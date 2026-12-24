/* Opt-in P4 boundary archive for uniform, one-cap-per-rank partitions
 * with two radial ranks. Include after CBF_native_output.h.
 * On-disk header: Python struct <8s4I8d2I. Payload is IEEE binary64 LE.
 * Inputs are the unchanged GLL boundary arrays, before they are freed. */
#ifndef CITCOMS_CBF_BINARY_H
#define CITCOMS_CBF_BINARY_H
#include <stdint.h>
#include <limits.h>
#include <string.h>
#include <float.h>
#include <zlib.h>
#include <errno.h>
#include <unistd.h>
#include <stdlib.h>
#include <stdio.h>

static void cbfb_require(struct All_variables *E,int ok,const char *why)
{
    if(!ok) {
        fprintf(stderr,"CBF_BINARY rank=%d %s\n",E->parallel.me,why);
        fflush(stderr);
        MPI_Abort(E->parallel.world,74);
        abort();
    }
}

/* Freeze the output mode on the first writer call. All ranks must make
 * the same decision before taking different MPI communication paths. */
static int cbf_mode = -1;
static int CBF_binary_enabled(void) { return cbf_mode > 0; }
static int CBF_fast_enabled(void) { return cbf_mode == 2; }

static void CBF_check_output_mode(struct All_variables *E)
{
    const char *binary, *fast;
    int mode, pair[2], limits[2];
    if(cbf_mode>=0)return;
    binary=getenv("CITCOMS_CBF_BINARY");
    fast=getenv("CITCOMS_CBF_FAST");
    cbfb_require(E,(!binary || !strcmp(binary,"0") || !strcmp(binary,"1")) &&
                   (!fast || !strcmp(fast,"0") || !strcmp(fast,"1")),
                 "CITCOMS_CBF_BINARY and CITCOMS_CBF_FAST must be 0 or 1");
    mode=binary && !strcmp(binary,"1");
    if(fast && !strcmp(fast,"1")) {
        cbfb_require(E,mode,"CITCOMS_CBF_FAST=1 requires CITCOMS_CBF_BINARY=1");
        mode=2;
    }
    pair[0]=mode; pair[1]=-mode;
    MPI_Allreduce(pair,limits,2,MPI_INT,MPI_MAX,E->parallel.world);
    cbfb_require(E,limits[0]==-limits[1],"inconsistent CBF mode across MPI ranks");
    if(mode) {
        cbfb_require(E,E->pices.enabled && E->pices.p4 && E->output.output_q_surf_CBF &&
                     E->output.output_q_botm_CBF && E->parallel.nprocz==2 &&
                     E->parallel.me_loc[3]==E->parallel.me%2 && E->sphere.caps_per_proc==1,
                     "need P4, both boundaries, one cap and radial pairs");
    }
    cbf_mode=mode;
}

/* A positive restart can regenerate the same geometry. Check every byte,
 * including the header, before reusing it. Never silently invalidate older
 * archives by replacing their shared mesh or accepting a truncated one. */
static int cbfb_reuse_mesh(struct All_variables *E,const char *path,
                           const unsigned char h[96],const double *values,size_t len)
{
    unsigned char buf[65536];
    const unsigned char *p=(const unsigned char *)values;
    FILE *fp=fopen(path,"rb");
    int ok;
    if(!fp) {
        cbfb_require(E,errno==ENOENT,"cannot read existing cbf.mesh.bin");
        return 0;
    }
    ok=fread(buf,1,96,fp)==96 && !memcmp(buf,h,96);
    while(ok && len) {
        size_t n=len<sizeof(buf)?len:sizeof(buf);
        ok=fread(buf,1,n,fp)==n && !memcmp(buf,p,n);
        p+=n;
        len-=n;
    }
    ok=ok && fgetc(fp)==EOF && !ferror(fp);
    cbfb_require(E,fclose(fp)==0 && ok,"existing cbf.mesh.bin differs from current mesh");
    return 1;
}

/* Store the checked header and data as one atomic unit on the root rank.
 * The geometry's checksum identifies the grid and partition of each step. */
static uint32_t cbfb_store(struct All_variables *E,int mesh,int nn,int nf,int step,
                           const double *values,size_t count,double *meta,uint32_t grid)
{
    char path[768],tmp[800];
    unsigned char h[96];
    uint32_t fields[4],sum;
    FILE *fp;
    size_t len=count*sizeof(double);
    int n;
    cbfb_require(E,len<=UINT_MAX,"archive exceeds format v1 CRC length");
    n=mesh ? snprintf(path,sizeof(path),"%s/cbf.mesh.bin",E->control.data_dir)
           : snprintf(path,sizeof(path),"%s/cbf.%d.bin",E->control.data_dir,step);
    cbfb_require(E,n>0 && n<(int)sizeof(path),"archive path too long");
    memcpy(h,mesh?"GQ1P4v01":"DQ1P4v01",8);
    fields[0]=E->parallel.nproc; fields[1]=nn; fields[2]=nf; fields[3]=mesh?0:step;
    memcpy(h+8,fields,16);
    if(mesh)memset(h+24,0,64); else memcpy(h+24,meta,64);
    memcpy(h+88,&grid,4);
    sum=(uint32_t)crc32(0L,h,92);
    sum=(uint32_t)crc32(sum,(const Bytef *)values,(uInt)len);
    memcpy(h+92,&sum,4);
    if(mesh) {
        int fd;
        if(cbfb_reuse_mesh(E,path,h,values,len)) {
            fprintf(E->fp,"CBF_BINARY_MESH crc=%08x action=reused\n",(unsigned)sum);
            return sum;
        }
        snprintf(tmp,sizeof(tmp),"%s.tmp.XXXXXX",path);
        fd=mkstemp(tmp);
        cbfb_require(E,fd>=0,"cannot create temporary mesh");
        fp=fdopen(fd,"wb");
    } else {
        snprintf(tmp,sizeof(tmp),"%s.tmp",path);
        fp=fopen(tmp,"wb");
    }
    cbfb_require(E,fp!=NULL,"cannot open archive temporary file");
    cbfb_require(E,fwrite(h,1,sizeof(h),fp)==sizeof(h) &&
                    fwrite(values,sizeof(double),count,fp)==count && !ferror(fp),
                 "short archive write");
    cbfb_require(E,fclose(fp)==0,"archive close failed");
    if(mesh) {
        /* Publish only a complete mesh, without overwriting a racing writer. */
        int published=link(tmp,path)==0;
        cbfb_require(E,unlink(tmp)==0 && published,"cannot publish new cbf.mesh.bin");
        fprintf(E->fp,"CBF_BINARY_MESH crc=%08x action=created\n",(unsigned)sum);
    } else cbfb_require(E,rename(tmp,path)==0,"archive rename failed");
    return sum;
}

static void CBF_binary_boundary(struct All_variables *E,int top,double *rhs[NCS],
                                double *mass[NCS],double *q[NCS],double totals[2])
{
    static int initialized=0,staged=-1,nn=0,nf=0;
    static uint32_t grid=0;
    static double meta[8],*local=NULL,*gathered=NULL;
    int me=E->parallel.me,nr=E->parallel.nproc,step=E->monitor.solution_cycles;
    int i,e,a,d,node,lev=E->mesh.levmax,elz=E->lmesh.elz,surf=E->parallel.me_loc[3];
    double r=E->data.radius_km*1000.,start,mid,end;
    if(!initialized) {
        int pair[2],lo[2],hi[2],pos=0,ng,side=surf?SIDE_TOP:SIDE_BOTTOM;
        uint32_t one=1;
        double *block,*all=NULL,xyz[4][3],dm[4];
        cbfb_require(E,top && elz>0 && nr%2==0,"invalid radial pairing or call order");
        cbfb_require(E,*(unsigned char *)&one==1 && sizeof(double)==8 && DBL_MANT_DIG==53,
                     "format v1 requires little-endian binary64");
        nn=E->lmesh.nsf; nf=E->lmesh.nel/elz;
        pair[0]=nn;pair[1]=nf;
        MPI_Allreduce(pair,lo,2,MPI_INT,MPI_MIN,E->parallel.world);
        MPI_Allreduce(pair,hi,2,MPI_INT,MPI_MAX,E->parallel.world);
        cbfb_require(E,nn>0 && nf>0 && lo[0]==hi[0] && lo[1]==hi[1] &&
                     (3.0+7.0*nn+9.0*nf)*nr*sizeof(double)<=UINT_MAX,
                     "nonuniform or oversized partition");
        ng=3+nn*7+nf*9;
        local=(double *)malloc((size_t)3*nn*sizeof(double));
        block=(double *)malloc((size_t)ng*sizeof(double));
        if(!me) {
            all=(double *)malloc((size_t)nr*ng*sizeof(double));
            gathered=(double *)malloc((size_t)nr*3*nn*sizeof(double));
        }
        cbfb_require(E,local && block && (me || (all && gathered)),"allocation failed");
        block[pos++]=me;block[pos++]=E->sphere.capid[1];block[pos++]=surf;
        for(i=1;i<=nn;i++) {
            node=E->surf_node[1][i]-(surf?0:E->lmesh.noz-1);
            block[pos++]=node;
            for(d=1;d<=3;d++)block[pos++]=E->X[lev][1][d][node];
            for(d=1;d<=3;d++)block[pos++]=E->SX[lev][1][d][node];
        }
        for(e=surf?elz:1;e<=E->lmesh.nel;e+=elz) {
            block[pos++]=e;
            for(a=0;a<4;a++){
                node=E->ien[1][e].node[sidenodes[side][a+1]];
                block[pos++]=node;
                for(d=0;d<3;d++)xyz[a][d]=E->X[lev][1][d+1][node];
            }
            CBF_face_gll_mass(xyz,dm);
            for(a=0;a<4;a++)block[pos++]=dm[a];
        }
        cbfb_require(E,pos==ng,"geometry length mismatch");
        cbfb_require(E,MPI_Gather(block,ng,MPI_DOUBLE,all,ng,MPI_DOUBLE,0,E->parallel.world)==MPI_SUCCESS,
                     "geometry gather failed");
        if(!me)grid=cbfb_store(E,1,nn,nf,0,all,(size_t)nr*ng,meta,0);
        free(all); free(block);
        initialized=1;
    }
    cbfb_require(E,step>=0 && (top?staged<0:staged==step),"mismatched top/bottom call order");
    if(top)staged=step;
    if(!me) {
        meta[0]=E->monitor.elapsed_time;meta[1]=r;meta[2]=E->data.k0;meta[3]=E->data.ref_temperature;
        meta[4+2*top]=totals[0]*r*r;meta[5+2*top]=totals[1]*r*r;
    }
    if(surf==top)for(i=1;i<=nn;i++) {
        node=E->surf_node[1][i]-(top?0:E->lmesh.noz-1);
        local[3*(i-1)]=q[1][node];local[3*(i-1)+1]=rhs[1][node];local[3*(i-1)+2]=mass[1][node];
    }
    if(top)return;
    start=MPI_Wtime();
    cbfb_require(E,MPI_Gather(local,3*nn,MPI_DOUBLE,gathered,3*nn,MPI_DOUBLE,0,E->parallel.world)==MPI_SUCCESS,
                 "step gather failed");
    mid=MPI_Wtime();
    if(!me) {
        uint32_t crc=cbfb_store(E,0,nn,nf,step,gathered,(size_t)nr*3*nn,meta,grid);
        end=MPI_Wtime();
        fprintf(E->fp,"CBF_BINARY_V1 step=%d ranks=%d mesh_crc=%08x crc=%08x bytes=%lu root_gather_s=%.9g root_write_crc_s=%.9g\n",
                step,nr,(unsigned)grid,(unsigned)crc,(unsigned long)(96+(size_t)nr*nn*24),mid-start,end-mid);
        fflush(E->fp);
    }
    /* No ready notice can be published until the root's rename has succeeded. */
    MPI_Barrier(E->parallel.world);
    staged=-1;
}
#endif
