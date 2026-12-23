#ifndef CITCOMS_CBF_FAST_H
#define CITCOMS_CBF_FAST_H
/* Experimental P4 output path for a fixed mesh, one cap per rank, nprocz=2.
 * All caches live for one solver process and are rebuilt after a restart.
 * The PG and non-output diagnostic paths always use the original operator. */
#include <stdlib.h>
#include <math.h>
#include <float.h>
#include <string.h>

static int CBF_fast_enabled(void)
{
    const char *s=getenv("CITCOMS_CBF_FAST");
    return s && !strcmp(s,"1");
}

struct CBF_fast_pass {
    int peer, n, *node;
    double *send, *recv;
};
struct CBF_fast_plane {
    struct All_variables *owner;
    int level, nno, nsf, elz, nfaces, npasses;
    double *mass, *rhs, *q, *weights, area;
    struct CBF_fast_pass *pass;
    MPI_Request *req;
};

static void CBF_fast_require(struct All_variables *E,int ok,const char *why)
{
    if(!ok) {
        fprintf(stderr,"CBF_FAST failed on rank %d: %s\n",E->parallel.me,why);
        fflush(stderr);
        MPI_Abort(E->parallel.world,73);
        abort();
    }
}

static void *CBF_fast_alloc(struct All_variables *E,size_t n,size_t size)
{
    void *p=calloc(n ? n : 1,size);
    CBF_fast_require(E,p!=NULL,"allocation");
    return p;
}

/* Filter each original horizontal pass in place order, including cap seams
 * and the extra corner contributions. Vertical exchanges only touch the
 * internal radial interface and have no support at the physical boundary. */
static void CBF_fast_setup(struct All_variables *E,struct CBF_fast_plane *c,int top)
{
    int lev=c->level,k,i,node,e,f,a,d,side=top?SIDE_TOP:SIDE_BOTTOM;
    double x[4][3];
    c->mass=CBF_fast_alloc(E,c->nno+2,sizeof(double));
    c->rhs=CBF_fast_alloc(E,c->nno+2,sizeof(double));
    c->q=CBF_fast_alloc(E,c->nno+2,sizeof(double));
    c->weights=CBF_fast_alloc(E,4*c->nfaces,sizeof(double));
    for(f=0;f<c->nfaces;f++) {
        double *w=c->weights+4*f;
        e=f*c->elz+(top?c->elz:1);
        for(a=0;a<4;a++) {
            node=E->ien[1][e].node[sidenodes[side][a+1]];
            CBF_fast_require(E,(E->node[1][node]&TBZ)!=0,"non-Dirichlet boundary");
            for(d=0;d<3;d++)x[a][d]=E->X[lev][1][d+1][node];
        }
        CBF_face_gll_mass(x,w);
        for(a=0;a<4;a++) {
            node=E->ien[1][e].node[sidenodes[side][a+1]];
            CBF_fast_require(E,w[a]>0 && isfinite(w[a]),"invalid face weight");
            c->mass[node]+=w[a];
            c->area+=w[a];
        }
    }
    c->npasses=E->parallel.TNUM_PASS[lev][1];
    c->pass=CBF_fast_alloc(E,c->npasses,sizeof(*c->pass));
    c->req=CBF_fast_alloc(E,2*c->npasses,sizeof(*c->req));
    for(k=1;k<=c->npasses;k++) {
        struct CBF_fast_pass *p=c->pass+k-1;
        int count=E->parallel.NUM_NODE[lev][1].pass[k],j;
        p->peer=E->parallel.PROCESSOR[lev][1].pass[k];
        if(p->peer==-1)continue;
        CBF_fast_require(E,p->peer>=0 && p->peer%2==top,"unexpected horizontal peer");
        for(j=0;j<2;j++) {
            int n=0;
            for(i=1;i<=count;i++) {
                node=E->parallel.EXCHANGE_NODE[lev][1][i].pass[k];
                CBF_fast_require(E,node>0 && node<=c->nno,"exchange node index");
                if((node-1)%E->lmesh.noz==(top?E->lmesh.noz-1:0)) {
                    if(j)p->node[n]=node;
                    n++;
                }
            }
            if(!j) {
                p->n=n;
                p->node=CBF_fast_alloc(E,n,sizeof(int));
                p->send=CBF_fast_alloc(E,n,sizeof(double));
                p->recv=CBF_fast_alloc(E,n,sizeof(double));
            }
        }
    }
}

/* Match exchange_node_d: pack before adding, sum local images first, then
 * remote images in the original pass order regardless of completion order. */
static void CBF_fast_exchange(struct All_variables *E,struct CBF_fast_plane *c,double *v)
{
    int i,k,nreq=0,me=E->parallel.me;
    for(k=0;k<c->npasses;k++) {
        struct CBF_fast_pass *p=c->pass+k;
        if(p->peer<0)continue;
        for(i=0;i<p->n;i++)p->send[i]=v[p->node[i]];
        if(p->peer!=me)
            MPI_Isend(p->send,p->n,MPI_DOUBLE,p->peer,257,E->parallel.world,&c->req[nreq++]);
    }
    for(k=0;k<c->npasses;k++) {
        struct CBF_fast_pass *p=c->pass+k;
        if(p->peer<0)continue;
        if(p->peer!=me)
            MPI_Irecv(p->recv,p->n,MPI_DOUBLE,p->peer,257,E->parallel.world,&c->req[nreq++]);
        else for(i=0;i<p->n;i++)v[p->node[i]]+=p->send[i];
    }
    MPI_Waitall(nreq,c->req,MPI_STATUSES_IGNORE);
    for(k=0;k<c->npasses;k++) {
        struct CBF_fast_pass *p=c->pass+k;
        if(p->peer<0 || p->peer==me)continue;
        for(i=0;i<p->n;i++)v[p->node[i]]+=p->recv[i];
    }
}

/* First accepted output: compare compact and full 3-D MPI assembly at every
 * physical boundary node. Both radial layers enter the original exchanges. */
static void CBF_fast_checked_exchange(struct All_variables *E,struct CBF_fast_plane *c,
                                      int top,int active,double *v)
{
    int i;
    double *ref[NCS]={NULL};
    ref[1]=CBF_fast_alloc(E,c->nno+2,sizeof(double));
    if(active) {
        memcpy(ref[1],v,(c->nno+2)*sizeof(double));
        CBF_fast_exchange(E,c,v);
    }
    E->exchange_node_d(E,ref,c->level);
    if(active)for(i=1;i<=c->nsf;i++) {
        int node=E->surf_node[1][i]-(top?0:E->lmesh.noz-1);
        CBF_fast_require(E,ref[1][node]==v[node],"compact vs full nodal assembly mismatch");
    }
    free(ref[1]);
}

static void CBF_fast_boundary(struct All_variables *E,int top,double *slice_flux[NCS],double stats[4])
{
    static struct CBF_fast_plane planes[2];
    struct CBF_fast_plane *c=&planes[top];
    int f,e,a,i,node,side=top?SIDE_TOP:SIDE_BOTTOM,active=E->parallel.me_loc[3]==top;
    int first=c->owner==NULL;
    double *rhs[NCS]={NULL},*mass[NCS]={NULL},*q[NCS]={NULL};
    double totals[2]={0,0},global_totals[2],extrema[2]={-DBL_MAX,DBL_MAX},global_extrema[2];
    const double sign=top?1.0:-1.0;
    const double scale=(double)E->data.k0*E->data.ref_temperature/(E->data.radius_km*1000.0);
    double t0=MPI_Wtime(),t1,t2,t3,t4,times[5],peak[5];
    if(first) {
        CBF_fast_require(E,CBF_binary_enabled() && E->pices.enabled && E->pices.p4 &&
            E->parallel.nprocz==2 && E->parallel.me_loc[3]==E->parallel.me%2 &&
            E->sphere.caps_per_proc==1 && E->lmesh.elz>0 && E->lmesh.noz==E->lmesh.elz+1 &&
            E->lmesh.nsf*E->lmesh.noz==E->lmesh.nno &&
            E->lmesh.nel%E->lmesh.elz==0,"requires fixed-mesh P4, binary, nprocz=2 and one local cap");
        c->owner=E; c->level=E->mesh.levmax; c->elz=E->lmesh.elz;
        c->nno=E->lmesh.nno; c->nsf=E->lmesh.nsf; c->nfaces=E->lmesh.nel/c->elz;
        if(active)CBF_fast_setup(E,c,top);
        CBF_fast_checked_exchange(E,c,top,active,c->mass);
    }
    CBF_fast_require(E,c->owner==E && c->level==E->mesh.levmax && c->nno==E->lmesh.nno &&
        c->nsf==E->lmesh.nsf && c->elz==E->lmesh.elz,"mesh changed after cache construction");
    t1=MPI_Wtime();
    if(active) {
        rhs[1]=c->rhs; mass[1]=c->mass; q[1]=c->q;
        for(i=1;i<=c->nsf;i++) {
            node=E->surf_node[1][i]-(top?0:E->lmesh.noz-1);
            c->rhs[node]=0;
        }
        for(f=0;f<c->nfaces;f++) {
            e=f*c->elz+(top?c->elz:1);
            for(a=0;a<4;a++) {
                int b=sidenodes[side][a+1];
                double r=E->pices.heat_residual[e*8+b-1];
                CBF_fast_require(E,isfinite(r),"non-finite boundary RHS");
                c->rhs[E->ien[1][e].node[b]]+=r;
            }
        }
    }
    t2=MPI_Wtime();
    if(first)CBF_fast_checked_exchange(E,c,top,active,c->rhs);
    else if(active)CBF_fast_exchange(E,c,c->rhs);
    t3=MPI_Wtime();
    if(active) {
        for(i=1;i<=c->nsf;i++) {
            node=E->surf_node[1][i]-(top?0:E->lmesh.noz-1);
            CBF_fast_require(E,c->mass[node]>0 && isfinite(c->mass[node]),"invalid assembled mass");
            c->q[node]=sign*scale*c->rhs[node]/c->mass[node];
            CBF_fast_require(E,isfinite(c->q[node]),"non-finite flux");
            slice_flux[1][i]=c->q[node];
            if(stats) {
                extrema[0]=fmax(extrema[0],c->q[node]);
                extrema[1]=fmin(extrema[1],c->q[node]);
            }
        }
        for(f=0;f<c->nfaces;f++) {
            e=f*c->elz+(top?c->elz:1);
            for(a=0;a<4;a++) {
                node=E->ien[1][e].node[sidenodes[side][a+1]];
                totals[0]+=c->weights[f*4+a]*c->q[node];
            }
        }
        totals[1]=c->area;
    }
    MPI_Allreduce(totals,global_totals,2,MPI_DOUBLE,MPI_SUM,E->parallel.world);
    if(stats) {
        double length=E->data.radius_km*1000.;
        MPI_Allreduce(extrema,global_extrema,1,MPI_DOUBLE,MPI_MAX,E->parallel.world);
        MPI_Allreduce(extrema+1,global_extrema+1,1,MPI_DOUBLE,MPI_MIN,E->parallel.world);
        stats[0]=global_totals[0]*length*length;
        stats[1]=global_extrema[0]; stats[2]=global_extrema[1];
        stats[3]=global_totals[1]*length*length;
    }
    t4=MPI_Wtime();
    CBF_binary_boundary(E,top,rhs,mass,q,global_totals);
    times[0]=t1-t0; times[1]=t2-t1; times[2]=t3-t2; times[3]=t4-t3; times[4]=MPI_Wtime()-t4;
    MPI_Reduce(times,peak,5,MPI_DOUBLE,MPI_MAX,0,E->parallel.world);
    if(E->parallel.me==0) {
        const char *label=top?"top":"bottom";
        if(first)fprintf(E->fp,"CBF_FAST_VERIFY step=%d boundary=%s mass=exact rhs=exact status=PASS\n",
                         E->monitor.solution_cycles,label);
        fprintf(E->fp,"CBF_FAST_TIMING step=%d boundary=%s setup_s=%.9g assembly_s=%.9g exchange_s=%.9g integrate_s=%.9g write_s=%.9g\n",
                E->monitor.solution_cycles,label,peak[0],peak[1],peak[2],peak[3],peak[4]);
        fprintf(E->fp,"CBF_GLL_Q1 boundary=%s mean_W_m2=%.16e area_nd=%.16e\n",
                label,global_totals[0]/global_totals[1],global_totals[1]);
        fflush(E->fp);
    }
}
#endif
