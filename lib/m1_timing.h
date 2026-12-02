/* Opt-in wall timers. No MPI collectives, no changes to solver state. */
#ifndef M1_TIMING_H
#define M1_TIMING_H
#include <stdlib.h>
#include <stdio.h>
#include <string.h>
#define PT_N 32
static int pt_enabled=-1,pt_active=0,pt_depth=0,pt_count=0;
static const char *pt_names[PT_N];
static double pt_in[PT_N],pt_ex[PT_N],pt_start[32],pt_child[32];
static int pt_id[32],pt_calls[PT_N];
static FILE *pt_file=NULL,*pt_heat=NULL;
static int pt_on(void) {
 if(pt_enabled<0){const char *v=getenv("PICES_TIMING");pt_enabled=v&&!strcmp(v,"1");}
 return pt_enabled;
}
static void pt_push(const char *name) {
 int i;if(!pt_active)return;
 for(i=0;i<pt_count;i++)if(!strcmp(name,pt_names[i]))break;
 if(i==pt_count){if(pt_count==PT_N)abort();pt_names[pt_count++]=name;}
 if(pt_depth==32)abort();
 pt_id[pt_depth]=i;pt_child[pt_depth]=0;pt_start[pt_depth++]=MPI_Wtime();
}
static void pt_pop(void) {
 int i;double d;if(!pt_active)return;
 if(!pt_depth)abort();--pt_depth;i=pt_id[pt_depth];d=MPI_Wtime()-pt_start[pt_depth];
 pt_in[i]+=d;pt_ex[i]+=d-pt_child[pt_depth];pt_calls[i]++;
 if(pt_depth)pt_child[pt_depth-1]+=d;
}
static void pt_begin(struct All_variables *E) {
 char path[1024];const char *dir;
 if(!pt_on())return;
 if(!pt_file){
  dir=getenv("PICES_TIMING_DIR");if(!dir)dir="timing";
  snprintf(path,sizeof(path),"%s/c_rank_%04d.jsonl",dir,E->parallel.me);pt_file=fopen(path,"w");
  snprintf(path,sizeof(path),"%s/heat_rank_%04d.jsonl",dir,E->parallel.me);pt_heat=fopen(path,"w");
  if(!pt_file||!pt_heat){fprintf(stderr,"Cannot create M1 timing files\n");MPI_Abort(E->parallel.world,73);}
  setvbuf(pt_file,NULL,_IOFBF,1048576);setvbuf(pt_heat,NULL,_IOFBF,1048576);
 }
 memset(pt_in,0,sizeof(pt_in));memset(pt_ex,0,sizeof(pt_ex));memset(pt_calls,0,sizeof(pt_calls));
 pt_depth=0;pt_active=1;pt_push("pices_advance");
}
static void pt_end(struct All_variables *E,int substeps) {
 int i;if(!pt_active)return;pt_pop();if(pt_depth)abort();pt_active=0;
 fprintf(pt_file,"{\"step\":%d,\"rank\":%d,\"substeps\":%d,\"timers\":{",E->monitor.solution_cycles,E->parallel.me,substeps);
 for(i=0;i<pt_count;i++)fprintf(pt_file,"%s\"%s\":{\"inclusive\":%.9g,\"exclusive\":%.9g,\"calls\":%d}",i?",":"",pt_names[i],pt_in[i],pt_ex[i],pt_calls[i]);
 fprintf(pt_file,"}}\n");fflush(pt_file);fflush(pt_heat);
}
#define PT_CALL(name,statement) do {pt_push(name);statement;pt_pop();} while(0)
#endif
