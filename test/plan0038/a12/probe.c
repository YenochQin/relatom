/* Optional Open MPI Fortran binding probe. Count logical endpoint payload,
   excluding self. Never infer link traffic or shared-window volume. */
#define _GNU_SOURCE
#include <mpi.h>
#include <dlfcn.h>
#include <stdio.h>
#include <time.h>
#include <unistd.h>

typedef unsigned long long u64;
static u64 calls[5], bytes[5], nanos[5];
static u64 tick(void) {
    struct timespec t;
    clock_gettime(CLOCK_MONOTONIC, &t);
    return (u64)t.tv_sec*1000000000 + t.tv_nsec;
}
static void measure(int i, int count, MPI_Datatype type, MPI_Comm comm, int root, u64 elapsed) {
    int rank, size, width;
    PMPI_Comm_rank(comm, &rank);
    PMPI_Comm_size(comm, &size);
    calls[i]++;
    nanos[i]+=elapsed;
    if (size<=1 || rank==root || count<=0) return;
    PMPI_Type_size(type,&width);
    bytes[i]+=(u64)width*count;
}
#define RUN(name,args,id,n,t,root) do { \
    static __typeof__(&PMPI_##name) next; \
    if(!next) next=dlsym(RTLD_NEXT,"PMPI_" #name); \
    if(!next) _exit(121); \
    u64 start=tick(); int rc=next args; \
    if(rc==MPI_SUCCESS) measure(id,n,t,c,root,tick()-start); \
    return rc; } while(0)
int PMPI_Bcast(void *a,int n,MPI_Datatype t,int r,MPI_Comm c) {
    RUN(Bcast,(a,n,t,r,c),0,n,t,r);
}
int PMPI_Allreduce(const void *a,void *b,int n,MPI_Datatype t,MPI_Op op,MPI_Comm c) {
    RUN(Allreduce,(a,b,n,t,op,c),1,n,t,-1);
}
int PMPI_Reduce(const void *a,void *b,int n,MPI_Datatype t,MPI_Op op,int r,MPI_Comm c) {
    RUN(Reduce,(a,b,n,t,op,r,c),2,n,t,r);
}
int PMPI_Gather(const void *a,int n,MPI_Datatype t,void *b,int m,MPI_Datatype u,int r,MPI_Comm c) {
    RUN(Gather,(a,n,t,b,m,u,r,c),3,n,t,r);
}
int PMPI_Scatter(const void *a,int n,MPI_Datatype t,void *b,int m,MPI_Datatype u,int r,MPI_Comm c) {
    RUN(Scatter,(a,n,t,b,m,u,r,c),4,m,u,r);
}
__attribute__((destructor)) static void report(void) {
    const char *names[]={"bcast","allreduce","reduce","gather","scatter"};
    for(int i=0;i<5;i++) if(calls[i])
        dprintf(2,"A12_MPI pid=%d op=%s calls=%llu bytes=%llu ns=%llu\n",
                getpid(),names[i],calls[i],bytes[i],nanos[i]);
}
