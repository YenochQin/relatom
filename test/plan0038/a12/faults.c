/* Only loaded in a private serial CI child. Stop once at a real transaction
   boundary. The parent controls only the child it started. */
#define _GNU_SOURCE
#include <dlfcn.h>
#include <errno.h>
#include <fcntl.h>
#include <signal.h>
#include <stdarg.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <unistd.h>

static int armed=1;
static int match(const char *path,const char *suffix,const char *mode) {
    const char *root=getenv("A12_PRIVATE"), *action=getenv("A12_EVENT");
    return armed && action && root && *root && !strcmp(action,mode)
        && !strncmp(path,root,strlen(root))
        && !strncmp(path+strlen(root),suffix,strlen(suffix));
}
static void pause_here(void) {
    armed=0;
    int fd=creat("barrier",0600);
    if(fd<0) _exit(119);
    close(fd);
    raise(SIGSTOP);
}
int rename(const char *a,const char *b) {
    int (*next)(const char*,const char*)=dlsym(RTLD_NEXT,"rename");
    if(match(b,"/CURRENT","full")) {
        armed=0;
        dprintf(2,"A12 injected ENOSPC before CURRENT\n");
        errno=ENOSPC;
        return -1;
    }
    if(match(b,"/CURRENT","interrupt") || (match(b,"/stage/","writer") && !strstr(b,".ready"))) pause_here();
    return next(a,b);
}
int open64(const char *path,int flags,...) {
    int (*next)(const char*,int,...)=dlsym(RTLD_NEXT,"open64");
    mode_t mode=0;
    if((flags&O_CREAT) || (flags&O_TMPFILE)==O_TMPFILE) {
        va_list ap; va_start(ap,flags); mode=va_arg(ap,mode_t); va_end(ap);
    }
    int fd=next(path,flags,mode);
    if(fd>=0 && (flags&O_ACCMODE)==O_RDONLY && match(path,"/tables/","reader")) pause_here();
    return fd;
}
