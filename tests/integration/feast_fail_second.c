#define _GNU_SOURCE
#include <complex.h>
#include <dlfcn.h>
#include <stdio.h>
#include <stdlib.h>
typedef void (*feast_fn)(const char *, const int *, const double _Complex *, const int *, const int *, int *, double *, int *, const double *, const double *, const int *, double *, double _Complex *, int *, double *, int *);
void zfeast_hcsrev(const char *u, const int *n, const double _Complex *a, const int *ia, const int *ja, int *fpm, double *eps, int *loop, const double *lo, const double *hi, const int *m0, double *e, double _Complex *x, int *m, double *res, int *info) {
 static int calls=0;
 static feast_fn original;
 if(!original) { original=(feast_fn)dlsym(RTLD_NEXT,"zfeast_hcsrev"); if(!original) {fprintf(stderr,"missing original FEAST\n");abort();} }
 if(*n==144 && ++calls==2) { *info=-73; *m=0; fprintf(stderr,"INJECTED_FEAST_SECOND n=%d\n",*n); return; }
 original(u,n,a,ia,ja,fpm,eps,loop,lo,hi,m0,e,x,m,res,info);
 if(*n==144 && calls==1) fprintf(stderr,"FIRST_FEAST info=%d states=%d\n",*info,*m);
}
