#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <time.h>
#include "fields.h"
#define MiB (1<<20)
static double now(void){struct timespec t; clock_gettime(CLOCK_MONOTONIC,&t); return t.tv_sec+1e-9*t.tv_nsec;}
static volatile uint64_t sink;
int main(int argc,char**av){
    size_t N=(size_t)(argc>1?atoi(av[1]):64)*MiB; int reps=argc>2?atoi(av[2]):3;
    uint8_t *buf=aligned_alloc(64,N); for(size_t i=0;i<N;i++) buf[i]=(uint8_t)(i*131u+17u);
    printf("N=%zu MiB, best of %d\n", N/MiB, reps);

    /* GF(2^64) eager */
    {uint64_t T[256][4]; for(int b=0;b<256;b++){T[b][0]=0x9e3779b97f4a7c15ULL^(uint64_t)b*0x100000001b3ULL;T[b][1]=0xc2b2ae3d27d4eb4fULL^b;T[b][2]=0x165667b19e3779f9ULL^b*7;T[b][3]=0x85ebca77c2b2ae63ULL^b*13;}
     double best=1e300; uint64_t chk=0;
     for(int r=0;r<reps;r++){uint64_t a[4]={1,0,0,1},t[4]; double t0=now();
      for(size_t i=0;i<N;i++){m64_eager(t,a,T[buf[i]]);a[0]=t[0];a[1]=t[1];a[2]=t[2];a[3]=t[3];}
      double dt=now()-t0; if(dt<best)best=dt; chk^=a[0]^a[3];}
     sink^=chk; printf("%-28s %7.1f MB/s  %6.2f ns/byte\n","GF(2^64) eager (v1-like)",(N/best)/MiB,1e9*best/N);}

    /* GF(2^64) lazy */
    {uint64_t T[256][4]; for(int b=0;b<256;b++){T[b][0]=0x9e3779b97f4a7c15ULL^(uint64_t)b*0x100000001b3ULL;T[b][1]=0xc2b2ae3d27d4eb4fULL^b;T[b][2]=0x165667b19e3779f9ULL^b*7;T[b][3]=0x85ebca77c2b2ae63ULL^b*13;}
     double best=1e300; uint64_t chk=0;
     for(int r=0;r<reps;r++){uint64_t a[4]={1,0,0,1},t[4]; double t0=now();
      for(size_t i=0;i<N;i++){m64_lazy(t,a,T[buf[i]]);a[0]=t[0];a[1]=t[1];a[2]=t[2];a[3]=t[3];}
      double dt=now()-t0; if(dt<best)best=dt; chk^=a[0]^a[3];}
     sink^=chk; printf("%-28s %7.1f MB/s  %6.2f ns/byte\n","GF(2^64) lazy-xor",(N/best)/MiB,1e9*best/N);}

    /* GF(2^127) */
    {f127 T[256][4]; for(int b=0;b<256;b++) for(int k=0;k<4;k++){T[b][k].w[0]=0x9e3779b97f4a7c15ULL*((uint64_t)b+k+1);T[b][k].w[1]=(0xbf58476d1ce4e5b9ULL*(b+3*k+1))&0x7fffffffffffffffULL;}
     double best=1e300; uint64_t chk=0;
     for(int r=0;r<reps;r++){f127 a[4]={{1,0},{0,0},{0,0},{1,0}},t[4]; double t0=now();
      for(size_t i=0;i<N;i++){m127(t,a,T[buf[i]]);a[0]=t[0];a[1]=t[1];a[2]=t[2];a[3]=t[3];}
      double dt=now()-t0; if(dt<best)best=dt; chk^=a[0].w[0]^a[3].w[0];}
     sink^=chk; printf("%-28s %7.1f MB/s  %6.2f ns/byte\n","GF(2^127) Karatsuba+red",(N/best)/MiB,1e9*best/N);}

    /* F_p 2^64-13493 */
    {uint64_t T[256][4]; for(int b=0;b<256;b++){T[b][0]=(1+b)%P64;T[b][1]=(2+3*(uint64_t)b)%P64;T[b][2]=(5+7*(uint64_t)b)%P64;T[b][3]=(11+13*(uint64_t)b)%P64;}
     double best=1e300; uint64_t chk=0;
     for(int r=0;r<reps;r++){uint64_t a[4]={1,0,0,1},t[4]; double t0=now();
      for(size_t i=0;i<N;i++){mp64(t,a,T[buf[i]]);a[0]=t[0];a[1]=t[1];a[2]=t[2];a[3]=t[3];}
      double dt=now()-t0; if(dt<best)best=dt; chk^=a[0]^a[3];}
     sink^=chk; printf("%-28s %7.1f MB/s  %6.2f ns/byte\n","F_p p=2^64-13493",(N/best)/MiB,1e9*best/N);}

    /* Goldilocks */
    {uint64_t T[256][4]; for(int b=0;b<256;b++){T[b][0]=(1+b)%PG;T[b][1]=(2+3*(uint64_t)b)%PG;T[b][2]=(5+7*(uint64_t)b)%PG;T[b][3]=(11+13*(uint64_t)b)%PG;}
     double best=1e300; uint64_t chk=0;
     for(int r=0;r<reps;r++){uint64_t a[4]={1,0,0,1},t[4]; double t0=now();
      for(size_t i=0;i<N;i++){mg(t,a,T[buf[i]]);a[0]=t[0];a[1]=t[1];a[2]=t[2];a[3]=t[3];}
      double dt=now()-t0; if(dt<best)best=dt; chk^=a[0]^a[3];}
     sink^=chk; printf("%-28s %7.1f MB/s  %6.2f ns/byte\n","Goldilocks F_p",(N/best)/MiB,1e9*best/N);}

    /* F_p 2^127-754845 */
    {u128 T[256][4]; for(int b=0;b<256;b++) for(int k=0;k<4;k++) T[b][k]=((u128)(0x9e3779b97f4a7c15ULL*(b+k+1))<<3 | (unsigned)(b+1)) % P127;
     double best=1e300; uint64_t chk=0;
     for(int r=0;r<reps;r++){u128 a[4]={1,0,0,1},t[4]; double t0=now();
      for(size_t i=0;i<N;i++){mp127(t,a,T[buf[i]]);a[0]=t[0];a[1]=t[1];a[2]=t[2];a[3]=t[3];}
      double dt=now()-t0; if(dt<best)best=dt; chk^=(uint64_t)a[0]^(uint64_t)a[3];}
     sink^=chk; printf("%-28s %7.1f MB/s  %6.2f ns/byte\n","F_p p=2^127-754845",(N/best)/MiB,1e9*best/N);}

    printf("sink=%llu\n",(unsigned long long)sink); free(buf);
}
