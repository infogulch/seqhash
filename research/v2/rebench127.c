#include "fields.h"
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#define MiB (1<<20)
int main(){
  f127 T[256][4]; FILE*f=fopen("seqhash127_table.bin","rb"); fread(T,1,16384,f); fclose(f);
  size_t N=64ULL*MiB; uint8_t*buf=aligned_alloc(64,N); for(size_t i=0;i<N;i++) buf[i]=i*131+17;
  volatile uint64_t sink=0; double best=1e300;
  for(int r=0;r<3;r++){ f127 a[4]={{1,0},{0,0},{0,0},{1,0}},t[4];
    struct timespec t0,t1; clock_gettime(CLOCK_MONOTONIC,&t0);
    for(size_t i=0;i<N;i++){m127(t,a,T[buf[i]]);a[0]=t[0];a[1]=t[1];a[2]=t[2];a[3]=t[3];}
    clock_gettime(CLOCK_MONOTONIC,&t1); double dt=(t1.tv_sec-t0.tv_sec)+1e-9*(t1.tv_nsec-t0.tv_nsec);
    if(dt<best)best=dt; sink^=a[0].w[0];}
  printf("seqhash127 real table 64 MiB: %.1f MB/s  %.2f ns/byte  sink=%llx\n",(N/best)/MiB,1e9*best/N,(unsigned long long)sink);
  /* also GF(2^64) lazy with v1 table */
  uint64_t T64[256][4]; f=fopen("../../seqhash_table_v1.bin","rb"); fread(T64,1,8192,f); fclose(f);
  best=1e300;
  for(int r=0;r<3;r++){ uint64_t a[4]={1,0,0,1},t[4];
    struct timespec t0,t1; clock_gettime(CLOCK_MONOTONIC,&t0);
    for(size_t i=0;i<N;i++){m64_lazy(t,a,T64[buf[i]]);a[0]=t[0];a[1]=t[1];a[2]=t[2];a[3]=t[3];}
    clock_gettime(CLOCK_MONOTONIC,&t1); double dt=(t1.tv_sec-t0.tv_sec)+1e-9*(t1.tv_nsec-t0.tv_nsec);
    if(dt<best)best=dt; sink^=a[0];}
  printf("seqhash64  lazy  real table: %.1f MB/s  %.2f ns/byte\n",(N/best)/MiB,1e9*best/N);
  best=1e300;
  for(int r=0;r<3;r++){ uint64_t a[4]={1,0,0,1},t[4];
    struct timespec t0,t1; clock_gettime(CLOCK_MONOTONIC,&t0);
    for(size_t i=0;i<N;i++){m64_eager(t,a,T64[buf[i]]);a[0]=t[0];a[1]=t[1];a[2]=t[2];a[3]=t[3];}
    clock_gettime(CLOCK_MONOTONIC,&t1); double dt=(t1.tv_sec-t0.tv_sec)+1e-9*(t1.tv_nsec-t0.tv_nsec);
    if(dt<best)best=dt; sink^=a[0];}
  printf("seqhash64  eager real table: %.1f MB/s  %.2f ns/byte\n",(N/best)/MiB,1e9*best/N);
  free(buf);
}
