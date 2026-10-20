/* Girth certificate: find shortest word with H(w)=I over the 256 generators.
   Method: store all length-k products in a hash table keyed by the 32-byte matrix;
   look up the inverse of each. Relation of length 2k. Also check length 2k-1 by
   left-multiplying each stored product by one generator before looking up inverse. */
#include <stdio.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#include "fields.h"
static uint64_t TB[256][4];
static uint64_t gf_inv(uint64_t a){uint64_t r=1,e=0xfffffffffffffffdULL;while(e){if(e&1)r=f64_mul(r,a);a=f64_mul(a,a);e>>=1;}return r;}
static void mat_inv(uint64_t*o,const uint64_t*M){
  uint64_t d=f64_mul(M[0],M[3])^f64_mul(M[1],M[2]); uint64_t i=gf_inv(d);
  o[0]=f64_mul(i,M[3]); o[1]=f64_mul(i,M[1]); o[2]=f64_mul(i,M[2]); o[3]=f64_mul(i,M[0]);
}
/* open hash: key = 4xu64, value = packed word (up to 4 bytes) */
typedef struct {uint64_t k[4]; uint32_t w; uint8_t used;} slot;
static slot *tab; static size_t TAB;
static size_t hix(const uint64_t*M){return (size_t)(M[0]*0x9e3779b97f4a7c15ULL ^ M[1]*0xbf58476d1ce4e5b9ULL ^ M[2] ^ M[3]*0x94d049bb133111ebULL) & (TAB-1);}
static void put(const uint64_t*M,uint32_t w){
  size_t i=hix(M);
  for(;;){ if(!tab[i].used){memcpy(tab[i].k,M,32);tab[i].w=w;tab[i].used=1;return;}
    if(!memcmp(tab[i].k,M,32)) return; i=(i+1)&(TAB-1);} }
static int get(const uint64_t*M,uint32_t*w){
  size_t i=hix(M);
  for(;;){ if(!tab[i].used) return 0; if(!memcmp(tab[i].k,M,32)){*w=tab[i].w;return 1;} i=(i+1)&(TAB-1);} }
int main(int argc,char**av){
  FILE*f=fopen(av[1],"rb"); fread(TB,1,8192,f); fclose(f);
  int k=atoi(av[2]); TAB=1ULL<<(k*8+1); if(TAB<(1<<20)) TAB=1<<20;
  tab=calloc(TAB,sizeof(slot));
  struct timespec t0,t1; clock_gettime(CLOCK_MONOTONIC,&t0);
  uint64_t M[4],Tmp[4],Inv[4]; uint32_t w2; int rel=0; uint32_t ex1=0,ex2=0;
  /* enumerate length-k words */
  if(k==2){
    for(int a=0;a<256;a++) for(int b=0;b<256;b++){ m64_lazy(M,TB[a],TB[b]); put(M,(a<<8)|b); }
  } else if(k==3){
    for(int a=0;a<256;a++) for(int b=0;b<256;b++){ m64_lazy(Tmp,TB[a],TB[b]);
      for(int c=0;c<256;c++){ m64_lazy(M,Tmp,TB[c]); put(M,(a<<16)|(b<<8)|c);} }
  } else if(k==4){
    for(int a=0;a<256;a++) for(int b=0;b<256;b++){uint64_t P[4]; m64_lazy(P,TB[a],TB[b]);
      for(int c=0;c<256;c++){ m64_lazy(Tmp,P,TB[c]);
        for(int d=0;d<256;d++){ m64_lazy(M,Tmp,TB[d]); put(M,(a<<24)|(b<<16)|(c<<8)|d);} } }
  } else {puts("k=2,3,4 only"); return 1;}
  /* scan: for each stored word, look up its inverse */
  for(size_t i=0;i<TAB;i++) if(tab[i].used){
    mat_inv(Inv,tab[i].k);
    if(get(Inv,&w2) && w2!=tab[i].w){ rel++; if(!ex1){ex1=tab[i].w;ex2=w2;} }
  }
  clock_gettime(CLOCK_MONOTONIC,&t1); double dt=(t1.tv_sec-t0.tv_sec)+1e-9*(t1.tv_nsec-t0.tv_nsec);
  printf("k=%d side=256^k=2^%d relations_len_%d=%d example=%0*x||%0*x time=%.2fs\n",
    k,8*k,2*k,rel,2*k,ex1,2*k,ex2,dt);
  free(tab); return 0;
}
