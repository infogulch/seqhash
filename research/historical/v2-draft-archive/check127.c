#include "fields.h"
#include <time.h>
#include <stdio.h>
#include <string.h>
static f127 gf_sq(f127 a){return f127_mul(a,a);}
static f127 gf_inv(f127 a){f127 r={{1,0}},base=a; uint64_t lo=0xfffffffffffffffeULL,hi=0x7fffffffffffffffULL;
  for(int i=0;i<64;i++){if(lo&1)r=f127_mul(r,base);base=gf_sq(base);lo>>=1;}
  for(int i=0;i<63;i++){if(hi&1)r=f127_mul(r,base);base=gf_sq(base);hi>>=1;} return r;}
static f127 det(const f127*M){return f127_add(f127_mul(M[0],M[3]),f127_mul(M[1],M[2]));}
int main(){
  f127 T[256][4]; FILE*f=fopen("seqhash127_table.bin","rb"); if(fread(T,1,16384,f)!=16384) return 1; fclose(f);
  int ok=0;
  for(int b=0;b<256;b++){f127 d=det(T[b]); if(d.w[0]==1 && d.w[1]==0) ok++; else printf("det fail byte %d %llx:%llx\n",b,(unsigned long long)d.w[1],(unsigned long long)d.w[0]);}
  printf("det=1 count: %d/256\n",ok);
  /* empty hash = I; hash of single bytes distinct */
  f127 acc[4]={{1,0},{0,0},{0,0},{1,0}},tmp[4];
  int distinct=1; f127 seen[256][4];
  for(int b=0;b<256;b++){ memcpy(acc,T[b],sizeof acc); memcpy(seen[b],acc,sizeof acc);
    for(int j=0;j<b;j++) if(!memcmp(seen[j],acc,sizeof acc)){distinct=0;printf("collision %d %d\n",j,b);} }
  printf("length-1 digests distinct: %d\n",distinct);
  /* associative: h(ab)=h(a)h(b) */
  f127 ab[4],a_[4],b_[4],p[4];
  m127(ab,(f127*)T[0x61],(f127*)T[0x62]); /* "ab" */
  memcpy(a_,T[0x61],sizeof a_); memcpy(b_,T[0x62],sizeof b_);
  /* hash "ab" via hash_bytes style */
  f127 h[4]={{1,0},{0,0},{0,0},{1,0}}; m127(tmp,h,T[0x61]); memcpy(h,tmp,sizeof h); m127(tmp,h,T[0x62]); memcpy(h,tmp,sizeof h);
  printf("associativity ab: %d\n", !memcmp(h,ab,sizeof h));
  /* throughput */
  uint8_t *buf=malloc(64<<20); for(size_t i=0;i<(64<<20);i++) buf[i]=i;
  struct timespec t0,t1; clock_gettime(CLOCK_MONOTONIC,&t0);
  f127 A[4]={{1,0},{0,0},{0,0},{1,0}};
  for(size_t i=0;i<(64<<20);i++){m127(tmp,A,T[buf[i]]);memcpy(A,tmp,sizeof A);}
  clock_gettime(CLOCK_MONOTONIC,&t1);
  double dt=(t1.tv_sec-t0.tv_sec)+1e-9*(t1.tv_nsec-t0.tv_nsec);
  printf("seqhash127 64 MiB: %.1f MB/s  %.2f ns/byte  sink=%llx\n",64.0/dt,1e9*dt/(64<<20),(unsigned long long)A[0].w[0]);
  free(buf); return 0;
}
