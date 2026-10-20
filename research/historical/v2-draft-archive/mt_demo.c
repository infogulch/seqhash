/* Demonstrate Mullan-Tsaban phase-1 meet-in-the-middle against v1, with a truncated code of C bits.
   Expected work ~2^{C/2}.  Confirms the attack shape scales as predicted. */
#include <stdio.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#include "fields.h"
static uint64_t TB[256][4];
static uint64_t gf_inv(uint64_t a){uint64_t r=1,e=0xfffffffffffffffdULL;while(e){if(e&1)r=f64_mul(r,a);a=f64_mul(a,a);e>>=1;}return r;}
static void word8(uint64_t x,uint64_t*M){uint64_t t[4];memcpy(M,TB[x&255],32);for(int i=1;i<8;i++){m64_lazy(t,M,TB[(x>>(8*i))&255]);memcpy(M,t,32);}}
/* code of CT : a/c ; code of C^{-1}T : d/c  (Proposition 3.8 of Mullan-Tsaban) */
int main(int argc,char**av){
  FILE*f=fopen(av[1],"rb"); fread(TB,1,8192,f); fclose(f);
  int C=atoi(av[2]); uint64_t mask=(C>=64)?~0ULL:((1ULL<<C)-1);
  size_t N=1ULL<<(C/2 + 1);   /* a few times sqrt */
  typedef struct{uint32_t code; uint64_t x; uint8_t kind;} E;  /* kind 0: a/c, kind 1: d/c */
  E*tab=malloc(N*2*sizeof(E)); size_t n=0;
  struct timespec t0,t1; clock_gettime(CLOCK_MONOTONIC,&t0);
  for(size_t i=0;i<N && n<N*2;i++){
    uint64_t x=i*0x9e3779b97f4a7c15ULL; uint64_t M[4]; word8(x,M);
    if(M[2]==0) continue;
    uint64_t inv=gf_inv(M[2]);
    tab[n++] = (E){(uint32_t)(f64_mul(M[0],inv)&mask), x, 0};
    tab[n++] = (E){(uint32_t)(f64_mul(M[3],inv)&mask), x, 1};
  }
  /* sort by code */
  int cmp(const void*a,const void*b){const E*A=a,*B=b; if(A->code<B->code)return -1; if(A->code>B->code)return 1; return (int)A->kind-(int)B->kind;}
  qsort(tab,n,sizeof(E),cmp);
  int hits=0; uint64_t x0=0,x1=0;
  for(size_t i=1;i<n;i++) if(tab[i].code==tab[i-1].code && tab[i].kind!=tab[i-1].kind){hits++; x0=tab[i-1].x; x1=tab[i].x; if(hits<=3) printf("hit code=%08x x0=%016llx (kind%d) x1=%016llx (kind%d)\n",tab[i].code,(unsigned long long)x0,tab[i-1].kind,(unsigned long long)x1,tab[i].kind);}
  clock_gettime(CLOCK_MONOTONIC,&t1); double dt=(t1.tv_sec-t0.tv_sec)+1e-9*(t1.tv_nsec-t0.tv_nsec);
  /* verify last hit: product of the two 8-byte words lands in Borel (c=0 after product? for kind0 then kind1: M1*M0 has form upper-triangular in the eigenbasis of [1:0], i.e. bottom-left = 0) */
  if(hits){
    uint64_t A[4],B[4],P[4];
    /* reconstruct: if kind0 then kind1: we need M_{kind1} * M_{kind0}  or vice versa depending on order in paper: h(vu) with v kind0-code = u kind1-code of inverse */
    /* Our encoding: kind0 stores a/c of M (= code of MT), kind1 stores d/c of M (= code of M^{-1}T). Match kind0(v)==kind1(u) => M_u^{-1} T = M_v T => M_v M_u in T? Wait. */
    /* Prop: code(CT)=a/c, code(C^{-1}T)=d/c. Match code(C1 T)=code(C2^{-1} T) => C1 T = C2^{-1} T => C2 C1 in T (Borel). So word = word(C2)||word(C1) with kind1(C2) matched to kind0(C1). */
    uint64_t u=x1, v=x0; if(tab[0].kind){} /* silence */
    /* find the matched pair properly from last printed — recompute: */
    for(size_t i=1;i<n;i++) if(tab[i].code==tab[i-1].code && tab[i].kind!=tab[i-1].kind){
      uint64_t ck0 = tab[i-1].kind==0? tab[i-1].x : tab[i].x;
      uint64_t ck1 = tab[i-1].kind==1? tab[i-1].x : tab[i].x;
      word8(ck1,A); word8(ck0,B); m64_lazy(P,A,B);
      printf("verify Borel (P[2]==0): %d  P=%016llx %016llx %016llx %016llx\n", P[2]==0,
        (unsigned long long)P[0],(unsigned long long)P[1],(unsigned long long)P[2],(unsigned long long)P[3]);
      break;
    }
  }
  printf("C=%d N=2^%.1f hits=%d time=%.2fs\n",C,__builtin_log2((double)N),hits,dt);
  free(tab); return 0;
}
