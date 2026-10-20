#include "fields.h"
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
static uint64_t gf_inv(uint64_t a){uint64_t r=1,e=0xfffffffffffffffdULL;while(e){if(e&1)r=f64_mul(r,a);a=f64_mul(a,a);e>>=1;}return r;}
int main(){
  /* Algebraic check of Mullan-Tsaban Prop 3.8 in char 2 / GL */
  int ok=0, trials=100000;
  for(int i=0;i<trials;i++){
    uint64_t A[4]={rand()|1,rand(),rand()|1,rand()}, B[4]={rand()|1,rand(),rand()|1,rand()}, P[4];
    if(A[2]==0||B[2]==0) continue;
    uint64_t cA=f64_mul(A[0],gf_inv(A[2])), cBinv=f64_mul(B[3],gf_inv(B[2]));
    if(cA!=cBinv) continue;  /* not a match — force a match by constructing B from A */
  }
  /* Constructive: pick C1 random, pick t in Borel, set C2 = t * C1^{-1}, then code(C1 T)=code(C2^{-1} T) and C2*C1 = t in Borel */
  for(int i=0;i<1000;i++){
    uint64_t C1[4]={rand()|1,rand(),rand()|1,rand()};
    uint64_t t[4]={rand()|1,rand(),0,rand()|1};  /* upper triangular */
    /* C1^{-1} = (1/det)[[d,b],[c,a]] */
    uint64_t det=f64_mul(C1[0],C1[3])^f64_mul(C1[1],C1[2]); if(!det||!C1[2]) continue;
    uint64_t idet=gf_inv(det);
    uint64_t C1i[4]={f64_mul(C1[3],idet),f64_mul(C1[1],idet),f64_mul(C1[2],idet),f64_mul(C1[0],idet)};
    uint64_t C2[4]; m64_lazy(C2,t,C1i);
    uint64_t code1=f64_mul(C1[0],gf_inv(C1[2]));
    uint64_t code2i=f64_mul(C2[3],gf_inv(C2[2]));
    uint64_t P[4]; m64_lazy(P,C2,C1);
    if(code1==code2i && P[2]==0) ok++;
    else printf("fail code %d borel %d\n",code1==code2i,P[2]==0);
  }
  printf("constructive MT identity: %d/1000\n",ok);
  /* Now: meet-in-the-middle with FULL codes on a small sample won't find matches; instead hash all length-2 words' codes into a table (65k) and look for matches among length-2 — too small.
     Full demonstration at reduced field size. */
  return 0;
}
