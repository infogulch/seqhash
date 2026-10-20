/* v1 "central element" collision search.
   Key observation: if H(w)^k is a SCALAR matrix (central in GL2), then H(w^k . u) = H(u . w^k) for every u.
   So we only need the PROJECTIVE order of H(w) to divide k, not H(w)^k = I.
   For a split word with eigenvalues a,b the projective order is ord(a/b).  a/b lies in F_{2^32}^* (order | 2^32-1)
   or in the norm-1 subgroup of F_{2^64}/F_{2^32} (order | 2^32+1) iff s = t^2/n lies in F_{2^32}  (t=trace, n=det).
   Test without inversion: (t^2)^(2^32) * n == t^2 * n^(2^32).  x -> x^(2^32) is F2-linear: 8 byte-table lookups.
   Expected cost ~2^32 words.  Usage: central_search table.bin seed nthreads maxwords_per_thread_log2 */
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <pthread.h>
#include <time.h>
#include "../../gf64.c"
static uint64_t T[256][4];
static uint64_t FROB32[8][256];   /* x^(2^32) linear map, byte-sliced */
static volatile int found = 0; static volatile long found_count=0;
static pthread_mutex_t mu = PTHREAD_MUTEX_INITIALIZER;
static uint64_t splitmix(uint64_t *s){uint64_t z=(*s+=0x9e3779b97f4a7c15ULL);z=(z^(z>>30))*0xbf58476d1ce4e5b9ULL;z=(z^(z>>27))*0x94d049bb133111ebULL;return z^(z>>31);}
static inline uint64_t frob32(uint64_t x){uint64_t r=0;for(int i=0;i<8;i++)r^=FROB32[i][(x>>(8*i))&255];return r;}
typedef struct {int id; uint64_t seed; uint64_t maxw; uint64_t tried;} targ;
static void *worker(void *vp){
    targ *a=vp; uint64_t s=a->seed; uint64_t P[4], M[4];
    while(!found && a->tried < a->maxw){
        uint8_t pre[4]; uint64_t r=splitmix(&s); pre[0]=r; pre[1]=r>>8; pre[2]=r>>16; pre[3]=r>>24;
        memcpy(P,T[pre[0]],32); mat_mul_i(M,P,T[pre[1]]); mat_mul_i(P,M,T[pre[2]]); mat_mul_i(M,P,T[pre[3]]); memcpy(P,M,32);
        for(int b=0;b<256;b++){
            mat_mul_i(M,P,T[b]);
            uint64_t t=M[0]^M[3]; uint64_t n=gf_mul_i(M[0],M[3])^gf_mul_i(M[1],M[2]);
            uint64_t t2=gf_mul_i(t,t);
            if(gf_mul_i(frob32(t2),n)==gf_mul_i(t2,frob32(n))){
                pthread_mutex_lock(&mu);
                printf("HIT thread=%d word=%02x%02x%02x%02x%02x after_this_thread=%llu\n",a->id,pre[0],pre[1],pre[2],pre[3],b,(unsigned long long)a->tried);
                fflush(stdout); found_count++; pthread_mutex_unlock(&mu);
            }
            a->tried++;
        }
    }
    return 0;
}
int main(int argc,char**argv){
    FILE*f=fopen(argv[1],"rb"); if(fread(T,1,8192,f)!=8192) return 1; fclose(f);
    uint64_t seed=strtoull(argv[2],0,0); int nt=atoi(argv[3]); uint64_t maxw=1ULL<<atoi(argv[4]);
    /* build frobenius^32 tables: image of basis x^j under 32 squarings */
    uint64_t img[64];
    for(int j=0;j<64;j++){uint64_t v=1ULL<<j; for(int k=0;k<32;k++) v=gf_mul_i(v,v); img[j]=v;}
    for(int i=0;i<8;i++) for(int b=0;b<256;b++){uint64_t r=0; for(int j=0;j<8;j++) if(b>>j&1) r^=img[8*i+j]; FROB32[i][b]=r;}
    /* self-test frob32 */
    uint64_t z=12345; for(int k=0;k<1000;k++){uint64_t x=splitmix(&z),y=x; for(int j=0;j<32;j++) y=gf_mul_i(y,y); if(frob32(x)!=y){puts("frob fail");return 1;}}
    pthread_t th[64]; targ A[64]; struct timespec t0,t1; clock_gettime(CLOCK_MONOTONIC,&t0);
    for(int i=0;i<nt;i++){A[i].id=i;A[i].seed=seed*1000003+i;A[i].maxw=maxw;A[i].tried=0;pthread_create(&th[i],0,worker,&A[i]);}
    uint64_t tot=0; for(int i=0;i<nt;i++){pthread_join(th[i],0); tot+=A[i].tried;}
    clock_gettime(CLOCK_MONOTONIC,&t1); double dt=(t1.tv_sec-t0.tv_sec)+1e-9*(t1.tv_nsec-t0.tv_nsec);
    printf("total_words=%llu (2^%.2f) time=%.1fs rate=%.1f Mwords/s hits=%ld expected=%.1f\n",(unsigned long long)tot,__builtin_log2((double)tot),dt,tot/dt/1e6,found_count,tot/4294967296.0);
}
