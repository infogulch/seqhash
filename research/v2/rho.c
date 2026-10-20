/* Parallel collision search (van Oorschot-Wiener distinguished points) for the Mullan-Tsaban style attack on v1.
   A walk point x (u64) maps to the 8-symbol word  w(x) = bytes of mix(x ^ salt)  over a 256-entry matrix table TB,
   M = TB[w0]...TB[w7]  (all matrices already conjugated into the attack basis), and
     mode 1 (hash into the Borel B = Stab([1:0])):  type = bit(x); code = type ? d/c : a/c
            a cross-type collision a_u/c_u == d_v/c_v means  M_v M_u [1:0] ~ [1:0], i.e. word v||u lands in B.
     mode 2 (commuting elements of B, M upper triangular): code = (a+d)/b
            any collision means M_u M_v == M_v M_u.
   f(x) = code.  Usage: rho table.bin mode salt nthreads dpbits maxsteps_log2 */
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <pthread.h>
#include <time.h>
#include "fields.h"
#define B 64
static uint64_t TB[256][4]; static int MODE; static uint64_t SALT; static int DPB; static uint64_t DPMASK;
static inline uint64_t mix(uint64_t z){z=(z^(z>>30))*0xbf58476d1ce4e5b9ULL;z=(z^(z>>27))*0x94d049bb133111ebULL;return z^(z>>31);}
static uint64_t f64_inv(uint64_t a){uint64_t r=1,e=0xfffffffffffffffdULL; while(e){if(e&1)r=f64_mul(r,a);a=f64_mul(a,a);e>>=1;}return r;}
static inline int wtype(uint64_t x){return (int)(mix(x^0x5bd1e995ULL^SALT)>>63);}
static inline void wordmat(uint64_t x,uint64_t*M){
    uint64_t y=mix(x^SALT), t[4]; memcpy(M,TB[y&255],32);
    for(int i=1;i<8;i++){m64_lazy(t,M,TB[(y>>(8*i))&255]); memcpy(M,t,32);}
}
static inline void numden(uint64_t x,uint64_t*num,uint64_t*den){
    uint64_t M[4]; wordmat(x,M);
    if(MODE==1){ *den=M[2]; *num = wtype(x)? M[3] : M[0]; }
    else { *den=M[1]; *num=M[0]^M[3]; }
}
static uint64_t f1(uint64_t x){uint64_t n,d; numden(x,&n,&d); return d? f64_mul(n,f64_inv(d)) : 0xffffffffffffffffULL;}
/* DP table */
typedef struct {uint64_t dp,start,len;} ent;
#define TBL (1<<22)
static ent *tab; static pthread_mutex_t mu=PTHREAD_MUTEX_INITIALIZER;
static volatile int done=0; static volatile uint64_t total=0; static uint64_t MAXS;
static int try_locate(uint64_t s1,uint64_t l1,uint64_t s2,uint64_t l2);
static void *worker(void*vp){
    uint64_t seed=(uint64_t)(uintptr_t)vp*0x9e3779b97f4a7c15ULL^SALT^time(0);
    uint64_t x[B],st[B],len[B],num[B],den[B],pre[B];
    for(int i=0;i<B;i++){x[i]=st[i]=mix(seed+i);len[i]=0;}
    uint64_t local=0;
    while(!done){
        for(int i=0;i<B;i++) numden(x[i],&num[i],&den[i]);
        uint64_t acc=1; for(int i=0;i<B;i++){pre[i]=acc; acc=f64_mul(acc,den[i]?den[i]:1);}
        uint64_t inv=f64_inv(acc);
        for(int i=B-1;i>=0;i--){ uint64_t di=den[i]?den[i]:1; uint64_t ii=f64_mul(inv,pre[i]); inv=f64_mul(inv,di);
            x[i]= den[i]? f64_mul(num[i],ii) : 0xffffffffffffffffULL; len[i]++;
            if((x[i]&DPMASK)==0){
                pthread_mutex_lock(&mu);
                uint64_t h=mix(x[i])&(TBL-1);
                while(tab[h].len && tab[h].dp!=x[i]) h=(h+1)&(TBL-1);
                if(tab[h].len==0){tab[h].dp=x[i];tab[h].start=st[i];tab[h].len=len[i];}
                else if(tab[h].start!=st[i]){
                    if(try_locate(tab[h].start,tab[h].len,st[i],len[i])) done=1;
                }
                pthread_mutex_unlock(&mu);
                st[i]=x[i]=mix(seed^(local*B+i)^0xabcdefULL); len[i]=0;
            } else if(len[i]> (40ULL<<DPB)){ st[i]=x[i]=mix(seed^(local*B+i)^0x1234567ULL); len[i]=0; }
        }
        local++; __atomic_add_fetch(&total,B,__ATOMIC_RELAXED);
        if(total>MAXS) done=1;
    }
    return 0;
}
static int ncoll=0;
static int try_locate(uint64_t s1,uint64_t l1,uint64_t s2,uint64_t l2){
    if(l1<l2){uint64_t t=s1;s1=s2;s2=t;t=l1;l1=l2;l2=t;}
    for(uint64_t i=0;i<l1-l2;i++) s1=f1(s1);
    if(s1==s2){printf("  (robin hood: start on other path)\n");return 0;}
    for(uint64_t i=0;i<l2;i++){
        uint64_t a=f1(s1),b=f1(s2);
        if(a==b){
            ncoll++;
            int useful = (MODE==1)? (wtype(s1)!=wtype(s2)) : 1;
            printf("COLLISION #%d x1=%016llx x2=%016llx type1=%d type2=%d code=%016llx useful=%d steps_so_far=%llu (2^%.2f)\n",ncoll,
               (unsigned long long)s1,(unsigned long long)s2,wtype(s1),wtype(s2),(unsigned long long)a,useful,(unsigned long long)total,__builtin_log2((double)total));
            printf("  w1=%016llx w2=%016llx\n",(unsigned long long)mix(s1^SALT),(unsigned long long)mix(s2^SALT));
            fflush(stdout); return useful;
        }
        s1=a; s2=b;
    }
    return 0;
}
int main(int argc,char**argv){
    FILE*f=fopen(argv[1],"rb"); if(fread(TB,1,8192,f)!=8192) return 1; fclose(f);
    MODE=atoi(argv[2]); SALT=strtoull(argv[3],0,0); int nt=atoi(argv[4]); DPB=atoi(argv[5]); DPMASK=(1ULL<<DPB)-1; MAXS=1ULL<<atoi(argv[6]);
    tab=calloc(TBL,sizeof(ent));
    struct timespec t0,t1; clock_gettime(CLOCK_MONOTONIC,&t0);
    pthread_t th[64]; for(int i=0;i<nt;i++) pthread_create(&th[i],0,worker,(void*)(uintptr_t)(i+1));
    for(int i=0;i<nt;i++) pthread_join(th[i],0);
    clock_gettime(CLOCK_MONOTONIC,&t1); double dt=(t1.tv_sec-t0.tv_sec)+1e-9*(t1.tv_nsec-t0.tv_nsec);
    printf("total_steps=%llu (2^%.2f) time=%.1fs rate=%.1f Msteps/s collisions=%d\n",(unsigned long long)total,__builtin_log2((double)total),dt,total/dt/1e6,ncoll);
}
