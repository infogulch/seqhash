/* Field + 2x2 matrix kernels for the v2 research benchmarks.
   F64  : GF(2^64), x^64+x^4+x^3+x+1 (v1), eager reduce (same as gf64.c) and lazy-reduce variants
   F127 : GF(2^127), x^127+x+1, Karatsuba PCLMUL (3 clmul) + lazy reduction (4 reductions per matmul)
   P64  : F_p, p = 2^64 - 13493   ((p-1)/2 and (p+1)/12 prime)
   P127 : F_p, p = 2^127 - 754845 ((p-1)/2 and (p+1)/12 prime)
   GOLD : F_p, p = 2^64 - 2^32 + 1 (Goldilocks), for speed reference only
   Research code: not constant-time (table lookup by data byte). */
#pragma once
#include <stdint.h>
#include <string.h>
#include <immintrin.h>
typedef unsigned __int128 u128;

/* ---------------- GF(2^64) ---------------- */
static inline uint64_t f64_red(uint64_t hi, uint64_t lo){
    uint64_t t=(hi>>63)^(hi>>61)^(hi>>60);
    lo^=hi^(hi<<1)^(hi<<3)^(hi<<4);
    return lo^t^(t<<1)^(t<<3)^(t<<4);
}
static inline __m128i clm(uint64_t a,uint64_t b){return _mm_clmulepi64_si128(_mm_cvtsi64_si128((long long)a),_mm_cvtsi64_si128((long long)b),0);}
static inline uint64_t f64_mul(uint64_t a,uint64_t b){__m128i p=clm(a,b);return f64_red((uint64_t)_mm_extract_epi64(p,1),(uint64_t)_mm_cvtsi128_si64(p));}
static inline uint64_t f64_red128(__m128i p){return f64_red((uint64_t)_mm_extract_epi64(p,1),(uint64_t)_mm_cvtsi128_si64(p));}
static inline void m64_eager(uint64_t*o,const uint64_t*x,const uint64_t*y){
    uint64_t a=f64_mul(x[0],y[0])^f64_mul(x[1],y[2]), b=f64_mul(x[0],y[1])^f64_mul(x[1],y[3]);
    uint64_t c=f64_mul(x[2],y[0])^f64_mul(x[3],y[2]), d=f64_mul(x[2],y[1])^f64_mul(x[3],y[3]);
    o[0]=a;o[1]=b;o[2]=c;o[3]=d;}
static inline void m64_lazy(uint64_t*o,const uint64_t*x,const uint64_t*y){
    uint64_t a=f64_red128(_mm_xor_si128(clm(x[0],y[0]),clm(x[1],y[2])));
    uint64_t b=f64_red128(_mm_xor_si128(clm(x[0],y[1]),clm(x[1],y[3])));
    uint64_t c=f64_red128(_mm_xor_si128(clm(x[2],y[0]),clm(x[3],y[2])));
    uint64_t d=f64_red128(_mm_xor_si128(clm(x[2],y[1]),clm(x[3],y[3])));
    o[0]=a;o[1]=b;o[2]=c;o[3]=d;}

/* ---------------- GF(2^127) = GF(2)[x]/(x^127+x+1) ; element = 2 x u64 (lo,hi), bit 127 = 0 ---------------- */
typedef struct { uint64_t w[2]; } f127;
typedef struct { __m128i lo, hi; } p254;          /* unreduced product, bits 0..252 */
static inline p254 f127_mulu(f127 a, f127 b){
    __m128i A=_mm_set_epi64x((long long)a.w[1],(long long)a.w[0]), B=_mm_set_epi64x((long long)b.w[1],(long long)b.w[0]);
    __m128i l=_mm_clmulepi64_si128(A,B,0x00), h=_mm_clmulepi64_si128(A,B,0x11);
    __m128i As=_mm_xor_si128(A,_mm_srli_si128(A,8)), Bs=_mm_xor_si128(B,_mm_srli_si128(B,8));
    __m128i m=_mm_xor_si128(_mm_xor_si128(_mm_clmulepi64_si128(As,Bs,0x00),l),h);
    p254 r; r.lo=_mm_xor_si128(l,_mm_slli_si128(m,8)); r.hi=_mm_xor_si128(h,_mm_srli_si128(m,8)); return r;}
static inline p254 p254_xor(p254 a,p254 b){a.lo=_mm_xor_si128(a.lo,b.lo);a.hi=_mm_xor_si128(a.hi,b.hi);return a;}
static inline f127 f127_red(p254 p){
    uint64_t p0=(uint64_t)_mm_cvtsi128_si64(p.lo), p1=(uint64_t)_mm_extract_epi64(p.lo,1);
    uint64_t p2=(uint64_t)_mm_cvtsi128_si64(p.hi), p3=(uint64_t)_mm_extract_epi64(p.hi,1);
    uint64_t h0=(p1>>63)|(p2<<1), h1=(p2>>63)|(p3<<1);       /* H = P >> 127 (deg <= 125) */
    f127 r; r.w[0]=p0^h0^(h0<<1); r.w[1]=(p1&0x7fffffffffffffffULL)^h1^(h1<<1)^(h0>>63); return r;}
static inline f127 f127_mul(f127 a,f127 b){return f127_red(f127_mulu(a,b));}
static inline f127 f127_add(f127 a,f127 b){a.w[0]^=b.w[0];a.w[1]^=b.w[1];return a;}
static inline void m127(f127*o,const f127*x,const f127*y){
    f127 a=f127_red(p254_xor(f127_mulu(x[0],y[0]),f127_mulu(x[1],y[2])));
    f127 b=f127_red(p254_xor(f127_mulu(x[0],y[1]),f127_mulu(x[1],y[3])));
    f127 c=f127_red(p254_xor(f127_mulu(x[2],y[0]),f127_mulu(x[3],y[2])));
    f127 d=f127_red(p254_xor(f127_mulu(x[2],y[1]),f127_mulu(x[3],y[3])));
    o[0]=a;o[1]=b;o[2]=c;o[3]=d;}

/* ---------------- F_p, p = 2^64 - C64 ---------------- */
#define C64 13493ULL
#define P64 (0ULL - C64)
static inline uint64_t p64_red(u128 x){
    uint64_t lo=(uint64_t)x, hi=(uint64_t)(x>>64);
    u128 y=(u128)hi*C64+lo; lo=(uint64_t)y; hi=(uint64_t)(y>>64);
    u128 z=(u128)hi*C64+lo; uint64_t r=(uint64_t)z; if(z>>64) r+=C64;   /* hi<=2^14 so one wrap at most */
    if(r>=P64) r-=P64; return r;}
static inline uint64_t p64_add(uint64_t a,uint64_t b){u128 s=(u128)a+b; uint64_t r=(uint64_t)s; if(s>>64) r+=C64; if(r>=P64) r-=P64; return r;}
static inline uint64_t p64_mul(uint64_t a,uint64_t b){return p64_red((u128)a*b);}
static inline void mp64(uint64_t*o,const uint64_t*x,const uint64_t*y){
    uint64_t a=p64_add(p64_mul(x[0],y[0]),p64_mul(x[1],y[2])), b=p64_add(p64_mul(x[0],y[1]),p64_mul(x[1],y[3]));
    uint64_t c=p64_add(p64_mul(x[2],y[0]),p64_mul(x[3],y[2])), d=p64_add(p64_mul(x[2],y[1]),p64_mul(x[3],y[3]));
    o[0]=a;o[1]=b;o[2]=c;o[3]=d;}

/* ---------------- Goldilocks p = 2^64 - 2^32 + 1 ---------------- */
#define PG 0xffffffff00000001ULL
static inline uint64_t g_red(u128 x){
    uint64_t lo=(uint64_t)x, hi=(uint64_t)(x>>64), hh=hi>>32, hl=hi&0xffffffffULL;
    uint64_t t=lo-hh; if(lo<hh) t-=0xffffffffULL;             /* lo - hh mod p */
    uint64_t u=hl*0xffffffffULL; uint64_t r=t+u; if(r<t) r+=0xffffffffULL;
    if(r>=PG) r-=PG; return r;}
static inline uint64_t g_add(uint64_t a,uint64_t b){uint64_t r=a+b; if(r<a) r+=0xffffffffULL; if(r>=PG) r-=PG; return r;}
static inline uint64_t g_mul(uint64_t a,uint64_t b){return g_red((u128)a*b);}
static inline void mg(uint64_t*o,const uint64_t*x,const uint64_t*y){
    uint64_t a=g_add(g_mul(x[0],y[0]),g_mul(x[1],y[2])), b=g_add(g_mul(x[0],y[1]),g_mul(x[1],y[3]));
    uint64_t c=g_add(g_mul(x[2],y[0]),g_mul(x[3],y[2])), d=g_add(g_mul(x[2],y[1]),g_mul(x[3],y[3]));
    o[0]=a;o[1]=b;o[2]=c;o[3]=d;}

/* ---------------- F_p, p = 2^127 - C127 ; element = (lo,hi) as u128 < p ---------------- */
#define C127 754845ULL
static const u128 P127 = (((u128)1)<<127) - C127;
static inline u128 p127_mul(u128 a,u128 b){
    uint64_t a0=(uint64_t)a,a1=(uint64_t)(a>>64),b0=(uint64_t)b,b1=(uint64_t)(b>>64);
    u128 m00=(u128)a0*b0, m01=(u128)a0*b1, m10=(u128)a1*b0, m11=(u128)a1*b1;
    /* 256-bit product r3:r2:r1:r0 */
    u128 mid=(u128)(uint64_t)(m00>>64)+(uint64_t)m01+(uint64_t)m10;
    uint64_t r0=(uint64_t)m00, r1=(uint64_t)mid;
    u128 hi=m11+(m01>>64)+(m10>>64)+(mid>>64);               /* bits 128..255 */
    u128 lo=((u128)r1<<64)|r0;
    /* P = lo + hi*2^128 = (lo mod 2^127) + (P>>127)*C ; P>>127 = hi*2 + (lo>>127) < 2^127 */
    u128 H=(hi<<1)|(lo>>127); u128 L=lo&((((u128)1)<<127)-1);
    uint64_t H0=(uint64_t)H, H1=(uint64_t)(H>>64);
    u128 t0=(u128)H0*C127, t1=(u128)H1*C127;                 /* H*C = t0 + t1*2^64 < 2^147 */
    u128 s=L+t0;  /* < 2^128 */
    u128 s_hi=(t1>>64);                                      /* part of H*C above 2^128 */
    u128 add_lo=t1<<64; u128 s2=s+add_lo; s_hi+= (s2<s);
    /* value = s2 + s_hi*2^128 ; fold bits >=127 */
    u128 H2=(s_hi<<1)|(s2>>127); u128 r=(s2&((((u128)1)<<127)-1))+H2*C127;
    while(r>=P127) r-=P127; return r;}
static inline u128 p127_add(u128 a,u128 b){u128 r=a+b; if(r>=P127) r-=P127; return r;}
static inline void mp127(u128*o,const u128*x,const u128*y){
    u128 a=p127_add(p127_mul(x[0],y[0]),p127_mul(x[1],y[2])), b=p127_add(p127_mul(x[0],y[1]),p127_mul(x[1],y[3]));
    u128 c=p127_add(p127_mul(x[2],y[0]),p127_mul(x[3],y[2])), d=p127_add(p127_mul(x[2],y[1]),p127_mul(x[3],y[3]));
    o[0]=a;o[1]=b;o[2]=c;o[3]=d;}
