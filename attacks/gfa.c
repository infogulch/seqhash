// Attack helpers over GF(2^64), modulus x^64+x^4+x^3+x+1 (same as ../gf64.c).
// Adds: big-exponent matrix power, exact multiplicative order, projective order,
// charpoly classification, and batch surveys. Big ints = 3 little-endian u64 limbs.
#include <stdint.h>
#include <string.h>
#include <wmmintrin.h>
#include <smmintrin.h>
#define NL 3
typedef unsigned __int128 u128;

static inline uint64_t gf_reduce(uint64_t hi, uint64_t lo){
  uint64_t t=(hi>>63)^(hi>>61)^(hi>>60);
  lo^=hi^(hi<<1)^(hi<<3)^(hi<<4); lo^=t^(t<<1)^(t<<3)^(t<<4); return lo;}
static inline uint64_t gmul(uint64_t a,uint64_t b){
  __m128i p=_mm_clmulepi64_si128(_mm_cvtsi64_si128((long long)a),_mm_cvtsi64_si128((long long)b),0);
  return gf_reduce((uint64_t)_mm_extract_epi64(p,1),(uint64_t)_mm_cvtsi128_si64(p));}
static inline void mm(uint64_t*o,const uint64_t*x,const uint64_t*y){
  uint64_t a=gmul(x[0],y[0])^gmul(x[1],y[2]), b=gmul(x[0],y[1])^gmul(x[1],y[3]);
  uint64_t c=gmul(x[2],y[0])^gmul(x[3],y[2]), d=gmul(x[2],y[1])^gmul(x[3],y[3]);
  o[0]=a;o[1]=b;o[2]=c;o[3]=d;}
static inline uint64_t gpow(uint64_t a,u128 e){uint64_t r=1;while(e){if(e&1)r=gmul(r,a);a=gmul(a,a);e>>=1;}return r;}
static inline uint64_t ginv(uint64_t a){return gpow(a,(u128)0xFFFFFFFFFFFFFFFEULL);}
static inline int gtrace(uint64_t z){uint64_t t=0,s=z;for(int i=0;i<64;i++){t^=s;s=gmul(s,s);}return (int)(t&1);}

void mat_pow_big(uint64_t*out,const uint64_t*M,const uint64_t*e){
  uint64
