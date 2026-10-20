/* Extend libgf64 with matrix pow and order helpers. Standalone shared lib. */
#include <stdint.h>
#include <string.h>
#include <wmmintrin.h>
#include <smmintrin.h>

static inline uint64_t gf_reduce(uint64_t hi, uint64_t lo) {
    uint64_t t = (hi >> 63) ^ (hi >> 61) ^ (hi >> 60);
    lo ^= hi ^ (hi << 1) ^ (hi << 3) ^ (hi << 4);
    lo ^= t ^ (t << 1) ^ (t << 3) ^ (t << 4);
    return lo;
}
static inline uint64_t gf_mul_i(uint64_t a, uint64_t b) {
    __m128i p = _mm_clmulepi64_si128(_mm_cvtsi64_si128((long long)a),
                                     _mm_cvtsi64_si128((long long)b), 0);
    return gf_reduce((uint64_t)_mm_extract_epi64(p, 1), (uint64_t)_mm_cvtsi128_si64(p));
}
uint64_t gf_mul(uint64_t a, uint64_t b) { return gf_mul_i(a, b); }

static inline void mat_mul_i(uint64_t *o, const uint64_t *x, const uint64_t *y) {
    uint64_t a = gf_mul_i(x[0], y[0]) ^ gf_mul_i(x[1], y[2]);
    uint64_t b = gf_mul_i(x[0], y[1]) ^ gf_mul_i(x[1], y[3]);
    uint64_t c = gf_mul_i(x[2], y[0]) ^ gf_mul_i(x[3], y[2]);
    uint64_t d = gf_mul_i(x[2], y[1]) ^ gf_mul_i(x[3], y[3]);
    o[0]=a; o[1]=b; o[2]=c; o[3]=d;
}
void mat_mul(uint64_t *o, const uint64_t *x, const uint64_t *y) { mat_mul_i(o, x, y); }

void hash_bytes(const uint64_t *table, const uint8_t *data, size_t n, uint64_t *out) {
    uint64_t acc[4] = {1,0,0,1};
    for (size_t i=0;i<n;i++) mat_mul_i(acc, acc, table + 4*(size_t)data[i]);
    memcpy(out, acc, 32);
}

/* out = M^e for e as little-endian limbs (nlim limbs). Square-and-multiply. */
void mat_pow(uint64_t *out, const uint64_t *M, const uint64_t *e, size_t nlim) {
    uint64_t base[4], acc[4]={1,0,0,1}, tmp[4];
    memcpy(base, M, 32);
    for (size_t i=0;i<nlim;i++) {
        uint64_t limb = e[i];
        for (int b=0;b<64;b++) {
            if (limb & 1ULL) { mat_mul_i(tmp, acc, base); memcpy(acc, tmp, 32); }
            mat_mul_i(tmp, base, base); memcpy(base, tmp, 32);
            limb >>= 1;
        }
    }
    memcpy(out, acc, 32);
}

/* out = M^e for 64-bit e */
void mat_pow64(uint64_t *out, const uint64_t *M, uint64_t e) { mat_pow(out, M, &e, 1); }

/* out = M^e for 128-bit e = lo + hi*2^64 */
void mat_pow128(uint64_t *out, const uint64_t *M, uint64_t lo, uint64_t hi) {
    uint64_t e[2]={lo,hi}; mat_pow(out, M, e, 2);
}

int mat_is_I(const uint64_t *M) {
    return M[0]==1 && M[1]==0 && M[2]==0 && M[3]==1;
}
int mat_is_scalar(const uint64_t *M) {
    return M[1]==0 && M[2]==0 && M[0]==M[3];
}
int mat_eq(const uint64_t *A, const uint64_t *B) {
    return A[0]==B[0] && A[1]==B[1] && A[2]==B[2] && A[3]==B[3];
}

uint64_t gf_mul_chain(uint64_t a, uint64_t b, size_t n) {
    for (size_t i=0;i<n;i++) a = gf_mul_i(a,b)^i;
    return a;
}
