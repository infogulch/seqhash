/* D≈2^48 smooth-order search; wall-clock capped; unbuffered progress. */
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>
#include <wmmintrin.h>
#include <smmintrin.h>

static inline uint64_t gf_reduce(uint64_t hi, uint64_t lo) {
    uint64_t t = (hi >> 63) ^ (hi >> 61) ^ (hi >> 60);
    lo ^= hi ^ (hi << 1) ^ (hi << 3) ^ (hi << 4);
    lo ^= t ^ (t << 1) ^ (t << 3) ^ (t << 4);
    return lo;
}
static inline uint64_t gf_mul(uint64_t a, uint64_t b) {
    __m128i p = _mm_clmulepi64_si128(_mm_cvtsi64_si128((long long)a),
                                     _mm_cvtsi64_si128((long long)b), 0);
    return gf_reduce((uint64_t)_mm_extract_epi64(p, 1), (uint64_t)_mm_cvtsi128_si64(p));
}
typedef struct { uint64_t a,b,c,d; } Mat;
static Mat mat_mul(Mat x, Mat y) {
    Mat o;
    o.a = gf_mul(x.a,y.a) ^ gf_mul(x.b,y.c);
    o.b = gf_mul(x.a,y.b) ^ gf_mul(x.b,y.d);
    o.c = gf_mul(x.c,y.a) ^ gf_mul(x.d,y.c);
    o.d = gf_mul(x.c,y.b) ^ gf_mul(x.d,y.d);
    return o;
}
static Mat mat_I(void) { Mat m = {1,0,0,1}; return m; }
static int mat_is_I(Mat m) { return m.a==1 && m.b==0 && m.c==0 && m.d==1; }
static Mat mat_pow64(Mat M, uint64_t e) {
    Mat base = M, acc = mat_I();
    while (e) { if (e & 1) acc = mat_mul(acc, base); base = mat_mul(base, base); e >>= 1; }
    return acc;
}
static Mat table[256];
static Mat hash_bytes(const uint8_t *d, size_t n) {
    Mat acc = mat_I();
    for (size_t i=0;i<n;i++) acc = mat_mul(acc, table[d[i]]);
    return acc;
}
static uint64_t rng_state = 0xDEADBEEF42ULL;
static uint64_t rng64(void) {
    uint64_t x = rng_state; x ^= x<<13; x ^= x>>7; x ^= x<<17; return rng_state=x;
}
static uint64_t FAC[] = {3,5,17,257,641,65537,6700417};
static uint64_t order_dividing(Mat M, uint64_t D) {
    uint64_t ord = D;
    for (int i=0;i<7;i++) {
        uint64_t p=FAC[i];
        while (ord%p==0 && mat_is_I(mat_pow64(M, ord/p))) ord/=p;
    }
    return ord;
}

int main(int argc, char **argv) {
    setvbuf(stdout, NULL, _IONBF, 0);
    setvbuf(stderr, NULL, _IONBF, 0);
    FILE *f = fopen(argc>1?argv[1]:"../seqhash_table_v1.bin","rb");
    for (int i=0;i<256;i++){uint64_t b[4];fread(b,8,4,f);table[i].a=b[0];table[i].b=b[1];table[i].c=b[2];table[i].d=b[3];}
    fclose(f);

    uint64_t D = 281470681808895ULL; /* (q-1)/65537 ≈ 2^48 */
    if (((__uint128_t)(~0ULL)) % D != 0) { puts("D !| q-1"); return 1; }
    printf("D=%llu (~2^%.2f) | (q-1); est work 2^33\n", (unsigned long long)D, log2((double)D));

    /* throughput probe */
    clock_t t0 = clock();
    for (uint64_t i=0;i<2000000;i++){
        uint8_t w[4]={(uint8_t)i,(uint8_t)(i>>8),(uint8_t)(i>>16),(uint8_t)(i>>24)};
        mat_is_I(mat_pow64(hash_bytes(w,4), D));
    }
    double dt=(double)(clock()-t0)/CLOCKS_PER_SEC;
    double rate=2000000/dt;
    printf("probe: %.2f M tests/s; 2^33 @ this rate => %.1f min\n", rate/1e6, (8.589934592e9)/rate/60);

    /* wall-clock cap 8 minutes */
    const double WALL = 8.0 * 60.0;
    t0 = clock();
    time_t wall0 = time(NULL);
    uint64_t hits=0, i=0;
    while (difftime(time(NULL), wall0) < WALL) {
        uint8_t w[4]={(uint8_t)rng64(),(uint8_t)rng64(),(uint8_t)rng64(),(uint8_t)rng64()};
        Mat M = hash_bytes(w, 4);
        if (mat_is_I(mat_pow64(M, D))) {
            uint64_t ord = order_dividing(M, D);
            hits++;
            printf("HIT word=%02x%02x%02x%02x order=%llu (~2^%.2f) trials=%llu (~2^%.2f)\n",
                   w[0],w[1],w[2],w[3], (unsigned long long)ord, log2((double)(ord?ord:1)),
                   (unsigned long long)(i+1), log2((double)(i+1)));
            uint8_t buf[400];
            for (int r=0;r<100;r++) memcpy(buf+4*r, w, 4);
            Mat H100=hash_bytes(buf,400), P100=mat_pow64(M,100);
            if (H100.a!=P100.a||H100.b!=P100.b||H100.c!=P100.c||H100.d!=P100.d){puts("mismatch");return 1;}
            if (!mat_is_I(mat_pow64(M,ord))){puts("order bug");return 1;}
            printf("  verified M^order=I, H(w*100)=M^100\n");
            printf("  SUCCINCT COLLISION: (%02x%02x%02x%02x)^%llu vs empty; expanded %llu bytes\n",
                   w[0],w[1],w[2],w[3], (unsigned long long)ord, (unsigned long long)ord*4);
            break;
        }
        i++;
        if ((i & ((1ULL<<26)-1)) == 0) {
            double elapsed = difftime(time(NULL), wall0);
            printf("  progress trials=%llu (~2^%.2f) hits=%llu elapsed=%.0fs rate=%.2f M/s\n",
                   (unsigned long long)i, log2((double)i), (unsigned long long)hits, elapsed, i/elapsed/1e6);
        }
    }
    double elapsed = difftime(time(NULL), wall0);
    printf("done hits=%llu trials=%llu (~2^%.2f) wall=%.1fs cpu=%.1fs\n",
           (unsigned long long)hits, (unsigned long long)i, i?log2((double)i):0,
           elapsed, (double)(clock()-t0)/CLOCKS_PER_SEC);
    if (!hits) printf("NO HIT within wall cap (expected trials ~2^33; ran ~2^%.2f)\n", i?log2((double)i):0);
    return 0;
}
