/* Sample M^((q+1)/274177) scalar rate (~1/274177 per nonsplit), not "proj|274177". */
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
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
static uint64_t gf_pow(uint64_t a, uint64_t e) {
    uint64_t r = 1;
    while (e) { if (e & 1) r = gf_mul(r, a); a = gf_mul(a, a); e >>= 1; }
    return r;
}
static uint64_t gf_inv(uint64_t a) { return gf_pow(a, ~0ULL - 1); }
static int gf_trace(uint64_t z) {
    uint64_t t = 0, s = z;
    for (int i = 0; i < 64; i++) { t ^= s; s = gf_mul(s, s); }
    return (int)(t & 1);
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
static int mat_is_scalar(Mat m) { return m.b==0 && m.c==0 && m.a==m.d; }
static int mat_is_I(Mat m) { return m.a==1 && m.b==0 && m.c==0 && m.d==1; }
static uint64_t mat_det(Mat m) { return gf_mul(m.a,m.d) ^ gf_mul(m.b,m.c); }
static Mat mat_pow64(Mat M, uint64_t e) {
    Mat base = M, acc = mat_I();
    while (e) {
        if (e & 1) acc = mat_mul(acc, base);
        base = mat_mul(base, base); e >>= 1;
    }
    return acc;
}
static Mat mat_pow128(Mat M, uint64_t lo, uint64_t hi) {
    Mat base = M, acc = mat_I();
    for (int limb = 0; limb < 2; limb++) {
        uint64_t e = limb ? hi : lo;
        for (int b = 0; b < 64; b++) {
            if (e & 1ULL) acc = mat_mul(acc, base);
            base = mat_mul(base, base); e >>= 1;
        }
    }
    return acc;
}
static int charpoly_type(Mat M) {
    uint64_t t = M.a ^ M.d;
    if (M.b == 0 && M.c == 0 && M.a == M.d) return 0;
    if (t == 0) return 1;
    uint64_t n = mat_det(M);
    uint64_t z = gf_mul(n, gf_mul(gf_inv(t), gf_inv(t)));
    return gf_trace(z) == 1 ? 3 : 2;
}
static Mat table[256];
static Mat hash_bytes(const uint8_t *data, size_t n) {
    Mat acc = mat_I();
    for (size_t i = 0; i < n; i++) acc = mat_mul(acc, table[data[i]]);
    return acc;
}
static uint64_t rng_state = 12345;
static uint64_t rng64(void) {
    uint64_t x = rng_state;
    x ^= x << 13; x ^= x >> 7; x ^= x << 17;
    return rng_state = x;
}

int main(int argc, char **argv) {
    FILE *f = fopen(argc>1?argv[1]:"../seqhash_table_v1.bin", "rb");
    for (int i = 0; i < 256; i++) {
        uint64_t buf[4]; fread(buf, 8, 4, f);
        table[i].a=buf[0]; table[i].b=buf[1]; table[i].c=buf[2]; table[i].d=buf[3];
    }
    fclose(f);

    const uint64_t DIV = 274177ULL;
    const uint64_t BIG = 67280421310721ULL;

    /* generators: none should have proj | 274177 */
    int ghits = 0;
    for (int b = 0; b < 256; b++) {
        if (mat_is_scalar(mat_pow64(table[b], BIG))) {
            ghits++;
            printf("gen %d: M^BIG scalar; M^274177 scalar? %d I? %d\n",
                   b, mat_is_scalar(mat_pow64(table[b], DIV)),
                   mat_is_I(mat_pow64(table[b], DIV)));
        }
        /* confirm M^(q+1) = det I */
        Mat Mp = mat_pow128(table[b], 1, 1);
        uint64_t d = mat_det(table[b]);
        if (!(Mp.a==d && Mp.b==0 && Mp.c==0 && Mp.d==d)) {
            printf("gen %d q+1 fail\n", b); return 1;
        }
    }
    printf("generator proj|274177 hits: %d (expect 0)\n", ghits);

    /* sample */
    int n_irr = 0, hits = 0;
    int N = 2000000;
    for (int i = 0; i < N; i++) {
        int L = 3 + (i % 6);
        uint8_t w[8];
        for (int j = 0; j < L; j++) w[j] = (uint8_t)rng64();
        Mat M = hash_bytes(w, L);
        if (charpoly_type(M) != 3) continue;
        n_irr++;
        if (mat_is_scalar(mat_pow64(M, BIG))) {
            hits++;
            Mat M274 = mat_pow64(M, DIV);
            printf("HIT #%d word=", hits);
            for (int j=0;j<L;j++) printf("%02x", w[j]);
            printf(" L=%d M^BIG scalar_val=%llx M^274 scalar=%d I=%d\n",
                   L, (unsigned long long)(mat_is_scalar(mat_pow64(M,BIG)) ? mat_pow64(M,BIG).a : 0),
                   mat_is_scalar(M274), mat_is_I(M274));
            /* full proj order: try dividing q+1 */
            int div274 = mat_is_scalar(M274);
            printf("  => M^BIG scalar; M^274177 scalar=%d (proj | 274177 only if true)\n", div274);
        }
        if ((i+1) % 500000 == 0)
            fprintf(stderr, "  %d words, %d irr, %d hits\n", i+1, n_irr, hits);
    }
    printf("sampled %d words, %d irr, %d hits with M^((q+1)/274177) scalar\n", N, n_irr, hits);
    printf("expected hits (WRONG formula historically; use n_irr/274177) ~ %.4f\n", n_irr * (274177.0 / (((__uint128_t)1<<64)+1)));
    return 0;
}
