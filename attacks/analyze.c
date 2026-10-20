/* Fast order analysis for seqhash over GF(2^64).
 * Compile: gcc -O3 -mpclmul -msse4.1 -o analyze analyze.c
 * Usage:   ./analyze ../seqhash_table_v1.bin
 */
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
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
static uint64_t gf_pow(uint64_t a, uint64_t e) {
    uint64_t r = 1;
    while (e) { if (e & 1) r = gf_mul(r, a); a = gf_mul(a, a); e >>= 1; }
    return r;
}
static uint64_t gf_inv(uint64_t a) { return gf_pow(a, ~0ULL - 1); } /* a^(2^64-2) */
static int gf_trace(uint64_t z) {
    uint64_t t = 0, s = z;
    for (int i = 0; i < 64; i++) { t ^= s; s = gf_mul(s, s); }
    return (int)(t & 1);
}
static uint64_t gf_order(uint64_t a) {
    /* order in F_q^*, N = 2^64-1 */
    static const uint64_t fac[] = {3,5,17,257,641,65537,6700417};
    uint64_t ord = ~0ULL; /* 2^64-1 */
    for (int i = 0; i < 7; i++) {
        uint64_t p = fac[i];
        while (ord % p == 0 && gf_pow(a, ord / p) == 1) ord /= p;
    }
    return ord;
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
static int mat_eq(Mat x, Mat y) { return x.a==y.a && x.b==y.b && x.c==y.c && x.d==y.d; }
static int mat_is_I(Mat m) { return m.a==1 && m.b==0 && m.c==0 && m.d==1; }
static int mat_is_scalar(Mat m) { return m.b==0 && m.c==0 && m.a==m.d; }
static uint64_t mat_det(Mat m) { return gf_mul(m.a,m.d) ^ gf_mul(m.b,m.c); }

/* pow with up to 128-bit exponent: e = lo + hi*2^64 */
static Mat mat_pow128(Mat M, uint64_t lo, uint64_t hi) {
    Mat base = M, acc = mat_I();
    for (int limb = 0; limb < 2; limb++) {
        uint64_t e = limb ? hi : lo;
        for (int b = 0; b < 64; b++) {
            if (e & 1ULL) acc = mat_mul(acc, base);
            base = mat_mul(base, base);
            e >>= 1;
        }
    }
    return acc;
}
static Mat mat_pow64(Mat M, uint64_t e) { return mat_pow128(M, e, 0); }

/* charpoly type: 0=scalar 1=repeated 2=split 3=irreducible */
static int charpoly_type(Mat M) {
    uint64_t t = M.a ^ M.d;
    uint64_t n = mat_det(M);
    if (M.b == 0 && M.c == 0 && M.a == M.d) return 0;
    if (t == 0) return 1; /* x^2+n is a square */
    uint64_t z = gf_mul(n, gf_mul(gf_inv(t), gf_inv(t)));
    return gf_trace(z) == 1 ? 3 : 2;
}

/* Factors */
static const uint64_t FAC_QM1[] = {3,5,17,257,641,65537,6700417};
static const uint64_t FAC_QP1_LO = 274177ULL;
static const uint64_t FAC_QP1_HI_LO = 67280421310721ULL; /* fits in 64 bits: ~2^45.9 */
/* q+1 = 274177 * 67280421310721 = 2^64+1 (exactly one more than 2^64, so as 128-bit: lo=1, hi=1) */

static Mat table[256];

static Mat hash_bytes(const uint8_t *data, size_t n) {
    Mat acc = mat_I();
    for (size_t i = 0; i < n; i++) acc = mat_mul(acc, table[data[i]]);
    return acc;
}

/* Exact order. Returns order as 128-bit (lo,hi). Also writes projective order. */
static void mat_order(Mat M, uint64_t *ord_lo, uint64_t *ord_hi, uint64_t *proj) {
    int typ = charpoly_type(M);
    if (typ == 0) { /* scalar */
        uint64_t o = gf_order(M.a);
        *ord_lo = o; *ord_hi = 0; *proj = 1;
        return;
    }
    if (typ == 3) { /* irreducible: order | q^2-1 = (q-1)(q+1) */
        /* Start from N = 2^128-1 = all-ones */
        uint64_t lo = ~0ULL, hi = ~0ULL;
        /* Verify M^N = I */
        if (!mat_is_I(mat_pow128(M, lo, hi))) {
            fprintf(stderr, "BUG: irr M^(q^2-1) != I\n"); abort();
        }
        /* Reduce by each prime factor */
        /* Factors of q-1 */
        for (int i = 0; i < 7; i++) {
            uint64_t p = FAC_QM1[i];
            for (;;) {
                /* candidate = current / p ; need current % p == 0 */
                /* current = hi||lo as 128-bit */
                /* check divisible by p */
                /* (hi*2^64 + lo) % p == 0 */
                __uint128_t cur = (((__uint128_t)hi) << 64) | lo;
                if (cur % p != 0) break;
                __uint128_t cand = cur / p;
                uint64_t clo = (uint64_t)cand, chi = (uint64_t)(cand >> 64);
                if (!mat_is_I(mat_pow128(M, clo, chi))) break;
                lo = clo; hi = chi;
            }
        }
        /* Factors of q+1 */
        for (int pass = 0; pass < 2; pass++) {
            uint64_t p = pass ? FAC_QP1_HI_LO : FAC_QP1_LO;
            for (;;) {
                __uint128_t cur = (((__uint128_t)hi) << 64) | lo;
                if (cur % p != 0) break;
                __uint128_t cand = cur / p;
                uint64_t clo = (uint64_t)cand, chi = (uint64_t)(cand >> 64);
                if (!mat_is_I(mat_pow128(M, clo, chi))) break;
                lo = clo; hi = chi;
            }
        }
        *ord_lo = lo; *ord_hi = hi;
        /* projective order divides q+1 */
        uint64_t plo = 1, phi = 1; /* q+1 as 128-bit */
        if (!mat_is_scalar(mat_pow128(M, plo, phi))) {
            fprintf(stderr, "BUG: irr M^(q+1) not scalar\n"); abort();
        }
        for (int pass = 0; pass < 2; pass++) {
            uint64_t p = pass ? FAC_QP1_HI_LO : FAC_QP1_LO;
            for (;;) {
                __uint128_t cur = (((__uint128_t)phi) << 64) | plo;
                if (cur % p != 0) break;
                __uint128_t cand = cur / p;
                uint64_t clo = (uint64_t)cand, chi = (uint64_t)(cand >> 64);
                if (!mat_is_scalar(mat_pow128(M, clo, chi))) break;
                plo = clo; phi = chi;
            }
        }
        /* proj may be q+1 = 2^64+1 which does not fit in uint64; store 0 as sentinel for ">=2^64" */
        if (phi != 0) *proj = 0; else *proj = plo;
        return;
    }
    if (typ == 2) { /* split: order | q-1 */
        uint64_t ord = ~0ULL;
        if (!mat_is_I(mat_pow64(M, ord))) { fprintf(stderr, "BUG: split M^(q-1)!=I\n"); abort(); }
        for (int i = 0; i < 7; i++) {
            uint64_t p = FAC_QM1[i];
            while (ord % p == 0 && mat_is_I(mat_pow64(M, ord / p))) ord /= p;
        }
        *ord_lo = ord; *ord_hi = 0;
        /* proj also | q-1 */
        uint64_t po = ord;
        while (po > 1) {
            int reduced = 0;
            for (int i = 0; i < 7; i++) {
                uint64_t p = FAC_QM1[i];
                if (po % p == 0 && mat_is_scalar(mat_pow64(M, po / p))) { po /= p; reduced = 1; break; }
            }
            if (!reduced) break;
        }
        /* also try from q-1 */
        po = ~0ULL;
        if (!mat_is_scalar(mat_pow64(M, po))) po = ord; /* fallback */
        else {
            for (int i = 0; i < 7; i++) {
                uint64_t p = FAC_QM1[i];
                while (po % p == 0 && mat_is_scalar(mat_pow64(M, po / p))) po /= p;
            }
        }
        *proj = po;
        return;
    }
    /* repeated non-scalar: M^2 = a^2 I, order | 2(q-1) */
    {
        uint64_t a = M.a ^ M.d; /* for Jordan, eigenvalue = a(=d) when b or c nonzero and t=0 so a=d */
        /* t = a+d = 0 in char 2 means a = d. Eigenvalue is a. */
        a = M.a;
        uint64_t ord = gf_order(a);
        /* Check if M^ord == I (then order = ord or ord already); else order = 2*ord */
        if (mat_is_I(mat_pow64(M, ord))) {
            *ord_lo = ord; *ord_hi = 0;
        } else if (mat_is_I(mat_pow64(M, 2 * ord))) { /* careful: 2*ord may overflow if ord > 2^63 */
            /* ord | (q-1) so ord <= q-1; 2*ord fits in 65 bits. Use 128-bit if needed. */
            if (ord > (~0ULL >> 1)) {
                Mat Mp = mat_pow128(M, (ord << 1), (ord >> 63)); /* 2*ord */
                if (!mat_is_I(Mp)) { fprintf(stderr, "BUG: repeated order\n"); abort(); }
                *ord_lo = ord << 1; *ord_hi = ord >> 63;
            } else {
                *ord_lo = 2 * ord; *ord_hi = 0;
            }
        } else {
            fprintf(stderr, "BUG: repeated M^(2*ord(a)) != I\n"); abort();
        }
        *proj = 2; /* M^2 is scalar */
        if (mat_is_scalar(M)) *proj = 1;
        else if (!mat_is_scalar(mat_pow64(M, 2))) {
            /* recompute */
            *proj = *ord_lo; /* fallback */
        }
        return;
    }
}

static int bitlen128(uint64_t lo, uint64_t hi) {
    if (hi) return 64 + (64 - __builtin_clzll(hi));
    if (!lo) return 0;
    return 64 - __builtin_clzll(lo);
}

/* Simple xorshift RNG */
static uint64_t rng_state = 0x20261020ULL;
static uint64_t rng64(void) {
    uint64_t x = rng_state;
    x ^= x << 13; x ^= x >> 7; x ^= x << 17;
    return rng_state = x;
}

int main(int argc, char **argv) {
    if (argc < 2) { fprintf(stderr, "usage: %s table.bin\n", argv[0]); return 1; }
    FILE *f = fopen(argv[1], "rb");
    if (!f) { perror(argv[1]); return 1; }
    for (int i = 0; i < 256; i++) {
        uint64_t buf[4];
        if (fread(buf, 8, 4, f) != 4) { fprintf(stderr, "short table\n"); return 1; }
        table[i].a = buf[0]; table[i].b = buf[1]; table[i].c = buf[2]; table[i].d = buf[3];
    }
    fclose(f);

    clock_t t0, t1;
    FILE *out = fopen("results_c.json", "w");
    fprintf(out, "{\n");

    /* ---- generators ---- */
    printf("=== Generators ===\n");
    t0 = clock();
    uint64_t gmin_lo=~0ULL, gmin_hi=~0ULL, gmax_lo=0, gmax_hi=0;
    int gmin_b = -1;
    int hist[129] = {0};
    int full_ord = 0, full_proj = 0;
    uint64_t min_proj = ~0ULL, max_proj = 0;
    uint64_t min_detord = ~0ULL, max_detord = 0;
    int n_ord_lt40 = 0;
    for (int b = 0; b < 256; b++) {
        uint64_t lo, hi, proj;
        int typ = charpoly_type(table[b]);
        if (typ != 3) { printf("gen %d type %d (expected irr)\n", b, typ); }
        mat_order(table[b], &lo, &hi, &proj);
        uint64_t dord = gf_order(mat_det(table[b]));
        int bl = bitlen128(lo, hi);
        hist[bl]++;
        if (hi < gmin_hi || (hi == gmin_hi && lo < gmin_lo)) { gmin_lo=lo; gmin_hi=hi; gmin_b=b; }
        if (hi > gmax_hi || (hi == gmax_hi && lo > gmax_lo)) { gmax_lo=lo; gmax_hi=hi; }
        if (hi == ~0ULL && lo == ~0ULL) full_ord++;
        if (proj == 1ULL && /* q+1 as 64? wait q+1 = 2^64+1 doesn't fit in 64 */
            0) {}
        /* proj for irr is exactly q+1 = 2^64+1 which does NOT fit in uint64!
           BUG: I stored proj as uint64 but q+1 = 2^64+1. */
        if (proj < min_proj) min_proj = proj;
        if (proj > max_proj) max_proj = proj;
        if (proj == (uint64_t)( ((__uint128_t)1 << 64) + 1 )) full_proj++; /* never: truncated */
        if (dord < min_detord) min_detord = dord;
        if (dord > max_detord) max_detord = dord;
        if (hi == 0 && lo < (1ULL << 40)) n_ord_lt40++;
        /* verify identities */
        Mat Mp = mat_pow128(table[b], 1, 1); /* (q+1) */
        uint64_t d = mat_det(table[b]);
        Mat expect = {d, 0, 0, d};
        if (!mat_eq(Mp, expect)) { fprintf(stderr, "gen %d: M^(q+1) != det I\n", b); abort(); }
        if (!mat_is_I(mat_pow128(table[b], ~0ULL, ~0ULL))) { fprintf(stderr, "gen %d: M^(q2-1)!=I\n", b); abort(); }
    }
    t1 = clock();
    printf("256 generators in %.2fs\n", (double)(t1-t0)/CLOCKS_PER_SEC);
    printf("min order gen b=%d bits=%d\n", gmin_b, bitlen128(gmin_lo, gmin_hi));
    printf("max order bits=%d\n", bitlen128(gmax_lo, gmax_hi));
    printf("full order q^2-1: %d/256\n", full_ord);
    printf("orders < 2^40: %d\n", n_ord_lt40);
    printf("proj min=%llu max=%llu (NOTE: q+1=2^64+1 overflows uint64; see fix)\n",
           (unsigned long long)min_proj, (unsigned long long)max_proj);
    printf("det order min bits=%d max bits=%d\n", bitlen128(min_detord,0), bitlen128(max_detord,0));
    printf("order bit histogram:");
    for (int i = 0; i < 129; i++) if (hist[i]) printf(" %d:%d", i, hist[i]);
    printf("\n");

    /* Fix projective order properly with 128-bit */
    printf("\n=== Regenerating projective orders (128-bit) ===\n");
    int proj_full = 0, proj_274177 = 0, proj_other = 0;
    uint64_t proj_min_lo=~0ULL, proj_min_hi=~0ULL;
    for (int b = 0; b < 256; b++) {
        /* q+1 = 2^64+1 */
        Mat Mp = mat_pow128(table[b], 1, 1);
        if (!mat_is_scalar(Mp)) { fprintf(stderr, "gen %d M^(q+1) not scalar\n", b); abort(); }
        /* try / 274177 */
        __uint128_t qp1 = ((__uint128_t)1 << 64) + 1;
        __uint128_t cand = qp1 / 274177ULL;
        int div274 = mat_is_scalar(mat_pow128(table[b], (uint64_t)cand, (uint64_t)(cand>>64)));
        cand = qp1 / FAC_QP1_HI_LO;
        int divbig = mat_is_scalar(mat_pow128(table[b], (uint64_t)cand, (uint64_t)(cand>>64)));
        __uint128_t po = qp1;
        if (div274) po /= 274177ULL;
        if (divbig) po /= FAC_QP1_HI_LO;
        if (po == qp1) proj_full++;
        else if (po == 274177ULL) proj_274177++;
        else proj_other++;
        if (po < (((__uint128_t)proj_min_hi << 64) | proj_min_lo)) {
            proj_min_lo = (uint64_t)po; proj_min_hi = (uint64_t)(po >> 64);
        }
    }
    printf("proj order = q+1 (full): %d/256\n", proj_full);
    printf("proj order = 274177: %d\n", proj_274177);
    printf("proj order other: %d\n", proj_other);
    printf("min proj bits=%d\n", bitlen128(proj_min_lo, proj_min_hi));

    fprintf(out, "\"generators\":{\"min_order_bits\":%d,\"max_order_bits\":%d,\"full_order\":%d,"
                 "\"orders_lt_2_40\":%d,\"proj_full_qp1\":%d,\"proj_274177\":%d,\"proj_other\":%d,"
                 "\"min_proj_bits\":%d,\"min_det_bits\":%d,\"max_det_bits\":%d},\n",
            bitlen128(gmin_lo,gmin_hi), bitlen128(gmax_lo,gmax_hi), full_ord, n_ord_lt40,
            proj_full, proj_274177, proj_other, bitlen128(proj_min_lo,proj_min_hi),
            bitlen128(min_detord,0), bitlen128(max_detord,0));

    /* ---- length 2 ---- */
    printf("\n=== All length-2 words (65536) ===\n");
    t0 = clock();
    int types[4] = {0};
    uint64_t min_o_lo=~0ULL, min_o_hi=~0ULL; int min_o_a=-1,min_o_b=-1,min_o_typ=-1;
    int n_split=0, n_ord_div16=0, n_ord_div32=0, n_ord_div41=0, n_ord_lt40_w=0, n_ord_lt48=0;
    int n_proj_274177=0;
    const uint64_t D16 = (1ULL<<16)-1, D32 = (1ULL<<32)-1;
    const uint64_t D41 = 3ULL*5*17*257*641*65537;
    /* Track smallest 20 */
    typedef struct { uint64_t lo, hi; int a,b,typ; uint64_t proj_lo; } Hit;
    Hit small[20]; int nsmall = 0;
    int split_hist[65] = {0};
    int irr_count = 0;

    for (int a = 0; a < 256; a++) {
        for (int b = 0; b < 256; b++) {
            uint8_t w[2] = {(uint8_t)a, (uint8_t)b};
            Mat M = hash_bytes(w, 2);
            int typ = charpoly_type(M);
            types[typ]++;
            uint64_t lo, hi, proj;
            /* For speed on irr: skip full order factorization for every word;
               just record type. Compute order only for split/repeated/scalar,
               and for a sample of irr. */
            if (typ == 3) {
                irr_count++;
                /* Cheap: check if proj divides 274177 */
                __uint128_t qp1 = ((__uint128_t)1 << 64) + 1;
                __uint128_t cand = qp1 / 274177ULL;
                if (mat_is_scalar(mat_pow128(M, (uint64_t)cand, (uint64_t)(cand>>64)))) {
                    n_proj_274177++;
                    /* full proj order */
                    mat_order(M, &lo, &hi, &proj);
                    Hit h = {lo, hi, a, b, typ, proj};
                    /* insert into small */
                    if (nsmall < 20) small[nsmall++] = h;
                    else {
                        /* replace max if smaller */
                        int mi = 0;
                        for (int i = 1; i < 20; i++)
                            if (small[i].hi > small[mi].hi || (small[i].hi==small[mi].hi && small[i].lo>small[mi].lo)) mi=i;
                        if (hi < small[mi].hi || (hi==small[mi].hi && lo < small[mi].lo)) small[mi] = h;
                    }
                }
                continue;
            }
            mat_order(M, &lo, &hi, &proj);
            if (typ == 2) {
                n_split++;
                int bl = bitlen128(lo, hi);
                if (bl < 65) split_hist[bl]++;
                if (hi == 0 && D16 % lo == 0) n_ord_div16++;
                if (hi == 0 && D32 % lo == 0) n_ord_div32++;
                if (hi == 0 && D41 % lo == 0) n_ord_div41++;
            }
            if (hi == 0 && lo < (1ULL<<40)) n_ord_lt40_w++;
            if (hi == 0 && lo < (1ULL<<48)) n_ord_lt48++;
            if (proj && proj <= 274177ULL) n_proj_274177++;
            if (hi < min_o_hi || (hi == min_o_hi && lo < min_o_lo)) {
                min_o_lo = lo; min_o_hi = hi; min_o_a = a; min_o_b = b; min_o_typ = typ;
            }
            Hit h = {lo, hi, a, b, typ, proj};
            if (nsmall < 20) small[nsmall++] = h;
            else {
                int mi = 0;
                for (int i = 1; i < 20; i++)
                    if (small[i].hi > small[mi].hi || (small[i].hi==small[mi].hi && small[i].lo>small[mi].lo)) mi=i;
                if (hi < small[mi].hi || (hi==small[mi].hi && lo < small[mi].lo)) small[mi] = h;
            }
        }
        if ((a & 15) == 15) {
            fprintf(stderr, "  len2: a=%d types=[%d,%d,%d,%d]\n", a, types[0],types[1],types[2],types[3]);
        }
    }
    t1 = clock();
    printf("done in %.2fs\n", (double)(t1-t0)/CLOCKS_PER_SEC);
    printf("types scalar/repeated/split/irr: %d/%d/%d/%d\n", types[0],types[1],types[2],types[3]);
    printf("split fraction: %.4f\n", types[2]/65536.0);
    printf("min order among split/rep/scalar: bits=%d word=%02x%02x type=%d\n",
           bitlen128(min_o_lo,min_o_hi), min_o_a, min_o_b, min_o_typ);
    printf("split order | 2^16-1: %d; | 2^32-1: %d; | ~2^41.3-smooth: %d (of %d split)\n",
           n_ord_div16, n_ord_div32, n_ord_div41, n_split);
    printf("orders < 2^40: %d; < 2^48: %d\n", n_ord_lt40_w, n_ord_lt48);
    printf("proj | 274177 hits (incl. irr cheap check): %d\n", n_proj_274177);
    printf("split order bit histogram:");
    for (int i = 0; i < 65; i++) if (split_hist[i]) printf(" %d:%d", i, split_hist[i]);
    printf("\n20 smallest orders found (split/rep/scalar + rare irr):\n");
    /* sort small */
    for (int i = 0; i < nsmall; i++)
        for (int j = i+1; j < nsmall; j++)
            if (small[j].hi < small[i].hi || (small[j].hi==small[i].hi && small[j].lo < small[i].lo)) {
                Hit tmp = small[i]; small[i] = small[j]; small[j] = tmp;
            }
    for (int i = 0; i < nsmall && i < 20; i++)
        printf("  order bits=%d lo=%llu hi=%llu word=%02x%02x type=%d proj=%llu\n",
               bitlen128(small[i].lo,small[i].hi),
               (unsigned long long)small[i].lo, (unsigned long long)small[i].hi,
               small[i].a, small[i].b, small[i].typ, (unsigned long long)small[i].proj_lo);

    /* Identity checks */
    printf("\n=== Identity checks ===\n");
    for (int a = 0; a < 256; a++) {
        for (int b = 0; b < 256; b++) {
            uint8_t w[2] = {(uint8_t)a,(uint8_t)b};
            Mat M = hash_bytes(w, 2);
            int typ = charpoly_type(M);
            if (typ == 2) {
                if (!mat_is_I(mat_pow64(M, ~0ULL))) { fprintf(stderr, "fail split\n"); abort(); }
                printf("split %02x%02x: H^(q-1)=I OK\n", a, b);
                goto split_done;
            }
        }
    }
split_done:
    for (int a = 0; a < 256; a++) {
        for (int b = 0; b < 256; b++) {
            uint8_t w[2] = {(uint8_t)a,(uint8_t)b};
            Mat M = hash_bytes(w, 2);
            if (charpoly_type(M) == 3) {
                if (!mat_is_I(mat_pow128(M, ~0ULL, ~0ULL))) { fprintf(stderr, "fail irr\n"); abort(); }
                uint64_t d = mat_det(M);
                Mat expect = {d,0,0,d};
                if (!mat_eq(mat_pow128(M, 1, 1), expect)) { fprintf(stderr, "fail q+1\n"); abort(); }
                printf("irr %02x%02x: H^(q^2-1)=I and H^(q+1)=det*I OK\n", a, b);
                goto irr_done;
            }
        }
    }
irr_done:

    fprintf(out, "\"len2\":{\"types\":{\"scalar\":%d,\"repeated\":%d,\"split\":%d,\"irr\":%d},"
                 "\"n_ord_div_2_16\":%d,\"n_ord_div_2_32\":%d,\"n_ord_div_smooth41\":%d,"
                 "\"orders_lt_2_40\":%d,\"orders_lt_2_48\":%d,\"proj_274177_hits\":%d,"
                 "\"min_order_bits\":%d,\"min_word\":\"%02x%02x\",\"min_type\":%d},\n",
            types[0],types[1],types[2],types[3],
            n_ord_div16,n_ord_div32,n_ord_div41,n_ord_lt40_w,n_ord_lt48,n_proj_274177,
            bitlen128(min_o_lo,min_o_hi), min_o_a, min_o_b, min_o_typ);

    /* ---- sample longer words ---- */
    printf("\n=== Sample 1e6 words length 3..8 ===\n");
    t0 = clock();
    int types2[4] = {0};
    n_split=0; n_ord_div16=0; n_ord_div32=0; n_ord_div41=0; n_ord_lt40_w=0;
    n_proj_274177=0;
    Hit small2[20]; int nsmall2 = 0;
    min_o_lo=~0ULL; min_o_hi=~0ULL;
    for (int i = 0; i < 1000000; i++) {
        int L = 3 + (i % 6);
        uint8_t w[8];
        for (int j = 0; j < L; j++) w[j] = (uint8_t)rng64();
        Mat M = hash_bytes(w, L);
        int typ = charpoly_type(M);
        types2[typ]++;
        if (typ == 2 || typ == 1 || typ == 0) {
            uint64_t lo, hi, proj;
            mat_order(M, &lo, &hi, &proj);
            if (typ == 2) {
                n_split++;
                if (hi==0 && D16 % lo == 0) n_ord_div16++;
                if (hi==0 && D32 % lo == 0) n_ord_div32++;
                if (hi==0 && D41 % lo == 0) n_ord_div41++;
            }
            if (hi==0 && lo < (1ULL<<40)) n_ord_lt40_w++;
            if (hi < min_o_hi || (hi==min_o_hi && lo < min_o_lo)) { min_o_lo=lo; min_o_hi=hi; }
            Hit h = {lo, hi, L, typ, typ, proj};
            /* reuse a,b fields as L, typ */
            h.a = L; h.b = typ;
            if (nsmall2 < 20) small2[nsmall2++] = h;
            else {
                int mi=0;
                for (int k=1;k<20;k++)
                    if (small2[k].hi>small2[mi].hi||(small2[k].hi==small2[mi].hi&&small2[k].lo>small2[mi].lo)) mi=k;
                if (hi<small2[mi].hi||(hi==small2[mi].hi&&lo<small2[mi].lo)) small2[mi]=h;
            }
        } else {
            /* irr: cheap proj check */
            __uint128_t qp1 = ((__uint128_t)1 << 64) + 1;
            __uint128_t cand = qp1 / 274177ULL;
            if (mat_is_scalar(mat_pow128(M, (uint64_t)cand, (uint64_t)(cand>>64))))
                n_proj_274177++;
        }
        if ((i+1) % 200000 == 0)
            fprintf(stderr, "  sample %d types=[%d,%d,%d,%d] split_small=%d\n",
                    i+1, types2[0],types2[1],types2[2],types2[3], n_ord_lt40_w);
    }
    t1 = clock();
    printf("done in %.2fs\n", (double)(t1-t0)/CLOCKS_PER_SEC);
    printf("types scalar/rep/split/irr: %d/%d/%d/%d\n", types2[0],types2[1],types2[2],types2[3]);
    printf("split: %d (%.4f)\n", n_split, n_split/1e6);
    printf("among split: |2^16-1: %d |2^32-1: %d |~2^41.3: %d; orders<2^40: %d\n",
           n_ord_div16, n_ord_div32, n_ord_div41, n_ord_lt40_w);
    printf("irr with proj | 274177: %d\n", n_proj_274177);
    printf("min order bits among split/rep/scalar: %d\n", bitlen128(min_o_lo,min_o_hi));
    for (int i = 0; i < nsmall2; i++)
        for (int j = i+1; j < nsmall2; j++)
            if (small2[j].hi < small2[i].hi || (small2[j].hi==small2[i].hi && small2[j].lo < small2[i].lo)) {
                Hit tmp=small2[i]; small2[i]=small2[j]; small2[j]=tmp;
            }
    printf("20 smallest:\n");
    for (int i = 0; i < nsmall2 && i < 20; i++)
        printf("  bits=%d lo=%llu L=%d type=%d\n", bitlen128(small2[i].lo,small2[i].hi),
               (unsigned long long)small2[i].lo, small2[i].a, small2[i].b);

    fprintf(out, "\"sample\":{\"n\":1000000,\"types\":{\"scalar\":%d,\"repeated\":%d,\"split\":%d,\"irr\":%d},"
                 "\"n_ord_div_2_16\":%d,\"n_ord_div_2_32\":%d,\"n_ord_div_smooth41\":%d,"
                 "\"orders_lt_2_40\":%d,\"proj_274177_hits\":%d,\"min_order_bits\":%d}\n}\n",
            types2[0],types2[1],types2[2],types2[3],
            n_ord_div16,n_ord_div32,n_ord_div41,n_ord_lt40_w,n_proj_274177,
            bitlen128(min_o_lo,min_o_hi));
    fclose(out);
    printf("\nwrote results_c.json\n");
    return 0;
}
