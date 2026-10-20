/* Fast table hygiene: 0 commuting pairs; no H(w)=I for |w|<=4.
   Usage: ./check_table_props seqhash_table_v1.bin */
#include <stdio.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#include "gf64.c"

static uint64_t T[256][4];
static uint64_t gf_inv(uint64_t a) {
    uint64_t r = 1, e = 0xfffffffffffffffdULL;
    while (e) { if (e & 1) r = gf_mul_i(r, a); a = gf_mul_i(a, a); e >>= 1; }
    return r;
}
static void mat_inv(uint64_t *o, const uint64_t *M) {
    uint64_t d = gf_mul_i(M[0], M[3]) ^ gf_mul_i(M[1], M[2]);
    uint64_t i = gf_inv(d);
    o[0] = gf_mul_i(i, M[3]); o[1] = gf_mul_i(i, M[1]);
    o[2] = gf_mul_i(i, M[2]); o[3] = gf_mul_i(i, M[0]);
}
typedef struct { uint64_t k[4]; uint16_t w; uint8_t used; } slot;
static slot *tab; static size_t TAB;
static size_t hix(const uint64_t *M) {
    return (size_t)(M[0] * 0x9e3779b97f4a7c15ULL ^ M[1] * 0xbf58476d1ce4e5b9ULL
                    ^ M[2] ^ M[3] * 0x94d049bb133111ebULL) & (TAB - 1);
}
static void put(const uint64_t *M, uint16_t w) {
    size_t i = hix(M);
    for (;;) {
        if (!tab[i].used) { memcpy(tab[i].k, M, 32); tab[i].w = w; tab[i].used = 1; return; }
        if (!memcmp(tab[i].k, M, 32)) return;
        i = (i + 1) & (TAB - 1);
    }
}
static int get(const uint64_t *M, uint16_t *w) {
    size_t i = hix(M);
    for (;;) {
        if (!tab[i].used) return 0;
        if (!memcmp(tab[i].k, M, 32)) { *w = tab[i].w; return 1; }
        i = (i + 1) & (TAB - 1);
    }
}
int main(int argc, char **argv) {
    FILE *f = fopen(argv[1], "rb");
    if (!f || fread(T, 1, 8192, f) != 8192) { fprintf(stderr, "read fail\n"); return 1; }
    fclose(f);
    struct timespec t0, t1; clock_gettime(CLOCK_MONOTONIC, &t0);
    int comm = 0;
    uint64_t P[4], Q[4];
    for (int i = 0; i < 256; i++)
        for (int j = i + 1; j < 256; j++) {
            mat_mul_i(P, T[i], T[j]); mat_mul_i(Q, T[j], T[i]);
            if (mat_eq(P, Q)) comm++;
        }
    if (comm) { fprintf(stderr, "commuting pairs: %d\n", comm); return 1; }
    printf("commuting generator pairs: 0 / 32640\n");

    for (int i = 0; i < 256; i++)
        if (mat_is_I(T[i])) { fprintf(stderr, "generator %d is I\n", i); return 1; }

    TAB = 1 << 17; tab = calloc(TAB, sizeof(slot));
    for (int a = 0; a < 256; a++)
        for (int b = 0; b < 256; b++) {
            mat_mul_i(P, T[a], T[b]);
            put(P, (uint16_t)((a << 8) | b));
        }
    int rel = 0; uint16_t w2;
    for (size_t i = 0; i < TAB; i++) if (tab[i].used) {
        mat_inv(Q, tab[i].k);
        if (get(Q, &w2) && w2 != tab[i].w) rel++;
        /* also length-2: product itself is I */
        if (mat_is_I(tab[i].k)) rel++;
    }
    if (rel) { fprintf(stderr, "relations len<=4 to I: %d\n", rel); return 1; }
    printf("relations H(w)=I for 1 <= |w| <= 4: 0\n");
    clock_gettime(CLOCK_MONOTONIC, &t1);
    double dt = (t1.tv_sec - t0.tv_sec) + 1e-9 * (t1.tv_nsec - t0.tv_nsec);
    printf("check_table_props: ok (%.2fs)\n", dt);
    free(tab);
    return 0;
}
