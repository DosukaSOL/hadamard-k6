// Exact four-list join for index-6 bordered Goethals-Seidel quadruples.
//
// G = Q x K0 with Q = Z_2 x Z_3 (coset index j = 3a + b) and K0 = Z_m1 x ... x Z_mr, S = 0 x K0.
// U is a group of multipliers of K0 (generators given as r-tuples), acting trivially on Q.
// We look for four U-invariant +-1 sequences on G with prescribed coset sums (sums over q x K0) and
//     sum_f PAF_f(d) = -20 for d in S \ 0,   +4 for d outside S.
//
// For every block the list of all U-invariant sequences with the prescribed coset sums is formed (or a random
// sample of `cap` of them when the list is larger than cap).  Each sequence is mapped to a 64-bit additive hash of
// its vector of PAF values on the lag classes, and the four lists are joined exactly:
//     h1 + h2 + h3 + h4 = h(target)   (mod 2^64),
// in time |L1||L2| + |L3||L4| and memory O(|L|).  Every hash match is re-verified in exact integer arithmetic on
// the full sequences before it is reported.
//
// usage: engine spec.txt cap seed maxsol
// spec.txt:
//   r m1 .. mr
//   g                      number of generators of U
//   u1 .. ur               (g lines)
//   s0 s1 s2 s3 s4 s5      coset sums of block 1 (index 3a+b)   (4 lines, blocks are joined as (1,2) x (3,4))
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <omp.h>

typedef uint64_t u64;
typedef uint32_t u32;

#define MAXR 4
#define MAXT 26
#define MAXCH 4096

static int r, mfac[MAXR], Msz, ngen, gens[16][MAXR];
static int *orb, t, wsize[MAXT];
static int ncls, *cls_dq, *cls_dk, *lagcls;
static u64 *rnd;
static int target_sums[4][6];
static u64 rng_state = 88172645463325252ULL;
static u64 rng(void) { rng_state ^= rng_state << 13; rng_state ^= rng_state >> 7; rng_state ^= rng_state << 17; return rng_state; }

static int qadd(int x, int y) { return 3 * ((x / 3 + y / 3) % 2) + (x % 3 + y % 3) % 3; }
static int qneg(int x) { return 3 * (x / 3) + (3 - x % 3) % 3; }
static int kmulg(int k, const int *g) {
    int c[MAXR], out = 0, kk = k;
    for (int i = r - 1; i >= 0; i--) { c[i] = kk % mfac[i]; kk /= mfac[i]; }
    for (int i = 0; i < r; i++) out = out * mfac[i] + (int)(((long)c[i] * g[i]) % mfac[i]);
    return out;
}
static int kadd(int k1, int k2) {
    int c1[MAXR], c2[MAXR], out = 0;
    for (int i = r - 1; i >= 0; i--) { c1[i] = k1 % mfac[i]; k1 /= mfac[i]; c2[i] = k2 % mfac[i]; k2 /= mfac[i]; }
    for (int i = 0; i < r; i++) out = out * mfac[i] + (c1[i] + c2[i]) % mfac[i];
    return out;
}
static int kneg(int k) {
    int c[MAXR], out = 0;
    for (int i = r - 1; i >= 0; i--) { c[i] = k % mfac[i]; k /= mfac[i]; }
    for (int i = 0; i < r; i++) out = out * mfac[i] + (mfac[i] - c[i]) % mfac[i];
    return out;
}
static int *uf;
static int find(int x) { while (uf[x] != x) { uf[x] = uf[uf[x]]; x = uf[x]; } return x; }
static void uni(int a, int b) { a = find(a); b = find(b); if (a != b) uf[a < b ? b : a] = a < b ? a : b; }

// per block data
typedef struct {
    int nch[6];             // number of sign choices per coset
    u32 *ch[6];             // sign masks (bit o set = +1 on orbit o)
    u64 *H1[6];             // H1[q][alpha]
    u64 *H2[3][6];          // H2[d][q][alpha * nch[q+d] + beta]
    double L;               // full list size
    u64 n;                  // stored elements
    u64 *h, *id;            // hash and packed choice tuple
} block_t;
static block_t blk[4];
static const int DQ[3] = {1, 3, 4};
static u64 *N0, *Nd[3];     // t x t combined class matrices (mod 2^64)

static void build_block(block_t *B, const int *sums, u64 cap) {
    B->L = 1;
    for (int q = 0; q < 6; q++) {
        u32 *tmp = malloc(sizeof(u32) * MAXCH); int n = 0;
        for (u32 mask = 0; mask < (1u << t); mask++) {
            int s = 0;
            for (int o = 0; o < t; o++) s += ((mask >> o) & 1) ? wsize[o] : -wsize[o];
            if (s == sums[q]) { if (n >= MAXCH) { fprintf(stderr, "too many choices per coset\n"); exit(2); } tmp[n++] = mask; }
        }
        B->nch[q] = n; B->ch[q] = tmp; B->L *= n;
    }
    if (B->L == 0) { B->n = 0; return; }
    for (int q = 0; q < 6; q++) {
        B->H1[q] = malloc(sizeof(u64) * B->nch[q]);
        for (int a = 0; a < B->nch[q]; a++) {
            u64 s = 0; u32 ma = B->ch[q][a];
            for (int o = 0; o < t; o++) for (int p = 0; p < t; p++) {
                u64 x = N0[o * t + p];
                s += (((ma >> o) ^ (ma >> p)) & 1) ? (u64)0 - x : x;
            }
            B->H1[q][a] = s;
        }
        for (int d = 0; d < 3; d++) {
            int q2 = qadd(q, DQ[d]);
            B->H2[d][q] = malloc(sizeof(u64) * (size_t)B->nch[q] * B->nch[q2]);
            for (int a = 0; a < B->nch[q]; a++) for (int b = 0; b < B->nch[q2]; b++) {
                u64 s = 0; u32 ma = B->ch[q][a], mb = B->ch[q2][b];
                for (int o = 0; o < t; o++) for (int p = 0; p < t; p++) {
                    u64 x = Nd[d][o * t + p];
                    s += (((ma >> o) ^ (mb >> p)) & 1) ? (u64)0 - x : x;
                }
                B->H2[d][q][(size_t)a * B->nch[q2] + b] = s;
            }
        }
    }
    int sampled = B->L > (double)cap;
    B->n = sampled ? cap : (u64)B->L;
    B->h = malloc(sizeof(u64) * B->n); B->id = malloc(sizeof(u64) * B->n);
    u64 cnt = 0;
    int a[6];
    if (!sampled) {
        for (a[0] = 0; a[0] < B->nch[0]; a[0]++) for (a[1] = 0; a[1] < B->nch[1]; a[1]++)
        for (a[2] = 0; a[2] < B->nch[2]; a[2]++) for (a[3] = 0; a[3] < B->nch[3]; a[3]++)
        for (a[4] = 0; a[4] < B->nch[4]; a[4]++) for (a[5] = 0; a[5] < B->nch[5]; a[5]++) {
            u64 s = 0, id = 0;
            for (int q = 0; q < 6; q++) {
                s += B->H1[q][a[q]]; id = id * B->nch[q] + a[q];
                for (int d = 0; d < 3; d++) { int q2 = qadd(q, DQ[d]); s += B->H2[d][q][(size_t)a[q] * B->nch[q2] + a[q2]]; }
            }
            B->h[cnt] = s; B->id[cnt] = id; cnt++;
        }
    } else {
        for (cnt = 0; cnt < cap; cnt++) {
            u64 s = 0, id = 0;
            for (int q = 0; q < 6; q++) a[q] = (int)(rng() % (u64)B->nch[q]);
            for (int q = 0; q < 6; q++) {
                s += B->H1[q][a[q]]; id = id * B->nch[q] + a[q];
                for (int d = 0; d < 3; d++) { int q2 = qadd(q, DQ[d]); s += B->H2[d][q][(size_t)a[q] * B->nch[q2] + a[q2]]; }
            }
            B->h[cnt] = s; B->id[cnt] = id;
        }
    }
}

static void decode(const block_t *B, u64 id, signed char *seq) {
    int a[6];
    for (int q = 5; q >= 0; q--) { a[q] = (int)(id % B->nch[q]); id /= B->nch[q]; }
    for (int q = 0; q < 6; q++) for (int k = 0; k < Msz; k++) seq[q * Msz + k] = ((B->ch[q][a[q]] >> orb[k]) & 1) ? 1 : -1;
}

static int verify(signed char seq[4][1 << 16]) {
    int v = 6 * Msz;
    for (int dq = 0; dq < 6; dq++) for (int dk = 0; dk < Msz; dk++) {
        if (dq == 0 && dk == 0) continue;
        long s = 0;
        for (int f = 0; f < 4; f++) for (int q = 0; q < 6; q++) { int q2 = qadd(q, dq);
            for (int k = 0; k < Msz; k++) s += seq[f][q * Msz + k] * seq[f][q2 * Msz + kadd(k, dk)]; }
        if (s != (dq == 0 ? -20 : 4)) return 0;
    }
    (void)v; return 1;
}


int main(int argc, char **argv) {
    if (argc < 5) { fprintf(stderr, "usage: engine spec cap seed maxsol\n"); return 1; }
    FILE *fp = fopen(argv[1], "r"); if (!fp) { perror("spec"); return 1; }
    u64 cap = strtoull(argv[2], 0, 10); rng_state ^= strtoull(argv[3], 0, 10) * 0x9E3779B97F4A7C15ULL; int maxsol = atoi(argv[4]);
    for (int i = 0; i < 20; i++) rng();
    if (fscanf(fp, "%d", &r) != 1) return 1;
    Msz = 1; for (int i = 0; i < r; i++) { if (fscanf(fp, "%d", &mfac[i]) != 1) return 1; Msz *= mfac[i]; }
    if (fscanf(fp, "%d", &ngen) != 1) return 1;
    for (int g = 0; g < ngen; g++) for (int i = 0; i < r; i++) if (fscanf(fp, "%d", &gens[g][i]) != 1) return 1;
    for (int f = 0; f < 4; f++) for (int q = 0; q < 6; q++) if (fscanf(fp, "%d", &target_sums[f][q]) != 1) return 1;
    fclose(fp);
    if (6 * Msz > (1 << 16)) { fprintf(stderr, "group too large\n"); return 1; }
    // orbits on K0
    uf = malloc(sizeof(int) * Msz); for (int k = 0; k < Msz; k++) uf[k] = k;
    for (int k = 0; k < Msz; k++) for (int g = 0; g < ngen; g++) uni(k, kmulg(k, gens[g]));
    orb = malloc(sizeof(int) * Msz); t = 0;
    for (int k = 0; k < Msz; k++) if (find(k) == k) { if (t >= MAXT) { fprintf(stderr, "too many orbits\n"); return 1; } orb[k] = t; wsize[t] = 0; t++; }
    for (int k = 0; k < Msz; k++) { orb[k] = orb[find(k)]; wsize[orb[k]]++; }
    free(uf);
    // lag classes on G \ 0 under <U, -1>
    int v = 6 * Msz;
    uf = malloc(sizeof(int) * v); for (int x = 0; x < v; x++) uf[x] = x;
    for (int dq = 0; dq < 6; dq++) for (int dk = 0; dk < Msz; dk++) {
        int x = dq * Msz + dk;
        for (int g = 0; g < ngen; g++) uni(x, dq * Msz + kmulg(dk, gens[g]));
        uni(x, qneg(dq) * Msz + kneg(dk));
    }
    lagcls = malloc(sizeof(int) * v); ncls = 0;
    cls_dq = malloc(sizeof(int) * v); cls_dk = malloc(sizeof(int) * v);
    for (int x = 0; x < v; x++) lagcls[x] = -1;
    for (int x = 1; x < v; x++) if (find(x) == x) lagcls[x] = ncls++;
    for (int x = 1; x < v; x++) lagcls[x] = lagcls[find(x)];
    for (int c = 0; c < ncls; c++) cls_dq[c] = -1;
    for (int x = 1; x < v; x++) { int c = lagcls[x], dq = x / Msz; if (cls_dq[c] < 0 && (dq == 0 || dq == 1 || dq == 3 || dq == 4)) { cls_dq[c] = dq; cls_dk[c] = x % Msz; } }
    free(uf);
    rnd = malloc(sizeof(u64) * ncls); for (int c = 0; c < ncls; c++) rnd[c] = rng() | 1;
    N0 = calloc((size_t)t * t, sizeof(u64)); for (int d = 0; d < 3; d++) Nd[d] = calloc((size_t)t * t, sizeof(u64));
    u64 hT = 0;
    for (int c = 0; c < ncls; c++) {
        u64 *N = cls_dq[c] == 0 ? N0 : cls_dq[c] == 1 ? Nd[0] : cls_dq[c] == 3 ? Nd[1] : Nd[2];
        for (int k = 0; k < Msz; k++) N[orb[k] * t + orb[kadd(k, cls_dk[c])]] += rnd[c];
        hT += rnd[c] * (u64)(long)(cls_dq[c] == 0 ? -20 : 4);
    }
    fprintf(stderr, "K0 order %d, %d orbits/coset, %d lag classes\n", Msz, t, ncls);
    for (int f = 0; f < 4; f++) {
        build_block(&blk[f], target_sums[f], cap);
        fprintf(stderr, "block %d: choices", f);
        for (int q = 0; q < 6; q++) fprintf(stderr, " %d", blk[f].nch[q]);
        fprintf(stderr, "  list %.4g  stored %llu\n", blk[f].L, (unsigned long long)blk[f].n);
    }
    double frac = 1; for (int f = 0; f < 4; f++) { if (blk[f].L == 0) { printf("RESULT empty-list exhaustive=1 solutions=0\n"); return 0; } frac *= blk[f].n / blk[f].L; }
    int exhaustive = frac >= 1.0;
    // join (0,1) x (2,3): bucket lists 1 and 3 on the low bits
    int kb = 1; while ((1ULL << kb) < blk[1].n || (1ULL << kb) < blk[3].n) kb++;
    if (kb > 27) kb = 27;
    u64 Mod = 1ULL << kb, mask = Mod - 1;
    // sort every list physically by the low kb bits of its hash, so that the join streams through memory
    u32 *start[4];
    for (int f = 0; f < 4; f++) {
        block_t *B = &blk[f];
        start[f] = calloc(Mod + 1, sizeof(u32));
        for (u64 i = 0; i < B->n; i++) start[f][(B->h[i] & mask) + 1]++;
        for (u64 c = 0; c < Mod; c++) start[f][c + 1] += start[f][c];
        u32 *pos = malloc(sizeof(u32) * Mod); memcpy(pos, start[f], sizeof(u32) * Mod);
        u64 *nh = malloc(sizeof(u64) * (B->n ? B->n : 1)), *nid = malloc(sizeof(u64) * (B->n ? B->n : 1));
        for (u64 i = 0; i < B->n; i++) { u32 p = pos[B->h[i] & mask]++; nh[p] = B->h[i]; nid[p] = B->id[i]; }
        free(pos); free(B->h); free(B->id); B->h = nh; B->id = nid;
    }
    double expect = (double)blk[0].n * blk[1].n / Mod;
    u64 tsz = 64; while (tsz < 2.5 * expect + 64) tsz <<= 1;
    int nsol = 0; u64 nhash = 0;
    double t0 = omp_get_wtime();
    #pragma omp parallel
    {
        // open-addressing table of 64-bit pair sums (0 = empty); slots used in this residue class are remembered
        // so that clearing costs O(pairs)
        u64 tcap = tsz; u64 *tab = calloc(tcap, sizeof(u64)); u32 *used = malloc(sizeof(u32) * tcap);
        signed char (*seq)[1 << 16] = malloc(4 * (1 << 16));
        #pragma omp for schedule(dynamic, 64)
        for (u64 c = 0; c < Mod; c++) {
            if (nsol >= maxsol) continue;
            u64 filled = 0;
            for (u64 i = 0; i < blk[0].n; i++) {
                u64 ha = blk[0].h[i], want = (c - ha) & mask;
                for (u32 j = start[1][want]; j < start[1][want + 1]; j++) {
                    u64 key = ha + blk[1].h[j]; if (!key) key = 1;
                    if (2 * (filled + 1) > tcap) {   // grow (rare)
                        u64 ncap = tcap * 2; u64 *nt = calloc(ncap, sizeof(u64)); u32 *nu = malloc(sizeof(u32) * ncap); u64 nf = 0;
                        for (u64 e = 0; e < filled; e++) { u64 k2 = tab[used[e]]; u64 s = ((k2 >> kb) * 0x9E3779B97F4A7C15ULL >> 24) & (ncap - 1); while (nt[s]) s = (s + 1) & (ncap - 1); nt[s] = k2; nu[nf++] = (u32)s; }
                        free(tab); free(used); tab = nt; used = nu; tcap = ncap;
                    }
                    u64 s = ((key >> kb) * 0x9E3779B97F4A7C15ULL >> 24) & (tcap - 1);
                    while (tab[s]) s = (s + 1) & (tcap - 1);
                    tab[s] = key; used[filled++] = (u32)s;
                }
            }
            if (!filled) continue;
            for (u64 i = 0; i < blk[2].n; i++) {
                u64 hc = blk[2].h[i], want = (hT - c - hc) & mask;
                for (u32 j = start[3][want]; j < start[3][want + 1]; j++) {
                    u64 key = hT - hc - blk[3].h[j]; if (!key) key = 1;
                    u64 s = ((key >> kb) * 0x9E3779B97F4A7C15ULL >> 24) & (tcap - 1);
                    while (tab[s]) {
                        if (tab[s] == key) {
                            // rare: recover the (a, b) pairs with this sum by rescanning the residue class
                            for (u64 i1 = 0; i1 < blk[0].n; i1++) {
                                u64 ha = blk[0].h[i1], w1 = (c - ha) & mask;
                                for (u32 j1 = start[1][w1]; j1 < start[1][w1 + 1]; j1++) {
                                    u64 k1 = ha + blk[1].h[j1]; if (!k1) k1 = 1;
                                    if (k1 != key) continue;
                                    decode(&blk[0], blk[0].id[i1], seq[0]); decode(&blk[1], blk[1].id[j1], seq[1]);
                                    decode(&blk[2], blk[2].id[i], seq[2]); decode(&blk[3], blk[3].id[j], seq[3]);
                                    #pragma omp atomic
                                    nhash++;
                                    if (verify(seq)) {
                                        #pragma omp critical
                                        {
                                            if (nsol < maxsol) {
                                                nsol++;
                                                printf("SOLUTION");
                                                for (int f = 0; f < 4; f++) { printf(" "); for (int x = 0; x < 6 * Msz; x++) putchar(seq[f][x] > 0 ? '+' : '-'); }
                                                printf("\n"); fflush(stdout);
                                            }
                                        }
                                    }
                                }
                            }
                            break;   // equal keys are adjacent duplicates of the same sum; the rescan handled all of them
                        }
                        s = (s + 1) & (tcap - 1);
                    }
                }
            }
            for (u64 e = 0; e < filled; e++) tab[used[e]] = 0;
        }
        free(tab); free(used); free(seq);
    }
    printf("RESULT exhaustive=%d sampled_fraction=%.3g hash_matches=%llu solutions=%d%s seconds=%.1f\n", exhaustive, frac,
           (unsigned long long)nhash, nsol, nsol >= maxsol ? "+" : "", omp_get_wtime() - t0);
    return 0;
}
