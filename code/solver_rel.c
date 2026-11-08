/*
 * Exhaustive solver: given a finite group (multiplication table) and a label sequence
 * v_0..v_{L-1} over n variables, find all element assignments z_i (non-identity, from an allowed
 * set per variable) such that the program prod z_i^{x_{v_i}} computes AND_n:
 *     f(S) = 1 for every proper subset S, f(full) != 1.
 * Symmetry: the first element of the first variable is restricted to automorphism-class reps.
 *
 * Algorithm: assign variables one at a time (order given).  When variable j is assigned, every
 * constraint S = S' u {j} with S' a subset of the already-assigned variables becomes an equation
 *   K_0 b_1 K_1 b_2 ... b_m K_m = 1     (b_i = unknown elements of variable j, K_i known)
 * solved by meet-in-the-middle on (b_1..b_t | b_{t+1}..b_m).
 *
 * Input (stdin):
 *   N id
 *   N*N mult table
 *   N inverse table
 *   N aut-class index per element
 *   R  rep_1 .. rep_R            (one representative per aut class)
 *   n
 *   for each var j: N flags allowed[j][g]
 *   NSEQ  MAXEX
 *   for each seq: L lab_0..lab_{L-1}
 * Output: per seq: "SEQ id count nclasses (class:count)... " and up to MAXEX example lines.
 */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>

#define MAXN 160
#define MAXL 40
#define MAXV 6

static int N, ID;
static uint8_t mul[MAXN][MAXN];
static uint8_t inv_[MAXN];
static uint8_t cosof[MAXN];  /* coset index of g*K (K = reference subgroup); identity map for absolute AND */
static int acls[MAXN];
static int reps[MAXN], nreps;
static int orbreps[MAXN][MAXN], norb[MAXN];
static long long maxsol;
static int stop_flag;
static int nv;
static uint8_t allowed[MAXV][MAXN];
static int L;
static int lab[MAXL];
static int pos[MAXV][MAXL], mcount[MAXV];
static int order[MAXV];
static uint8_t z[MAXL];
static long long nsol;
static long long clshist[MAXN];
static int maxex, nex;

/* ---------- hash table for meet in the middle ---------- */
#define KEYMAX 32
typedef struct {
    uint64_t h;
    int next;
    uint8_t key[KEYMAX];
    uint8_t asg[8];  /* left assignment b_1..b_t (t<=8) */
    uint8_t fullL;      /* left value of the full constraint (if any) */
} Entry;

typedef struct {
    Entry *e;
    int n, cap;
    int *head;
    int hsize;
} Table;

static uint64_t hashkey(const uint8_t *k, int len) {
    uint64_t h = 1469598103934665603ULL;
    for (int i = 0; i < len; i++) { h ^= k[i]; h *= 1099511628211ULL; }
    return h;
}

static void table_init(Table *T, int hsize) {
    T->cap = 1024; T->n = 0;
    T->e = (Entry *)malloc(sizeof(Entry) * T->cap);
    T->hsize = hsize;
    T->head = (int *)malloc(sizeof(int) * hsize);
    for (int i = 0; i < hsize; i++) T->head[i] = -1;
}
static void table_free(Table *T) { free(T->e); free(T->head); }
static void table_add(Table *T, const uint8_t *key, int klen, const uint8_t *asg, int t, uint8_t fullL) {
    if (T->n == T->cap) { T->cap *= 2; T->e = (Entry *)realloc(T->e, sizeof(Entry) * T->cap); }
    Entry *E = &T->e[T->n];
    E->h = hashkey(key, klen);
    memcpy(E->key, key, klen);
    memcpy(E->asg, asg, t);
    E->fullL = fullL;
    int b = (int)(E->h % (uint64_t)T->hsize);
    E->next = T->head[b];
    T->head[b] = T->n;
    T->n++;
}

/* ---------- search ---------- */
static void record_solution(void) {
    uint8_t f = ID;
    for (int i = 0; i < L; i++) f = mul[f][z[i]];
    nsol++;
    clshist[acls[f]]++;
    if (maxsol > 0 && nsol >= maxsol) stop_flag = 1;
    if (nex < maxex) {
        printf("EX");
        for (int i = 0; i < L; i++) printf(" %d", z[i]);
        printf("\n");
        nex++;
    }
}

static void level(int k, int assignedmask);

/* for the variable j at level k: constraints S = S' u {j}, S' subset of assignedmask */
static void level(int k, int assignedmask) {
    if (stop_flag) return;
    if (k == nv) { record_solution(); return; }
    int j = order[k];
    int m = mcount[j];
    int full = (1 << nv) - 1;
    /* enumerate S' subsets of assignedmask */
    int subs[64], nsubs = 0;
    int sp = assignedmask;
    while (1) {
        subs[nsubs++] = sp;
        if (sp == 0) break;
        sp = (sp - 1) & assignedmask;
    }
    /* K[s][i]: product of known elements with var in S' located in gap i (i=0..m) */
    static uint8_t Kst[MAXV][64][MAXL + 1];
    uint8_t (*K)[MAXL + 1] = Kst[k];
    int isfull[64];
    int neq = 0;
    for (int s = 0; s < nsubs; s++) {
        int Sp = subs[s];
        isfull[s] = ((Sp | (1 << j)) == full);
        if (!isfull[s]) neq++;
        int gap = 0;
        uint8_t acc = ID;
        for (int i = 0; i < L; i++) {
            if (lab[i] == j) { K[s][gap] = acc; gap++; acc = ID; }
            else if ((Sp >> lab[i]) & 1) acc = mul[acc][z[i]];
        }
        K[s][gap] = acc; /* gap == m */
    }
    int t = m / 2;
    if (t < 1) t = 1;
    if (t > 8) { fprintf(stderr, "multiplicity too large\n"); exit(1); }
    int r = m - t;
    int hasfull = 0;
    for (int s = 0; s < nsubs; s++) if (isfull[s]) hasfull = 1;
    /* enumerate left assignments */
    Table T;
    int leftcount = 1;
    for (int i = 0; i < t; i++) leftcount *= N;
    int hs = 1;
    while (hs < 2 * leftcount && hs < (1 << 24)) hs <<= 1;
    table_init(&T, hs + 1);
    uint8_t b[MAXL];
    /* candidate lists */
    int cand[MAXN], nc = 0;
    for (int g = 0; g < N; g++) if (g != ID && allowed[j][g]) cand[nc++] = g;
    int repc[MAXN], nrc = 0;
    if (k == 0) {
        for (int q = 0; q < nreps; q++) if (reps[q] != ID && allowed[j][reps[q]]) repc[nrc++] = reps[q];
    } else if (k == 1) {
        int g0 = z[pos[order[0]][0]];
        for (int q = 0; q < norb[g0]; q++) { int g = orbreps[g0][q]; if (g != ID && allowed[j][g]) repc[nrc++] = g; }
    }
    int restricted = (k <= 1);
    /* odometer over left */
    int idxs[MAXL];
    for (int i = 0; i < t; i++) idxs[i] = 0;
    uint8_t key[KEYMAX];
    while (1) {
        /* build b */
        int okc = 1;
        for (int i = 0; i < t; i++) {
            if (restricted && i == 0) { if (idxs[0] >= nrc) { okc = 0; break; } b[0] = (uint8_t)repc[idxs[0]]; }
            else b[i] = (uint8_t)cand[idxs[i]];
        }
        if (!okc) break;
        /* compute left values */
        int kl = 0; uint8_t fullL = ID;
        for (int s = 0; s < nsubs; s++) {
            uint8_t acc = K[s][0];
            for (int i = 0; i < t; i++) { acc = mul[acc][b[i]]; acc = mul[acc][K[s][i + 1]]; }
            if (isfull[s]) fullL = acc;
            else key[kl++] = cosof[inv_[acc]];
        }
        table_add(&T, key, kl, b, t, fullL);
        /* increment odometer */
        int p = t - 1;
        while (p >= 0) {
            idxs[p]++;
            int lim = (restricted && p == 0) ? nrc : nc;
            if (idxs[p] < lim) break;
            idxs[p] = 0;
            p--;
        }
        if (p < 0) break;
    }
    /* enumerate right assignments */
    for (int i = 0; i < r; i++) idxs[i] = 0;
    uint8_t rk[KEYMAX];
    while (1) {
        for (int i = 0; i < r; i++) b[t + i] = (uint8_t)cand[idxs[i]];
        int kl = 0; uint8_t fullR = ID;
        for (int s = 0; s < nsubs; s++) {
            uint8_t acc = ID;
            for (int i = 0; i < r; i++) { acc = mul[acc][b[t + i]]; acc = mul[acc][K[s][t + i + 1]]; }
            if (isfull[s]) fullR = acc;
            else rk[kl++] = cosof[acc];
        }
        uint64_t h = hashkey(rk, kl);
        int bkt = (int)(h % (uint64_t)T.hsize);
        for (int e = T.head[bkt]; e >= 0; e = T.e[e].next) {
            Entry *E = &T.e[e];
            if (E->h != h || memcmp(E->key, rk, kl) != 0) continue;
            if (hasfull && cosof[mul[E->fullL][fullR]] == cosof[ID]) continue;
            /* write assignment */
            for (int i = 0; i < t; i++) z[pos[j][i]] = E->asg[i];
            for (int i = 0; i < r; i++) z[pos[j][t + i]] = b[t + i];
            level(k + 1, assignedmask | (1 << j));
            if (stop_flag) break;
        }
        if (stop_flag) break;
        int p = r - 1;
        while (p >= 0) {
            idxs[p]++;
            if (idxs[p] < nc) break;
            idxs[p] = 0;
            p--;
        }
        if (p < 0) break;
    }
    table_free(&T);
}

int main(void) {
    if (scanf("%d %d", &N, &ID) != 2) return 1;
    for (int i = 0; i < N; i++) for (int j = 0; j < N; j++) { int x; scanf("%d", &x); mul[i][j] = (uint8_t)x; }
    for (int i = 0; i < N; i++) { int x; scanf("%d", &x); inv_[i] = (uint8_t)x; }
    for (int i = 0; i < N; i++) { int x; scanf("%d", &x); cosof[i] = (uint8_t)x; }
    for (int i = 0; i < N; i++) scanf("%d", &acls[i]);
    scanf("%d", &nreps);
    for (int i = 0; i < nreps; i++) scanf("%d", &reps[i]);
    for (int g = 0; g < N; g++) norb[g] = 0;
    { int nr; scanf("%d", &nr);
      for (int q = 0; q < nr; q++) { int g, c; scanf("%d %d", &g, &c); norb[g] = c; for (int i = 0; i < c; i++) scanf("%d", &orbreps[g][i]); } }
    scanf("%d", &nv);
    for (int j = 0; j < nv; j++) for (int g = 0; g < N; g++) { int x; scanf("%d", &x); allowed[j][g] = (uint8_t)x; }
    int nseq;
    scanf("%d %d %lld", &nseq, &maxex, &maxsol);
    for (int sidx = 0; sidx < nseq; sidx++) {
        scanf("%d", &L);
        for (int i = 0; i < L; i++) scanf("%d", &lab[i]);
        for (int j = 0; j < nv; j++) mcount[j] = 0;
        for (int i = 0; i < L; i++) { int j = lab[i]; pos[j][mcount[j]++] = i; }
        /* order: ascending multiplicity */
        {
            int used[MAXV] = {0};
            for (int k2 = 0; k2 < nv; k2++) {
                int best = -1, bestm = 1 << 30, bestil = -1;
                for (int j = 0; j < nv; j++) if (!used[j]) {
                    /* interleaving score with already chosen vars: number of alternations */
                    int il = 0;
                    for (int q = 0; q < k2; q++) {
                        int o = order[q], last = -1, alt = 0;
                        for (int i = 0; i < L; i++) if (lab[i] == j || lab[i] == o) { if (last != -1 && last != lab[i]) alt++; last = lab[i]; }
                        il += alt;
                    }
                    if (mcount[j] < bestm || (mcount[j] == bestm && il > bestil)) { best = j; bestm = mcount[j]; bestil = il; }
                }
                order[k2] = best; used[best] = 1;
            }
        }
        int bad = 0;
        for (int j = 0; j < nv; j++) if (mcount[j] < 1) bad = 1;
        nsol = 0; nex = 0; stop_flag = 0;
        for (int c = 0; c < N; c++) clshist[c] = 0;
        printf("SEQ %d\n", sidx);
        if (!bad) level(0, 0);
        printf("RES %d %lld", sidx, nsol);
        for (int c = 0; c < N; c++) if (clshist[c]) printf(" %d:%lld", c, clshist[c]);
        printf("\n");
        fflush(stdout);
    }
    return 0;
}
