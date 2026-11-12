/* solver_ref.c -- referee's independent exhaustive solver.
 *
 * Decides, for a label pattern s[0..L-1] over K variables (2<=K<=4) and a group G
 * (A_n or S_n, n<=5), whether there are NON-IDENTITY elements z[0..L-1] with
 *      P(S) := prod_{i : s[i] in S} z[i]  (program order)  = 1  for every proper subset S,
 *      P(all) != 1.
 *
 * Method (variable by variable, exhaustive):
 *   Order the variables pi(0),...,pi(K-1).  Stage j assigns ALL reads of v = pi(j), given the
 *   reads of pi(0..j-1).  Every non-empty subset S of variables has a unique pi-latest variable v,
 *   and the condition on S is imposed at the stage of v.  Write the reads of v as g_1..g_m and,
 *   for S' a subset of the earlier variables, b_t(S') = product of the already assigned elements
 *   of S' lying cyclically between the t-th and (t+1)-th read of v.  After rotating to start at
 *   the first read of v (rotation conjugates the value, so "=1" and "!=1" are unaffected)
 *        P(S' + v) ~ g_1 b_1 g_2 b_2 ... g_m b_m = prod_{t=1..m} c_t b_t c_t^{-1},  c_t = g_1...g_t,
 *   and S' = {} gives c_m = 1.  So stage j enumerates (c_1..c_{m-1}), c_0=c_m=1, c_t != c_{t-1}
 *   (i.e. g_t != 1), with prod_t b_t(S')^{c_t} = 1 for every non-empty S' (and != 1 for the full
 *   set at the last stage).  Meet in the middle on t: the right part c_{h+1}..c_{m-1} is put in a
 *   hash table keyed by the vector of inverse partial products, the left part c_1..c_h is
 *   enumerated depth first and looked up; ALL matches are enumerated.  A subset S' whose blocks
 *   b_t(S') are trivial on one side is checked on the other side alone (no loss).
 *   Symmetry (unless -nosym): conjugation by S_n acts on solutions.  Stage 0 keeps only tuples
 *   that are lexicographically least under S_n; stage j (0<j<K-1) keeps only tuples that are
 *   least under the stabilizer of the earlier stages.  Totals are weighted by orbit sizes, so
 *   "total" is the number of ALL solutions (used for cross-checks against brute.c).
 *   The variable order only affects speed: -order auto chooses it by cheap dry runs.
 *
 * Usage: solver_ref GROUP MODE [options] < patterns     (one pattern per line, digits 0..K-1)
 *   GROUP: A5 A4 S3 S4 ...   MODE: first | count
 *   options: -nosym   -order abcd (e.g. -order 3120) | -order auto (default) | -order reads
 */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <time.h>

#define MAXN 120
#define MAXL 32
#define MAXK 4
#define HBITS 19

static int N, NPTS, E;
static unsigned char PERM[MAXN][5];
static unsigned char mul[MAXN][MAXN], inv_[MAXN], cj[MAXN][MAXN];
static int nAut;
static unsigned char AUT[120][MAXN];

static int parity(const unsigned char *p, int n) {
    int c = 0;
    for (int i = 0; i < n; i++) for (int j = i + 1; j < n; j++) if (p[i] > p[j]) c++;
    return c & 1;
}
static int find_perm(const unsigned char *p) {
    for (int i = 0; i < N; i++) if (memcmp(PERM[i], p, NPTS) == 0) return i;
    return -1;
}
static void gen_group(char kind, int n) {
    static unsigned char all[120][5];
    int na = 0;
    unsigned char p[5];
    int idx[5];
    NPTS = n;
    int total = 1; for (int i = 0; i < n; i++) total *= n;
    for (int code = 0; code < total; code++) {
        int c = code, ok = 1, used = 0;
        for (int i = n - 1; i >= 0; i--) { idx[i] = c % n; c /= n; }
        for (int i = 0; i < n; i++) { if (used & (1 << idx[i])) ok = 0; used |= 1 << idx[i]; p[i] = (unsigned char)idx[i]; }
        if (!ok) continue;
        memcpy(all[na++], p, n);
    }
    N = 0;
    for (int i = 0; i < na; i++) {
        if (kind == 'A' && parity(all[i], n)) continue;
        memcpy(PERM[N++], all[i], n);
    }
    E = -1;
    for (int i = 0; i < N; i++) { int id = 1; for (int j = 0; j < n; j++) if (PERM[i][j] != j) id = 0; if (id) E = i; }
    for (int a = 0; a < N; a++) for (int b = 0; b < N; b++) {
        for (int j = 0; j < n; j++) p[j] = PERM[a][PERM[b][j]];   /* (a*b)(j) = a(b(j)) */
        int r = find_perm(p);
        if (r < 0) { fprintf(stderr, "not closed\n"); exit(2); }
        mul[a][b] = (unsigned char)r;
    }
    for (int a = 0; a < N; a++) for (int b = 0; b < N; b++) if (mul[a][b] == E) inv_[a] = (unsigned char)b;
    for (int c = 0; c < N; c++) for (int b = 0; b < N; b++) cj[c][b] = mul[mul[c][b]][inv_[c]];
    nAut = 0;
    for (int i = 0; i < na; i++) {
        unsigned char gi[5];
        for (int j = 0; j < n; j++) gi[all[i][j]] = (unsigned char)j;
        for (int x = 0; x < N; x++) {
            for (int j = 0; j < n; j++) p[j] = all[i][PERM[x][gi[j]]];
            int r = find_perm(p);
            if (r < 0) { fprintf(stderr, "aut not closed\n"); exit(2); }
            AUT[nAut][x] = (unsigned char)r;
        }
        nAut++;
    }
}

typedef struct { uint64_t key; uint32_t cs; int32_t next; uint8_t full; uint8_t first; } REnt;
/* right entries with the same key form a group; fullval/multi summarise their 'full' components so
   that at the last stage a left candidate whose full-set product equals the only value present
   can be rejected without walking the chain (every entry of the group would be rejected). */
typedef struct { uint64_t key; int32_t head; int32_t nextg; uint8_t fullval; uint8_t multi; } RGrp;

static int L, K;
static int s[MAXL], ord[MAXK], z[MAXL];
static int npos[MAXK], posn[MAXK][MAXL];
static double nsol;
static long long nsol_raw;
static int stop_first, found, use_sym, maxdepth;
static long long stage_states[MAXK + 1];
static REnt *rbuf[MAXK];
static RGrp *gbuf[MAXK];
static int aborted; static long long dry_limit;
static int32_t *htab[MAXK];
static uint32_t *hstamp[MAXK];
static uint32_t stampctr[MAXK];
static int wit[MAXL];
static int nstab[MAXK];
static unsigned char stab[MAXK][120];

static void verify_full(void) {
    for (int mask = 0; mask < (1 << K); mask++) {
        int p = E;
        for (int i = 0; i < L; i++) if (mask >> s[i] & 1) p = mul[p][z[i]];
        int full = (mask == (1 << K) - 1);
        if ((p == E) == full) { fprintf(stderr, "INTERNAL ERROR: solution fails direct verification\n"); exit(3); }
    }
    for (int i = 0; i < L; i++) if (z[i] == E || z[i] < 0) { fprintf(stderr, "INTERNAL ERROR: identity element\n"); exit(3); }
}

static void stage(int j);

/* c[0..m] are the prefix products of the reads of ord[j], the reads being numbered cyclically
   starting from read number rot (in position order); c[0]=c[m]=E.  g[1..m] below is the tuple of
   elements in POSITION order (independent of rot), used for the symmetry test. */
static void finish_assign(int j, const int *c, int rot) {
    int v = ord[j], m = npos[v];
    int g[MAXL];
    for (int t = 1; t <= m; t++) g[(rot + t - 1) % m + 1] = mul[inv_[c[t - 1]]][c[t]];
    if (j < K - 1) {
        /* symmetry: keep only tuples least under the stabilizer of the earlier stages */
        if (use_sym) {
            int ns = (j == 0) ? nAut : nstab[j - 1];
            int cnt = 0;
            for (int a = 0; a < ns; a++) {
                const unsigned char *A = AUT[(j == 0) ? a : stab[j - 1][a]];
                int cmp = 0;
                for (int q = 1; q <= m; q++) {
                    int im = A[g[q]];
                    if (im < g[q]) { cmp = -1; break; }
                    if (im > g[q]) { cmp = 1; break; }
                }
                if (cmp < 0) return;
                if (cmp == 0) stab[j][cnt++] = (unsigned char)((j == 0) ? a : stab[j - 1][a]);
            }
            nstab[j] = cnt;
        }
    }
    for (int t = 1; t <= m; t++) z[posn[v][t - 1]] = g[t];
    stage_states[j]++;
    if (j == maxdepth) {
        /* dry run: count only */
        if (stage_states[j] > dry_limit) aborted = 1;
    } else if (j == K - 1) {
        verify_full();
        double w = 1.0;
        if (use_sym) w = (K >= 2) ? (double)nAut / nstab[K - 2] : 1.0;
        nsol += w; nsol_raw++;
        if (!found) { found = 1; memcpy(wit, z, sizeof(int) * L); }
    } else stage(j + 1);
    for (int t = 1; t <= m; t++) z[posn[v][t - 1]] = -1;
}

static void stage(int j) {
    int v = ord[j], m = npos[v];
    if ((stop_first && found) || aborted) return;
    if (m < 2) return; /* a single read is forced to be the identity */
    int nm = 1 << j;
    int final = (j == K - 1);
    unsigned char b[MAXL + 1][8];      /* b[t][mask], t = 1..m */
    unsigned char B0[MAXL + 1][8];     /* blocks in position order: B0[i] lies between reads i and i+1 (cyclic) */
    int bit[MAXK];
    for (int i = 0; i < K; i++) bit[i] = -1;
    for (int i = 0; i < j; i++) bit[ord[i]] = i;
    for (int t = 0; t < m; t++) {
        for (int mk = 0; mk < nm; mk++) B0[t][mk] = (unsigned char)E;
        int p = posn[v][t], q = posn[v][(t + 1) % m];
        int i = (p + 1) % L;
        while (i != q) {
            int w = s[i];
            if (bit[w] >= 0) {
                for (int mk = 0; mk < nm; mk++) if (mk >> bit[w] & 1) B0[t][mk] = mul[B0[t][mk]][z[i]];
            }
            i = (i + 1) % L;
        }
    }
    int nr = (m - 1) / 2; if (nr > 3) nr = 3;
    int h = m - 1 - nr;                 /* left: c_1..c_h ; right: c_{h+1}..c_{m-1}, c_m = E */
    /* choose the cyclic starting read (rotation): any choice is valid, it only affects how early
       the left enumeration can be pruned.  Estimate: sum over depths of N^(t - #conditions complete by depth t). */
    int rot = 0;
    {
        double bestcost = -1;
        for (int r = 0; r < m; r++) {
            int done[MAXL + 2];
            for (int t = 0; t <= m; t++) done[t] = 0;
            for (int mk = 1; mk < nm; mk++) {
                int last = 0;
                for (int t = 1; t <= m; t++) if (B0[(r + t - 1) % m][mk] != E) last = t;
                if (last >= 1 && last <= h) done[last]++;
            }
            double cost = 0, nodes = 1;
            for (int t = 1; t <= h; t++) {
                nodes *= N; cost += nodes;
                for (int q = 0; q < done[t]; q++) nodes /= N;
                if (nodes < 1) nodes = 1;
            }
            if (bestcost < 0 || cost < bestcost) { bestcost = cost; rot = r; }
        }
    }
    for (int t = 1; t <= m; t++) for (int mk = 0; mk < nm; mk++) b[t][mk] = B0[(rot + t - 1) % m][mk];
    /* classify the masks */
    int kind[8];                        /* 0 ignore, 1 left only, 2 right only, 3 joint */
    int lastnt[8], firstnt[8];
    for (int mk = 1; mk < nm; mk++) {
        lastnt[mk] = 0; firstnt[mk] = m + 1;
        for (int t = 1; t <= m; t++) if (b[t][mk] != E) { lastnt[mk] = t; if (firstnt[mk] > m) firstnt[mk] = t; }
        if (lastnt[mk] == 0) { kind[mk] = 0; if (final && mk == nm - 1) return; }  /* value is 1 whatever c */
        else if (lastnt[mk] <= h) kind[mk] = 1;
        else if (firstnt[mk] > h) kind[mk] = 2;
        else kind[mk] = 3;
    }
    int fullmk = final ? nm - 1 : -1;
    /* ---- right table ---- */
    REnt *buf = rbuf[j];
    RGrp *grp = gbuf[j];
    long ngrp = 0;
    int32_t *ht = htab[j];
    uint32_t *hs = hstamp[j];
    int hbits = nr <= 1 ? 8 : (nr == 2 ? 14 : HBITS);
    uint32_t stamp = ++stampctr[j];
    if (stamp == 0) { memset(hs, 0, sizeof(uint32_t) << HBITS); stamp = ++stampctr[j]; }
    long nrent = 0;
    {
        int c[MAXL + 2];
        int tot = 1; for (int q = 0; q < nr; q++) tot *= N;
        for (int code = 0; code < tot; code++) {
            int cc = code, ok = 1;
            for (int q = nr - 1; q >= 0; q--) { c[h + 1 + q] = cc % N; cc /= N; }
            c[m] = E;
            for (int q = h + 2; q <= m; q++) if (c[q] == c[q - 1]) { ok = 0; break; }
            if (!ok) continue;
            uint64_t key = 0; uint8_t full = 0;
            for (int mk = 1; mk < nm && ok; mk++) {
                if (kind[mk] < 2) continue;
                int r = E;
                for (int t = h + 1; t <= m; t++) r = mul[r][cj[c[t]][b[t][mk]]];
                if (kind[mk] == 2) {
                    if (mk == fullmk) { if (r == E) ok = 0; }
                    else if (r != E) ok = 0;
                } else {
                    r = inv_[r];
                    if (mk == fullmk) full = (uint8_t)r; else key = key * 128 + (uint64_t)r;
                }
            }
            if (!ok) continue;
            uint32_t cs = 0; for (int q = h + 1; q <= m - 1; q++) cs = cs * 128 + (uint32_t)c[q];
            uint32_t hidx = (uint32_t)((key * 0x9E3779B97F4A7C15ULL) >> (64 - hbits));
            buf[nrent].key = key; buf[nrent].cs = cs; buf[nrent].full = full; buf[nrent].first = (uint8_t)c[h + 1];
            if (hs[hidx] != stamp) { hs[hidx] = stamp; ht[hidx] = -1; }
            int32_t g = ht[hidx];
            while (g >= 0 && grp[g].key != key) g = grp[g].nextg;
            if (g < 0) {
                g = (int32_t)ngrp++;
                grp[g].key = key; grp[g].head = -1; grp[g].nextg = ht[hidx]; grp[g].fullval = full; grp[g].multi = 0;
                ht[hidx] = g;
            }
            if (grp[g].fullval != full) grp[g].multi = 1;
            buf[nrent].next = grp[g].head; grp[g].head = (int32_t)nrent;
            nrent++;
        }
    }
    if (nrent == 0) return;
    /* ---- left enumeration ---- */
    {
        int c[MAXL + 2]; unsigned char pr[MAXL + 1][8];
        c[0] = E; for (int mk = 0; mk < nm; mk++) pr[0][mk] = (unsigned char)E;
        int t = 1; c[1] = -1;
        while (t >= 1) {
            if ((stop_first && found) || aborted) return;
            c[t]++;
            if (c[t] >= N) { t--; continue; }
            if (c[t] == c[t - 1]) continue;
            int ok = 1;
            for (int mk = 1; mk < nm; mk++) {
                if (kind[mk] == 0 || kind[mk] == 2) continue;
                int r = mul[pr[t - 1][mk]][cj[c[t]][b[t][mk]]];
                pr[t][mk] = (unsigned char)r;
                if (kind[mk] == 1 && lastnt[mk] == t) {
                    if (mk == fullmk) { if (r == E) { ok = 0; break; } }
                    else if (r != E) { ok = 0; break; }
                }
            }
            if (!ok) continue;
            if (t < h) { t++; c[t] = -1; continue; }
            uint64_t key = 0; int lfull = 0;
            for (int mk = 1; mk < nm; mk++) {
                if (kind[mk] != 3) continue;
                if (mk == fullmk) lfull = pr[t][mk]; else key = key * 128 + pr[t][mk];
            }
            uint32_t hidx = (uint32_t)((key * 0x9E3779B97F4A7C15ULL) >> (64 - hbits));
            if (hs[hidx] != stamp) continue;
            int32_t g = ht[hidx];
            while (g >= 0 && grp[g].key != key) g = grp[g].nextg;
            if (g < 0) continue;
            if (fullmk >= 0 && kind[fullmk] == 3 && !grp[g].multi && grp[g].fullval == lfull) continue;  /* all entries would fail the != 1 test */
            for (int32_t e = grp[g].head; e >= 0; e = buf[e].next) {
                if (buf[e].first == c[h]) continue;                      /* g_{h+1} would be the identity */
                if (fullmk >= 0 && kind[fullmk] == 3 && buf[e].full == lfull) continue;   /* full set must give != 1 */
                int cfull[MAXL + 2];
                for (int q = 0; q <= h; q++) cfull[q] = c[q];
                uint32_t cs = buf[e].cs;
                for (int q = m - 1; q >= h + 1; q--) { cfull[q] = cs % 128; cs /= 128; }
                cfull[m] = E;
                finish_assign(j, cfull, rot);
                if ((stop_first && found) || aborted) return;
            }
        }
    }
}

static void stage0(void) {
    int v = ord[0], m = npos[v];
    if (m < 2) return;
    int g[MAXL + 1], pr[MAXL + 1], c[MAXL + 1];
    pr[0] = E;
    int t = 1; g[1] = -1;
    while (t >= 1) {
        if ((stop_first && found) || aborted) return;
        g[t]++;
        if (g[t] >= N) { t--; continue; }
        if (g[t] == E) continue;
        pr[t] = mul[pr[t - 1]][g[t]];
        if (t < m - 1) { t++; g[t] = -1; continue; }
        if (pr[m - 1] == E) continue;           /* last read would be the identity */
        c[0] = E;
        for (int q = 1; q <= m - 1; q++) c[q] = pr[q];
        c[m] = E;
        finish_assign(0, c, 0);
    }
}

static double run(int depth) {
    for (int i = 0; i < L; i++) z[i] = -1;
    nsol = 0; nsol_raw = 0; found = 0; maxdepth = depth; aborted = 0;
    for (int j = 0; j <= MAXK; j++) stage_states[j] = 0;
    stage0();
    return nsol;
}

static double stage_cost(int m) {
    int nr = (m - 1) / 2; if (nr > 3) nr = 3;
    int h = m - 1 - nr;
    double a = 1, b2 = 1;
    for (int i = 0; i < h; i++) a *= N;
    for (int i = 0; i < nr; i++) b2 *= N;
    return a + b2;
}

static void choose_order(void) {
    /* cheap dry runs of stages 0-1 for every admissible (first, second); estimate the rest */
    int best[MAXK]; double bestc = -1;
    int minr = npos[0];
    for (int v = 1; v < K; v++) if (npos[v] < minr) minr = npos[v];
    int save_first = stop_first; stop_first = 0;
    for (int a = 0; a < K; a++) {
        if (npos[a] > minr + 1 || npos[a] > 4) { if (npos[a] != minr) continue; }
        for (int b = 0; b < K; b++) {
            if (b == a) continue;
            ord[0] = a; ord[1] = b;
            int rest[MAXK], nrest = 0;
            for (int v = 0; v < K; v++) if (v != a && v != b) rest[nrest++] = v;
            for (int q = 0; q < nrest; q++) ord[2 + q] = rest[q];
            double s1, s0;
            dry_limit = 3000000;
            if (K == 2) { s1 = 0; run(0); s0 = (double)stage_states[0]; }
            else { run(1); s0 = (double)stage_states[0]; s1 = (double)stage_states[1]; }
            if (aborted) continue;       /* too many states: not a good order (speed heuristic only) */
            /* candidates for the remaining order */
            int nperm = (nrest == 2) ? 2 : 1;
            for (int pm = 0; pm < nperm; pm++) {
                int o[MAXK]; o[0] = a; o[1] = b;
                if (nrest == 1) o[2] = rest[0];
                if (nrest == 2) { o[2] = rest[pm]; o[3] = rest[1 - pm]; }
                double cost = s0 * stage_cost(npos[b]);
                if (K >= 3) cost += s1 * stage_cost(npos[o[2]]);
                if (K == 4) {
                    /* count the stage-2 states of this order by a dry run (abandoned as soon as the
                       order cannot beat the best one found so far) */
                    if (bestc >= 0 && cost >= bestc) continue;
                    double fc = stage_cost(npos[o[3]]);
                    double lim = (bestc >= 0) ? (bestc - cost) / fc : 2.0e7;
                    if (lim > 2.0e7) lim = 2.0e7;
                    dry_limit = (long long)lim + 1;
                    memcpy(ord, o, sizeof(int) * K);
                    run(2);
                    if (aborted) continue;
                    cost += (double)stage_states[2] * fc;
                }
                if (bestc < 0 || cost < bestc) { bestc = cost; memcpy(best, o, sizeof(int) * K); }
            }
        }
    }
    stop_first = save_first; aborted = 0;
    if (bestc < 0) {             /* fall back to increasing number of reads */
        int used[MAXK] = {0};
        for (int j = 0; j < K; j++) {
            int bst = -1;
            for (int v = 0; v < K; v++) if (!used[v] && (bst < 0 || npos[v] < npos[bst])) bst = v;
            best[j] = bst; used[bst] = 1;
        }
    }
    memcpy(ord, best, sizeof(int) * K);
}

int main(int argc, char **argv) {
    if (argc < 3) { fprintf(stderr, "usage: solver_ref GROUP first|count [-nosym] [-order xyz|auto|reads]\n"); return 1; }
    gen_group(argv[1][0], argv[1][1] - '0');
    int want_first = (strcmp(argv[2], "first") == 0);
    use_sym = 1;
    const char *ordstr = "auto";
    for (int i = 3; i < argc; i++) {
        if (!strcmp(argv[i], "-nosym")) use_sym = 0;
        else if (!strcmp(argv[i], "-order") && i + 1 < argc) ordstr = argv[++i];
    }
    for (int j = 0; j < MAXK; j++) {
        rbuf[j] = (REnt *)malloc(sizeof(REnt) * ((size_t)N * N * N + 16));
        gbuf[j] = (RGrp *)malloc(sizeof(RGrp) * ((size_t)N * N * N + 16));
        htab[j] = (int32_t *)malloc(sizeof(int32_t) << HBITS);
        hstamp[j] = (uint32_t *)calloc((size_t)1 << HBITS, sizeof(uint32_t));
        stampctr[j] = 0;
    }
    char line[256];
    while (fgets(line, sizeof line, stdin)) {
        L = 0; K = 0;
        for (char *p = line; *p; p++) if (*p >= '0' && *p <= '9') { s[L] = *p - '0'; if (s[L] + 1 > K) K = s[L] + 1; L++; }
        if (L == 0) continue;
        if (K > MAXK || K < 2) { fprintf(stderr, "bad K\n"); return 1; }
        for (int v = 0; v < K; v++) npos[v] = 0;
        for (int i = 0; i < L; i++) { posn[s[i]][npos[s[i]]++] = i; z[i] = -1; }
        clock_t t0 = clock();
        stop_first = want_first;
        if (!strcmp(ordstr, "auto")) choose_order();
        else if (!strcmp(ordstr, "reads")) {
            int used[MAXK] = {0};
            for (int j = 0; j < K; j++) {
                int bst = -1;
                for (int v = 0; v < K; v++) if (!used[v] && (bst < 0 || npos[v] < npos[bst])) bst = v;
                ord[j] = bst; used[bst] = 1;
            }
        } else { for (int j = 0; j < K; j++) ord[j] = ordstr[j] - '0'; }
        run(-1);
        double el = (double)(clock() - t0) / CLOCKS_PER_SEC;
        printf("{\"seq\": \"");
        for (int i = 0; i < L; i++) printf("%d", s[i]);
        printf("\", \"group\": \"%s\", \"realizable\": %d, ", argv[1], found);
        if (!stop_first) printf("\"total\": %.0f, \"visited\": %lld, ", nsol, nsol_raw);
        printf("\"order\": \"");
        for (int j = 0; j < K; j++) printf("%d", ord[j]);
        printf("\", \"states\": [");
        for (int j = 0; j < K; j++) printf("%s%lld", j ? ", " : "", stage_states[j]);
        printf("], \"time\": %.3f", el);
        if (found) {
            printf(", \"witness\": [");
            for (int i = 0; i < L; i++) {
                printf("%s[", i ? ", " : "");
                for (int q = 0; q < NPTS; q++) printf("%s%d", q ? "," : "", PERM[wit[i]][q]);
                printf("]");
            }
            printf("]");
        }
        printf("}\n");
        fflush(stdout);
    }
    return 0;
}
