/* solver_ref.c -- referee's independent exhaustive solver.
 *
 * Decides, for a label pattern s[0..L-1] over K variables (K<=4) and a group G
 * (A_n or S_n, n<=5), whether there are NON-IDENTITY elements z[0..L-1] with
 *      P(S) := prod_{i : s[i] in S} z[i]  (program order)  = 1  for every proper subset S,
 *      P(all) != 1.
 *
 * Method (variable by variable, exhaustive):
 *   Order the variables pi(0),...,pi(K-1) (default: increasing number of reads).
 *   Stage j assigns ALL reads of v = pi(j), given the reads of pi(0..j-1).  Every non-empty
 *   subset S of variables has a unique pi-latest variable v, and the condition on S is imposed at
 *   the stage of v.  Write the reads of v as g_1..g_m and, for S' a subset of the earlier
 *   variables, b_t(S') = product of the already assigned elements of S' lying cyclically between
 *   the t-th and (t+1)-th read of v.  After rotating to start at the first read of v
 *   (rotation conjugates the value, so "=1" and "!=1" are unaffected)
 *        P(S' + v) ~ g_1 b_1 g_2 b_2 ... g_m b_m = prod_{t=1..m} c_t b_t c_t^{-1},  c_t = g_1...g_t,
 *   and S' = {} gives c_m = 1.  So stage j enumerates (c_1..c_{m-1}), c_0=c_m=1, c_t != c_{t-1}
 *   (i.e. g_t != 1), with prod_t b_t(S')^{c_t} = 1 for every non-empty S' (and != 1 for the full
 *   set at the last stage).  This is done by meet in the middle on t (left c_1..c_h, right the
 *   rest), joining on the vector of partial products.  All matches are enumerated.
 *   Stage 0: all tuples g_1..g_m != 1 with product 1; with -sym only tuples that are
 *   lexicographically least under simultaneous conjugation by S_n (automorphisms preserve all
 *   conditions), each weighted by its orbit size in the reported total.
 *
 * Usage: solver_ref GROUP MODE [options] < patterns     (one pattern per line, digits 0..K-1)
 *   GROUP: A5 A4 S3 S4 S5(not supported: order 120 ok)   MODE: first | count
 *   options: -nosym   -order abcd (permutation of variables, e.g. -order 3120)
 * Output per pattern: one JSON line.
 */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <time.h>

#define MAXN 120
#define MAXL 32
#define MAXK 4
#define HMAX 3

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
    /* all permutations of n points in lexicographic order */
    static unsigned char all[120][5];
    int na = 0;
    unsigned char p[5];
    int idx[5];
    NPTS = n;
    /* simple enumeration through base-n counters */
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
    /* automorphisms: conjugation by every permutation of the n points */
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

typedef struct { uint64_t key; uint32_t cs; uint8_t full; uint8_t last; } LEnt;
static int cmpL(const void *a, const void *b) {
    uint64_t x = ((const LEnt *)a)->key, y = ((const LEnt *)b)->key;
    return x < y ? -1 : (x > y ? 1 : 0);
}

static int L, K;
static int s[MAXL], ord[MAXK], z[MAXL];
static int npos[MAXK], posn[MAXK][MAXL];
static double nsol;            /* weighted total (orbit sizes) */
static long long nsol_raw;     /* number of solutions actually visited */
static int stop_first, found, use_sym;
static long long stage_states[MAXK + 1];
static LEnt *lbuf[MAXK];
static int wit[MAXL];
static double cur_weight;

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

static void finish_assign(int j, const int *c) {
    int v = ord[j], m = npos[v];
    for (int t = 1; t <= m; t++) z[posn[v][t - 1]] = mul[inv_[c[t - 1]]][c[t]];
    stage_states[j]++;
    if (j == K - 1) {
        verify_full();
        nsol += cur_weight; nsol_raw++;
        if (!found) { found = 1; memcpy(wit, z, sizeof(int) * L); }
    } else stage(j + 1);
    for (int t = 1; t <= m; t++) z[posn[v][t - 1]] = -1;
}

static void stage(int j) {
    int v = ord[j], m = npos[v];
    if (stop_first && found) return;
    if (m < 2) return; /* a single read is forced to be the identity */
    int nm = 1 << j;
    int final = (j == K - 1);
    unsigned char b[MAXL][8];
    int bit[MAXK];
    for (int i = 0; i < K; i++) bit[i] = -1;
    for (int i = 0; i < j; i++) bit[ord[i]] = i;
    for (int t = 0; t < m; t++) {
        for (int mk = 0; mk < nm; mk++) b[t][mk] = (unsigned char)E;
        int p = posn[v][t], q = posn[v][(t + 1) % m];
        int i = (p + 1) % L;
        while (i != q) {
            int w = s[i];
            if (bit[w] >= 0) {
                for (int mk = 0; mk < nm; mk++) if (mk >> bit[w] & 1) b[t][mk] = mul[b[t][mk]][z[i]];
            }
            i = (i + 1) % L;
        }
    }
    int h = m / 2; if (h > HMAX) h = HMAX;      /* left: c_1..c_h ; right: c_{h+1}..c_{m-1} */
    int nr = m - 1 - h;
    LEnt *buf = lbuf[j];
    long nl = 0;
    /* enumerate left */
    {
        int c[HMAX + 1]; unsigned char pr[HMAX + 1][8];
        c[0] = E; for (int mk = 0; mk < nm; mk++) pr[0][mk] = (unsigned char)E;
        int t = 1; c[1] = -1;
        while (t >= 1) {
            c[t]++;
            if (c[t] >= N) { t--; continue; }
            if (c[t] == c[t - 1]) continue;
            for (int mk = 1; mk < nm; mk++) pr[t][mk] = mul[pr[t - 1][mk]][cj[c[t]][b[t - 1][mk]]];
            if (t < h) { t++; c[t] = -1; continue; }
            uint64_t key = 0; uint8_t full = 0;
            for (int mk = 1; mk < nm; mk++) {
                if (final && mk == nm - 1) full = pr[t][mk];
                else key = key * 128 + pr[t][mk];
            }
            uint32_t cs = 0; for (int q = 1; q <= h; q++) cs = cs * 128 + (uint32_t)c[q];
            buf[nl].key = key; buf[nl].cs = cs; buf[nl].full = full; buf[nl].last = (uint8_t)c[h]; nl++;
        }
    }
    qsort(buf, nl, sizeof(LEnt), cmpL);
    /* enumerate right: c_{h+1}..c_{m-1}, c_m = E */
    {
        int c[MAXL + 2];
        int tot = 1; for (int q = 0; q < nr; q++) tot *= N;   /* nr <= 4 in practice */
        if (nr > 4) { fprintf(stderr, "variable with too many reads\n"); exit(4); }
        for (int code = 0; code < tot; code++) {
            if (stop_first && found) return;
            int cc = code, ok = 1;
            for (int q = nr - 1; q >= 0; q--) { c[h + 1 + q] = cc % N; cc /= N; }
            c[m] = E;
            for (int q = h + 2; q <= m; q++) if (c[q] == c[q - 1]) { ok = 0; break; }
            if (!ok) continue;
            uint64_t key = 0; uint8_t full = 0;
            for (int mk = 1; mk < nm; mk++) {
                int r = E;
                for (int t = h + 1; t <= m; t++) r = mul[r][cj[c[t]][b[t - 1][mk]]];
                r = inv_[r];
                if (final && mk == nm - 1) full = (uint8_t)r; else key = key * 128 + (uint64_t)r;
            }
            /* binary search lower bound */
            long lo = 0, hi = nl;
            while (lo < hi) { long mid = (lo + hi) / 2; if (buf[mid].key < key) lo = mid + 1; else hi = mid; }
            for (long e = lo; e < nl && buf[e].key == key; e++) {
                if (buf[e].last == c[h + 1]) continue;          /* g_{h+1} would be the identity */
                if (final && buf[e].full == full) continue;      /* full set must give != 1 */
                uint32_t cs = buf[e].cs;
                for (int q = h; q >= 1; q--) { c[q] = cs % 128; cs /= 128; }
                c[0] = E;
                finish_assign(j, c);
                if (stop_first && found) return;
            }
        }
    }
}

static void stage0(void) {
    int v = ord[0], m = npos[v];
    if (m < 2) return;
    int g[MAXL + 1], pr[MAXL + 1];
    pr[0] = E;
    int t = 1; g[1] = -1;
    while (t >= 1) {
        if (stop_first && found) return;
        g[t]++;
        if (g[t] >= N) { t--; continue; }
        if (g[t] == E) continue;
        pr[t] = mul[pr[t - 1]][g[t]];
        if (t < m - 1) { t++; g[t] = -1; continue; }
        /* t == m-1 : last forced */
        g[m] = inv_[pr[m - 1]];
        if (g[m] == E) continue;
        double weight = 1.0;
        if (use_sym) {
            int canon = 1, stab = 0;
            for (int a = 0; a < nAut && canon; a++) {
                int cmp = 0;
                for (int q = 1; q <= m; q++) {
                    int im = AUT[a][g[q]];
                    if (im < g[q]) { cmp = -1; break; }
                    if (im > g[q]) { cmp = 1; break; }
                }
                if (cmp < 0) canon = 0;
                if (cmp == 0) stab++;
            }
            if (!canon) continue;
            weight = (double)nAut / stab;
        }
        cur_weight = weight;
        int c[MAXL + 1]; c[0] = E;
        for (int q = 1; q <= m; q++) c[q] = mul[c[q - 1]][g[q]];
        /* c[m] must be E */
        if (c[m] != E) { fprintf(stderr, "INTERNAL ERROR stage0\n"); exit(3); }
        finish_assign(0, c);
    }
}

int main(int argc, char **argv) {
    if (argc < 3) { fprintf(stderr, "usage: solver_ref GROUP first|count [-nosym] [-order xyz]\n"); return 1; }
    gen_group(argv[1][0], argv[1][1] - '0');
    stop_first = (strcmp(argv[2], "first") == 0);
    use_sym = 1;
    const char *ordstr = NULL;
    for (int i = 3; i < argc; i++) {
        if (!strcmp(argv[i], "-nosym")) use_sym = 0;
        else if (!strcmp(argv[i], "-order") && i + 1 < argc) ordstr = argv[++i];
    }
    for (int j = 0; j < MAXK; j++) lbuf[j] = (LEnt *)malloc(sizeof(LEnt) * (size_t)N * N * N + 16);
    char line[256];
    while (fgets(line, sizeof line, stdin)) {
        L = 0; K = 0;
        for (char *p = line; *p; p++) if (*p >= '0' && *p <= '9') { s[L] = *p - '0'; if (s[L] + 1 > K) K = s[L] + 1; L++; }
        if (L == 0) continue;
        if (K > MAXK || K < 2) { fprintf(stderr, "bad K\n"); return 1; }
        for (int v = 0; v < K; v++) npos[v] = 0;
        for (int i = 0; i < L; i++) { posn[s[i]][npos[s[i]]++] = i; z[i] = -1; }
        if (ordstr) { for (int j = 0; j < K; j++) ord[j] = ordstr[j] - '0'; }
        else {
            /* increasing number of reads (stable) */
            int used[MAXK] = {0};
            for (int j = 0; j < K; j++) {
                int best = -1;
                for (int v = 0; v < K; v++) if (!used[v] && (best < 0 || npos[v] < npos[best])) best = v;
                ord[j] = best; used[best] = 1;
            }
        }
        nsol = 0; nsol_raw = 0; found = 0;
        for (int j = 0; j <= MAXK; j++) stage_states[j] = 0;
        clock_t t0 = clock();
        stage0();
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
