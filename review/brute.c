/* brute.c -- naive cross-check for solver_ref.c (shares no search code with it).
 * Counts ALL assignments z[0..L-1] of non-identity elements with P(S)=1 for proper S and
 * P(all) != 1, by plain depth-first search in POSITION order.  The only pruning: at the last
 * read of a variable, every subset S whose members have all been completely read must already
 * give the right value (this is a necessary condition, so nothing is lost).
 * With -naive no pruning at all is used (check at the leaves only).
 * With -forced, additionally the last read of a variable v is set directly to the unique element
 * that makes P({v}) = 1 (instead of trying all elements); requires K >= 2.
 * Usage: brute GROUP [-naive] < patterns
 */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#define MAXN 120
static int N, NPTS, E;
static unsigned char PERM[MAXN][5];
static unsigned char mul[MAXN][MAXN], inv_[MAXN];

static int parity(const unsigned char *p, int n) {
    int c = 0;
    for (int i = 0; i < n; i++) for (int j = i + 1; j < n; j++) if (p[i] > p[j]) c++;
    return c & 1;
}
static void gen(char kind, int n) {
    unsigned char p[5]; int idx[5];
    NPTS = n; N = 0;
    int total = 1; for (int i = 0; i < n; i++) total *= n;
    for (int code = total - 1; code >= 0; code--) {      /* a different element order than solver_ref */
        int c = code, ok = 1, used = 0;
        for (int i = 0; i < n; i++) { idx[i] = c % n; c /= n; }
        for (int i = 0; i < n; i++) { if (used & (1 << idx[i])) ok = 0; used |= 1 << idx[i]; p[i] = (unsigned char)idx[i]; }
        if (!ok) continue;
        if (kind == 'A' && parity(p, n)) continue;
        memcpy(PERM[N++], p, n);
    }
    for (int i = 0; i < N; i++) { int id = 1; for (int j = 0; j < n; j++) if (PERM[i][j] != j) id = 0; if (id) E = i; }
    for (int a = 0; a < N; a++) for (int b = 0; b < N; b++) {
        for (int j = 0; j < n; j++) p[j] = PERM[a][PERM[b][j]];
        int r = -1;
        for (int i = 0; i < N; i++) if (memcmp(PERM[i], p, n) == 0) r = i;
        mul[a][b] = (unsigned char)r;
    }
    for (int a = 0; a < N; a++) for (int b = 0; b < N; b++) if (mul[a][b] == E) inv_[a] = (unsigned char)b;
}

static int L, K, s[32], z[32], lastpos[4], naive, forced;
static long long cnt;
static int part[33][16];   /* part[i][mask] = product over positions < i with label in mask */

static void dfs(int i) {
    if (i == L) {
        for (int mask = 1; mask < (1 << K); mask++) {
            int full = (mask == (1 << K) - 1);
            if ((part[L][mask] == E) == full) return;
        }
        cnt++; return;
    }
    int gf = -1;
    if (forced && lastpos[s[i]] == i) gf = inv_[part[i][1 << s[i]]];  /* forced by the subset {s[i]} (K >= 2) */
    for (int g = 0; g < N; g++) {
        if (g == E) continue;
        if (gf >= 0 && g != gf) continue;
        z[i] = g;
        for (int mask = 0; mask < (1 << K); mask++)
            part[i + 1][mask] = (mask >> s[i] & 1) ? mul[part[i][mask]][g] : part[i][mask];
        int ok = 1;
        if (!naive) {
            /* subsets whose last read is position i are complete now */
            for (int mask = 1; mask < (1 << K) && ok; mask++) {
                if (!(mask >> s[i] & 1)) continue;
                int complete = 1;
                for (int v = 0; v < K; v++) if ((mask >> v & 1) && lastpos[v] > i) complete = 0;
                if (!complete) continue;
                int full = (mask == (1 << K) - 1);
                if ((part[i + 1][mask] == E) == full) ok = 0;
            }
        }
        if (ok) dfs(i + 1);
    }
}

int main(int argc, char **argv) {
    gen(argv[1][0], argv[1][1] - '0');
    naive = (argc > 2 && !strcmp(argv[2], "-naive"));
    forced = (argc > 2 && !strcmp(argv[2], "-forced"));
    char line[256];
    while (fgets(line, sizeof line, stdin)) {
        L = 0; K = 0;
        for (char *p = line; *p; p++) if (*p >= '0' && *p <= '9') { s[L] = *p - '0'; if (s[L] + 1 > K) K = s[L] + 1; L++; }
        if (!L) continue;
        for (int i = 0; i < L; i++) lastpos[s[i]] = i;
        for (int mask = 0; mask < 16; mask++) part[0][mask] = E;
        cnt = 0;
        dfs(0);
        printf("{\"seq\": \"");
        for (int i = 0; i < L; i++) printf("%d", s[i]);
        printf("\", \"group\": \"%s\", \"total\": %lld}\n", argv[1], cnt);
        fflush(stdout);
    }
    return 0;
}
