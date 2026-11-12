"""Shortest programs for AND_n obtainable from ALL rules of the S5 family explored by the search
(not only the asymptotically optimal policy): dynamic programming over n, explicit construction,
brute-force check on all inputs.  usage: PAPR_GROUP=S5 python s5_small_n.py state.pkl [N=16] [NV=14]"""
import sys, os, pickle, json
os.environ.setdefault('PAPR_GROUP', 'S5')
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'code'))
from tsearch import *
S, q, x = pickle.load(open(sys.argv[1], 'rb'))
N = int(sys.argv[2]) if len(sys.argv) > 2 else 16
NV = int(sys.argv[3]) if len(sys.argv) > 3 else 14
fam = S.fam
nt = len(fam)
INF = 10 ** 9
C = np.full((nt, N + 1), INF, dtype=np.int64)
C[:, 1] = 1
choice = {}
WK = np.array(fam.weakcls, dtype=bool)
for n in range(2, N + 1):
    for j in S.order:                                   # expanded types
        R = fam.rows[j]
        if not len(R):
            continue
        best = INF
        for a in range(1, n):
            v = (R[:, 2] + 1) * C[R[:, 0], a] + (R[:, 3] + 1) * C[R[:, 1], n - a]
            k = int(np.argmin(v))
            if v[k] < best:
                best, choice[(j, n)] = int(v[k]), ('split', tuple(int(t) for t in R[k]), a)
        C[j, n] = best
    for j in range(nt):                                  # weakening to an absolute type of a class present
        for c in range(NCLS):
            if WK[j, c] and fam.ABS[c] != j and C[fam.ABS[c], n] < C[j, n]:
                C[j, n] = C[fam.ABS[c], n]
                choice[(j, n)] = ('weak', c, None)
root = fam.ABS[ROOTCLS]
print(GROUP, "family:", nt, "types,", len(S.order), "expanded")
print("best root lengths n=1..%d:" % N, [int(C[root, n]) for n in range(1, N + 1)])
cache = {}


def build(j, n):
    if (j, n) in cache:
        return cache[(j, n)]
    K, T = fam.sets(j)
    if n == 1:
        P = [(0, int(np.flatnonzero(T)[0]), int(np.flatnonzero(K)[0]))]
    else:
        kind, data, a = choice[(j, n)]
        if kind == 'weak':
            P = apply_aff_prog(build(fam.ABS[data], n), weak_detail(fam, j, data))
        else:
            c0, c1, e0, e1, ti = data
            occ = rule_detail(fam, j, ti, c0, c1)
            sub = [build(c0, a), shift(build(c1, n - a), a)]
            P = []
            for sl, af in occ:
                P += apply_aff_prog(sub[sl], af)
    assert len(P) == C[j, n], (j, n, len(P), C[j, n])
    cache[(j, n)] = P
    return P


progs = {}
for n in range(1, NV + 1):
    P = build(root, n)
    nf, const = normal_form(P)
    assert const == ID
    f = np.full(1 << n, ID, dtype=np.int64)
    Sx = np.arange(1 << n)
    for v, z in nf:
        m = ((Sx >> v) & 1).astype(bool)
        f[m] = MUL[f[m], z]
    assert (f[:-1] == ID).all() and f[-1] != ID and G.ctype(int(f[-1])) == (5,), n
    odd = sum(int(PARITY[z]) for v, z in nf) if GROUP == 'S5' else 0
    progs[str(n)] = [[v, [int(t) for t in G.elems[z]]] for v, z in nf]
    print(f"  n={n:2d}: length {len(nf):4d}, odd permutations {odd:3d}: computes AND_n on all 2^{n} inputs (5-cycle output)", flush=True)
json.dump({"group": GROUP, "convention": "program = list of [variable, permutation p of {0..4}], p[j] = image of j; "
           "(p*q)(j) = p(q(j)); P(S) = product in program order of the permutations whose variable is in S; "
           "P(S) = identity unless S is everything", "programs": progs},
          open(os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'data', 'programs_s5.json' if GROUP == 'S5' else 'programs_a5_family.json'), 'w'))
