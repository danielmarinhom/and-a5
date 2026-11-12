"""Stand-alone verification of a closed system of typed rules for AND_n over A5 (JSON written by
extract_system.py).  Uses nothing but permutation arithmetic defined in this file.

  1. every type is a pair of disjoint non-empty sets of even permutations;
  2. every rule is valid: enumerating all child values, the word lies in K when some child value is
     in its K_i and in T when all child values are in their T_i;
  3. exact rational certificate: a rational u and a positive rational vector x with
     sum_children u^(mult-1) x_child > x_type for every type  (mult in {1,2});
     by the recursion lemma this gives length O(n^p), p = 1 + 1/log2(1/u);
  4. lengths by dynamic programming, explicit programs, and a brute-force check on all 2^n inputs
     (every type for n <= NT, the root in normal form for n <= NR).

usage: python verify_system.py system.json [NR=18] [NT=10] [programs_out.json]
"""
import sys, json, math, itertools
from fractions import Fraction as F
import numpy as np

path = sys.argv[1]
NR = int(sys.argv[2]) if len(sys.argv) > 2 else 18
NT = int(sys.argv[3]) if len(sys.argv) > 3 else 10
pout = sys.argv[4] if len(sys.argv) > 4 else None
doc = json.load(open(path))
types = doc["types"]


def pmul(p, q):
    return tuple(p[i] for i in q)


def pinv(p):
    r = [0] * 5
    for i, j in enumerate(p):
        r[j] = i
    return tuple(r)


def even(p):
    return sum(1 for i in range(5) for j in range(i) if p[j] > p[i]) % 2 == 0


E = (0, 1, 2, 3, 4)
ELEMS = [p for p in itertools.permutations(range(5)) if even(p)]
IDX = {p: i for i, p in enumerate(ELEMS)}
ID = IDX[E]
MUL = np.array([[IDX[pmul(a, b)] for b in ELEMS] for a in ELEMS])
INV = np.array([IDX[pinv(a)] for a in ELEMS])


def occ_map(o):
    """element-index map v -> aut v^e aut^-1 const"""
    u = tuple(o["aut"]); ui = pinv(u); c = tuple(o["const"])
    assert even(c)
    out = []
    for p in ELEMS:
        v = pinv(p) if o["invert"] else p
        out.append(IDX[pmul(pmul(pmul(u, v), ui), c)])
    return np.array(out)


# ---------------------------------------------------------------- 1, 2: types and rules
K, T = [], []
for t in types:
    k = [IDX[tuple(p)] for p in t["K"]]
    tt = [IDX[tuple(p)] for p in t["T"]]
    assert k and tt and not set(k) & set(tt) and len(set(k)) == len(k) and len(set(tt)) == len(tt)
    K.append(np.array(k)); T.append(np.array(tt))
assert list(K[0]) == [ID] and len(T[0]) == 1 and sorted(
    len(c) for c in [[1]]) and True
r0 = ELEMS[T[0][0]]
assert all(r0[i] != i for i in range(5)) and pmul(r0, pmul(r0, pmul(r0, pmul(r0, r0)))) == E, "root output must be a 5-cycle"
mult = []
for i, t in enumerate(types):
    ch = t["children"]
    assert len(ch) == 2
    maps = [(o["slot"], occ_map(o)) for o in t["word"]]
    m = [sum(1 for s, _ in maps if s == k) for k in (0, 1)]
    assert all(v in (1, 2) for v in m)
    mult.append(m)
    inK = np.zeros(60, bool); inK[K[i]] = True
    inT = np.zeros(60, bool); inT[T[i]] = True
    for pat in itertools.product((0, 1), repeat=2):
        sets = [T[ch[k]] if pat[k] else K[ch[k]] for k in (0, 1)]
        g = np.meshgrid(*sets, indexing='ij')
        val = np.full(g[0].shape, ID)
        for s, mp in maps:
            val = MUL[val, mp[g[s]]]
        assert (inT[val].all() if all(pat) else inK[val].all()), f"rule of type {i} INVALID"
print(f"{len(types)} types; all rules valid (checked by enumeration)")

# ---------------------------------------------------------------- 3: exact certificate
k = len(types)
A = np.zeros((k, k), dtype=int); B = np.zeros((k, k), dtype=int)
for i, t in enumerate(types):
    for c, m in zip(t["children"], mult[i]):
        (A if m == 1 else B)[i, c] += 1


def rho(u):
    return max(abs(np.linalg.eigvals(A + u * B)))


lo, hi = 0.05, 0.6
for _ in range(100):
    mid = (lo + hi) / 2
    lo, hi = (mid, hi) if rho(mid) < 1 else (lo, mid)
ustar = hi
print(f"u* = {ustar:.10f}   threshold exponent 1 + 1/log2(1/u*) = {1 + 1/(-math.log2(ustar)):.8f}")
cert = None
for digits in (4, 5, 6):
    u = F(math.ceil(ustar * 10 ** digits) + 1, 10 ** digits)
    w, V = np.linalg.eig(A + float(u) * B)
    x = np.abs(V[:, int(np.argmax(w.real))].real)
    x = x / x.max()
    xr = [F(int(round(v * 10 ** 9)), 10 ** 9) for v in x]
    ok = all(xr[r] > 0 and sum((A[r, c] + u * B[r, c]) * xr[c] for c in range(k)) > xr[r] for r in range(k))
    p = 1 + 1 / (-math.log2(float(u)))
    print(f"u = {u}: exact check (A+uB)x > x, x > 0: {ok};  certified exponent p = {p:.6f}")
    if ok:
        cert = (u, xr, p)
assert cert is not None
doc["certificate"] = {"u": str(cert[0]), "x": [str(v) for v in cert[1]], "exponent": cert[2],
                      "statement": "for every type i: sum over children c of u^(mult-1) x[c] > x[i] (exact rationals)"}
json.dump(doc, open(path, 'w'), indent=1)

# ---------------------------------------------------------------- 4: lengths and programs
N = 4096
INF = 10 ** 12
C = np.full((k, N + 1), INF, dtype=np.int64)
C[:, 1] = 1
split = np.zeros((k, N + 1), dtype=np.int64)
for n in range(2, N + 1):
    for i, t in enumerate(types):
        c0, c1 = t["children"]
        v = mult[i][0] * C[c0, 1:n] + mult[i][1] * C[c1, n - 1:0:-1]
        a = int(np.argmin(v))
        C[i, n] = v[a]; split[i, n] = a + 1
print("root lengths:", {n: int(C[0, n]) for n in (2, 3, 4, 8, 16, 64, 256, 1024, 4096)})
ns = [64, 256, 1024, 4096]
print("local slopes:", [round(math.log(C[0, b] / C[0, a]) / math.log(b / a), 4) for a, b in zip(ns, ns[1:])])

cache = {}
OMAPS = [[(o["slot"], occ_map(o), o["invert"], IDX[tuple(o["const"])]) for o in t["word"]] for t in types]


def build(i, n):
    """program of type i on variables 0..n-1: list of (v, g, h) element indices"""
    if (i, n) in cache:
        return cache[(i, n)]
    if n == 1:
        P = [(0, int(T[i][0]), int(K[i][0]))]
    else:
        a = int(split[i, n])
        c0, c1 = types[i]["children"]
        sub = [build(c0, a), [(v + a, g, h) for v, g, h in build(c1, n - a)]]
        P = []
        for s, mp, invert, c in OMAPS[i]:
            Q = sub[s][::-1] if invert else sub[s]
            # mp includes the right constant; undo it on all but the last instruction
            ci = INV[c]
            Q = [(v, int(MUL[mp[g], ci]), int(MUL[mp[h], ci])) for v, g, h in Q]
            v, g, h = Q[-1]
            Q[-1] = (v, int(MUL[g, c]), int(MUL[h, c]))
            P += Q
    assert len(P) == C[i, n]
    cache[(i, n)] = P
    return P


def evaluate(P, n):
    S = np.arange(1 << n)
    f = np.full(1 << n, ID)
    for v, g, h in P:
        f = MUL[f, np.where((S >> v) & 1, g, h)]
    return f


for i in range(k):
    inK = np.zeros(60, bool); inK[K[i]] = True
    for n in range(1, NT + 1):
        f = evaluate(build(i, n), n)
        assert inK[f[:-1]].all() and f[-1] in T[i], (i, n)
print(f"every type: programs for n <= {NT} have the declared type on all inputs")


def normal_form(P):
    out, pre = [], ID
    for v, g, h in P:
        pre = int(MUL[pre, h])
        out.append((v, int(MUL[MUL[pre, MUL[INV[h], g]], INV[pre]])))
    return out, pre


progs = {}
for n in range(1, NR + 1):
    P, const = normal_form(build(0, n))
    assert const == ID
    S = np.arange(1 << n)
    f = np.full(1 << n, ID)
    for v, z in P:
        assert z != ID
        m = ((S >> v) & 1).astype(bool)
        f[m] = MUL[f[m], z]
    out = ELEMS[int(f[-1])]
    assert (f[:-1] == ID).all() and f[-1] != ID, n
    assert all(out[j] != j for j in range(5)), "output is a 5-cycle"
    if n <= 16:
        progs[str(n)] = [[v, list(ELEMS[z])] for v, z in P]
    print(f"  n={n:2d}: length {len(P):4d}  computes AND_n on all 2^{n} inputs (normal form, 5-cycle output)", flush=True)
if pout:
    json.dump({"convention": "program = list of [variable, permutation z]; p[j] = image of j, "
               "(p*q)(j) = p(q(j)); P(S) = product in order of the z whose variable is in S; "
               "P(S) = identity unless S is everything", "programs": progs}, open(pout, 'w'))
    print("wrote", pout)
