"""Stand-alone verification of a closed system of typed rules for balanced formulas over
{AND, OR, NOT} by programs over A5 (JSON written by fextract.py).  Only permutation arithmetic
defined in this file is used.

  1. types are pairs of disjoint non-empty sets of even permutations;
  2. each type has an AND-rule and an OR-rule, checked by enumerating all child values:
     AND: word in T iff both child values are in their T_i, else in K;
     OR : word in K iff both child values are in their K_i, else in T;
  3. exact rational certificate: lambda and v >= 1 with, for every type and both gates,
     sum_i mult_i v[child_i] <= lambda v[type];  hence every formula that is a complete binary
     tree of depth d (s = 2^d leaves, NOT pushed to the leaves) has a program of length
     <= v[0] lambda^d = v[0] s^(log2 lambda);
  4. brute force: programs built for explicit formulas are evaluated on all inputs.

usage: python verify_formula_system.py system.json [random_depth4=40] [seed=1]
"""
import sys, json, math, itertools, random
from fractions import Fraction as F
import numpy as np

path = sys.argv[1]
NRAND = int(sys.argv[2]) if len(sys.argv) > 2 else 40
random.seed(int(sys.argv[3]) if len(sys.argv) > 3 else 1)
doc = json.load(open(path))
types = doc["types"]
k = len(types)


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


def occ(o):
    """(slot, phi, invert, const): phi[v] = aut v^e aut^-1 (element indices)"""
    u = tuple(o["aut"]); ui = pinv(u); c = tuple(o["const"])
    assert even(c) and sorted(u) == [0, 1, 2, 3, 4]
    phi = np.array([IDX[pmul(pmul(u, pinv(p) if o["invert"] else p), ui)] for p in ELEMS])
    return o["slot"], phi, bool(o["invert"]), IDX[c]


K, T, RULE = [], [], []
for t in types:
    kk = [IDX[tuple(p)] for p in t["K"]]
    tt = [IDX[tuple(p)] for p in t["T"]]
    assert kk and tt and not set(kk) & set(tt) and len(set(kk)) == len(kk) and len(set(tt)) == len(tt)
    K.append(np.array(kk)); T.append(np.array(tt))
r0 = ELEMS[T[0][0]]
assert list(K[0]) == [ID] and len(T[0]) == 1 and all(r0[i] != i for i in range(5)) \
    and pmul(r0, pmul(r0, pmul(r0, pmul(r0, r0)))) == E, "root: K = {1}, T = {5-cycle}"
MAND = np.zeros((k, k), dtype=np.int64); MOR = np.zeros((k, k), dtype=np.int64)
for i, t in enumerate(types):
    inK = np.zeros(60, bool); inK[K[i]] = True
    inT = np.zeros(60, bool); inT[T[i]] = True
    rules = []
    for gate, key, M in ((0, "and", MAND), (1, "or", MOR)):
        ch = t[key]["children"]
        w = [occ(o) for o in t[key]["word"]]
        assert len(ch) == 2 and all(s in (0, 1) for s, _, _, _ in w)
        m = [sum(1 for s, _, _, _ in w if s == j) for j in (0, 1)]
        assert min(m) >= 1
        for j in (0, 1):
            M[i, ch[j]] += m[j]
        for pat in itertools.product((0, 1), repeat=2):
            g = np.meshgrid(*[T[ch[j]] if pat[j] else K[ch[j]] for j in (0, 1)], indexing='ij')
            val = np.full(g[0].shape, ID)
            for s, phi, invert, c in w:
                val = MUL[MUL[val, phi[g[s]]], c]
            acc = all(pat) if gate == 0 else any(pat)
            assert (inT[val].all() if acc else inK[val].all()), f"type {i}: {key}-rule INVALID"
        rules.append((ch, w))
    RULE.append(rules)
print(f"{k} types; every AND-rule and OR-rule valid (checked by enumeration)")
print("multiplicity profiles used (AND):", sorted(set(tuple(sorted(int(x) for x in r[r > 0])) for r in MAND)),
      "(OR):", sorted(set(tuple(sorted(int(x) for x in r[r > 0])) for r in MOR)))

# ---------------------------------------------------------------- certificate
v = np.ones(k)
lam = 4.0
for it in range(20000):
    y = np.maximum(MAND @ v, MOR @ v)
    lam2 = y.max() / v.max()
    y = y / y.max()
    if np.abs(y - v).max() < 1e-14:
        v = y
        break
    v, lam = y, lam2
lam = float(np.max(np.maximum(MAND @ v, MOR @ v) / v))
print(f"lambda* ~ {lam:.9f}   exponent log2(lambda*) ~ {math.log2(lam):.7f}")
vr = [F(int(round(x * 10 ** 10)), 10 ** 10) for x in v / v.min()]
lamr = F(math.ceil(lam * 10 ** 6) + 1, 10 ** 6)
ok = all(vr[i] >= 1 and sum(int(M[i, c]) * vr[c] for c in range(k)) <= lamr * vr[i]
         for i in range(k) for M in (MAND, MOR))
print(f"exact check with lambda = {lamr} and rational v >= 1: {ok};  v[root] = {float(vr[0]):.4f}")
assert ok
p = math.log2(float(lamr))
print(f"CERTIFIED: every balanced formula of depth d has a program of length <= {float(vr[0]):.3f} * ({lamr})^d "
      f"= O(s^{p:.6f}),  s = 2^d")
doc["certificate"] = {"lambda": str(lamr), "v": [str(x) for x in vr], "exponent": p,
                      "statement": "for every type i and gate g: sum_j mult_j v[child_j] <= lambda v[i]; v >= 1"}
json.dump(doc, open(path, 'w'), indent=1)
c = np.ones(k, dtype=object)
print("worst-case length bound for the root, by depth (DP with the worst gate at every node):")
for d in range(1, 13):
    c = np.maximum(MAND.astype(object) @ c, MOR.astype(object) @ c)
    print(f"   d={d:2d} s={2**d:5d}: {int(c[0]):>10d}   4^d={4**d:>9d}   s^1.811={int(round((2**d)**1.811)):>9d}")

# ---------------------------------------------------------------- brute force on formulas


def build(i, node):
    """program of type i for the formula node: list of (var, g, h)"""
    if node[0] == 'lit':
        _, var, neg = node
        t, kk = int(T[i][0]), int(K[i][0])
        return [(var, kk, t) if neg else (var, t, kk)]
    ch, w = RULE[i][0 if node[0] == 'and' else 1]
    sub = [build(ch[0], node[1]), build(ch[1], node[2])]
    P = []
    for s, phi, invert, c in w:
        Q = [(x, int(phi[g]), int(phi[h])) for x, g, h in (sub[s][::-1] if invert else sub[s])]
        x, g, h = Q[-1]
        Q[-1] = (x, int(MUL[g, c]), int(MUL[h, c]))
        P += Q
    return P


def truth(node, S):
    if node[0] == 'lit':
        b = ((S >> node[1]) & 1).astype(bool)
        return ~b if node[2] else b
    a, b = truth(node[1], S), truth(node[2], S)
    return (a & b) if node[0] == 'and' else (a | b)


def check(i, node, nvars):
    S = np.arange(1 << nvars)
    f = np.full(1 << nvars, ID)
    P = build(i, node)
    for x, g, h in P:
        f = MUL[f, np.where((S >> x) & 1, g, h)]
    tr = truth(node, S)
    inK = np.zeros(60, bool); inK[K[i]] = True
    inT = np.zeros(60, bool); inT[T[i]] = True
    assert inT[f[tr]].all() and inK[f[~tr]].all(), (i, node)
    return len(P)


def tree(depth, gates, leaves):
    """complete binary tree; gates: iterator of 'and'/'or'; leaves: iterator of ('lit', var, neg)"""
    if depth == 0:
        return next(leaves)
    g = next(gates)
    return (g, tree(depth - 1, gates, leaves), tree(depth - 1, gates, leaves))


n1 = 0
for i in range(k):
    for g in ('and', 'or'):
        for s0, s1 in itertools.product((0, 1), repeat=2):
            check(i, (g, ('lit', 0, s0), ('lit', 1, s1)), 2); n1 += 1
    for gs in itertools.product(('and', 'or'), repeat=3):
        lv = iter([('lit', j, random.randint(0, 1)) for j in range(4)])
        check(i, tree(2, iter(gs), lv), 4); n1 += 1
print(f"every type: all depth-1 formulas (both gates, all literal signs) and all depth-2 gate patterns: {n1} programs correct on all inputs")
mx = 0
for gs in itertools.product(('and', 'or'), repeat=7):
    lv = iter([('lit', j, random.randint(0, 1)) for j in range(8)])
    mx = max(mx, check(0, tree(3, iter(gs), lv), 8))
print(f"root: all 128 gate patterns of depth 3 (8 variables): correct on all 2^8 inputs; max length {mx}")
mx = 0
for r in range(NRAND):
    gs = iter([random.choice(('and', 'or')) for _ in range(15)])
    lv = iter([('lit', j, random.randint(0, 1)) for j in range(16)])
    mx = max(mx, check(0, tree(4, gs, lv), 16))
for pat in (['and'] * 15, ['or'] * 15, ['and', 'or', 'or'] + ['and'] * 4 + ['or'] * 8, ['or', 'and', 'and'] + ['or'] * 4 + ['and'] * 8):
    lv = iter([('lit', j, 0) for j in range(16)])
    mx = max(mx, check(0, tree(4, iter(pat), lv), 16))
print(f"root: {NRAND} random formulas of depth 4 plus AND-only, OR-only and alternating ones (16 variables): "
      f"correct on all 2^16 inputs; max length {mx}")
for r in range(max(2, NRAND // 10)):
    gs = iter([random.choice(('and', 'or')) for _ in range(31)])
    lv = iter([('lit', random.randrange(16), random.randint(0, 1)) for j in range(32)])
    mx = check(0, tree(5, gs, lv), 16)
print(f"root: {max(2, NRAND // 10)} random formulas of depth 5 (32 leaves over 16 variables): correct on all 2^16 inputs; last length {mx}")
