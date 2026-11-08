r"""
Type-DP over 'gadget' constructions for programs over A5.

A type tau = (K, T) (subsets of A5, 1 in K, K and T disjoint) is the requirement
    P(S) in K for every proper subset S,   P(full) in T.
Absolute AND with output in T is the type ({1}, T).

Rules (each produces a correct program of the parent type from programs of the child types,
on disjoint blocks of variables):
  base   : n = 1, one instruction x -> t with t in T.                     cost 1
  abs    : (K,T) <- ({1},T)                                                cost A(n)
  conj   : P = g Q g^-1, Q absolute with output q in K\{1},
           g of type (K_q, T_q), K_q={x: x q x^-1 in K}, T_q={x: x q x^-1 in T}   cost 2g(a)+Q(b)
  rprod  : P = P1 Q, Q absolute output t in K\{1}, P1 of type (K & K t^-1, K & T t^-1)   cost P1(a)+Q(b)
  lprod  : P = Q P1, Q absolute output t in K\{1}, P1 of type (K & t^-1 K, K & t^-1 T)   cost P1(a)+Q(b)
  comm   : P = [P1, W], W absolute output w, P1 of type ({x:[x,w] in K}, {y:[y,w] in T})  cost 2P1(a)+2W(b)
Types are considered up to automorphisms of A5 (conjugation by S5).
"""
import sys, time, collections
import numpy as np
import os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from groups import *

G = A5()
NE = G.N
ID = G.id
MUL = G.mul.astype(np.int64)
INV = G.inv.astype(np.int64)
# conjtab[x, q] = x q x^-1 ; commtab[x, w] = x w x^-1 w^-1
CONJ = np.zeros((NE, NE), dtype=np.int64)
COMM = np.zeros((NE, NE), dtype=np.int64)
for x in range(NE):
    for q in range(NE):
        CONJ[x, q] = MUL[MUL[x, q], INV[x]]
        COMM[x, q] = MUL[CONJ[x, q], INV[q]]
# automorphisms as permutations of element indices
AUT = np.array([[G.apply_aut(u, g) for g in range(NE)] for u in G.over], dtype=np.int64)
NA = len(AUT)
AUTINV = np.argsort(AUT, axis=1)
CLS = G.aut_cls_of


def canon(K, T):
    """K, T boolean arrays. returns (key, aut_index) where key is canonical and
    AUT[a] maps canonical sets onto (K,T):  K = image of canonical K under AUT[a]."""
    # image of set S under automorphism u: {u(s)} -> boolean array B with B[u(s)] = S[s]  <=> B = S[AUTINV[u]]
    KK = K[AUTINV]          # NA x NE : KK[u] = image of K under u
    TT = T[AUTINV]
    packed = np.concatenate([np.packbits(KK, axis=1), np.packbits(TT, axis=1)], axis=1)
    # lexicographic min row
    order = np.lexsort(packed.T[::-1])
    u = order[0]
    key = packed[u].tobytes()
    # canonical sets = image under u; so (K,T) = image of canonical under u^-1
    return key, int(u)


class Family:
    def __init__(self, cap=4000):
        self.types = []       # list of (K, T) canonical boolean arrays
        self.index = {}       # key -> idx
        self.rules = []       # per type: list of rules
        self.cap = cap

    def get(self, K, T):
        """return (idx, u) where canonical type idx maps to (K,T) via AUT^-1[u]..."""
        key, u = canon(K, T)
        if key not in self.index:
            # store canonical representative: image of (K,T) under automorphism u
            Kc = K[AUTINV[u]]
            Tc = T[AUTINV[u]]
            self.index[key] = len(self.types)
            self.types.append((Kc, Tc))
            self.rules.append(None)
        return self.index[key], u


def singleton(e):
    a = np.zeros(NE, dtype=bool)
    a[e] = True
    return a


ONE = singleton(ID)


def expand(fam, idx, use_rules=('abs', 'conj', 'rprod', 'lprod', 'comm')):
    K, T = fam.types[idx]
    rules = []
    isabs = K.sum() == 1
    if 'abs' in use_rules and not isabs:
        j, u = fam.get(ONE, T.copy())
        rules.append(('abs', j, u))
    KK = K[AUTINV]; TT = T[AUTINV]
    stab = np.flatnonzero(np.all(KK == K, axis=1) & np.all(TT == T, axis=1))
    def reps(cands):
        seen = set(); out = []
        for x in cands:
            if x in seen: continue
            out.append(x)
            for u in stab: seen.add(int(AUT[u, x]))
        return out
    Kel = reps([x for x in range(NE) if K[x] and x != ID])
    Wel = reps([x for x in range(NE) if x != ID])
    if 'conj' in use_rules:
        for q in Kel:
            Kq = K[CONJ[:, q]]
            Tq = T[CONJ[:, q]]
            if Tq.any():
                jg, ug = fam.get(Kq, Tq)
                jq, uq = fam.get(ONE, singleton(q))
                rules.append(('conj', q, jg, ug, jq, uq))
    if 'rprod' in use_rules:
        for t in Kel:
            K1 = K & K[MUL[:, t]]
            T1 = K & T[MUL[:, t]]
            if T1.any():
                j1, u1 = fam.get(K1, T1)
                jq, uq = fam.get(ONE, singleton(t))
                rules.append(('rprod', t, j1, u1, jq, uq))
    if 'lprod' in use_rules:
        for t in Kel:
            K1 = K & K[MUL[t, :]]
            T1 = K & T[MUL[t, :]]
            if T1.any():
                j1, u1 = fam.get(K1, T1)
                jq, uq = fam.get(ONE, singleton(t))
                rules.append(('lprod', t, j1, u1, jq, uq))
    if 'comm' in use_rules and (isabs or 'commrel' in use_rules):
        for w in Wel:
            K1 = K[COMM[:, w]]
            T1 = T[COMM[:, w]]
            if T1.any():
                j1, u1 = fam.get(K1, T1)
                jw, uw = fam.get(ONE, singleton(w))
                rules.append(('comm', w, j1, u1, jw, uw))
    if 'ltrans' in use_rules:
        for c in Kel:
            K1 = K[MUL[c, :]]; T1 = T[MUL[c, :]]
            j1, u1 = fam.get(K1, T1)
            if j1 != idx: rules.append(('ltrans', c, j1, u1))
    if 'rtrans' in use_rules:
        for c in Kel:
            K1 = K[MUL[:, c]]; T1 = T[MUL[:, c]]
            j1, u1 = fam.get(K1, T1)
            if j1 != idx: rules.append(('rtrans', c, j1, u1))
    if 'cconst' in use_rules:
        for c in Wel:
            K1 = K[COMM[:, c]]; T1 = T[COMM[:, c]]
            if T1.any() and K1[ID]:
                j1, u1 = fam.get(K1, T1)
                if j1 != idx: rules.append(('cconst', c, j1, u1))
    if 'aprod' in use_rules:
        for t in Kel:
            T1 = K & T[MUL[:, t]]
            if T1.any():
                j1, u1 = fam.get(ONE, T1)
                jq, uq = fam.get(ONE, singleton(t))
                rules.append(('rprod', t, j1, u1, jq, uq))
    if 'aprod2' in use_rules:
        for t in Kel:
            t2 = int(MUL[t, t])
            if t2 == ID or not K[t2]: continue
            T1 = K & T[MUL[:, t]] & T[MUL[:, t2]]
            if T1.any():
                j1, u1 = fam.get(ONE, T1)
                jq, uq = fam.get(ONE, singleton(t) | singleton(t2))
                rules.append(('rprod2', t, j1, u1, jq, uq))
    if 'rprod2' in use_rules:
        for t in Kel:
            t2 = int(MUL[t, t])
            if t2 == ID or not K[t2]: continue
            K1 = K & K[MUL[:, t]] & K[MUL[:, t2]]
            T1 = K & T[MUL[:, t]] & T[MUL[:, t2]]
            if T1.any():
                j1, u1 = fam.get(K1, T1)
                TQ = singleton(t) | singleton(t2)
                jq, uq = fam.get(ONE, TQ)
                rules.append(('rprod2', t, j1, u1, jq, uq))
    # dedupe rules by (kind, child types)
    seen = set()
    out = []
    for r in rules:
        sig = (r[0],) + tuple(r[i] for i in range(len(r)) if (r[0] == 'abs' and i == 1) or (r[0] != 'abs' and i in (2, 4)))
        if r[0] in ('ltrans', 'rtrans', 'cconst'): sig = (r[0], r[2])
        if sig in seen:
            continue
        seen.add(sig)
        out.append(r)
    fam.rules[idx] = out


def build_family(roots, cap=3000, use_rules=('abs', 'conj', 'rprod', 'lprod', 'comm'), verbose=True):
    fam = Family(cap)
    for K, T in roots:
        fam.get(K, T)
    i = 0
    t0 = time.time()
    while i < len(fam.types):
        if len(fam.types) > cap:
            if verbose:
                print("family cap reached", len(fam.types))
            break
        expand(fam, i, use_rules)
        i += 1
    # types beyond i have no rules: give them only base + abs fallback (computed lazily)
    for j in range(len(fam.types)):
        if fam.rules[j] is None:
            fam.rules[j] = []
    if verbose:
        print(f"family: {len(fam.types)} types, expanded {i}, {time.time()-t0:.1f}s")
    return fam


def dp(fam, N):
    INF = 10 ** 9
    nt = len(fam.types)
    C = np.full((nt, N + 1), INF, dtype=np.int64)
    C[:, 1] = 1
    choice = [[None] * (N + 1) for _ in range(nt)]
    isabs = np.array([fam.types[j][0].sum() == 1 for j in range(nt)])
    order = [j for j in range(nt) if isabs[j]] + [j for j in range(nt) if not isabs[j]]
    SAME = {'abs': 1, 'ltrans': 1, 'rtrans': 1, 'cconst': 2}
    for n in range(1, N + 1):
      if n >= 2:
        a = np.arange(1, n)
        for j in order:
            best = INF
            bc = None
            for r in fam.rules[j]:
                kind = r[0]
                if kind in SAME:
                    continue
                c1 = C[r[2], 1:n]
                c2 = C[r[4], n - 1:0:-1]
                if kind == 'conj':
                    v = 2 * c1 + c2
                elif kind == 'rprod2':
                    v = c1 + c2
                elif kind in ('rprod', 'lprod'):
                    v = c1 + c2
                elif kind == 'comm':
                    v = 2 * c1 + 2 * c2
                k = int(np.argmin(v))
                if v[k] < best:
                    best, bc = int(v[k]), (r, int(a[k]))
            C[j, n] = best
            choice[j][n] = bc
      changed = True
      while changed:
        changed = False
        for j in range(nt):
            for r in fam.rules[j]:
                if r[0] in SAME:
                    ch = r[1] if r[0] == 'abs' else r[2]
                    v = SAME[r[0]] * C[ch, n]
                    if v < C[j, n]:
                        C[j, n] = v; choice[j][n] = (r, None); changed = True
    return C, choice


# ------------------------------------------------------------------ explicit construction

class Constructor:
    def __init__(self, fam, C, choice):
        self.fam, self.C, self.choice = fam, C, choice
        self.cache = {}

    def build(self, j, n):
        """program (list of (var, elem)) of canonical type j on n variables"""
        key = (j, n)
        if key in self.cache:
            return self.cache[key]
        K, T = self.fam.types[j]
        if n == 1:
            t = int(np.flatnonzero(T)[0])
            P = [(0, t)]
        else:
            r, a = self.choice[j][n]
            kind = r[0]
            if kind == 'abs':
                P = self.req(r[1], r[2], n)
            else:
                b = n - a
                if kind == 'conj':
                    _, q, jg, ug, jq, uq = r
                    g = self.req(jg, ug, a)
                    Q = shift(self.req(jq, uq, b), a)
                    P = g + Q + invprog(g)
                elif kind == 'rprod':
                    _, t, j1, u1, jq, uq = r
                    P1 = self.req(j1, u1, a)
                    Q = shift(self.req(jq, uq, b), a)
                    P = P1 + Q
                elif kind == 'lprod':
                    _, t, j1, u1, jq, uq = r
                    P1 = shift(self.req(j1, u1, a), b)
                    Q = self.req(jq, uq, b)
                    P = Q + P1
                elif kind == 'comm':
                    _, w, j1, u1, jw, uw = r
                    P1 = self.req(j1, u1, a)
                    W = shift(self.req(jw, uw, b), a)
                    P = P1 + W + invprog(P1) + invprog(W)
        assert len(P) == self.C[j, n], (j, n, len(P), self.C[j, n])
        self.cache[key] = P
        return P

    def req(self, jc, u, n):
        """program for the requirement whose canonical type is jc; the requirement = image of canonical
        under automorphism AUT^{-1}... we stored u with canonical = image of requirement under u,
        so requirement = image of canonical under u^{-1}."""
        P = self.build(jc, n)
        uinv = AUTINV[u]
        return [(v, int(uinv[z])) for v, z in P]


def invprog(P):
    return [(v, int(INV[z])) for v, z in reversed(P)]


def shift(P, off):
    return [(v + off, z) for v, z in P]


def check_type(P, n, K, T):
    f = eval_program(G, P, n)
    full = (1 << n) - 1
    return bool(all(K[int(f[S])] for S in range(full))) and bool(T[int(f[full])])


def classmask(ct):
    return np.array([G.ctype(g) == ct for g in range(NE)])


if __name__ == '__main__':
    cap = int(sys.argv[1]) if len(sys.argv) > 1 else 2000
    N = int(sys.argv[2]) if len(sys.argv) > 2 else 64
    rules = tuple(sys.argv[3].split(',')) if len(sys.argv) > 3 else ('abs', 'conj', 'rprod', 'lprod', 'comm')
    FIVEm = classmask((5,))
    roots = [(ONE, FIVEm), (ONE, classmask((3, 1, 1))), (ONE, classmask((2, 2, 1)))]
    fam = build_family(roots, cap=cap, use_rules=rules)
    t0 = time.time()
    C, choice = dp(fam, N)
    print(f"dp done {time.time()-t0:.1f}s")
    root = fam.get(ONE, FIVEm)[0]
    for n in [1, 2, 3, 4, 5, 6, 7, 8, 10, 12, 16, 24, 32, 48, 64, 96, 128, 192, 256, 384, 512]:
        if n <= N:
            print(f"n={n:4d}  best A5 AND_n length (5-cycle output) = {C[root, n]}")
    # verification
    con = Constructor(fam, C, choice)
    for n in range(1, min(N, 14) + 1):
        P = con.build(root, n)
        K, T = fam.types[root]
        assert check_type(P, n, K, T), n
    print("verified explicit programs by brute force for n <=", min(N, 14))
