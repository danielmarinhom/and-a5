"""B1: independent verification of data/types_and.json (15-type system for AND_n over A5)
and of data/programs_and.json.   Run:  ../.venv/Scripts/python b1_and_system.py [NMAX_ROOT]
(sympy is used only for the determinant; everything else is plain Python / numpy)."""
import json, sys, math, time
from fractions import Fraction as Fr
import numpy as np
from a5 import *

NMAX_ROOT = int(sys.argv[1]) if len(sys.argv) > 1 else 20
D = json.load(open("../data/types_and.json"))
types = D["types"]
nt = len(types)
ok_all = True


def check(cond, msg):
    global ok_all
    print(("  ok   " if cond else "  FAIL ") + msg)
    ok_all &= bool(cond)


print("== (i) types ==")
K = []; T = []
for i, t in enumerate(types):
    assert t["id"] == i
    k = [tuple(p) for p in t["K"]]; tt = [tuple(p) for p in t["T"]]
    good = (len(k) > 0 and len(tt) > 0 and len(set(k)) == len(k) and len(set(tt)) == len(tt)
            and all(p in A5SET for p in k + tt) and not (set(k) & set(tt)))
    if not good:
        check(False, "type %d is not a pair of disjoint non-empty subsets of A5" % i)
    K.append(set(k)); T.append(set(tt))
check(nt == 15, "15 types")
check(all(len(K[i]) > 0 for i in range(nt)), "all types: disjoint non-empty sets of even permutations")
check(K[0] == {ID} and len(T[0]) == 1 and cycle_type(next(iter(T[0]))) == (5,), "root type 0 = ({1},{a 5-cycle})")
for i in range(nt):
    print("   t%-2d K: %s   T: %s   rule=%s children=%s" % (i, describe(K[i]), describe(T[i]), types[i]["rule"], types[i]["children"]))

print("== (ii) rules: conditions 1 and 2 of Lemma 'words' by enumeration ==")
mult = []
for i, t in enumerate(types):
    c0, c1 = t["children"]
    maps = []
    m = [0, 0]
    for w in t["word"]:
        aut = tuple(w["aut"]); const = tuple(w["const"])
        assert sorted(aut) == [0, 1, 2, 3, 4], "aut must be a permutation of 5 points"
        assert const in A5SET, "const must be in A5"
        maps.append((w["slot"], affine(aut, w["invert"], const)))
        m[w["slot"]] += 1
    mult.append(tuple(m))
    good = m[0] >= 1 and m[1] >= 1
    for a in K[c0] | T[c0]:
        for b in K[c1] | T[c1]:
            val = ID
            for slot, f in maps:
                val = mul(val, f(a if slot == 0 else b))
            if a in T[c0] and b in T[c1]:
                good &= val in T[i]
            else:
                good &= val in K[i]
    if not good:
        check(False, "rule of type %d" % i)
check(ok_all, "all 15 rules satisfy conditions 1 and 2 (every pair of child values enumerated)")
print("   multiplicities:", {i: (types[i]["rule"], types[i]["children"], mult[i]) for i in range(nt)})
# shape of the words (to compare with the paper's table)
for i, t in enumerate(types):
    shape = "".join(("x" if w["slot"] == 0 else "y") + ("^-1" if w["invert"] else "") for w in t["word"])
    print("   t%-2d %-5s word %s" % (i, t["rule"], shape))

print("== (iii) certificate ==")
cert = D["certificate"]
u = Fr(cert["u"]); x = [Fr(s) for s in cert["x"]]
check(len(x) == nt and all(v > 0 for v in x), "x has 15 positive rational entries")
margins = []
for i, t in enumerate(types):
    lhs = sum(u ** (mult[i][s] - 1) * x[t["children"][s]] for s in (0, 1))
    margins.append(lhs / x[i] - 1)
check(all(mg > 0 for mg in margins), "sum_children u^(mult-1) x[child] > x[type] for all types (exact rationals); min relative margin %.3e" % float(min(margins)))
check(all(m in ((1, 1), (2, 1), (1, 2), (2, 2)) for m in mult), "multiplicities in {1,2}")
expo = 1 + 1 / math.log2(1 / float(u))
print("   u = %s, exponent 1+1/log2(1/u) = %.9f" % (u, expo))
check(abs(expo - 1.653576) < 5e-7 and expo < 1.6536, "exponent = 1.653576... < 1.6536")
# threshold
A = np.zeros((nt, nt)); B = np.zeros((nt, nt))
for i, t in enumerate(types):
    for s in (0, 1):
        (A if mult[i][s] == 1 else B)[i][t["children"][s]] += 1


def rho(uu):
    return max(abs(np.linalg.eigvals(A + uu * B)))


lo, hi = 0.0, 1.0
for _ in range(80):
    mid = (lo + hi) / 2
    if rho(mid) > 1:
        hi = mid
    else:
        lo = mid
ustar = (lo + hi) / 2
print("   threshold u* (rho(A+uB)=1) = %.10f, exponent %.9f" % (ustar, 1 + 1 / math.log2(1 / ustar)))
check(abs(ustar - 0.3462653) < 5e-8, "u* = 0.3462653...")
check(abs(1 + 1 / math.log2(1 / ustar) - 1.653573) < 1e-6, "threshold exponent 1.653573...")
check(float(u) > ustar, "certificate u is above the threshold")
try:
    import sympy as sp
    us = sp.symbols("u")
    M = sp.eye(nt) - sp.Matrix(nt, nt, lambda i, j: int(A[i][j]) + us * int(B[i][j]))
    det = sp.factor(M.det())
    paper = 2 * us**8 + us**7 - 2 * us**6 - 3 * us**5 + 2 * us**3 - 6 * us**2 - us + 1
    print("   det(I - A - uB) =", det, "  expanded:", sp.expand(det))
    ratio = sp.simplify(sp.expand(det) / paper)
    check(ratio.is_number and ratio != 0, "det(I-A-uB) equals the paper's polynomial up to the constant factor %s" % ratio)
    if not (ratio.is_number):
        print("   quotient det / paper polynomial =", sp.factor(sp.cancel(sp.expand(det) / paper)))
        print("   paper polynomial divides det:", sp.rem(sp.expand(det), paper, us) == 0)
    roots = [r for r in sp.Poly(paper, us).nroots(n=15) if abs(sp.im(r)) < 1e-12]
    print("   real roots of the paper's polynomial:", [float(sp.re(r)) for r in roots])
    check(any(abs(float(sp.re(r)) - ustar) < 1e-9 for r in roots), "u* is a root of the paper's polynomial")
    pos = sorted(float(sp.re(r)) for r in roots if sp.re(r) > 0)
    check(abs(pos[0] - ustar) < 1e-9, "u* is the smallest positive root of the paper's polynomial")
except ImportError:
    print("   sympy not available: determinant NOT checked")

print("== (iv) lengths by dynamic programming over splits ==")
NDP = 4096
c = np.zeros((nt, NDP + 1), dtype=np.int64)
c[:, 1] = 1
best_split = np.zeros((nt, NDP + 1), dtype=np.int64)
for n in range(2, NDP + 1):
    for i, t in enumerate(types):
        c0, c1 = t["children"]
        cand = mult[i][0] * c[c0, 1:n] + mult[i][1] * c[c1, n - 1:0:-1]   # a = 1..n-1 to child 0
        a = int(np.argmin(cand))
        c[i, n] = cand[a]; best_split[i, n] = a + 1
paper_tab = {4: 14, 16: 144, 64: 1392, 256: 13632, 1024: 137472, 4096: 1369600}
for n, v in paper_tab.items():
    check(int(c[0, n]) == v, "c_root(%d) = %d (paper: %d)" % (n, int(c[0, n]), v))
print("   root lengths n=1..20:", [int(c[0, n]) for n in range(1, 21)])

print("== (v) explicit programs ==")
memo = {}


def one_var(i, v):
    g = min(T[i]); h = min(K[i])
    return [(v, g, h)]


def transform(P, w):
    """exactly as the convention says: apply x -> aut x^e aut^-1 to both elements of every
    instruction, reverse the order if invert, multiply the last instruction by const (right)."""
    aut = tuple(w["aut"]); const = tuple(w["const"])
    f = affine(aut, w["invert"], ID)
    Q = [(v, f(g), f(h)) for (v, g, h) in P]
    if w["invert"]:
        Q = Q[::-1]
    v, g, h = Q[-1]
    Q[-1] = (v, mul(g, const), mul(h, const))
    return Q


def build(i, lo, n):
    """program of type i on variables lo..lo+n-1 (optimal split from the DP)"""
    key = (i, lo, n)
    if key in memo:
        return memo[key]
    if n == 1:
        P = one_var(i, lo)
    else:
        t = types[i]
        a = int(best_split[i, n])
        P0 = build(t["children"][0], lo, a)
        P1 = build(t["children"][1], lo + a, n - a)
        P = []
        for w in t["word"]:
            P += transform(P0 if w["slot"] == 0 else P1, w)
    memo[key] = P
    return P


MULT = np.array(MUL, dtype=np.uint8)


def eval_general(P, n):
    """values on all 2^n inputs (bit v of the input index = variable v); general instructions"""
    idx = np.arange(1 << n, dtype=np.uint32)
    cur = np.full(1 << n, E, dtype=np.uint8)
    for (v, g, h) in P:
        bit = ((idx >> v) & 1).astype(bool)
        z = np.where(bit, IDX[g], IDX[h]).astype(np.uint8)
        cur = MULT[cur, z]
    return cur


def normal_form(P):
    """(v,g,h) = h (h^-1 g)^x ; push the constants to the end: z_i = H_{i-1} g_i H_i^{-1}"""
    H = ID
    out = []
    for (v, g, h) in P:
        Hn = mul(H, h)
        out.append((v, mul(mul(H, g), inv(Hn))))
        H = Hn
    return out, H


def eval_normal(Q, n):
    idx = np.arange(1 << n, dtype=np.uint32)
    cur = np.full(1 << n, E, dtype=np.uint8)
    for (v, zz) in Q:
        bit = ((idx >> v) & 1).astype(bool)
        col = MULT[:, IDX[zz]]
        cur = np.where(bit, col[cur], cur)
    return cur


# every type, n <= 10 (paper: n <= 10), all inputs, general instructions
t0 = time.time()
NT_MAX = 12
good = True
for n in range(1, NT_MAX + 1):
    for i in range(nt):
        P = build(i, 0, n)
        good &= (len(P) == c[i, n])
        vals = eval_general(P, n)
        Kset = np.zeros(60, dtype=bool); Tset = np.zeros(60, dtype=bool)
        for p in K[i]: Kset[IDX[p]] = True
        for p in T[i]: Tset[IDX[p]] = True
        good &= bool(Tset[vals[-1]]) and bool(Kset[vals[:-1]].all())
check(good, "programs of all 15 types for n = 1..%d have the DP length and satisfy their type on ALL inputs (%.1fs)" % (NT_MAX, time.time() - t0))

t0 = time.time()
good = True
root_T = IDX[next(iter(T[0]))]
for n in range(1, NMAX_ROOT + 1):
    P = build(0, 0, n)
    Q, const = normal_form(P)
    good &= (const == ID) and len(Q) == len(P) == c[0, n]
    vals = eval_normal(Q, n)
    good &= bool((vals[:-1] == E).all()) and vals[-1] == root_T
    good &= all(v in range(n) for v, _ in Q) and all(zz in A5SET for _, zz in Q)
    if n <= 16:
        good &= bool((eval_general(P, n) == vals).all())
check(good, "root programs n = 1..%d: normal form (constant = 1), value 1 on all non-all-ones inputs and the root 5-cycle on all-ones, ALL 2^n inputs (%.1fs)" % (NMAX_ROOT, time.time() - t0))
nonid = all(zz != ID for n in range(2, NMAX_ROOT + 1) for _, zz in normal_form(build(0, 0, n))[0])
print("   all normal-form elements non-identity (n=2..%d): %s" % (NMAX_ROOT, nonid))

print("== (vi) data/programs_and.json on all inputs ==")
PD = json.load(open("../data/programs_and.json"))["programs"]
good = True
lens = {}
for key, prog in PD.items():
    n = int(key)
    Q = [(v, tuple(zz)) for v, zz in prog]
    good &= all(0 <= v < n for v, _ in Q) and all(zz in A5SET for _, zz in Q)
    vals = eval_normal(Q, n)
    good &= bool((vals[:-1] == E).all()) and vals[-1] != E
    good &= cycle_type(A5[vals[-1]]) == (5,)
    lens[n] = len(Q)
    good &= (len(Q) == c[0, n])
check(good, "programs_and.json: n = %s: identity except on all-ones (a 5-cycle there), all 2^n inputs; lengths equal the DP lengths" % sorted(lens))
print("   lengths:", [lens[n] for n in sorted(lens)])
p4 = "".join(str(v) for v, _ in PD["4"])
print("   label sequence of the n=4 program (length %d): %s" % (len(p4), p4))
open("prog4_pattern.txt", "w").write(p4 + "\n")
print("ALL B1 CHECKS PASSED" if ok_all else "SOME B1 CHECK FAILED")
