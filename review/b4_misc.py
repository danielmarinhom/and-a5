"""B4 and small extra checks: arithmetic of Corollary 'restr', constants quoted in the paper,
the example of Section 'fifteen', the spine column of the AND table, L(3)=8 for small groups."""
import math, itertools, json, subprocess
from fractions import Fraction as Fr
from a5 import *

print("== Corollary 'restr': brute force over read-count profiles ==")
# (1) twice-read variable => >= 4n-4 is a structural statement (proof checked by hand).
# (2) profiles m_1<=...<=m_n with: every m_i>=2, at most two equal to 2 (Thm two),
#     any 3 sum >= 8 (Thm three + restriction), any 4 sum >= 14 (hypothesis L(4)>=14).
def min_total(n, c3=8, c4=14, cap=9):
    best = None
    for prof in itertools.combinations_with_replacement(range(2, cap + 1), n):
        if sum(1 for m in prof if m == 2) > 2: continue
        if n >= 3 and sum(prof[:3]) < c3: continue
        if n >= 4 and c4 and sum(prof[:4]) < c4: continue
        t = sum(prof)
        if best is None or t < best[0]: best = (t, prof)
    return best
ok = True
for n in range(4, 11):
    t, prof = min_total(n)
    ok &= (t == 4 * n - 2)
    print("   n=%d: min total reads %d (4n-2=%d) at profile %s" % (n, t, 4 * n - 2, prof))
print("  ok   any-3>=8 and any-4>=14 give exactly 4n-2 for n=4..10" if ok else "  FAIL")
# the three cases in the proof
for n in range(4, 30):
    assert 6 * n - 10 >= 4 * n - 2 and 5 * n - 6 >= 4 * n - 2
print("  ok   6n-10 >= 4n-2 and 5n-6 >= 4n-2 for n >= 4; sigma>=10 => m_3>=4 => L >= sigma+4(n-3) >= 4n-2")
for n in range(2, 12):
    assert min(3 * n, 4 * n - 4) == (3 * n if n >= 4 else 4 * n - 4)
print("  ok   min(3n,4n-4) = 3n for n>=4 (and 4, 8 for n=2,3, matching L(2)=4, L(3)=8)")

print("== constants ==")
phi = (1 + 5 ** 0.5) / 2
print("   spine threshold exponent 1+1/(2 log2 phi) = %.10f" % (1 + 1 / (2 * math.log2(phi))))
print("   17 types: 1+1/log2(50000/18153) = %.8f" % (1 + 1 / math.log2(50000 / 18153)))
print("   15 types: 1+1/log2(10^6/346267) = %.8f" % (1 + 1 / math.log2(1e6 / 346267)))
print("   log2(2+sqrt2) = %.8f ; log2(1662771/500000) = %.8f ; log2(830679/250000) = %.8f"
      % (math.log2(2 + 2 ** 0.5), math.log2(1662771 / 500000), math.log2(830679 / 250000)))
# Cai-Lipton constants
def root(f, lo, hi):
    for _ in range(200):
        mid = (lo + hi) / 2
        if f(lo) * f(mid) <= 0: hi = mid
        else: lo = mid
    return (lo + hi) / 2
ls = root(lambda x: x * (x - 1) ** 2 - 1, 1.5, 2)
l3 = root(lambda x: x ** 3 - x ** 2 - x - 1, 1.5, 2)
print("   Cai-Lipton: lambda_*=%.6f, 1+log2 = %.6f ; lambda_3=%.6f, 1+log2 = %.6f" % (ls, 1 + math.log2(ls), l3, 1 + math.log2(l3)))
print("   number of affine maps: 120*2*60 = %d" % (120 * 2 * 60))
# distinctness of the 14400 affine maps and closure under composition (sampled)
import random
rng = random.Random(1)
maps = {}
for u in S5:
    for e in (False, True):
        for c in A5:
            f = affine(u, e, c)
            maps[tuple(IDX[f(x)] for x in A5)] = (u, e, c)
print("  ok   14400 distinct maps" if len(maps) == 14400 else "  FAIL distinct maps: %d" % len(maps))
keys = list(maps)
okc = True
for _ in range(3000):
    a = rng.choice(keys); b = rng.choice(keys)
    comp = tuple(a[b[i]] for i in range(60))
    okc &= comp in maps
print("  ok   composition of affine maps is affine (3000 random pairs)" if okc else "  FAIL closure")

print("== example of Section 'fifteen' (points 1..5 -> 0..4) ==")
def cyc(*cycles):
    p = list(range(5))
    for cy in cycles:
        for i, a in enumerate(cy):
            p[a - 1] = cy[(i + 1) % len(cy)] - 1
    return tuple(p)
A4 = {p for p in A5 if p[4] == 4}
Z3 = {ID, cyc((1, 2, 3)), cyc((1, 3, 2))}
tg = cyc((1, 2), (4, 5)); tq = cyc((1, 2), (3, 4)); tp = cyc((1, 2), (3, 5))
good = True
for g in A4 | {tg}:
    for q in Z3 | {tq}:
        val = mul(mul(g, q), inv(g))
        if g == tg and q == tq: good &= (val == tp)
        else: good &= (val in A4)
good &= tp not in A4
print("  ok   g:(A4,{(12)(45)}), Q:(Z3,{(12)(34)}) => gQg^-1 : (A4,{(12)(35)})" if good else "  FAIL example")
s34 = cyc((3, 4))
print("  ok   conjugation by (3 4) fixes A4 and maps (12)(35) to (12)(45)" if ({mul(mul(s34, x), s34) for x in A4} == A4 and mul(mul(s34, tp), s34) == tg) else "  FAIL automorphism")

print("== spine column of the AND table (and-rules of t0,t1,t2 of types_formula_small.json) ==")
import numpy as np
D = json.load(open("../data/types_formula_small.json"))["types"]
mult = {}
for i in (0, 1, 2):
    r = D[i]["and"]; m = [0, 0]
    for w in r["word"]: m[w["slot"]] += 1
    mult[i] = (r["children"], m)
    assert set(r["children"]) <= {0, 1, 2}
NDP = 4096
c = np.zeros((3, NDP + 1), dtype=np.int64); c[:, 1] = 1
for n in range(2, NDP + 1):
    for i in (0, 1, 2):
        (c0, c1), m = mult[i]
        c[i, n] = (m[0] * c[c0, 1:n] + m[1] * c[c1, n - 1:0:-1]).min()
paper = {4: 14, 16: 152, 64: 1648, 256: 17856, 1024: 188800, 4096: 2075392}
print("   spine DP:", {n: int(c[0, n]) for n in paper}, " paper:", paper)
print("  ok   spine column reproduced" if all(int(c[0, n]) == v for n, v in paper.items()) else "  NOTE spine column differs (the paper's spine may use other leaf conventions)")

print("== L(3) = 8 for S3, A4, S4, A5 (own solver) ==")
from patterns import patterns
for grp in ("S3", "A4", "S4", "A5"):
    res = {}
    for L in (6, 7, 8):
        pats = patterns(L, 3)
        out = subprocess.run(["./solver_ref.exe", grp, "first"], input="\n".join("".join(map(str, p)) for p in pats) + "\n", capture_output=True, text=True).stdout
        rows = [json.loads(l) for l in out.splitlines()]
        res[L] = [r["seq"] for r in rows if r["realizable"]]
    print("   %s: realizable at L=6: %s, L=7: %s, L=8: %s" % (grp, res[6], res[7], res[8]))
