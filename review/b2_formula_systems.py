"""B2: independent verification of the formula type systems
   data/types_formula.json (137 types), data/types_formula_small.json (5 types),
   data/types_formula_long.json (207 types).
Run:  ../.venv/Scripts/python b2_formula_systems.py            (all three files)
      ../.venv/Scripts/python b2_formula_systems.py FILE ...   (given files)"""
import json, sys, math, random, time, itertools
from fractions import Fraction as Fr
import numpy as np
from a5 import *

MULT = np.array(MUL, dtype=np.uint8)
ALL_OK = True


def check(cond, msg):
    global ALL_OK
    print(("  ok   " if cond else "  FAIL ") + msg)
    ALL_OK &= bool(cond)
    return bool(cond)


def transform(P, w):
    """value v -> aut v^e aut^-1 const : map both elements of every instruction, reverse if invert,
    multiply the last instruction by const on the right"""
    aut = tuple(w["aut"]); const = tuple(w["const"])
    f = affine(aut, w["invert"], ID)
    Q = [(v, f(g), f(h)) for (v, g, h) in P]
    if w["invert"]:
        Q = Q[::-1]
    v, g, h = Q[-1]
    Q[-1] = (v, mul(g, const), mul(h, const))
    return Q


def eval_general(P, n):
    idx = np.arange(1 << n, dtype=np.uint32)
    cur = np.full(1 << n, E, dtype=np.uint8)
    for (v, g, h) in P:
        bit = ((idx >> v) & 1).astype(bool)
        cur = MULT[cur, np.where(bit, IDX[g], IDX[h]).astype(np.uint8)]
    return cur


def truth(F, n):
    idx = np.arange(1 << n, dtype=np.uint32)

    def rec(F):
        if F[0] == "lit":
            b = ((idx >> F[1]) & 1).astype(bool)
            return ~b if F[2] else b
        a = rec(F[1]); b = rec(F[2])
        return (a & b) if F[0] == "and" else (a | b)
    return rec(F)


def complete(depth, gates, leaves):
    """complete binary tree; gates: iterator of 'and'/'or' in preorder; leaves: iterator of (var, neg)"""
    if depth == 0:
        v, neg = next(leaves)
        return ("lit", v, neg)
    g = next(gates)
    l = complete(depth - 1, gates, leaves)
    r = complete(depth - 1, gates, leaves)
    return (g, l, r)


def run_file(path, is_small=False, heavy=True):
    print("=" * 100)
    print("FILE", path)
    D = json.load(open(path))
    types = D["types"]; nt = len(types)
    rng = random.Random(2026)
    K = []; T = []
    good = True
    for i, t in enumerate(types):
        good &= (t["id"] == i)
        k = [tuple(p) for p in t["K"]]; tt = [tuple(p) for p in t["T"]]
        good &= (len(k) > 0 and len(tt) > 0 and len(set(k)) == len(k) and len(set(tt)) == len(tt)
                 and all(p in A5SET for p in k + tt) and not (set(k) & set(tt)))
        K.append(set(k)); T.append(set(tt))
    check(good, "%d types, each a pair of disjoint non-empty subsets of A5" % nt)
    check(K[0] == {ID} and len(T[0]) == 1 and cycle_type(next(iter(T[0]))) == (5,), "root type 0 = ({1},{a 5-cycle})")

    # (ii) rules
    mult = {}
    bad = []
    shapes = {}
    for i, t in enumerate(types):
        for gate in ("and", "or"):
            r = t[gate]
            c0, c1 = r["children"]
            if not (0 <= c0 < nt and 0 <= c1 < nt):
                bad.append((i, gate, "child out of range")); continue
            maps = []; m = [0, 0]
            for w in r["word"]:
                aut = tuple(w["aut"]); const = tuple(w["const"])
                if sorted(aut) != [0, 1, 2, 3, 4] or const not in A5SET or w["slot"] not in (0, 1):
                    bad.append((i, gate, "bad word entry"))
                maps.append((w["slot"], affine(aut, w["invert"], const)))
                m[w["slot"]] += 1
            mult[(i, gate)] = tuple(m)
            shape = "".join(("x" if w["slot"] == 0 else "y") + ("'" if w["invert"] else "") for w in r["word"])
            shapes[shape] = shapes.get(shape, 0) + 1
            okr = m[0] >= 1 and m[1] >= 1
            for a in K[c0] | T[c0]:
                for b in K[c1] | T[c1]:
                    val = ID
                    for slot, f in maps:
                        val = mul(val, f(a if slot == 0 else b))
                    if gate == "and":
                        want_T = (a in T[c0]) and (b in T[c1])
                    else:
                        want_T = (a in T[c0]) or (b in T[c1])
                    okr &= (val in T[i]) if want_T else (val in K[i])
            if not okr:
                bad.append((i, gate, "rule violated"))
    check(not bad, "all %d AND-rules and %d OR-rules valid by enumeration of all child values%s" % (nt, nt, "" if not bad else " -- violations: %s" % bad[:10]))
    from collections import Counter
    print("   multiplicity patterns:", dict(Counter(mult.values())))
    print("   word shapes (x' = inverted occurrence):", shapes)

    # (iii) certificate
    cert = D["certificate"]
    lam = Fr(cert["lambda"]); v = [Fr(s) for s in cert["v"]]
    check(len(v) == nt and all(x >= 1 for x in v), "v has %d rational entries, all >= 1" % nt)
    worst = None
    okc = True
    for i, t in enumerate(types):
        for gate in ("and", "or"):
            c0, c1 = t[gate]["children"]; m = mult[(i, gate)]
            lhs = m[0] * v[c0] + m[1] * v[c1]
            okc &= lhs <= lam * v[i]
            slack = float(1 - lhs / (lam * v[i]))
            if worst is None or slack < worst:
                worst = slack
    check(okc, "sum_j mult_j v[child_j] <= lambda v[type] for all types and both gates (exact rationals); min relative slack %.3e" % worst)
    print("   lambda = %s = %.9f, log2(lambda) = %.9f, v_root = %.10f, max v = %.6f" % (lam, float(lam), math.log2(float(lam)), float(v[0]), float(max(v))))
    # growth rate actually achieved by the max-recursion (lower limit of what this system gives)
    Wd = [1] * nt
    table = {}
    for d in range(1, 41):
        Wd = [max(mult[(i, g)][0] * Wd[types[i][g]["children"][0]] + mult[(i, g)][1] * Wd[types[i][g]["children"][1]] for g in ("and", "or")) for i in range(nt)]
        table[d] = Wd[0]
        if d == 39: w39 = Wd[0]
    print("   worst-case root lengths d=1..12:", [table[d] for d in range(1, 13)])
    print("   growth ratio W(40)/W(39) = %.6f (log2 = %.6f)" % (table[40] / w39, math.log2(table[40] / w39)))
    okb = all(table[d] <= float(v[0]) * float(lam) ** d * (1 + 1e-12) for d in range(1, 41))
    check(okb, "worst-case root length <= v_root * lambda^d for d <= 40 (consistency with the certificate)")

    # (iii) explicit programs for explicit formulas, all inputs
    memo_leaf_rng = random.Random(7)

    def prog(i, F):
        if F[0] == "lit":
            g = memo_leaf_rng.choice(sorted(T[i])); h = memo_leaf_rng.choice(sorted(K[i]))
            return [(F[1], h, g)] if F[2] else [(F[1], g, h)]       # negated literal: swap
        r = types[i][F[0]]
        P0 = prog(r["children"][0], F[1]); P1 = prog(r["children"][1], F[2])
        P = []
        for w in r["word"]:
            P += transform(P0 if w["slot"] == 0 else P1, w)
        return P

    def length(i, F):
        if F[0] == "lit":
            return 1
        r = types[i][F[0]]; m = mult[(i, F[0])]
        return m[0] * length(r["children"][0], F[1]) + m[1] * length(r["children"][1], F[2])

    Kmask = np.zeros((nt, 60), dtype=bool); Tmask = np.zeros((nt, 60), dtype=bool)
    for i in range(nt):
        for p in K[i]: Kmask[i, IDX[p]] = True
        for p in T[i]: Tmask[i, IDX[p]] = True

    def test(i, F, n):
        P = prog(i, F)
        if len(P) != length(i, F):
            return False
        vals = eval_general(P, n)
        tr = truth(F, n)
        return bool(Tmask[i][vals[tr]].all()) and bool(Kmask[i][vals[~tr]].all())

    t0 = time.time()
    ok1 = True; cnt = 0
    for i in range(nt):
        for gate in ("and", "or"):
            for s0 in (False, True):
                for s1 in (False, True):
                    ok1 &= test(i, (gate, ("lit", 0, s0), ("lit", 1, s1)), 2); cnt += 1
                    ok1 &= test(i, (gate, ("lit", 0, s0), ("lit", 0, s1)), 1); cnt += 1     # shared variable
    check(ok1, "every type: all depth-1 formulas (both gates, all signs; distinct variables and one shared variable): %d formulas, all inputs" % cnt)
    ok2 = True; cnt = 0
    for i in range(nt):
        for gs in itertools.product(("and", "or"), repeat=3):
            for rep in range(2):
                signs = [(rep == 1 and rng.random() < 0.5) for _ in range(4)]
                F = complete(2, iter(gs), iter([(q, signs[q]) for q in range(4)]))
                ok2 &= test(i, F, 4); cnt += 1
    check(ok2, "every type: all 8 gate patterns of depth 2 (positive literals and random signs): %d formulas, all inputs" % cnt)
    ok3 = True; cnt = 0; maxlen = 0
    for gs in itertools.product(("and", "or"), repeat=7):
        for rep in range(2):
            signs = [(rep == 1 and rng.random() < 0.5) for _ in range(8)]
            F = complete(3, iter(gs), iter([(q, signs[q]) for q in range(8)]))
            ok3 &= test(0, F, 8); cnt += 1
            maxlen = max(maxlen, length(0, F))
    check(ok3, "root: all 128 gate patterns of depth 3 on 8 variables (positive and random signs): %d formulas, all 256 inputs; max length %d" % (cnt, maxlen))
    # root value is exactly 1 / the fixed 5-cycle (follows from the type, re-checked on one example)
    ok4 = True; cnt = 0; maxlen = 0
    specials = [["and"] * 15, ["or"] * 15]
    # alternating by level (preorder gate list for depth 4)
    def alt(first):
        out = []
        def rec(d, g):
            if d == 0: return
            out.append(g); o = "or" if g == "and" else "and"
            rec(d - 1, o); rec(d - 1, o)
        rec(4, first); return out
    specials += [alt("and"), alt("or")]
    nrand = 40 if heavy else 12
    for q in range(len(specials) + nrand):
        gs = specials[q] if q < len(specials) else [rng.choice(("and", "or")) for _ in range(15)]
        signs = [rng.random() < 0.5 for _ in range(16)] if q >= 2 else [False] * 16
        F = complete(4, iter(gs), iter([(j, signs[j]) for j in range(16)]))
        ok4 &= test(0, F, 16); cnt += 1
        maxlen = max(maxlen, length(0, F))
    check(ok4, "root: depth 4 on 16 variables: all-AND, all-OR, both alternating, %d random formulas with random signs; all 65536 inputs; max length %d (worst-case bound %d)" % (nrand, maxlen, table[4]))
    ok5 = True; cnt = 0
    for q in range(6 if heavy else 2):
        gs = [rng.choice(("and", "or")) for _ in range(31)]
        leaves = [(rng.randrange(12), rng.random() < 0.5) for _ in range(32)]
        F = complete(5, iter(gs), iter(leaves))
        ok5 &= test(0, F, 12); cnt += 1
    check(ok5, "root: %d random formulas of depth 5 with repeated variables (32 leaves over 12 variables), all 4096 inputs" % cnt)
    # a few random non-root types at depth 3
    ok6 = True
    for q in range(60):
        i = rng.randrange(nt)
        gs = [rng.choice(("and", "or")) for _ in range(7)]
        F = complete(3, iter(gs), iter([(j, rng.random() < 0.5) for j in range(8)]))
        ok6 &= test(i, F, 8)
    check(ok6, "random types: 60 random formulas of depth 3, all inputs")
    print("   (program tests took %.1fs)" % (time.time() - t0))
    return D, types, K, T, mult, table, lam, v


if __name__ == "__main__":
    files = sys.argv[1:]
    if not files:
        # ---------------- 137-type system ----------------
        D, types, K, T, mult, table, lam, v = run_file("../data/types_formula.json")
        print("-- claims of Theorem 'formula' and of the formula table --")
        check(lam == Fr(1662771, 500000), "lambda = 1662771/500000")
        check(abs(math.log2(float(lam)) - 1.733589) < 1e-6 and math.log2(float(lam)) < 1.7336, "log2(lambda) = 1.733589... < 1.7336")
        check(v[0] < Fr(2048, 1000), "v_root = %.10f < 2.048" % float(v[0]))
        paper = {2: 14, 4: 156, 6: 1704, 8: 18928, 10: 209568, 12: 2316480}
        for d, val in paper.items():
            check(table[d] == val, "worst case depth %d: %d (paper %d)" % (d, table[d], val))
        cols = {2: (16, 12), 4: (256, 152), 6: (4096, 1866), 8: (65536, 22979), 10: (1048576, 282913), 12: (16777216, 3483244)}
        for d, (b4, cl) in cols.items():
            check(4 ** d == b4 and round((2 ** d) ** 1.811) == cl, "table columns d=%d: 4^d=%d, s^1.811=%.1f (paper %d)" % (d, 4 ** d, (2 ** d) ** 1.811, cl))
        # ---------------- 207-type system ----------------
        D, types, K, T, mult, table, lam, v = run_file("../data/types_formula_long.json", heavy=False)
        print("-- claims for the 207-type system --")
        check(len(types) == 207, "207 types")
        check(lam == Fr(830679, 250000), "lambda = 830679/250000 = %.6f" % float(lam))
        check(abs(math.log2(float(lam)) - 1.732363) < 1e-6, "log2(lambda) = %.7f (claimed 1.732363)" % math.log2(float(lam)))
        # ---------------- small system ----------------
        D, types, K, T, mult, table, lam, v = run_file("../data/types_formula_small.json")
        print("-- claims of Theorem 'fsmall' --")
        for i in range(5):
            print("   t%d: K %s, T %s" % (i, describe(K[i]), describe(T[i])))
        costs = {i: {g: (types[i][g]["children"], mult[(i, g)]) for g in ("and", "or")} for i in range(5)}
        want = {0: {"and": {0: 2, 1: 2}, "or": {0: 2, 1: 2}}, 4: {"and": {0: 2, 1: 2}, "or": {0: 2, 1: 2}},
                1: {"and": {2: 2, 0: 1}, "or": {3: 2, 0: 1}}, 2: {"and": {2: 2, 0: 1}, "or": {4: 1, 1: 1}},
                3: {"and": {4: 1, 1: 1}, "or": {3: 2, 0: 1}}}
        okt = True
        for i in range(5):
            for g in ("and", "or"):
                ch, m = costs[i][g]
                got = {}
                for c_, m_ in zip(ch, m):
                    got[c_] = got.get(c_, 0) + m_
                okt &= (got == want[i][g])
                print("   t%d %-3s: children %s mult %s  word %s" % (i, g, ch, m, "".join(("x" if w["slot"] == 0 else "y") + ("'" if w["invert"] else "") for w in types[i][g]["word"])))
        check(okt, "rules/costs of the five types match the table in the proof of Theorem 'fsmall'")
        check(len(K[1]) == 5 and describe(K[1])[1] == "subgroup" and len(K[2]) == 10 and describe(K[2])[1] == "subgroup"
              and len(K[3]) == 10 and describe(K[3])[1] != "subgroup" and len(K[4]) == 2 and describe(K[4])[1] == "subgroup" and len(K[0]) == 1,
              "t0 absolute; K(t1)=Z5; K(t2)=D5 (subgroup of order 10); K(t3) a 10-element non-subgroup; K(t4)=Z2")
        try:
            import sympy as sp
            r2 = sp.sqrt(2)
            vv = {0: r2, 1: 1, 2: 1, 3: 1, 4: r2}; lm = 2 + r2
            oks = True
            for i in range(5):
                for g in ("and", "or"):
                    ch, m = costs[i][g]
                    lhs = m[0] * vv[ch[0]] + m[1] * vv[ch[1]]
                    diff = sp.simplify(lm * vv[i] - lhs)
                    oks &= bool(diff >= 0)
                    print("   t%d %-3s: lambda*v - sum = %s" % (i, g, diff))
            check(oks, "exact (sympy): with v=(sqrt2,1,1,1,sqrt2), lambda=2+sqrt2 all inequalities of Lemma 'balanced recursion' hold")
            x = math.log2(2 + math.sqrt(2))
            check(1.77155 < x < 1.77156, "log2(2+sqrt2) = %.7f lies in (1.77155, 1.77156)" % x)
            print("   NOTE: the paper prints 1.77156; the correctly rounded value is 1.77155 (as an upper bound 1.77156 is still true)")
            okb = all(table[d] <= math.sqrt(2) * (2 + math.sqrt(2)) ** d * (1 + 1e-12) for d in range(1, 41))
            check(okb, "small system: worst-case root length <= sqrt2 (2+sqrt2)^d for d <= 40; values d=1..8: %s" % [table[d] for d in range(1, 9)])
        except ImportError:
            print("   sympy not available: sqrt2 inequalities NOT checked symbolically")
    else:
        for f in files:
            run_file(f)
    print("ALL B2 CHECKS PASSED" if ALL_OK else "SOME B2 CHECK FAILED")
