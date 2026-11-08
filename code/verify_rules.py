"""Check, by explicit enumeration in A5, that every rule of an extracted policy is valid:
the child requirements (after undoing the canonicalising automorphism) satisfy the set inclusions
that make the composed program meet the parent's type.  Also exports a human-readable JSON."""
import sys, json, pickle
import numpy as np
import os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from gadgets import *
from exponent import rule_children

pkl = sys.argv[1] if len(sys.argv) > 1 else 'policy.pkl'
cap = int(sys.argv[2]) if len(sys.argv) > 2 else 10000
out_json = sys.argv[3] if len(sys.argv) > 3 else 'types17.json'
fam = build_family([(ONE, classmask((5,))), (ONE, classmask((3, 1, 1))), (ONE, classmask((2, 2, 1)))],
                   cap=cap, verbose=False)
P = pickle.load(open(pkl, 'rb'))
reach, pol = P['reach'], P['pol']
idx = {j: i for i, j in enumerate(reach)}


def S(mask):
    return set(int(e) for e in np.flatnonzero(mask))


def requirement(jc, u):
    """the actual requirement (K, T) = image of canonical type jc under automorphism u^{-1}"""
    Kc, Tc = fam.types[jc]
    inv_u = AUTINV[u]
    return set(int(inv_u[e]) for e in np.flatnonzero(Kc)), set(int(inv_u[e]) for e in np.flatnonzero(Tc))


def mul(a, b):
    return int(MUL[a, b])


def conj(x, q):
    return int(CONJ[x, q])


def comm(x, w):
    return int(COMM[x, w])


ok_all = True
export = []
for j in reach:
    K, T = (S(m) for m in fam.types[j])
    assert ID in K and T and not (K & T), j
    r = pol[j]
    kind = r[0]
    checks = []
    if kind == 'conj':
        _, q, jg, ug, jq, uq = r
        Kg, Tg = requirement(jg, ug)
        KQ, TQ = requirement(jq, uq)
        checks += [q in K, q != ID, KQ == {ID}, TQ == {q},
                   all(conj(x, q) in K for x in Kg), all(conj(y, q) in T for y in Tg),
                   ID in Kg, bool(Tg), not (Kg & Tg)]
        el = q
    elif kind in ('rprod', 'lprod'):
        _, t, j1, u1, jq, uq = r
        K1, T1 = requirement(j1, u1)
        KQ, TQ = requirement(jq, uq)
        if kind == 'rprod':   # P = P1 . Q
            checks += [all(mul(x, t) in K for x in K1), all(mul(y, t) in T for y in T1)]
        else:                 # P = Q . P1
            checks += [all(mul(t, x) in K for x in K1), all(mul(t, y) in T for y in T1)]
        checks += [t in K, KQ == {ID}, TQ == {t}, K1 <= K, T1 <= K, ID in K1, bool(T1), not (K1 & T1)]
        el = t
    elif kind == 'comm':
        _, w, j1, u1, jw, uw = r
        K1, T1 = requirement(j1, u1)
        KW, TW = requirement(jw, uw)
        checks += [KW == {ID}, TW == {w}, ID in K,
                   all(comm(x, w) in K for x in K1), all(comm(y, w) in T for y in T1),
                   ID in K1, bool(T1), not (K1 & T1)]
        el = w
    else:
        checks += [False]
    ok = all(checks)
    ok_all &= ok
    perm = lambda e: list(G.elems[e])
    export.append({
        "type": idx[j],
        "K": [perm(e) for e in sorted(K)], "T": [perm(e) for e in sorted(T)],
        "rule": kind, "element": perm(el),
        "children": [{"type": idx[c], "multiplicity": m} for c, m in rule_children(r)],
        "rule_checked": ok})
    print(f"type {idx[j]:2d}: |K|={len(K):2d} |T|={len(T):2d} rule {kind:5s} -> {'OK' if ok else 'FAIL'}")
print("ALL RULES VALID" if ok_all else "SOME RULE FAILED")
json.dump({"convention": "permutations of {0..4}, p[j] = image of j; (p*q)(j) = p(q(j)); "
           "conj: P = g Q g^-1; rprod: P = P1 Q; lprod: P = Q P1; comm: P = P1 W P1^-1 W^-1. "
           "Children: conj -> [g, Q]; rprod/lprod -> [P1, Q]; comm -> [P1, W]. "
           "A type (K,T) means P(S) in K for proper S and P(full) in T. Children types are given up to "
           "an automorphism of A5 (conjugation by S5), which preserves all costs.",
           "types": export}, open(out_json, 'w'))
