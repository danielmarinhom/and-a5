"""Run the guided search, extract the optimal closed system of types (one rule per type), inline
weakenings, re-check every rule by enumeration and export a self-contained JSON description.

usage: python extract_system.py out.json [f] [maxtime]
"""
import sys, os, json, math, pickle
from fractions import Fraction as F
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from tsearch import *


def extract(S, log=print):
    fam = S.fam
    qp, xp = S.qstar(1.0, None)
    pol, frontier = S.policy(qp, xp, 1.0)
    assert not frontier
    root = fam.ABS[ROOTCLS]

    def resolve(j):
        """(final type, affine a): a(rep of final) is inside rep of j; final has a split rule."""
        a = AFF_ID
        while pol[j][0] != 'split':
            if pol[j][0] == 'weak':
                c = fam.ABS[pol[j][1]]
                b = weak_detail(fam, j, pol[j][1])
            else:
                c = pol[j][1]
                b = sub_affine(fam.K[c], fam.T[c], fam.K[j], fam.T[j])
                assert b >= 0
            a = aff_comp(a, b)
            j = c
        return j, a

    system = {}
    stack = [root]
    while stack:
        j = stack.pop()
        if j in system:
            continue
        assert pol[j][0] == 'split', "root must have a split rule"
        c0, c1, e0, e1, ti = pol[j][1]
        occ = rule_detail(fam, j, ti, c0, c1)
        res = [resolve(c0), resolve(c1)]
        occ2 = [(sl, aff_comp(a, res[sl][1])) for sl, a in occ]
        ch = [res[0][0], res[1][0]]
        K, T = fam.sets(j)
        assert check_rule_sets(K, T, [fam.sets(c) for c in ch], occ2), j
        system[j] = (TEMPLATES[ti][0], ch, occ2)
        stack.extend(ch)
    order = [root] + sorted(k for k in system if k != root)
    return qp, xp, order, system


def export(fam, order, system, path, extra=None):
    idx = {j: i for i, j in enumerate(order)}
    perm = lambda e: [int(v) for v in G.elems[e]]
    types = []
    for j in order:
        name, ch, occ = system[j]
        K, T = fam.sets(j)
        word = []
        for sl, a in occ:
            s, c = a // NE, a % NE
            word.append({"slot": sl, "aut": [int(v) for v in G.over[s % NA]], "invert": bool(s >= NA),
                         "const": perm(c)})
        types.append({"id": idx[j], "K": [perm(e) for e in np.flatnonzero(K)],
                      "T": [perm(e) for e in np.flatnonzero(T)], "rule": name,
                      "children": [idx[c] for c in ch], "word": word})
    doc = {"convention":
           "Permutations p of {0..4} are lists with p[j] = image of j; (p*q)(j) = p(q(j)). "
           "A program is a list of instructions (variable, g, h): value g if the variable is 1, else h; "
           "the value of the program is the product of the instruction values in order. "
           "Type (K,T): value in K on every input that is not all-ones, in T on the all-ones input. "
           "A rule builds a program of the type from programs P_0, P_1 of the children types on two "
           "disjoint blocks of variables: its value is the product over the entries of 'word' of "
           "aut * v^e * aut^-1 * const, where v is the value of P_slot, e = -1 if invert else +1. "
           "On programs this is realised as follows: replace both elements g, h of every instruction of P_slot "
           "by aut*g^e*aut^-1 and aut*h^e*aut^-1, reverse the order of the instructions if invert, and then "
           "multiply both elements of the (new) last instruction by const on the right. "
           "A one-variable program exists for every type. "
           "Type 0 is the root: K = {identity}, T = {one 5-cycle}.",
           "group": GROUP, "types": types}
    if extra:
        doc.update(extra)
    json.dump(doc, open(path, 'w'), indent=1)


if __name__ == '__main__':
    out = sys.argv[1]
    f = float(sys.argv[2]) if len(sys.argv) > 2 else 3.0
    maxtime = float(sys.argv[3]) if len(sys.argv) > 3 else 600
    S, q, x = run(f, maxtime, None, log=lambda s: print(s, flush=True))
    qp, xp, order, system = extract(S)
    fam = S.fam
    print(f"q* = {qp:.7f}  exponent {1+1/qp:.7f}  u* = {2**-qp:.8f};  closed system: {len(order)} types")
    for i, j in enumerate(order):
        name, ch, occ = system[j]
        m = [sum(1 for sl, _ in occ if sl == k) for k in (0, 1)]
        print(f"  t{i:<2} {describe(fam, j)}  {name:5s} -> t{order.index(ch[0])}x{m[0]}, t{order.index(ch[1])}x{m[1]}")
    export(fam, order, system, out)
    print("wrote", out)
