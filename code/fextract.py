"""Extract a closed system for balanced formulas (one AND-rule and one OR-rule per type) from a
search state of fsearch.py, re-check every rule by enumeration, export JSON.

usage: python fextract.py state.pkl out.json
"""
import sys, os, json, math, pickle
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from fsearch import *

RMUL = lambda c: SID * NE + c


def post_compose(occ, b):
    """word whose value is aff(b) applied to the value of the word occ."""
    s, c = b // NE, b % NE
    o = [(sl, aff_comp(aff_of_sym(s), a)) for sl, a in occ]
    if IS_INVERTING[s]:
        o = o[::-1]
    sl, a = o[-1]
    o[-1] = (sl, aff_comp(RMUL(c), a))
    return o


def check_gate_rule(K, T, childsets, occ, gate):
    """gate 0 (AND): word in T iff all children accept; gate 1 (OR): word in K iff all children reject."""
    import itertools
    Ks = [np.flatnonzero(a) for a, b in childsets]
    Ts = [np.flatnonzero(b) for a, b in childsets]
    perms = [aff_perm(a) for _, a in occ]
    for pat in itertools.product((0, 1), repeat=2):
        g = np.meshgrid(*[Ts[i] if pat[i] else Ks[i] for i in (0, 1)], indexing='ij')
        val = np.full(g[0].shape, ID, dtype=np.int64)
        for (sl, _a), p in zip(occ, perms):
            val = MUL[val, p[g[sl]]]
        acc = all(pat) if gate == 0 else any(pat)
        if not (T[val].all() if acc else K[val].all()):
            return False
    return True


def extract(S):
    fam = S.fam
    v, lam = S.iterate(None, 1.0, 3000, 1e-13)
    pol, frontier = S.policy(v, 1.0, closed=True)
    assert not frontier

    def and_rule(j):
        kind, data = pol[j][0]
        if kind == 'split':
            c0, c1, e0, e1, ti = data
            return [c0, c1], rule_detail(fam, j, ti, c0, c1)
        b = weak_detail(fam, j, data)
        ch, occ = and_rule(fam.ABS[data])
        return ch, post_compose(occ, b)

    def or_rule(j):
        kind, data = pol[j][1]
        if kind == 'split':
            c0s, c1s, e0, e1, ti = data
            d = S.dual_of(j)
            c0, c1 = S.dual_of(c0s), S.dual_of(c1s)
            occ = rule_detail(fam, d, ti, c0, c1)
            bs = []
            for c, cs in ((c0, c0s), (c1, c1s)):
                jj, b = fam.get(fam.T[c], fam.K[c])
                assert jj == cs
                bs.append(b)
            occ = [(sl, aff_comp(a, bs[sl])) for sl, a in occ]
            jj, b = fam.get(fam.T[j], fam.K[j])
            assert jj == d
            return [c0s, c1s], post_compose(occ, b)
        b = weak_detail(fam, j, data)
        ch, occ = or_rule(fam.ABS[data])
        return ch, post_compose(occ, b)

    root = fam.ABS[ROOTCLS]
    system = {}
    stack = [root]
    while stack:
        j = stack.pop()
        if j in system:
            continue
        K, T = fam.sets(j)
        rules = []
        for gate, fn in ((0, and_rule), (1, or_rule)):
            ch, occ = fn(j)
            assert check_gate_rule(K, T, [fam.sets(c) for c in ch], occ, gate), (j, gate)
            rules.append((ch, occ))
            stack.extend(ch)
        system[j] = rules
    order = [root] + sorted(k for k in system if k != root)
    return lam, v, order, system


def export(fam, order, system, path):
    idx = {j: i for i, j in enumerate(order)}
    perm = lambda e: [int(x) for x in G.elems[e]]

    def word(occ):
        return [{"slot": sl, "aut": [int(x) for x in G.over[(a // NE) % NA]], "invert": bool(a // NE >= NA),
                 "const": perm(a % NE)} for sl, a in occ]
    types = []
    for j in order:
        K, T = fam.sets(j)
        (cha, occa), (cho, occo) = system[j]
        types.append({"id": idx[j], "K": [perm(e) for e in np.flatnonzero(K)], "T": [perm(e) for e in np.flatnonzero(T)],
                      "and": {"children": [idx[c] for c in cha], "word": word(occa)},
                      "or": {"children": [idx[c] for c in cho], "word": word(occo)}})
    doc = {"convention":
           "Permutations p of {0..4}: p[j] = image of j; (p*q)(j) = p(q(j)). A program is a list of "
           "instructions (variable, g, h): value g if the variable is 1, else h; the program value is the "
           "product of the instruction values in order. A program has type (K,T) for a Boolean function f "
           "if its value is in K when f=0 and in T when f=1. For f = f_0 AND f_1 (rule 'and') or "
           "f = f_0 OR f_1 (rule 'or'), with programs P_0, P_1 of the children types for f_0, f_1, the "
           "program is the concatenation over 'word' of P_slot transformed so that its value v becomes "
           "aut * v^e * aut^-1 * const (e = -1 if invert). On programs this is realised as follows: replace "
           "both elements g, h of every instruction of P_slot by aut*g^e*aut^-1 and aut*h^e*aut^-1, reverse the "
           "order of the instructions if invert, and then multiply both elements of the (new) last instruction "
           "by const on the right. Literals x, not x have one-instruction "
           "programs of every type. Type 0 is the root: K = {identity}, T = {a 5-cycle}.",
           "group": GROUP, "types": types}
    json.dump(doc, open(path, 'w'), indent=1)


if __name__ == '__main__':
    S, v = pickle.load(open(sys.argv[1], 'rb'))
    lam, v, order, system = extract(S)
    print(f"lambda = {lam:.8f}  exponent log2(lambda) = {math.log2(lam):.6f}; closed system: {len(order)} types")
    export(S.fam, order, system, sys.argv[2])
    print("wrote", sys.argv[2])
