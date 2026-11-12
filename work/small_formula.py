"""Smallest closed formula system met along the search: stop as soon as lambda <= 2 + sqrt(2)."""
import sys, os, math, pickle
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'code'))
from fextract import *
fam = Family(); S = FSys(fam)
for j in fam.ABS: S.add(j)
v = None
for rnd in range(200):
    v, lam = S.iterate(v, 1.5, 200, 1e-7)
    pol, frontier = S.policy(v, 1.5)
    vr, lamr = S.iterate(None, 1.0, 600, 1e-11)
    polr, _ = S.policy(vr, 1.0)
    if lamr <= 2 + math.sqrt(2) + 1e-6:
        break
    for j in frontier: S.add(j)
print("round", rnd, "lambda", lamr, "log2", math.log2(lamr), "policy types", len(polr))
lam, v, order, system = extract(S)
export(fam, order, system, sys.argv[1])
def cyc(e):
    p = G.elems[e]; seen = set(); out = ""
    for i in range(5):
        if i not in seen and p[i] != i:
            c = [i]; seen.add(i); j = p[i]
            while j != i: c.append(j); seen.add(j); j = p[j]
            out += "(" + "".join(str(x + 1) for x in c) + ")"
    return out or "1"
for i, j in enumerate(order):
    K, T = fam.sets(j)
    print(f"t{i}: K = {{{', '.join(cyc(e) for e in np.flatnonzero(K))}}}  T = {{{', '.join(cyc(e) for e in np.flatnonzero(T))}}}  v={v[j]/v[order[0]]:.4f}")
    for gname, (ch, occ) in zip(("AND", "OR "), system[j]):
        w = " . ".join(f"{'xy'[sl]}[{'inv ' if a//NE>=NA else ''}aut={''.join(str(q+1) for q in G.over[(a//NE)%NA])} c={cyc(a%NE)}]" for sl, a in occ)
        print(f"     {gname}: x=t{order.index(ch[0])}, y=t{order.index(ch[1])}:  {w}")
