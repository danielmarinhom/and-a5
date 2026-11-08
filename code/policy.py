"""Extract the optimal stationary policy from the gadget family, describe it, and certify its exponent."""
import sys, pickle, collections, math
import numpy as np
import os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from gadgets import *
from exponent import growth, rule_children

cap = int(sys.argv[1]) if len(sys.argv) > 1 else 10000
FIVEm = classmask((5,))
roots = [(ONE, FIVEm), (ONE, classmask((3, 1, 1))), (ONE, classmask((2, 2, 1)))]
fam = build_family(roots, cap=cap, verbose=False)
root = fam.get(ONE, FIVEm)[0]
lo, hi = 0.8, 3.0
for _ in range(40):
    mid = (lo + hi) / 2
    if growth(fam.types, fam.rules, mid, iters=150) >= 1:
        lo = mid
    else:
        hi = mid
qstar = lo
print(f"q* = {qstar:.6f}, p* = {1 + 1/qstar:.6f}")
lam, x, pol = growth(fam.types, fam.rules, qstar, iters=600, ret=True)
reach = []
seen = set()
stack = [root]
while stack:
    j = stack.pop()
    if j in seen or pol.get(j) is None:
        continue
    seen.add(j)
    reach.append(j)
    for c, m in rule_children(pol[j]):
        stack.append(c)
reach.sort()

# subgroup identification
def subgroup_name(K):
    els = [int(e) for e in np.flatnonzero(K)]
    S = set(els)
    closed = all(G.m(a, b) in S for a in els for b in els)
    cls = collections.Counter(G.ctype(e) for e in els)
    nm = {1: '1', 3: 'Z3', 4: 'V4', 5: 'Z5', 6: 'S3', 10: 'D5', 12: 'A4', 60: 'A5'}
    if closed:
        return f"subgroup {nm.get(len(els), len(els))}"
    return f"non-subgroup set of size {len(els)}"

def classes(T):
    c = collections.Counter(G.ctype(int(e)) for e in np.flatnonzero(T))
    names = {(5,): '5cyc', (3, 1, 1): '3cyc', (2, 2, 1): 'inv', (1, 1, 1, 1, 1): 'id'}
    return ", ".join(f"{v} {names[k]}" for k, v in sorted(c.items()))

name = {j: f"t{i}" for i, j in enumerate(reach)}
print(f"\npolicy restricted to the {len(reach)} types reachable from the root:")
for j in reach:
    K, T = fam.types[j]
    r = pol[j]
    ch = ", ".join(f"{name[c]}x{m}" for c, m in rule_children(r))
    el = G.ctype(r[1]) if r[0] != 'abs' else ''
    print(f"  {name[j]:>4}: K={subgroup_name(K)} [{classes(K)}]; T: {classes(T)} | rule {r[0]} {el} -> {ch} | x={x[j]:.4f}")

# certificate: restricted linear system M_q on reach, check spectral radius
def Mq(q):
    idx = {j: i for i, j in enumerate(reach)}
    M = np.zeros((len(reach), len(reach)))
    for j in reach:
        for c, m in rule_children(pol[j]):
            M[idx[j], idx[c]] += m ** (-q)
    return M

for q in (qstar - 1e-3, qstar, qstar + 1e-3):
    ev = max(abs(np.linalg.eigvals(Mq(q))))
    print(f"q={q:.5f}  p={1+1/q:.5f}  spectral radius of policy matrix = {ev:.6f}")
pickle.dump({'reach': reach, 'pol': {j: pol[j] for j in reach}, 'types': {j: fam.types[j] for j in reach},
             'qstar': qstar, 'root': root}, open('policy.pkl', 'wb'))
