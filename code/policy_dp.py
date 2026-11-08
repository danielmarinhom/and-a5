"""DP + explicit construction using ONLY the extracted 17-type policy; brute-force verification."""
import sys, pickle, math, time
import numpy as np
import os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from gadgets import *
from exponent import rule_children

cap = 10000
FIVEm = classmask((5,))
roots = [(ONE, FIVEm), (ONE, classmask((3, 1, 1))), (ONE, classmask((2, 2, 1)))]
fam = build_family(roots, cap=cap, verbose=False)
P = pickle.load(open('policy.pkl', 'rb'))
reach, pol, root = P['reach'], P['pol'], P['root']
assert root == fam.get(ONE, FIVEm)[0]
# restrict rules
for j in range(len(fam.rules)):
    fam.rules[j] = [pol[j]] if j in pol else []
N = int(sys.argv[1]) if len(sys.argv) > 1 else 1024
t0 = time.time()
C, choice = dp(fam, N)
print(f"restricted DP done ({time.time()-t0:.1f}s)")
for n in [2, 3, 4, 5, 6, 8, 16, 32, 64, 128, 256, 512, 1024, 2048, 4096]:
    if n <= N:
        print(f"n={n:5d}  policy length {C[root, n]:9d}   n^2={n*n:9d}")
# local slopes
ns = [64, 128, 256, 512, 1024, 2048, 4096]
for a, b in zip(ns, ns[1:]):
    if b <= N:
        print(f"slope {a}->{b}: {math.log(C[root, b] / C[root, a]) / math.log(b / a):.4f}")
con = Constructor(fam, C, choice)
vmax = int(sys.argv[2]) if len(sys.argv) > 2 else 18
for n in range(1, vmax + 1):
    t1 = time.time()
    prog = con.build(root, n)
    ok, out = check_AND(G, prog, n)
    assert ok and G.ctype(out) == (5,), n
    print(f"  verified n={n:2d}: length {len(prog)} ({time.time()-t1:.1f}s)", flush=True)
