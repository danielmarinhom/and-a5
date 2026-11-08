import sys, time
import os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from gadgets2 import *
from exponent2 import growth
roots = [(ONE, classmask((5,))), (ONE, classmask((3,1,1))), (ONE, classmask((2,2,1)))]
def pstar(fam):
    lo, hi = 0.5, 3.0
    for _ in range(30):
        mid = (lo+hi)/2
        if growth(fam.types, fam.rules, mid, iters=120) >= 1: lo = mid
        else: hi = mid
    return 1 + 1/lo
name, rules, cap = sys.argv[1], tuple(sys.argv[2].split(',')), int(sys.argv[3])
t0 = time.time()
fam = build_family(roots, cap=cap, use_rules=rules, verbose=False)
nexp = sum(1 for r in fam.rules if r)
C, ch = dp(fam, 256)
root = fam.get(ONE, classmask((5,)))[0]
print(f"{name}: types {len(fam.types)} expanded {nexp}  p*={pstar(fam):.5f}  L(64)={C[root,64]} L(256)={C[root,256]}  ({time.time()-t0:.0f}s)", flush=True)
