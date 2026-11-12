import sys, os, time, random
os.environ['PAPR_GROUP'] = sys.argv[1] if len(sys.argv) > 1 else 'S5'
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'code'))
import numpy as np
from tsys_g import *
t0 = time.time()
fam = Family()
print(GROUP, "NE", NE, "NS", NS, "classes", CLSNAME, "root class", ROOTCLS, "ABS", fam.ABS)
rng = np.random.default_rng(1)
for trial in range(150):
    nk, nt = rng.integers(1, 20), rng.integers(1, 20)
    perm = rng.permutation(NE)
    K = np.zeros(NE, bool); K[perm[:nk]] = True
    T = np.zeros(NE, bool); T[perm[nk:nk + nt]] = True
    j, a = fam.get(mask_of(K), mask_of(T))
    Kr, Tr = fam.sets(j); p = aff_perm(a)
    Ki = np.zeros(NE, bool); Ki[p[np.flatnonzero(Kr)]] = True
    Ti = np.zeros(NE, bool); Ti[p[np.flatnonzero(Tr)]] = True
    assert (Ki == K).all() and (Ti == T).all() and Kr[ID]
    b = int(rng.integers(0, NS * NE)); pb = aff_perm(b)
    K2 = np.zeros(NE, bool); K2[pb[np.flatnonzero(K)]] = True
    T2 = np.zeros(NE, bool); T2[pb[np.flatnonzero(T)]] = True
    assert fam.get(mask_of(K2), mask_of(T2))[0] == j
print("canonical form consistent under random affine maps", f"{time.time()-t0:.1f}s")
fam = Family()
random.seed(0); nchk = 0
for j in range(0, 30):
    if j >= len(fam): break
    t1 = time.time(); R = expand(fam, j); K, T = fam.sets(j)
    if j < 10: print("type", j, "|K|", K.sum(), "|T|", T.sum(), "rules", len(R), "types", len(fam), f"{time.time()-t1:.2f}s", np.bincount(R[:, 4], minlength=len(TEMPLATES)) if len(R) else "")
    for r in random.sample(list(R), min(4, len(R))):
        occ = rule_detail(fam, j, int(r[4]), int(r[0]), int(r[1]))
        assert check_rule_sets(K, T, [fam.sets(int(r[0])), fam.sets(int(r[1]))], occ), (j, r)
        nchk += 1
print("checked", nchk, "random rules exhaustively: all valid; types", len(fam), f"{time.time()-t0:.1f}s")
