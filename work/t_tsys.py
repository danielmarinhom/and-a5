import sys, os, time, random
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'code'))
import numpy as np
from tsys import *
t0 = time.time()
fam = Family()
print("init", time.time() - t0, "types", len(fam), "ABS", fam.ABS)
rng = np.random.default_rng(1)
# 1. canonical form consistency under random affine maps
for trial in range(300):
    nk, nt = rng.integers(1, 20), rng.integers(1, 20)
    perm = rng.permutation(NE)
    K = np.zeros(NE, bool); K[perm[:nk]] = True
    T = np.zeros(NE, bool); T[perm[nk:nk + nt]] = True
    j, a = fam.get(mask_of(K), mask_of(T))
    Kr, Tr = fam.sets(j)
    p = aff_perm(a)
    Ki = np.zeros(NE, bool); Ki[p[np.flatnonzero(Kr)]] = True
    Ti = np.zeros(NE, bool); Ti[p[np.flatnonzero(Tr)]] = True
    assert (Ki == K).all() and (Ti == T).all()
    assert Kr[ID]
    b = int(rng.integers(0, NS * NE)); pb = aff_perm(b)
    K2 = np.zeros(NE, bool); K2[pb[np.flatnonzero(K)]] = True
    T2 = np.zeros(NE, bool); T2[pb[np.flatnonzero(T)]] = True
    j2, a2 = fam.get(mask_of(K2), mask_of(T2))
    assert j2 == j
print("canon ok; types", len(fam), time.time() - t0)
fam = Family()
for j in list(fam.ABS):
    t1 = time.time()
    R = expand(fam, j)
    print("expanded abs", j, "rules", len(R), "types now", len(fam), f"{time.time()-t1:.2f}s",
          "by template", np.bincount(R[:, 4], minlength=len(TEMPLATES)))
# expand a few more and check random rules exhaustively
random.seed(0)
nchk = 0
for j in range(3, 40):
    t1 = time.time()
    R = expand(fam, j)
    K, T = fam.sets(j)
    if j < 12:
        print("type", j, "|K|", K.sum(), "|T|", T.sum(), "rules", len(R), "types", len(fam), f"{time.time()-t1:.2f}s",
              np.bincount(R[:, 4], minlength=len(TEMPLATES)))
    for r in random.sample(list(R), min(6, len(R))):
        occ = rule_detail(fam, j, int(r[4]), int(r[0]), int(r[1]))
        assert check_rule_sets(K, T, [fam.sets(int(r[0])), fam.sets(int(r[1]))], occ), (j, r)
        nchk += 1
print("checked", nchk, "random rules exhaustively: all valid;  types", len(fam), time.time() - t0)
