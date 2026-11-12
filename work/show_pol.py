import sys, os, pickle, collections
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'code'))
from tsearch import *
S, q, x = pickle.load(open(sys.argv[1], 'rb'))
fam = S.fam
qp, xp = S.qstar(1.0, None)
pol, _ = S.policy(qp, xp, 1.0)
print(f"q*={qp:.6f} p*={1+1/qp:.6f} u={2**-qp:.6f}; policy types {len(pol)}")
nm = {j: f"t{i}" for i, j in enumerate(pol)}
def cls(mask):
    c = collections.Counter(int(CLS3[e]) for e in np.flatnonzero(bool_of(mask)))
    return "/".join(f"{c.get(k,0)}" for k in (-1, 0, 1, 2))
for j, r in pol.items():
    K, T = fam.sets(j)
    if r[0] == 'weak':
        print(f"{nm[j]:>4} {describe(fam,j)} K[id/inv/3/5]={cls(fam.K[j])} T={cls(fam.T[j])} x={xp[j]:.4f}  weak -> {nm[fam.ABS[r[1]]]}")
    else:
        c0, c1, e0, e1, ti = r[1]
        print(f"{nm[j]:>4} {describe(fam,j)} K[id/inv/3/5]={cls(fam.K[j])} T={cls(fam.T[j])} x={xp[j]:.4f}  {TEMPLATES[ti][0]:5s} -> {nm[c0]}x{1<<e0}, {nm[c1]}x{1<<e1}")
