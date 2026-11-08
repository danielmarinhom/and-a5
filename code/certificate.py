"""Exact rational certificate for the exponent of the extracted policy.

For a closed system of types with rules tau -> children (sigma_j, m_j), m_j in {1,2}, the cost
c_tau(n) = O(n^p) holds for p = 1 + 1/q whenever there is x > 0 with
      sum_j m_j^{-q} x_{sigma_j} >= x_tau   for every tau.
With u = 2^{-q} this reads (A + u B) x >= x, A = #children with m=1, B = #children with m=2.
"""
import sys, pickle, math
from fractions import Fraction as F
import numpy as np
import os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from exponent import rule_children

P = pickle.load(open(sys.argv[1] if len(sys.argv) > 1 else 'policy.pkl', 'rb'))
reach, pol = P['reach'], P['pol']
idx = {j: i for i, j in enumerate(reach)}
k = len(reach)
A = np.zeros((k, k), dtype=int)
B = np.zeros((k, k), dtype=int)
for j in reach:
    for c, m in rule_children(pol[j]):
        if m == 1:
            A[idx[j], idx[c]] += 1
        elif m == 2:
            B[idx[j], idx[c]] += 1
        else:
            raise ValueError
print("A (mult-1 children):\n", A)
print("B (mult-2 children):\n", B)


def rho(u):
    return max(abs(np.linalg.eigvals(A + u * B)))


lo, hi = 0.2, 0.6
for _ in range(80):
    mid = (lo + hi) / 2
    if rho(mid) < 1:
        lo = mid
    else:
        hi = mid
ustar = hi
print(f"u* = {ustar:.10f}  q* = {-math.log2(ustar):.8f}  p* = {1 + 1/(-math.log2(ustar)):.8f}")

# rational certificate slightly above u*
for digits in (4, 5):
    u = F(math.ceil(ustar * 10 ** digits) + 1, 10 ** digits)
    M = A + float(u) * B
    w, V = np.linalg.eig(M)
    i = int(np.argmax(w.real))
    x = np.abs(V[:, i].real)
    x = x / x.max()
    xr = [F(int(round(t * 10 ** 8)), 10 ** 8) for t in x]
    ok = True
    for r in range(k):
        lhs = sum(A[r, c] * xr[c] + B[r, c] * u * xr[c] for c in range(k))
        if not (lhs > xr[r] and xr[r] > 0):
            ok = False
    qv = -math.log2(float(u))
    print(f"u = {u} (= {float(u)}): exact check (A+uB)x > x strictly, x>0: {ok};  certified exponent p = 1 + 1/log2(1/u) = {1 + 1/qv:.6f}")
