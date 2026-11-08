"""
Asymptotic exponent of the gadget family.

For a policy (one rule per type) with child multiplicities m and block fractions s, the recursion
c_tau(n) <= sum_j m_j c_{sigma_j}(s_j n) has solution O(n^p) iff, with q = 1/(p-1) and
x_tau = c_tau^{-q},  x <= M_q x  has a positive solution, where (M_q)[tau, sigma] = sum m_j^{-q}
(optimal fractions s_j proportional to (m_j c_j)^{-q}).  With a choice of rules per type, this is
a max-linear operator  (T_q x)_tau = max_r sum_j m_{r,j}^{-q} x_{sigma_{r,j}}.
The best exponent is p* = 1 + 1/q*, q* = sup{q : growth rate of T_q >= 1}.
"""
import sys, pickle, collections
import numpy as np
import os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))


def load(path):
    types, rules, C, choice, root = pickle.load(open(path, 'rb'))
    return types, rules, root


def rule_children(r):
    k = r[0]
    if k == 'abs':
        return [(r[1], 1)]
    if k == 'conj':
        return [(r[2], 2), (r[4], 1)]
    if k in ('ltrans', 'rtrans'):
        return [(r[2], 1)]
    if k == 'cconst':
        return [(r[2], 2)]
    if k in ('rprod', 'lprod', 'rprod2'):
        return [(r[2], 1), (r[4], 1)]
    if k == 'comm':
        return [(r[2], 2), (r[4], 2)]
    raise ValueError(k)


def growth(types, rules, q, iters=400, ret=False):
    SAME = ('abs', 'ltrans', 'rtrans', 'cconst')
    nt = len(types)
    expanded = [rules[j] is not None and len(rules[j]) > 0 for j in range(nt)]
    split, same = [], []
    for j in range(nt):
        sp, sm = [], []
        if expanded[j]:
            for r in rules[j]:
                ch = rule_children(r)
                if not all(expanded[c] for c, _ in ch):
                    continue
                if r[0] in SAME:
                    c, m = ch[0]
                    sm.append((r, c, m ** (-q)))
                else:
                    sp.append((r, [(c, m ** (-q)) for c, m in ch]))
        split.append(sp); same.append(sm)
    x = np.array([1.0 if expanded[j] else 0.0 for j in range(nt)])
    lam = 0
    for it in range(iters):
        y = np.zeros(nt)
        for j in range(nt):
            best = 0.0
            for r, ch in split[j]:
                v = sum(w * x[c] for c, w in ch)
                if v > best: best = v
            y[j] = best
        # closure over same-size rules (factors <= 1): x_j = max(y_j, w * x_child)
        z = y.copy()
        for _ in range(60):
            ch_ = False
            for j in range(nt):
                for r, c, w in same[j]:
                    if w * z[c] > z[j] + 1e-15:
                        z[j] = w * z[c]; ch_ = True
            if not ch_: break
        mx = z.max()
        lam = mx / x.max() if x.max() > 0 else 0
        x = z / mx if mx > 0 else z
    if ret:
        pol = {}
        for j in range(nt):
            best, br = 0.0, None
            for r, ch in split[j]:
                v = sum(w * x[c] for c, w in ch)
                if v > best: best, br = v, r
            for r, c, w in same[j]:
                if w * x[c] > best + 1e-12: best, br = w * x[c], r
            pol[j] = br
        return lam, x, pol
    return lam


if __name__ == '__main__':
    types, rules, root = load(sys.argv[1])
    lo, hi = 0.8, 3.0
    for _ in range(40):
        mid = (lo + hi) / 2
        lam = growth(types, rules, mid, iters=150)
        if lam >= 1:
            lo = mid
        else:
            hi = mid
    q = lo
    print(f"q* = {q:.6f}  exponent p* = 1 + 1/q* = {1 + 1/q:.6f}")
    lam, x, pol = growth(types, rules, q, iters=400, ret=True)
    # types in the support reachable from the root under the policy
    reach = set()
    stack = [root]
    while stack:
        j = stack.pop()
        if j in reach or pol.get(j) is None:
            continue
        reach.add(j)
        for c, m in rule_children(pol[j]):
            stack.append(c)
    print("types reachable from root under optimal policy:", len(reach))
    cnt = collections.Counter(pol[j][0] for j in reach)
    print("rule kinds used:", dict(cnt))
