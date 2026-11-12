r"""
Balanced formulas over {AND, OR, NOT} by typed programs over A5.

A program has type (K, T) for a Boolean function f if its value is in K when f = 0 and in T when
f = 1.  A literal has a one-instruction program of every type.  NOT gates are pushed to the leaves.
AND-rules are the two-slot words of tsys.py.  An OR-rule for (K, T) is an AND-rule for the dual
type (T, K) with the children dualised (De Morgan).  For a complete binary tree of depth d the two
children have the same depth, so if v > 0 satisfies, for every type and each of the two gates,
      sum_i m_i v_{child_i} <= lambda v_type        (some rule for that gate)
then every balanced formula of depth d has a program of length <= v_root lambda^d = O(s^{log2 lambda}).
"""
import sys, os, time, math, pickle
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
if os.environ.get('PAPR_GROUP', 'A5') == 'S5':
    from tsys_g import *          # generic engine (S5: odd permutations allowed)
else:
    from tsys import *

INF = float('inf')
MULT = np.array([1.0, 2.0])


class FSys:
    def __init__(self, fam, comm_max=60):
        self.fam = fam
        self.dual = {}
        self.done = set()
        self.order = []
        self.orrows = {}
        self.comm_max = comm_max      # commutator template only if |K| <= comm_max
        self.dirty = True

    def dual_of(self, j):
        d = self.dual.get(j)
        if d is None:
            d = self.fam.get_idx(self.fam.T[j], self.fam.K[j])
            self.dual[j] = d
            self.dual[d] = j
        return d

    def _dualise(self, R):
        R2 = R.copy()
        for col in (0, 1):
            R2[:, col] = [self.dual_of(int(c)) for c in R[:, col]]
        return R2

    def add(self, j):
        if j in self.done:
            return
        fam = self.fam
        d = self.dual_of(j)
        for t in (j, d):
            if not fam.expanded[t]:
                tl = list(range(len(TEMPLATES)))
                if bin(fam.K[t]).count('1') > self.comm_max:
                    tl = [x for x in tl if TEMPLATES[x][0] != 'comm']
                expand(fam, t, tl)
        self.orrows[j] = self._dualise(fam.rows[d])
        self.orrows[d] = self._dualise(fam.rows[j])
        for t in dict.fromkeys((j, d)):
            self.done.add(t)
            self.order.append(t)
        self.dirty = True

    def build(self):
        if not self.dirty:
            return
        fam = self.fam
        self.nt = len(fam)
        self.arr = []
        for rows in (fam.rows, self.orrows):
            segs = [j for j in self.order if len(rows[j])]
            R = np.concatenate([rows[j] for j in segs]) if segs else np.zeros((0, 5), np.int32)
            lens = np.array([len(rows[j]) for j in segs], dtype=np.int64)
            starts = np.concatenate([[0], np.cumsum(lens)[:-1]]).astype(np.int64) if segs else np.zeros(0, np.int64)
            self.arr.append((np.array(segs, dtype=np.int64), starts, R[:, 0].astype(np.int64),
                             R[:, 1].astype(np.int64), R[:, 2].astype(np.int64), R[:, 3].astype(np.int64)))
        self.WK = np.array(fam.weakcls, dtype=bool)
        self.undone = np.ones(self.nt, dtype=bool)
        self.undone[list(self.done)] = False
        self.ABS = np.array(fam.ABS)
        self.dirty = False

    def gate_values(self, v):
        out = []
        for segpar, starts, C0, C1, E0, E1 in self.arr:
            y = np.full(self.nt, INF)
            if len(C0):
                y[segpar] = np.minimum.reduceat(MULT[E0] * v[C0] + MULT[E1] * v[C1], starts)
            yw = np.where(self.WK, y[self.ABS][None, :], INF).min(axis=1)
            out.append((y, yw))
        return out

    def step(self, v, f=1.0):
        (ya, yaw), (yo, yow) = self.gate_values(v)
        y = np.maximum(np.minimum(ya, yaw), np.minimum(yo, yow))
        if f != 1.0:
            if GROUP != 'A5':    # floor for unexpanded types without an even absolute weakening
                y[self.undone] = np.minimum(y[self.undone], y[self.ABS[ROOTCLS]])
            y[self.undone] /= f
        return y

    def iterate(self, v, f=1.0, iters=300, tol=1e-9):
        self.build()
        root = self.ABS[ROOTCLS]
        if v is None or len(v) != self.nt:
            v0 = np.ones(self.nt)
            if v is not None:
                v0[:len(v)] = v
            v = v0
        lam = 4.0
        for it in range(iters):
            y = self.step(v, f)
            lam2 = y[root] / v[root]
            v2 = y / y[root]
            done = abs(lam2 - lam) < tol and np.abs(v2 - v).max() < tol
            v, lam = v2, lam2
            if done:
                break
        return v, lam

    def policy(self, v, f=1.0, closed=False):
        """pol[j] = {gate: ('split', row) | ('weak', cls)} for gate in (0 = AND, 1 = OR)."""
        fam = self.fam
        self.build()
        gv = self.gate_values(v)
        pol, frontier = {}, []
        stack = [int(self.ABS[ROOTCLS])]
        seen = set()
        while stack:
            j = stack.pop()
            if j in seen:
                continue
            seen.add(j)
            if j not in self.done:
                if closed:      # unexpanded type: implement it by an absolute program (both gates)
                    c = min([c for c in range(NCLS) if fam.weakcls[j][c]], key=lambda c: v[self.ABS[c]])
                    pol[j] = {0: ('weak', c), 1: ('weak', c)}
                    stack.append(int(fam.ABS[c]))
                else:
                    frontier.append(j)
                continue
            pol[j] = {}
            for gate, rows in ((0, fam.rows[j]), (1, self.orrows[j])):
                y, yw = gv[gate]
                if y[j] <= yw[j]:
                    vals = MULT[rows[:, 2]] * v[rows[:, 0]] + MULT[rows[:, 3]] * v[rows[:, 1]]
                    k = int(np.argmin(vals))
                    pol[j][gate] = ('split', tuple(int(x) for x in rows[k]))
                    stack.extend([int(rows[k, 0]), int(rows[k, 1])])
                else:
                    cands = [c for c in range(NCLS) if fam.weakcls[j][c]]
                    c = min(cands, key=lambda c: y[self.ABS[c]])
                    assert fam.ABS[c] != j
                    pol[j][gate] = ('weak', c)
                    stack.append(int(fam.ABS[c]))
        return pol, frontier


def run(f, maxtime, state=None, log=print, report=20, comm_max=60, maxtypes=600000):
    if state is None:
        fam = Family()
        S = FSys(fam, comm_max)
        for j in fam.ABS:
            S.add(j)
        v = None
    else:
        S, v = state
        fam = S.fam
    t0 = time.time()
    rnd = 0
    while time.time() - t0 < maxtime and len(fam) < maxtypes:
        v, lam = S.iterate(v, f, 200, 1e-7)
        pol, frontier = S.policy(v, f)
        if rnd % report == 0 or not frontier:
            vr, lamr = S.iterate(None, 1.0, 600, 1e-10)
            polr, _ = S.policy(vr, 1.0)
            log(f"[{time.time()-t0:6.0f}s] round {rnd}: types {len(fam)} done {len(S.done)} | optimistic(f={f}) "
                f"lambda={lam:.5f} frontier {len(frontier)} | REAL lambda={lamr:.6f} exponent {math.log2(lamr):.5f} "
                f"policy types {len(polr)}")
        if not frontier:
            log("optimistic policy closed")
            break
        for j in frontier:
            S.add(j)
        rnd += 1
    return S, v


if __name__ == '__main__':
    f = float(sys.argv[1]) if len(sys.argv) > 1 else 1.5
    maxtime = float(sys.argv[2]) if len(sys.argv) > 2 else 300
    out = sys.argv[3] if len(sys.argv) > 3 else None
    comm_max = int(sys.argv[4]) if len(sys.argv) > 4 else 60
    maxtypes = int(sys.argv[5]) if len(sys.argv) > 5 else 600000
    S, v = run(f, maxtime, None, log=lambda s: print(s, flush=True), comm_max=comm_max, maxtypes=maxtypes)
    vr, lamr = S.iterate(None, 1.0, 1000, 1e-11)
    print(f"FINAL lambda={lamr:.7f} exponent log2(lambda)={math.log2(lamr):.6f}  types {len(S.fam)} done {len(S.done)}", flush=True)
    if out:
        pickle.dump((S, v), open(out, 'wb'))
