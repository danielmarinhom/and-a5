r"""
Exponent computation and guided search over the type family of tsys.py (AND_n).

x_tau = c_tau^{-q}; a split rule with children (c0, c1) and multiplicities 2^e0, 2^e1 gives
x_tau >= u^e0 x_c0 + u^e1 x_c1 (u = 2^-q); weakening to an absolute program gives x_tau >= x_abs.
growth(q) >= 1  <=>  exponent 1 + 1/q is achievable (then certified exactly by certify.py).

Search: unexpanded types get an optimistic value f * (weakening value); the optimal policy under
these values is followed from the root and the unexpanded types it uses are expanded.
"""
import sys, os, time, math, pickle
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
if os.environ.get('PAPR_GROUP', 'A5') == 'S5':
    from tsys_g import *          # generic engine (S5: odd permutations allowed)
else:
    from tsys import *


class Sys:
    def __init__(self, fam, comm_all=False, templates=None, level=1):
        self.fam = fam
        self.level = level        # seed level of expand(): 2 adds pairwise intersections of child types
        self.comm_all = comm_all
        self.templates = templates
        self.order = []
        self.dirty = True
        self.w2 = {}          # general weakenings: parent -> set of children (child type inside parent type)
        self.w2tested = set()
        self.imgcache = {}

    def add(self, j):
        fam = self.fam
        if fam.expanded[j]:
            return
        tl = list(range(len(TEMPLATES))) if self.templates is None else list(self.templates)
        if not self.comm_all and bin(fam.K[j]).count('1') > 1:
            tl = [t for t in tl if TEMPLATES[t][0] != 'comm']
        expand(fam, j, tl, getattr(self, 'level', 1))
        self.order.append(j)
        self.dirty = True

    def build(self):
        if not self.dirty:
            return
        fam = self.fam
        segs = [j for j in self.order if len(fam.rows[j])]
        R = np.concatenate([fam.rows[j] for j in segs]) if segs else np.zeros((0, 5), np.int32)
        lens = np.array([len(fam.rows[j]) for j in segs], dtype=np.int64)
        self.starts = np.concatenate([[0], np.cumsum(lens)[:-1]]).astype(np.int64) if segs else np.zeros(0, np.int64)
        self.segpar = np.array(segs, dtype=np.int64)
        self.C0, self.C1 = R[:, 0].astype(np.int64), R[:, 1].astype(np.int64)
        self.E0, self.E1 = R[:, 2].astype(np.int64), R[:, 3].astype(np.int64)
        self.nt = len(fam)
        self.WK = np.array(fam.weakcls, dtype=float)
        self.unexp = ~np.array(fam.expanded, dtype=bool)
        self.ABS = np.array(fam.ABS)
        e = [(p, c) for p, cs in self.w2.items() for c in cs]
        self.W2P = np.array([p for p, c in e], dtype=np.int64)
        self.W2C = np.array([c for p, c in e], dtype=np.int64)
        self.dirty = False

    def step(self, q, x, f=1.0):
        u = 2.0 ** (-q)
        W = np.array([1.0, u])
        y = np.zeros(self.nt)
        if len(self.C0):
            vals = W[self.E0] * x[self.C0] + W[self.E1] * x[self.C1]
            y[self.segpar] = np.maximum.reduceat(vals, self.starts)
        y = np.maximum(y, (self.WK * y[self.ABS]).max(axis=1))
        if len(self.W2P):
            for _ in range(2):
                np.maximum.at(y, self.W2P, y[self.W2C])
        if f != 1.0:
            if GROUP != 'A5':    # an unexpanded type may have no even absolute weakening: floor at the root value
                y[self.unexp] = np.maximum(y[self.unexp], y[self.ABS[ROOTCLS]])
            y[self.unexp] *= f
        return y

    def iterate(self, q, x, f=1.0, iters=200, tol=1e-10):
        """returns (x normalised to x[root]=1 with root = ABS[2], lam_lo, lam_hi)."""
        self.build()
        if x is None or len(x) != self.nt:
            x0 = np.ones(self.nt)
            if x is not None:
                x0[:len(x)] = x
                if len(x) < self.nt:
                    x0[len(x):] = x[self.ABS].max() * f
            x = x0
        root = self.ABS[ROOTCLS]
        lo = hi = 1.0
        for it in range(iters):
            y = self.step(q, x, f)
            pos = x > 0
            r = y[pos] / x[pos]
            lo, hi = float(r.min()), float(r.max())
            x = y / y[root]
            if hi - lo < tol:
                break
        return x, lo, hi

    def qstar(self, f=1.0, x=None, lo=0.9, hi=4.0, steps=26, iters=400):
        """largest q with growth >= 1 (bisection)."""
        for _ in range(steps):
            mid = (lo + hi) / 2
            x2, l, h = self.iterate(mid, x, f, iters)
            lam = math.sqrt(l * h)
            if lam >= 1:
                lo, x = mid, x2
            else:
                hi = mid
        if x is None or len(x) != self.nt:
            x, _, _ = self.iterate(lo, x, f, iters)
        return lo, x

    def policy(self, q, x, f=1.0, roots=None):
        """optimal rule per type under x, followed from the roots.  pol[j] = ('split', row) or
        ('weak', cls).  Returns pol, frontier (unexpanded types reached)."""
        fam = self.fam
        u = 2.0 ** (-q)
        W = np.array([1.0, u])
        pol, frontier = {}, []
        stack = list([self.ABS[ROOTCLS]] if roots is None else roots)
        seen = set()
        while stack:
            j = int(stack.pop())
            if j in seen:
                continue
            seen.add(j)
            wv, wc = -1.0, None
            for c in range(NCLS):
                if fam.weakcls[j][c] and fam.ABS[c] != j and x[fam.ABS[c]] > wv:
                    wv, wc = x[fam.ABS[c]], c
            if not fam.expanded[j]:
                frontier.append(j)
                continue
            R = fam.rows[j]
            sv = -1.0
            if len(R):
                vals = W[R[:, 2]] * x[R[:, 0]] + W[R[:, 3]] * x[R[:, 1]]
                k = int(np.argmax(vals))
                sv = float(vals[k])
            w2v, w2c = -1.0, None
            for c in self.w2.get(j, ()):
                if x[c] > w2v:
                    w2v, w2c = x[c], c
            if max(sv, wv, w2v) <= 0:           # no rule and no weakening with positive value: dead end
                pol[j] = ('none', None)
            elif w2v > max(sv, wv) * (1 + 1e-12):
                pol[j] = ('weak2', w2c)
                stack.append(w2c)
            elif sv >= wv:
                pol[j] = ('split', tuple(int(v) for v in R[k]))
                stack.extend([int(R[k, 0]), int(R[k, 1])])
            else:
                pol[j] = ('weak', wc)
                stack.append(fam.ABS[wc])
        return pol, frontier


def weak_pass(S, x, sources, targets):
    """add general weakening edges X <- sigma (sigma embeds in X by an affine map) when x[sigma] > x[X]."""
    fam = S.fam
    new = 0
    pc = [bin(v).count('1') for v in fam.K], [bin(v).count('1') for v in fam.T]
    for X in targets:
        KX, TX = np.uint64(fam.K[X]), np.uint64(fam.T[X])
        for sg in sources:
            if sg == X or x[sg] <= x[X] * (1 + 1e-9) or (X, sg) in S.w2tested:
                continue
            S.w2tested.add((X, sg))
            if pc[0][sg] > pc[0][X] or pc[1][sg] > pc[1][X]:
                continue
            im = S.imgcache.get(sg)
            if im is None:
                im = (all_images(fam.K[sg]), all_images(fam.T[sg]))
                S.imgcache[sg] = im
            if (((im[0] & ~KX) == 0) & ((im[1] & ~TX) == 0)).any():
                S.w2.setdefault(X, set()).add(sg)
                new += 1
    if new:
        S.dirty = True
    return new


def deep(S, f=3.0, rounds=10, nsrc=200, tmax=300, log=print, level=1):
    fam = S.fam
    q, x = 1.5, None
    last = None
    for r in range(rounds):
        qp, xp = S.qstar(1.0, None)
        pol, _ = S.policy(qp, xp, 1.0)
        P = list(pol)
        targets = set(P)
        for j in P:
            if fam.expanded[j] and len(fam.rows[j]):
                targets |= set(int(v) for v in fam.rows[j][:, :2].ravel())
        exp = [j for j in S.order]
        exp.sort(key=lambda j: -xp[j])
        sources = list(dict.fromkeys(P + exp[:nsrc]))
        t0 = time.time()
        new = weak_pass(S, xp, sources, targets)
        log(f"deep round {r}: q*={qp:.5f} p*={1+1/qp:.5f} policy {len(P)} targets {len(targets)} "
            f"sources {len(sources)} new weak edges {new} ({time.time()-t0:.0f}s) types {len(fam)}")
        S, q, x = run(f, tmax, (S, q, x), log=log, report=10 ** 9)
        if new == 0 and last is not None and abs(qp - last) < 1e-7:
            break
        last = qp
    return S


def describe(fam, j):
    K, T = fam.sets(j)
    ks, ts = np.flatnonzero(K), np.flatnonzero(T)
    S = set(int(v) for v in ks)
    sub = all(int(MUL[a, b]) in S for a in ks for b in ks)
    return f"|K|={len(ks)}{'g' if sub else ' '} |T|={len(ts)}"


def run(f, maxtime, state=None, comm_all=False, log=print, report=20, maxtypes=400000, level=1):
    if state is None:
        fam = Family()
        S = Sys(fam, comm_all=comm_all, level=level)
        for j in fam.ABS:
            S.add(j)
        q, x = 1.3, None
    else:
        S, q, x = state
        fam = S.fam
    t0 = time.time()
    rnd = 0
    while time.time() - t0 < maxtime and len(fam) < maxtypes:
        for inner in range(8):
            x, l, h = S.iterate(q, x, f, 80, 1e-7)
            lam = math.sqrt(l * h)
            if abs(math.log(lam)) < 1e-4:
                break
            q += math.log(lam) / 0.6
        pol, frontier = S.policy(q, x, f)
        if rnd % report == 0 or not frontier:
            qp, xp = S.qstar(1.0, None)
            polp, _ = S.policy(qp, xp, 1.0)
            log(f"[{time.time()-t0:7.0f}s] round {rnd}: types {len(fam)} expanded {len(S.order)} rules {len(S.C0)} | "
                f"optimistic(f={f}) p={1+1/q:.5f} frontier {len(frontier)} | REAL q*={qp:.5f} p*={1+1/qp:.5f} "
                f"policy types {len(polp)}")
        if not frontier:
            log("optimistic policy closed: no unexpanded type is used")
            break
        for j in frontier:
            S.add(j)
        rnd += 1
    return S, q, x


if __name__ == '__main__':
    f = float(sys.argv[1]) if len(sys.argv) > 1 else 2.0
    maxtime = float(sys.argv[2]) if len(sys.argv) > 2 else 600
    out = sys.argv[3] if len(sys.argv) > 3 else None
    comm_all = len(sys.argv) > 4 and sys.argv[4] == 'commall'
    state = None
    if out and os.path.exists(out):
        state = pickle.load(open(out, 'rb'))
        print("resumed", out, "types", len(state[0].fam), flush=True)
    level = int(sys.argv[6]) if len(sys.argv) > 6 else 1
    S, q, x = run(f, maxtime, state, comm_all, log=lambda s: print(s, flush=True), level=level)
    if len(sys.argv) > 5 and sys.argv[5] == 'deep':
        S = deep(S, f, tmax=maxtime, log=lambda s: print(s, flush=True))
    qp, xp = S.qstar(1.0, None)
    print(f"FINAL real q*={qp:.6f} exponent {1+1/qp:.6f}  types {len(S.fam)} expanded {len(S.order)}", flush=True)
    if out:
        pickle.dump((S, q, x), open(out, 'wb'))
