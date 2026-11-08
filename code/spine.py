"""
'Spine' construction of A5-programs for AND_n.

Types (all over A5, variables 0..n-1):
  A(n)      absolute AND: P(S)=1 for S proper, P(full) a 5-cycle.
  R_Z5(n)   relative to Z5=<w>:  P(S) in Z5 for S proper, P(full) not in Z5, and [P(full), w] a 5-cycle.
  R_D5(n)   relative to D5=N(<w>): P(S) in D5 for S proper, P(full) not in D5.
Rules:
  A    -> [A, A]                    cost 2A(a)+2A(b)        (Barrington)
  A    -> [R_Z5, A_w]               cost 2R(a)+2A(b)        (R relative to C(w)=Z5, W outputs w)
  R_Z5 -> g Q g^-1  (g: R_D5, Q: A with output q in Z5)   cost 2R(a)+A(b)
  R_D5 -> g Q g^-1  (g: R_D5, Q: A with output q in Z5)   cost 2R(a)+A(b)
  R_*  -> A (absolute program with a suitable output), and R_*(1) = 1 (single instruction).
"""
import sys, functools
import os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from groups import *

G = A5()
FIVE = [a for a in range(G.N) if G.ctype(a) == (5,)]
W = FIVE[0]
Z5 = set(x for x in range(G.N) if G.comm(x, W) == G.id and (x == G.id or G.ctype(x) == (5,)))
D5 = set(g for g in range(G.N) if all(G.conj(g, z) in Z5 for z in Z5))
assert len(Z5) == 5 and len(D5) == 10
# automorphisms (conjugation by S5 elements) stabilising D5 setwise (they also stabilise Z5)
STAB_D5 = [u for u in G.over if set(G.apply_aut(u, d) for d in D5) == D5]
assert len(STAB_D5) == 20


def inv(z):
    return int(G.inv[z])


def invprog(P):
    return [(v, inv(z)) for v, z in reversed(P)]


def shift(P, off):
    return [(v + off, z) for v, z in P]


def out(P):
    return G.prod([z for _, z in P])


def aut(u, P):
    return [(v, G.apply_aut(u, z)) for v, z in P]


def is5(x):
    return G.ctype(x) == (5,)


def costs(Nmax):
    A = [None] * (Nmax + 1)
    R = [None] * (Nmax + 1)
    chA = [None] * (Nmax + 1)
    chR = [None] * (Nmax + 1)
    A[1] = R[1] = 1
    chA[1] = chR[1] = ('base',)
    for n in range(2, Nmax + 1):
        best = None
        for a in range(1, n):
            b = n - a
            for c, ch in ((2 * A[a] + 2 * A[b], ('comm', a, b)), (2 * R[a] + 2 * A[b], ('rcomm', a, b))):
                if best is None or c < best[0]:
                    best = (c, ch)
        A[n], chA[n] = best
        best = (A[n], ('abs',))
        for a in range(1, n):
            b = n - a
            c = 2 * R[a] + A[b]
            if c < best[0]:
                best = (c, ('conj', a, b))
        R[n], chR[n] = best
    return A, R, chA, chR


class Builder:
    def __init__(self, Nmax):
        self.A, self.R, self.chA, self.chR = costs(Nmax)
        self.cA = {}
        self.cR = {}

    def build_A(self, n):
        """absolute AND_n, output a 5-cycle"""
        if n in self.cA:
            return self.cA[n]
        ch = self.chA[n]
        if ch[0] == 'base':
            P = [(0, W)]
        elif ch[0] == 'comm':
            _, a, b = ch
            P1 = self.build_A(a)
            o1 = out(P1)
            Q = self.build_A(b)
            oq = out(Q)
            # map Q's output to some o2 with [o1,o2] a 5-cycle
            for o2 in FIVE:
                if is5(G.comm(o1, o2)):
                    break
            Q = aut(G.conjugator(oq, o2), Q)
            Q = shift(Q, a)
            P = P1 + Q + invprog(P1) + invprog(Q)
        elif ch[0] == 'rcomm':
            _, a, b = ch
            Rp = self.build_R(a, 'Z5')          # relative to Z5=<W>, [out, W] a 5-cycle
            Q = self.build_A(b)
            Q = aut(G.conjugator(out(Q), W), Q)  # output exactly W
            Q = shift(Q, a)
            P = Rp + Q + invprog(Rp) + invprog(Q)
        self.cA[n] = P
        return P

    def build_R(self, n, kind):
        key = (n, kind)
        if key in self.cR:
            return self.cR[key]
        K = Z5 if kind == 'Z5' else D5

        def good(x):
            if x in K:
                return False
            if kind == 'Z5':
                return is5(G.comm(x, W))
            return True

        ch = self.chR[n]
        if ch[0] == 'base':
            x = next(x for x in range(G.N) if good(x))
            P = [(0, x)]
        elif ch[0] == 'abs':
            P = self.build_A(n)
            o = out(P)
            x = next(x for x in FIVE if good(x))
            P = aut(G.conjugator(o, x), P)
        elif ch[0] == 'conj':
            _, a, b = ch
            g = self.build_R(a, 'D5')
            Q0 = self.build_A(b)
            oq = out(Q0)
            ga = out(g)
            found = None
            for u in STAB_D5:
                gu = G.apply_aut(u, ga)
                for q in Z5:
                    if q == G.id:
                        continue
                    acc = G.conj(gu, q)
                    if good(acc):
                        found = (u, q)
                        break
                if found:
                    break
            assert found, ("no valid choice", n, kind)
            u, q = found
            g = aut(u, g)
            Q = shift(aut(G.conjugator(oq, q), Q0), a)
            P = g + Q + invprog(g)
        self.cR[key] = P
        return P


def check_relative(P, n, K, extra=None):
    f = eval_program(G, P, n)
    full = (1 << n) - 1
    if not all(int(f[S]) in K for S in range(full)):
        return False
    if int(f[full]) in K:
        return False
    if extra is not None and not extra(int(f[full])):
        return False
    return True


if __name__ == '__main__':
    Nmax = int(sys.argv[1]) if len(sys.argv) > 1 else 20
    B = Builder(Nmax)
    A, R = B.A, B.R
    from compose import dp, TEMPLATES
    L422, _ = dp(min(Nmax, 400), TEMPLATES)
    print("  n    spine A(n)   R(n)   (4,2,2)-template   Barrington-best")
    import math
    for n in list(range(1, 17)) + [32, 64, 128, 256, 512, 1024, 2048]:
        if n <= Nmax:
            l4 = L422[n] if n < len(L422) else ''
            print(f"{n:5d} {A[n]:10d} {R[n]:6d} {str(l4):>12s}")
    vmax = min(Nmax, 15)
    for n in range(1, vmax + 1):
        P = B.build_A(n)
        assert len(P) == A[n]
        ok, o = check_AND(G, P, n)
        assert ok and is5(o), n
        Pz = B.build_R(n, 'Z5')
        assert len(Pz) == R[n]
        assert check_relative(Pz, n, Z5, lambda x: is5(G.comm(x, W))), n
        Pd = B.build_R(n, 'D5')
        assert check_relative(Pd, n, D5), n
    print(f"verified spine programs (A, R_Z5, R_D5) by brute force for n <= {vmax}")
