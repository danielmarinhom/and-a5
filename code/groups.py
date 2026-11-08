"""
Toolkit for programs over finite groups (Barrington-style group programs).

A program on n Boolean variables is a list of instructions (v, z): variable index v
and group element z (an index into G.elems).  Normal form: every instruction
"x_v ? g : h" can be rewritten so that the program is  f(x) = prod_i z_i^{x_{v_i}}
(up to a constant factor), so we only store (v, z).

For a subset S of variables (bitmask), f(S) = ordered product of z_i over the
instructions with v_i in S.  The program computes AND_n iff f(S) = 1 for every
proper subset S and f(full) != 1.
"""
import itertools
import numpy as np


def pmul(p, q):
    """composition: (p*q)(i) = p(q(i))  (apply q first, then p)"""
    return tuple(p[i] for i in q)


def pinv(p):
    r = [0] * len(p)
    for i, j in enumerate(p):
        r[j] = i
    return tuple(r)


def closure(gens):
    d = len(gens[0])
    e = tuple(range(d))
    seen = {e}
    frontier = [e]
    while frontier:
        nf = []
        for x in frontier:
            for g in gens:
                y = pmul(x, g)
                if y not in seen:
                    seen.add(y)
                    nf.append(y)
        frontier = nf
    return sorted(seen)


def cycle_type(p):
    seen = [False] * len(p)
    ct = []
    for i in range(len(p)):
        if not seen[i]:
            l = 0
            j = i
            while not seen[j]:
                seen[j] = True
                j = p[j]
                l += 1
            ct.append(l)
    return tuple(sorted(ct, reverse=True))


class Group:
    def __init__(self, gens, name="G", over_gens=None):
        self.name = name
        self.elems = closure(gens)
        self.N = len(self.elems)
        self.idx = {p: i for i, p in enumerate(self.elems)}
        d = len(gens[0])
        self.id = self.idx[tuple(range(d))]
        N = self.N
        self.mul = np.zeros((N, N), dtype=np.int32)
        for i, a in enumerate(self.elems):
            for j, b in enumerate(self.elems):
                self.mul[i, j] = self.idx[pmul(a, b)]
        self.inv = np.array([self.idx[pinv(a)] for a in self.elems], dtype=np.int32)
        # conjugacy classes inside G
        self.cls = self._classes([self.elems[i] for i in range(N)])
        # "automorphism classes": classes under conjugation by an overgroup (e.g. S5 acting on A5)
        if over_gens is not None:
            self.over = closure(over_gens)
        else:
            self.over = self.elems
        self.aut_cls = self._classes(self.over)
        self.aut_cls_of = np.zeros(N, dtype=np.int32)
        for c, members in enumerate(self.aut_cls):
            for m in members:
                self.aut_cls_of[m] = c
        # conjugators: conj_to[(a,b)] = element u of overgroup with u a u^-1 = b (lazily)
        self._conj_cache = {}

    def _classes(self, conjugators):
        N = self.N
        seen = [False] * N
        classes = []
        for i in range(N):
            if not seen[i]:
                orb = set()
                a = self.elems[i]
                for u in conjugators:
                    b = pmul(pmul(u, a), pinv(u))
                    orb.add(self.idx[b])
                for j in orb:
                    seen[j] = True
                classes.append(sorted(orb))
        classes.sort(key=lambda c: (len(c), c))
        return classes

    def m(self, a, b):
        return int(self.mul[a, b])

    def prod(self, seq):
        r = self.id
        for z in seq:
            r = int(self.mul[r, z])
        return r

    def comm(self, a, b):  # a b a^-1 b^-1
        return self.prod([a, b, int(self.inv[a]), int(self.inv[b])])

    def conj(self, u, a):  # u a u^-1 (u, a are elements of G)
        return self.prod([u, a, int(self.inv[u])])

    def ctype(self, a):
        return cycle_type(self.elems[a])

    def conjugator(self, a, b):
        """an element u of the overgroup (as a permutation) with u a u^-1 = b"""
        key = (a, b)
        if key in self._conj_cache:
            return self._conj_cache[key]
        A = self.elems[a]
        B = self.elems[b]
        for u in self.over:
            if pmul(pmul(u, A), pinv(u)) == B:
                self._conj_cache[key] = u
                return u
        raise ValueError("not conjugate under overgroup")

    def apply_aut(self, u, z):
        """apply conjugation by overgroup permutation u to element index z"""
        Z = self.elems[z]
        return self.idx[pmul(pmul(u, Z), pinv(u))]

    def centralizer(self, a):
        return [b for b in range(self.N) if self.mul[a, b] == self.mul[b, a]]


def S(n):
    gens = [tuple([1, 0] + list(range(2, n))), tuple(list(range(1, n)) + [0])]
    return gens


def A5():
    g1 = (1, 2, 0, 3, 4)       # (0 1 2)
    g2 = (0, 1, 3, 4, 2)       # (2 3 4)
    g3 = (1, 2, 3, 4, 0)       # 5-cycle
    return Group([g1, g2, g3], "A5", over_gens=S(5))


def S5():
    return Group(S(5), "S5")


def S3():
    return Group(S(3), "S3")


def S4():
    return Group(S(4), "S4")


def A4():
    return Group([(1, 2, 0, 3), (0, 2, 3, 1)], "A4", over_gens=S(4))


def D4():
    # symmetries of square on 4 points
    return Group([(1, 2, 3, 0), (0, 3, 2, 1)], "D4")


def Q8():
    # regular representation of Q8 on 8 points: elements 1,-1,i,-i,j,-j,k,-k
    names = ['1', '-1', 'i', '-i', 'j', '-j', 'k', '-k']
    table = {}
    base = {('i', 'j'): 'k', ('j', 'k'): 'i', ('k', 'i'): 'j',
            ('j', 'i'): '-k', ('k', 'j'): '-i', ('i', 'k'): '-j',
            ('i', 'i'): '-1', ('j', 'j'): '-1', ('k', 'k'): '-1'}

    def mulq(a, b):
        sa = -1 if a.startswith('-') else 1
        sb = -1 if b.startswith('-') else 1
        a0 = a.lstrip('-')
        b0 = b.lstrip('-')
        s = sa * sb
        if a0 == '1':
            r = b0
        elif b0 == '1':
            r = a0
        else:
            r = base[(a0, b0)]
        if r.startswith('-'):
            s = -s
            r = r[1:]
        if r == '1':
            return '1' if s == 1 else '-1'
        return r if s == 1 else '-' + r
    gi = tuple(names.index(mulq('i', x)) for x in names)
    gj = tuple(names.index(mulq('j', x)) for x in names)
    return Group([gi, gj], "Q8")


# ---------------------------------------------------------------- programs

def eval_program(G, prog, n):
    """return numpy array f of length 2^n with f[S] = ordered product over instructions with var in S"""
    M = 1 << n
    f = np.full(M, G.id, dtype=np.int32)
    Sidx = np.arange(M)
    for v, z in prog:
        mask = ((Sidx >> v) & 1).astype(bool)
        f[mask] = G.mul[f[mask], z]
    return f


def check_AND(G, prog, n):
    """returns (ok, output_element)"""
    f = eval_program(G, prog, n)
    full = (1 << n) - 1
    ok = bool(np.all(f[:full] == G.id)) and f[full] != G.id
    return ok, int(f[full])


def inverse_program(G, prog):
    return [(v, int(G.inv[z])) for (v, z) in reversed(prog)]


def conj_program(G, u_perm, prog):
    """apply automorphism x -> u x u^-1 (u permutation in overgroup) to every instruction"""
    return [(v, G.apply_aut(u_perm, z)) for (v, z) in prog]


def relabel(prog, mapping):
    return [(mapping[v], z) for (v, z) in prog]


def multiplicities(prog, n):
    m = [0] * n
    for v, _ in prog:
        m[v] += 1
    return m
