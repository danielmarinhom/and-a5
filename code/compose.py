"""
Recursive composition of AND templates over A5.

A template is an AND_k program over A5 whose instruction elements are all 5-cycles and whose
output is a 5-cycle.  Plugging, for every occurrence of slot i, an automorphic image of an
AND program on block B_i (output = that occurrence's element) gives an AND program on the union
of the blocks.  Cost = sum over occurrences of L(|B_i|).
"""
import sys, math, functools
import os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from groups import *

G = A5()
FIVE = [a for a in range(G.N) if G.ctype(a) == (5,)]


def inv(z):
    return int(G.inv[z])


def make_templates():
    T = {}
    # (2,2): Barrington commutator
    for a in FIVE:
        for b in FIVE:
            c = G.comm(a, b)
            if G.ctype(c) == (5,):
                T['comm'] = [(0, a), (1, b), (0, inv(a)), (1, inv(b))]
                break
        if 'comm' in T:
            break
    # (4,2,2): [x y x^-1, w] with y = w
    w = FIVE[0]
    y = w
    for x in FIVE:
        out = G.comm(G.conj(x, y), w)
        if out != G.id and G.ctype(out) == (5,):
            T['conjcomm'] = [(0, x), (1, y), (0, inv(x)), (2, w), (0, x), (1, inv(y)), (0, inv(x)), (2, inv(w))]
            break
    for name, t in T.items():
        k = 1 + max(v for v, _ in t)
        ok, out = check_AND(G, t, k)
        assert ok and G.ctype(out) == (5,), name
        assert all(G.ctype(z) == (5,) for _, z in t)
    return T


TEMPLATES = make_templates()


def template_mults(t):
    k = 1 + max(v for v, _ in t)
    return [sum(1 for v, _ in t if v == i) for i in range(k)]


def dp(Nmax, templates):
    """L[n] = min over templates and compositions n = n_1+...+n_k (n_i >= 1) of sum m_i L[n_i]."""
    INF = float('inf')
    L = [INF] * (Nmax + 1)
    choice = [None] * (Nmax + 1)
    L[1] = 1
    tm = {name: template_mults(t) for name, t in templates.items()}
    # partial convolution arrays per template: best[name][j][s] = min cost of first j slots with total size s
    for n in range(2, Nmax + 1):
        best = INF
        bc = None
        for name, ms in tm.items():
            k = len(ms)
            if k == 2:
                for a in range(1, n):
                    c = ms[0] * L[a] + ms[1] * L[n - a]
                    if c < best:
                        best, bc = c, (name, (a, n - a))
            elif k == 3:
                for a in range(1, n - 1):
                    for b in range(1, n - a):
                        c = ms[0] * L[a] + ms[1] * L[b] + ms[2] * L[n - a - b]
                        if c < best:
                            best, bc = c, (name, (a, b, n - a - b))
            else:
                raise NotImplementedError
        L[n] = best
        choice[n] = bc
    return L, choice


def build(n, choice, templates, _cache={}):
    """program on variables 0..n-1 computing AND_n, output a 5-cycle"""
    if n in _cache:
        return _cache[n]
    if n == 1:
        prog = [(0, FIVE[0])]
    else:
        name, sizes = choice[n]
        t = templates[name]
        subs = [build(s, choice, templates) for s in sizes]
        offs = [sum(sizes[:i]) for i in range(len(sizes))]
        prog = []
        for slot, e in t:
            sub = subs[slot]
            ok, o = True, sub_output(sub, sizes[slot])
            u = G.conjugator(o, e)
            img = conj_program(G, u, sub)
            prog += [(v + offs[slot], z) for v, z in img]
    _cache[n] = prog
    return prog


_out_cache = {}


def sub_output(prog, n):
    key = id(prog)
    if key not in _out_cache:
        # product of all instructions = f(full)
        _out_cache[key] = G.prod([z for _, z in prog])
    return _out_cache[key]


if __name__ == '__main__':
    Nmax = int(sys.argv[1]) if len(sys.argv) > 1 else 64
    L, choice = dp(Nmax, TEMPLATES)
    Lb, _ = dp(Nmax, {'comm': TEMPLATES['comm']})
    print(" n   new   barrington(best commutator tree)")
    for n in list(range(1, 17)) + [32, 64, 128, 256, 512, 1024]:
        if n <= Nmax:
            print(f"{n:4d} {L[n]:6d} {Lb[n]:8d}   {choice[n]}")
    # verify by brute force for n <= 14
    for n in range(1, min(Nmax, 14) + 1):
        prog = build(n, choice, TEMPLATES)
        assert len(prog) == L[n], (n, len(prog), L[n])
        ok, out = check_AND(G, prog, n)
        assert ok, n
        assert all(G.ctype(z) == (5,) for _, z in prog)
    print("verified AND_n programs (all instructions 5-cycles) for n <= 14")
