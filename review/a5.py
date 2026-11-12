"""Referee's own permutation / A5 arithmetic.  Convention (from the JSON files):
p[j] = image of j, (p*q)(j) = p(q(j)).  Nothing is imported from the authors' code."""
import itertools

N5 = 5
ID = tuple(range(N5))


def mul(p, q):
    return tuple(p[q[j]] for j in range(len(q)))


def inv(p):
    r = [0] * len(p)
    for j, pj in enumerate(p):
        r[pj] = j
    return tuple(r)


def sign(p):
    s = 0
    for i in range(len(p)):
        for j in range(i + 1, len(p)):
            if p[i] > p[j]:
                s ^= 1
    return s  # 0 = even


def cycle_type(p):
    seen = [False] * len(p)
    out = []
    for i in range(len(p)):
        if not seen[i]:
            n = 0
            j = i
            while not seen[j]:
                seen[j] = True
                j = p[j]
                n += 1
            out.append(n)
    return tuple(sorted(out, reverse=True))


S5 = [tuple(p) for p in itertools.permutations(range(N5))]
A5 = [p for p in S5 if sign(p) == 0]
A5SET = set(A5)
assert len(A5) == 60 and len(S5) == 120
IDX = {p: i for i, p in enumerate(A5)}
E = IDX[ID]
# integer tables on A5
MUL = [[IDX[mul(a, b)] for b in A5] for a in A5]
INV = [IDX[inv(a)] for a in A5]


def prod(seq):
    r = ID
    for x in seq:
        r = mul(r, x)
    return r


def affine(aut, invert, const):
    """x -> aut * x^e * aut^-1 * const  (e = -1 if invert)."""
    ai = inv(aut)

    def f(x):
        y = inv(x) if invert else x
        return mul(mul(mul(aut, y), ai), const)
    return f


def describe(S):
    """rough description of a set of permutations (for the report)"""
    S = set(S)
    from collections import Counter
    ct = Counter(cycle_type(p) for p in S)
    closed = all(mul(a, b) in S for a in S for b in S)
    return len(S), ("subgroup" if closed else "not a subgroup"), dict(ct)
