"""Label patterns up to rotation, reversal and renaming (referee's own enumeration).

A pattern is a cyclic sequence over {0..k-1} using all k labels, no two cyclically adjacent
labels equal, every label at least `minreads` times.  Canonical form: the lexicographically
least sequence among all rotations and reversals, each relabelled by order of first occurrence.
"""
import sys


def relabel(seq):
    m = {}
    out = []
    for a in seq:
        if a not in m:
            m[a] = len(m)
        out.append(m[a])
    return tuple(out)


def canon(seq):
    seq = list(seq)
    L = len(seq)
    best = None
    for s in (seq, seq[::-1]):
        d = s + s
        for r in range(L):
            c = relabel(d[r:r + L])
            if best is None or c < best:
                best = c
    return best


def collapse(seq):
    """Merge cyclically adjacent equal labels until none are left."""
    seq = list(seq)
    out = []
    for a in seq:
        if not out or out[-1] != a:
            out.append(a)
    while len(out) > 1 and out[0] == out[-1]:
        out.pop()
    return tuple(out)


def patterns(L, k, minreads=2):
    res = set()
    seq = [0] * L

    def rec(i, mx, cnt):
        if i == L:
            if mx != k - 1 or seq[-1] == seq[0]:
                return
            if min(cnt) < minreads:
                return
            res.add(canon(seq))
            return
        # remaining positions must be able to complete the counts
        need = sum(max(0, minreads - c) for c in cnt) + (k - 1 - mx) * minreads
        if need > L - i:
            return
        for a in range(min(mx + 1, k - 1) + 1):
            if a == seq[i - 1]:
                continue
            seq[i] = a
            if a > mx:
                cnt.append(1)
                rec(i + 1, a, cnt)
                cnt.pop()
            else:
                cnt[a] += 1
                rec(i + 1, mx, cnt)
                cnt[a] -= 1

    seq[0] = 0
    rec(1, 0, [1])
    return sorted(res)


if __name__ == "__main__":
    k = int(sys.argv[1])
    for L in map(int, sys.argv[2:]):
        for p in patterns(L, k):
            print("".join(map(str, p)))
