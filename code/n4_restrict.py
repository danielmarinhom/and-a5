"""Restriction filter for label sequences of AND_4 programs.

If P computes AND_4 and c is a variable, fixing x_c = 1 and pushing the constants to the end gives
a program computing AND_3 on the other variables whose label sequence is the sequence of P with
the instructions of c deleted.  Some of its elements may be the identity (delete them) and equal
labels may be cyclically adjacent (merge them; a merged element may again be the identity).  Hence
some sequence obtained from the c-deleted sequence by deleting a set of positions and then merging
cyclically adjacent equal labels must be the label sequence of an AND_3 program with non-identity
elements and no cyclically adjacent equal labels.  Those are known exhaustively for lengths 8..10
(solver.c; none exists below 8).

usage: python n4_restrict.py L [Lmax3]   (prints the counts; builds work/and3_patterns.json if missing;
       Lmax3 = longest AND_3 length to tabulate, default L - 2)
"""
import sys, os, json, itertools, collections, time
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from driver import gen_sequences, profile, canon, run
from groups import A5

CACHE = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'work', 'and3_patterns.json')


def and3_patterns(Lmax=10):
    if os.path.exists(CACHE):
        d = json.load(open(CACHE))
        if d['Lmax'] >= Lmax:
            return {int(k): set(tuple(s) for s in v) for k, v in d['realizable'].items()}
    G = A5()
    out, allc = {}, {}
    for L in range(6, Lmax + 1):
        seqs = gen_sequences(3, L)
        res = run(G, 3, seqs, maxex=0, maxsol=1)
        out[L] = sorted(s for s, c, h, ex in res if c > 0)
        allc[L] = len(seqs)
        print(f"AND_3, length {L}: {len(seqs)} label classes, realizable {len(out[L])}", flush=True)
    json.dump({'Lmax': Lmax, 'classes': allc, 'realizable': {str(k): [list(s) for s in v] for k, v in out.items()}},
              open(CACHE, 'w'))
    return {k: set(v) for k, v in out.items()}


def reduce_cyclic(s):
    """merge cyclically adjacent equal labels"""
    s = list(s)
    out = []
    for v in s:
        if not out or out[-1] != v:
            out.append(v)
    while len(out) > 1 and out[0] == out[-1]:
        out.pop()
    return tuple(out)


def restriction_ok(seq, c, R3):
    rest = [v for v in seq if v != c]
    names = sorted(set(rest))
    rest = [names.index(v) for v in rest]
    m = len(rest)
    for keep in range(m, 7, -1):
        if keep not in R3 and keep < 8:
            break
        for pos in itertools.combinations(range(m), keep):
            t = reduce_cyclic([rest[i] for i in pos])
            if len(t) < 8 or len(set(t)) < 3:
                continue
            if canon(t) in R3.get(len(t), ()):
                return True
    return False


def survives(seq, R3, n=4):
    """restrictions that leave more labels than the longest AND_3 length tabulated are not tested"""
    Lmax = max(R3)
    return all(restriction_ok(seq, c, R3) for c in range(n) if len(seq) - seq.count(c) <= Lmax)


if __name__ == '__main__':
    L = int(sys.argv[1])
    cnt_max = max(L - 2 * 1, 10)
    t0 = time.time()
    seqs = gen_sequences(4, L)
    need = int(sys.argv[2]) if len(sys.argv) > 2 else L - min(min(profile(s, 4)) for s in seqs)
    R3 = and3_patterns(need)
    from n4_filter import survives as lemma_ok
    keep = [s for s in seqs if survives(s, R3)]
    both = [s for s in keep if lemma_ok(s)]
    print(f"L={L}: {len(seqs)} classes {dict(collections.Counter(profile(s, 4) for s in seqs))}")
    print(f"   restriction filter: {len(keep)} {dict(collections.Counter(profile(s, 4) for s in keep))}")
    print(f"   restriction + lemmas: {len(both)} {dict(collections.Counter(profile(s, 4) for s in both))}  ({time.time()-t0:.0f}s)")
