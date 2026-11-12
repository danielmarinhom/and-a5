"""Label sequences for AND_4 of length L that survive the structural lemmas of the paper
(valid in every group).  If a variable c is read exactly twice, rotate it to the front:
P = c V c X.  Then V and X each contain every other variable (Lemma 2), and at most one variable
occurs exactly once in V, and at most one in X (Lemma 3 applied to V and to X).

usage: python n4_filter.py L        (prints the counts by multiplicity profile)
"""
import sys, os, collections, time
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from driver import gen_sequences, profile


def survives(seq, n=4):
    cnt = collections.Counter(seq)
    for c in range(n):
        if cnt[c] != 2:
            continue
        i, j = [p for p, v in enumerate(seq) if v == c]
        V = seq[i + 1:j]
        X = seq[j + 1:] + seq[:i]
        for part in (V, X):
            pc = collections.Counter(part)
            if any(pc[v] == 0 for v in range(n) if v != c):
                return False
            if sum(1 for v in range(n) if v != c and pc[v] == 1) > 1:
                return False
    return True


if __name__ == '__main__':
    L = int(sys.argv[1])
    t0 = time.time()
    seqs = gen_sequences(4, L)
    keep = [s for s in seqs if survives(s)]
    print(f"L={L}: {len(seqs)} classes {dict(collections.Counter(profile(s, 4) for s in seqs))}")
    print(f"   after lemma filter: {len(keep)} {dict(collections.Counter(profile(s, 4) for s in keep))}  ({time.time()-t0:.0f}s)")
