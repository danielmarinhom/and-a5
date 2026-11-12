"""Soundness test of the restriction filter where solutions exist: the same filter one level down.
AND_3 label patterns (lengths 8..10, exhaustively decided by the solver) versus the filter built from
the AND_2 patterns: every realizable AND_3 pattern must survive."""
import sys, os, itertools, json
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'code'))
from driver import gen_sequences, canon, run, profile
from groups import A5
from n4_restrict import reduce_cyclic, and3_patterns
G = A5()
R2 = {}
for L in range(4, 9):
    seqs = gen_sequences(2, L)
    res = run(G, 2, seqs, maxex=0, maxsol=1) if seqs else []
    R2[L] = set(s for s, c, h, ex in res if c > 0)
    print(f"AND_2, length {L}: {len(seqs)} label classes, realizable {len(R2[L])}")
def ok(seq, c):
    rest = [v for v in seq if v != c]
    names = sorted(set(rest)); rest = [names.index(v) for v in rest]
    for keep in range(len(rest), 3, -1):
        for pos in itertools.combinations(range(len(rest)), keep):
            t = reduce_cyclic([rest[i] for i in pos])
            if len(t) >= 4 and len(set(t)) == 2 and canon(t) in R2.get(len(t), ()):
                return True
    return False
R3 = and3_patterns(10)
tot = bad = pruned = 0
for L in (8, 9, 10):
    for s in gen_sequences(3, L):
        surv = all(ok(s, c) for c in range(3) if L - s.count(c) <= max(R2))
        real = s in R3[L]
        tot += 1
        if real and not surv: bad += 1; print("FILTER UNSOUND on", s)
        if not surv: pruned += 1
print(f"AND_3 patterns of length 8..10: {tot}; pruned by the AND_2 restriction filter: {pruned}; realizable but pruned (must be 0): {bad}")
