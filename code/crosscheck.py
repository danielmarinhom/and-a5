import sys, itertools
import os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from driver import *
import numpy as np

def brute_count(G, n, seq):
    L = len(seq)
    nonid = [g for g in range(G.N) if g != G.id]
    full = (1 << n) - 1
    cnt = 0
    for zs in itertools.product(nonid, repeat=L):
        ok = True
        for S in range(1, full):
            r = G.id
            for v, z in zip(seq, zs):
                if (S >> v) & 1:
                    r = G.mul[r, z]
            if r != G.id:
                ok = False; break
        if ok:
            r = G.id
            for z in zs:
                r = G.mul[r, z]
            if r != G.id:
                cnt += 1
    return cnt

G = S3()
# solver with no symmetry reduction: hack reps = all elements by temporarily replacing aut classes
class NoSym: pass
import copy
H = copy.copy(G)
H.aut_cls = [[g] for g in range(G.N)]
H.aut_cls_of = np.arange(G.N, dtype=np.int32)
H.over = [tuple(range(len(G.elems[0])))]
for n, L in [(2,4),(2,5),(2,6),(3,7),(3,8)]:
    seqs = gen_sequences(n, L)
    res = run(H, n, seqs, maxex=1000000)
    for (s, c, h, ex) in res:
        b = brute_count(G, n, s)
        # verify examples
        for e in ex:
            ok, out = check_AND(G, list(zip(s, e)), n)
            assert ok
        print(n, L, s, "solver", c, "brute", b, "OK" if b == c else "MISMATCH")
