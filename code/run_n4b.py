import sys, time, collections, pickle
import os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from driver import *
G = A5()
Lmin, Lmax = int(sys.argv[1]), int(sys.argv[2])
profs_only = None
if len(sys.argv) > 3:
    profs_only = set(eval(sys.argv[3]))
for L in range(Lmin, Lmax + 1):
    seqs = gen_sequences(4, L, profiles=profs_only)
    t0 = time.time()
    res = run(G, 4, seqs, maxex=2, maxsol=1)
    good = [(s, c, h, ex) for s, c, h, ex in res if c > 0]
    profs = collections.Counter(profile(s, 4) for s, c, h, ex in good)
    allp = collections.Counter(profile(s, 4) for s in seqs)
    print(f"A5 n=4 L={L}: {len(seqs)} label classes {dict(allp)}; realizable {len(good)} {dict(profs)}  ({time.time()-t0:.1f}s)", flush=True)
    for s, c, h, ex in good[:20]:
        ok, out = check_AND(G, list(zip(s, ex[0])), 4)
        print("   ", s, profile(s,4), "verified" if ok else "FAIL", "out", G.ctype(out), [G.ctype(z) for z in ex[0]])
    pickle.dump(res, open(f'n4_L{L}.pkl', 'wb'))
