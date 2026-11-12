"""AND_4 over S5 (width-5 permutation branching programs that may use odd permutations).

Same method as for A5: the AND_3 label patterns realizable over S5 are tabulated for lengths up to
10 (solver.c), the restriction filter of n4_restrict.py is applied to the label patterns for n = 4
of every length 8..Lmax, and the solver decides the patterns that survive.

usage: python n4_s5.py [Lmax=13] [workers=8]
"""
import sys, os, json, time, collections
from concurrent.futures import ThreadPoolExecutor, as_completed
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from driver import *
import n4_restrict

Lmax = int(sys.argv[1]) if len(sys.argv) > 1 else 13
workers = int(sys.argv[2]) if len(sys.argv) > 2 else 8
G = S5()
W = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'work')
cache = os.path.join(W, 'and3_patterns_S5.json')
if os.path.exists(cache):
    d = json.load(open(cache))
    R3 = {int(k): set(tuple(s) for s in v) for k, v in d['realizable'].items()}
else:
    R3, allc = {}, {}
    for L in range(6, 11):
        seqs = gen_sequences(3, L)
        t0 = time.time()
        res = run(G, 3, seqs, maxex=1, maxsol=1)
        for s, c, h, ex in res:
            if c:
                assert check_AND(G, list(zip(s, ex[0])), 3)[0]
        R3[L] = set(s for s, c, h, ex in res if c > 0)
        allc[L] = len(seqs)
        print(f"S5, AND_3, length {L}: {len(seqs)} label classes, realizable {len(R3[L])}  ({time.time()-t0:.0f}s)", flush=True)
    json.dump({'group': 'S5', 'Lmax': 10, 'classes': allc,
               'realizable': {str(k): [list(s) for s in sorted(v)] for k, v in R3.items()}}, open(cache, 'w'))
print("S5 AND_3 realizable patterns:", {L: len(v) for L, v in sorted(R3.items())}, flush=True)


def work(s):
    t0 = time.time()
    (s2, c, h, ex), = run(G, 4, [s], maxex=1, maxsol=1)
    rec = {'seq': list(s), 'count': c, 'ex': [list(e) for e in ex], 'time': time.time() - t0}
    if c:
        rec['verified'] = bool(check_AND(G, list(zip(s, ex[0])), 4)[0])
    return rec


for L in range(8, Lmax + 1):
    seqs = gen_sequences(4, L)
    keep = [s for s in seqs if n4_restrict.survives(s, R3)]
    log = os.path.join(W, f'n4_S5_L{L}.jsonl')
    done = {}
    if os.path.exists(log):
        for line in open(log):
            r = json.loads(line)
            done[tuple(r['seq'])] = r
    todo = [s for s in keep if s not in done]
    print(f"S5, n=4, L={L}: {len(seqs)} label classes; restriction filter keeps {len(keep)} "
          f"{dict(collections.Counter(profile(s, 4) for s in keep))}; to solve {len(todo)}", flush=True)
    t0 = time.time()
    with ThreadPoolExecutor(workers) as ex, open(log, 'a') as f:
        for fut in as_completed([ex.submit(work, s) for s in todo]):
            r = fut.result()
            f.write(json.dumps(r) + "\n"); f.flush()
            done[tuple(r['seq'])] = r
            if r['count']:
                print("FOUND", r, flush=True)
    good = [s for s in keep if done[s]['count'] > 0]
    print(f"S5, n=4, L={L}: decided {len(keep)} surviving patterns, realizable {len(good)}  ({time.time()-t0:.0f}s)", flush=True)
