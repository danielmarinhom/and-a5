"""Discriminating test of the restriction filter at n = 4, length 14 (where programs exist):
run the solver on label patterns the filter discards (must find nothing) and on patterns it keeps."""
import sys, os, json, random, time, collections
from concurrent.futures import ThreadPoolExecutor
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'code'))
from driver import *
import n4_restrict
G = A5()
R3 = n4_restrict.and3_patterns(10)
seqs = gen_sequences(4, 14)
keep = [s for s in seqs if n4_restrict.survives(s, R3)]
kset = set(keep)
pruned = [s for s in seqs if s not in kset]
print(f"L=14: {len(seqs)} classes; kept {len(keep)} {dict(collections.Counter(profile(s,4) for s in keep))}; pruned {len(pruned)}", flush=True)
random.seed(14)
sample = random.sample(pruned, int(sys.argv[1]) if len(sys.argv) > 1 else 60)
out = open(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'n4_L14_sample.jsonl'), 'a')
def work(job):
    kind, s = job
    t0 = time.time()
    try:
        (s2, c, h, ex), = run(G, 4, [s], maxex=1, maxsol=1, timeout=TIMEOUT)
    except Exception as e:          # solver exceeded the time limit: undecided
        return {'kind': kind, 'seq': list(s), 'count': None, 'time': time.time() - t0}
    return {'kind': kind, 'seq': list(s), 'count': c, 'time': time.time() - t0}
TIMEOUT = float(sys.argv[3]) if len(sys.argv) > 3 else 900
nkept = int(sys.argv[2]) if len(sys.argv) > 2 else 0
jobs = [('pruned', s) for s in sample] + [('kept', s) for s in random.sample(keep, nkept)]
n = collections.Counter()
from concurrent.futures import as_completed
with ThreadPoolExecutor(4) as ex:
    for fut in as_completed([ex.submit(work, j) for j in jobs]):
        r = fut.result()
        out.write(json.dumps(r) + chr(10)); out.flush()
        n[(r['kind'], None if r['count'] is None else r['count'] > 0)] += 1
        if r['kind'] == 'pruned' and r['count']:
            print("FILTER UNSOUND:", r, flush=True)
print("results (kind, realizable; None = time limit): count ->", dict(n), flush=True)
