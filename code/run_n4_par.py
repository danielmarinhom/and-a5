"""Parallel exhaustive search for AND_4 programs over A5 of a given length L.

Every label sequence (up to rotation, reversal, relabeling; no two cyclically adjacent equal
labels; every variable read at least twice) is given to solver.c, which decides whether some
assignment of non-identity elements computes AND_4.  Results are appended to a JSONL log so the
run can be resumed.   usage: python run_n4_par.py L [workers] [chunk] [lemma]
With "lemma", label sequences excluded by Lemmas 2 and 3 of the paper (n4_filter.py) are skipped.
With "restrict", those excluded by the restriction lemma and the AND_3 tables (n4_restrict.py).
"""
import sys, os, json, time, collections
from concurrent.futures import ThreadPoolExecutor
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from driver import *

L = int(sys.argv[1])
workers = int(sys.argv[2]) if len(sys.argv) > 2 else 5
chunk = int(sys.argv[3]) if len(sys.argv) > 3 else 4
G = A5()
log = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'work', f'n4_L{L}.jsonl')
os.makedirs(os.path.dirname(log), exist_ok=True)
seqs = gen_sequences(4, L)
if len(sys.argv) > 4 and sys.argv[4] == 'lemma':
    from n4_filter import survives
    nall = len(seqs)
    seqs = [s for s in seqs if survives(s)]
    print(f"lemma filter: {nall} -> {len(seqs)} label classes", flush=True)
if len(sys.argv) > 4 and sys.argv[4] == 'restrict':
    import n4_restrict
    R3 = n4_restrict.and3_patterns(int(sys.argv[5]) if len(sys.argv) > 5 else 10)
    nall = len(seqs)
    seqs = [s for s in seqs if n4_restrict.survives(s, R3)]
    print(f"restriction filter (AND_3 patterns up to length {max(R3)}): {nall} -> {len(seqs)} label classes", flush=True)
done = {}
if os.path.exists(log):
    for line in open(log):
        r = json.loads(line)
        done[tuple(r['seq'])] = r
todo = [s for s in seqs if s not in done]
allp = collections.Counter(profile(s, 4) for s in seqs)
print(f"L={L}: {len(seqs)} label classes {dict(allp)}; already done {len(done)}; todo {len(todo)}", flush=True)
# hardest (highest max multiplicity) last
todo.sort(key=lambda s: (max(profile(s, 4)), min(profile(s, 4)) != 2, s))
chunks = [todo[i:i + chunk] for i in range(0, len(todo), chunk)]
t0 = time.time()


def work(ch):
    t1 = time.time()
    res = run(G, 4, ch, maxex=1, maxsol=1)
    out = []
    for s, c, h, ex in res:
        rec = {'seq': list(s), 'count': c, 'ex': [list(e) for e in ex], 'time': (time.time() - t1) / len(ch)}
        if c > 0:
            ok, o = check_AND(G, list(zip(s, ex[0])), 4)
            rec['verified'] = bool(ok)
        out.append(rec)
    return out


nd = 0
with ThreadPoolExecutor(workers) as ex, open(log, 'a') as f:
    for out in ex.map(work, chunks):
        for rec in out:
            f.write(json.dumps(rec) + "\n")
            done[tuple(rec['seq'])] = rec
            if rec['count'] > 0:
                print("FOUND", rec, flush=True)
        f.flush()
        nd += len(out)
        if nd % (chunk * 10) == 0:
            print(f"  {nd}/{len(todo)} done, {time.time()-t0:.0f}s", flush=True)
good = [r for r in done.values() if r['count'] > 0]
print(f"L={L}: {len(done)}/{len(seqs)} label classes decided; realizable: {len(good)}  ({time.time()-t0:.0f}s)", flush=True)
for r in good[:10]:
    print("   ", r['seq'], r['ex'][0], r.get('verified'))
