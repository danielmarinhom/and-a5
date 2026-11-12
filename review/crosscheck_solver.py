"""Cross-check solver_ref (variable-by-variable meet in the middle) against brute.c
(position-order DFS) by comparing TOTAL solution counts, with and without symmetry reduction
and for several variable orders.  Run: python crosscheck_solver.py"""
import subprocess, json, random, itertools, sys, time
from patterns import patterns

def run(exe, args, pats):
    inp = "\n".join("".join(map(str, p)) for p in pats) + "\n"
    out = subprocess.run([exe] + args, input=inp, capture_output=True, text=True)
    if out.returncode != 0:
        print(out.stderr); raise SystemExit("solver failed")
    return [json.loads(l) for l in out.stdout.splitlines() if l.strip()]

def randpat(L, k, rng):
    while True:
        p = [rng.randrange(k) for _ in range(L)]
        if len(set(p)) == k:
            return tuple(p)

rng = random.Random(12345)
tests = []   # (group, brute mode, patterns)
tests.append(("S3", "-naive", [p for L in (4, 6, 8) for p in patterns(L, 2)] + [p for L in range(6, 11) for p in patterns(L, 3)]))
tests.append(("S3", "-naive", [p for L in (8, 9, 10) for p in patterns(L, 4)]))
tests.append(("S3", "-naive", [randpat(L, k, rng) for k in (2, 3, 4) for L in (7, 8, 9, 10) for _ in range(15)]))   # arbitrary (non-reduced) sequences
tests.append(("S3", "-forced", rng.sample(patterns(12, 4), 40) + rng.sample(patterns(13, 4), 40)))
tests.append(("A4", "-naive", [p for L in (4, 6) for p in patterns(L, 2)] + [p for L in (6, 7, 8) for p in patterns(L, 3)]))
tests.append(("A4", "-forced", [p for L in (9, 10) for p in patterns(L, 3)] + rng.sample(patterns(10, 4), 20) + [randpat(L, k, rng) for k in (3, 4) for L in (9, 10) for _ in range(10)]))
tests.append(("S4", "-forced", [p for L in (6, 7, 8) for p in patterns(L, 3)] + rng.sample(patterns(9, 4), 6)))
tests.append(("A5", "-naive", [p for L in (4,) for p in patterns(L, 2)]))
tests.append(("A5", "-forced", [p for L in (4, 6) for p in patterns(L, 2)] + [p for L in (6, 7) for p in patterns(L, 3)] + [(0,0,1,1,0,1),(0,1,1,0,1,0,2,2)]))
if "--long" in sys.argv:
    tests.append(("A5", "-forced", [p for L in (8,) for p in patterns(L, 3)]))

allok = True
for grp, mode, pats in tests:
    t0 = time.time()
    b = run("./brute.exe", [grp, mode], pats)
    tb = time.time() - t0
    variants = [["count"], ["count", "-nosym"]]
    k = max(max(p) for p in pats) + 1
    res = {}
    for v in variants:
        res[" ".join(v)] = run("./solver_ref.exe", [grp] + v, pats)
    # other variable orders, pattern by pattern (same k only)
    bad = 0; npos = 0
    for i, p in enumerate(pats):
        kk = max(p) + 1
        tot = b[i]["total"]
        if tot > 0: npos += 1
        got = [res[key][i]["total"] for key in res]
        perms = list(itertools.permutations(range(kk)))
        rng.shuffle(perms)
        for pi in perms[:3]:
            r = run("./solver_ref.exe", [grp, "count", "-order", "".join(map(str, pi))], [p])
            got.append(r[0]["total"])
        if any(g != tot for g in got):
            bad += 1; allok = False
            print("MISMATCH", grp, p, "brute", tot, "solver", got)
    print(f"{grp} {mode}: {len(pats)} patterns ({npos} with solutions), mismatches: {bad}, brute time {tb:.1f}s")
print("ALL COUNTS AGREE" if allok else "DISAGREEMENT FOUND")
