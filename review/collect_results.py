"""Summarise the solver runs in review/runs (no recomputation)."""
import json, glob, collections
def load(globs):
    rows = {}
    for g in globs:
        for f in sorted(glob.glob(g)):
            for l in open(f):
                l = l.strip()
                if not l: continue
                try: r = json.loads(l)
                except Exception: continue
                rows.setdefault(r["seq"], r)
    return rows
allp = {L: set(open("pat4_%d.txt" % L).read().split()) for L in range(8, 14)}
r13 = load(["runs/out13_[0-3].jsonl", "runs/out13r_[0-3].jsonl", "runs/partial_v3/out13_*.jsonl"])
rle = load(["runs/out_le12.jsonl", "runs/out_le12_rest.jsonl", "runs/partial_v3/out_le12.jsonl"])
print("L=13: rows %d, cover my 2061 patterns: %s, realizable: %d, cpu %.0f s, max %.0f s" % (
    len(r13), set(r13) == allp[13], sum(r["realizable"] for r in r13.values()),
    sum(r["time"] for r in r13.values()), max(r["time"] for r in r13.values())))
for L in range(8, 13):
    rows = [rle[s] for s in allp[L] if s in rle]
    print("L=%d: %d patterns, decided %d, realizable %d, cpu %.0f s" % (L, len(allp[L]), len(rows),
          sum(r["realizable"] for r in rows), sum(r["time"] for r in rows)))
prof = collections.Counter(tuple(sorted(collections.Counter(s).values())) for s in allp[13])
print("L=13 read profiles:", dict(prof))
prof = collections.Counter(tuple(sorted(collections.Counter(s).values())) for s in allp[12])
print("L=12 read profiles:", dict(prof))
sv = load(["surv13_v1_out*.jsonl"]); s12 = load(["surv12_v1_out.jsonl"])
print("92 survivors (solver v1): rows %d realizable %d cpu %.0f s; same verdict in final-solver run: %s" % (
    len(sv), sum(r["realizable"] for r in sv.values()), sum(r["time"] for r in sv.values()),
    all(r13[s]["realizable"] == sv[s]["realizable"] for s in sv if s in r13)))
print("18 survivors L=12 (solver v1): rows %d realizable %d" % (len(s12), sum(r["realizable"] for r in s12.values())))
# compare with the authors' files
from patterns import canon
for f, mine in (("../work/n4_L13.jsonl", r13), ("../work/n4_L12.jsonl", rle)):
    rows = [json.loads(l) for l in open(f)]
    keys = ["".join(map(str, canon(r["seq"]))) for r in rows]
    agree = sum(1 for k, r in zip(keys, rows) if k in mine and (r["count"] > 0) == bool(mine[k]["realizable"]))
    print("%s: %d rows, %d with count>0; in my runs %d; verdicts agree %d" % (f, len(rows), sum(r["count"] > 0 for r in rows), sum(k in mine for k in keys), agree))
print("filter_counts.json:", json.load(open("filter_counts.json")))
print("and3_ref.json:", {L: (v["classes"], v["realizable"]) for L, v in json.load(open("and3_ref.json")).items()})
