"""Run the referee's solver on all AND_3 label patterns of lengths 6..10 over A5 and store the
realizable ones (review/and3_ref.json).  Compare with work/and3_patterns.json."""
import subprocess, json, sys
from patterns import patterns, canon
exe = sys.argv[1] if len(sys.argv) > 1 else "./solver_ref.exe"
res = {}
for L in range(6, 11):
    pats = patterns(L, 3)
    out = subprocess.run([exe, "A5", "first"], input="\n".join("".join(map(str, p)) for p in pats) + "\n",
                         capture_output=True, text=True).stdout
    rows = [json.loads(l) for l in out.splitlines()]
    res[L] = {"classes": len(pats), "realizable": [r["seq"] for r in rows if r["realizable"]],
              "time": sum(r["time"] for r in rows)}
    print(L, "classes", len(pats), "realizable", len(res[L]["realizable"]), res[L]["realizable"], "time %.1fs" % res[L]["time"])
json.dump(res, open("and3_ref.json", "w"), indent=1)
ref = json.load(open("../work/and3_patterns.json"))
ok = True
for L in range(6, 11):
    mine = sorted(res[L]["realizable"])
    theirs = sorted("".join(map(str, canon(p))) for p in ref["realizable"][str(L)])
    same = (mine == theirs) and ref["classes"][str(L)] == res[L]["classes"]
    ok &= same
    print("L=%d: agrees with work/and3_patterns.json: %s" % (L, same))
print("AND3 TABLES AGREE" if ok else "AND3 TABLES DIFFER")
