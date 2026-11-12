"""Human-readable description of a system JSON (types_and.json / formula systems)."""
import sys, json, itertools, collections
doc = json.load(open(sys.argv[1]))
def pmul(p, q): return tuple(p[i] for i in q)
def cyc(p):
    seen = set(); out = ""
    for i in range(5):
        if i not in seen and p[i] != i:
            c = [i]; seen.add(i); j = p[i]
            while j != i: c.append(j); seen.add(j); j = p[j]
            out += "(" + "".join(str(x + 1) for x in c) + ")"
    return out or "1"
def ctype(p):
    return {"1": "id"}.get(cyc(p)) or {2: "inv", 1: "3c" if cyc(p).count("(") == 1 and len(cyc(p)) == 5 else "5c"}[cyc(p).count("(")]
def kname(K):
    S = set(map(tuple, K))
    closed = all(pmul(a, b) in S for a in S for b in S)
    nm = {1: "1", 2: "Z_2", 3: "Z_3", 4: "V_4", 5: "Z_5", 6: "S_3", 10: "D_5", 12: "A_4", 60: "A_5"}
    return nm[len(S)] if closed else f"set of size {len(S)}"
for t in doc["types"]:
    K, T = t["K"], t["T"]
    cl = collections.Counter(ctype(tuple(p)) for p in T)
    tdesc = ", ".join(f"{v} {k}" for k, v in sorted(cl.items()))
    if "rule" in t:
        m = [sum(1 for o in t["word"] if o["slot"] == k) for k in (0, 1)]
        print(f"t{t['id']:<3} K: {kname(K):16s} |T|={len(T):2d} ({tdesc:18s})  {t['rule']:5s} -> t{t['children'][0]}x{m[0]}, t{t['children'][1]}x{m[1]}")
    else:
        row = f"t{t['id']:<3} K: {kname(K):16s} |T|={len(T):2d}"
        for g in ("and", "or"):
            m = [sum(1 for o in t[g]["word"] if o["slot"] == k) for k in (0, 1)]
            row += f"  {g.upper()}: t{t[g]['children'][0]}x{m[0]}, t{t[g]['children'][1]}x{m[1]}"
        print(row)
    if len(sys.argv) > 2 and len(K) <= 12 and len(T) <= 6:
        print("      K =", " ".join(cyc(tuple(p)) for p in K), "| T =", " ".join(cyc(tuple(p)) for p in T))
