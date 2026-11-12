"""Restriction filter (referee's own derivation from Lemma 'restriction').

If P computes AND_4 with label pattern s (non-identity elements) and c is a variable, then fixing
x_c = 1 and pushing constants to the end gives a normal-form program Q on the other three variables
with label sequence s|U (c removed), non-identity elements, computing AND_3.  Then reduce:
a maximal cyclic run of >= 2 equal labels is merged into ONE instruction, which is either
non-identity (keep one label) or the identity (delete the run); repeat until no two cyclically
adjacent labels are equal.  The result computes AND_3 with non-identity elements, so its pattern
must be in the table of realizable AND_3 patterns.

  FINE  reductions: exactly the terminal sequences of the process above (single instructions are
        never deleted, because their elements are non-identity).
  COARSE reductions: collapse(s|keep) over all subsets keep (what the STATEMENT of the lemma says:
        'deleting further positions and merging').  FINE is a subset of COARSE.

A pattern survives if for every variable c whose removal leaves <= Lmax (=10) labels some reduction
is a realizable AND_3 pattern (tables complete for lengths <= 10; nothing realizable below 8).
"""
import json, sys, itertools
from patterns import patterns, canon, collapse


def runs_cyclic(seq):
    """maximal cyclic runs as lists of indices"""
    n = len(seq)
    if n == 0:
        return []
    if all(a == seq[0] for a in seq):
        return [list(range(n))]
    # start at a boundary
    st = next(i for i in range(n) if seq[i] != seq[i - 1])
    runs = []
    cur = [st]
    for d in range(1, n):
        i = (st + d) % n
        if seq[i] == seq[cur[-1]]:
            cur.append(i)
        else:
            runs.append(cur); cur = [i]
    runs.append(cur)
    return runs


def fine_reductions(seq):
    seen = set()
    out = set()
    stack = [tuple(seq)]
    while stack:
        s = stack.pop()
        key = canon(s) if s else ()
        if key in seen:
            continue
        seen.add(key)
        rs = runs_cyclic(s)
        long_runs = [r for r in rs if len(r) >= 2]
        if not long_runs:
            out.add(key)
            continue
        # every long run: keep one label or delete it (all combinations)
        for choice in itertools.product((0, 1), repeat=len(long_runs)):
            drop = set()
            for r, ch in zip(long_runs, choice):
                drop.update(r if ch == 0 else r[1:])
            stack.append(tuple(a for i, a in enumerate(s) if i not in drop))
    return out


def coarse_reductions(seq):
    out = set()
    n = len(seq)
    for mask in range(1, 1 << n):
        t = collapse([seq[i] for i in range(n) if mask >> i & 1])
        out.add(canon(t))
    return out


def survives(seq, table, k, mode, Lmax=10):
    for c in range(k):
        rest = [a for a in seq if a != c]
        if len(rest) > Lmax:
            continue
        red = fine_reductions(rest) if mode == "fine" else coarse_reductions(rest)
        if not any(r in table for r in red):
            return False
    return True


if __name__ == "__main__":
    t3 = json.load(open("and3_ref.json"))
    table3 = set(tuple(int(ch) for ch in s) for L in t3 for s in t3[L]["realizable"])
    res = {}
    for L in (8, 9, 10, 11, 12, 13, 14):
        pats = patterns(L, 4)
        row = {"patterns": len(pats)}
        for mode in ("fine", "coarse"):
            sv = [p for p in pats if survives(p, table3, 4, mode)]
            row[mode] = len(sv)
            with open("survivors_%s_L%d.txt" % (mode, L), "w") as f:
                f.write("".join("".join(map(str, p)) + "\n" for p in sv))
        print("L=%d: %d patterns; survive fine filter: %d; coarse filter: %d" % (L, len(pats), row["fine"], row["coarse"]))
        res[L] = row
    # one level down: AND_3 patterns filtered by the AND_2 patterns (01)^2,(01)^3,(01)^4
    table2 = {canon((0, 1) * r) for r in (2, 3, 4)}
    for L in (6, 7, 8, 9, 10):
        pats = patterns(L, 3)
        real = set(tuple(int(ch) for ch in s) for s in t3[str(L)]["realizable"])
        for mode in ("fine", "coarse"):
            sv = set(p for p in pats if survives(p, table2, 3, mode, Lmax=8))
            print("  AND_3 L=%d (%d patterns, %d realizable): AND_2-filter (%s) keeps %d; all realizable kept: %s"
                  % (L, len(pats), len(real), mode, len(sv), real <= sv))
    json.dump(res, open("filter_counts.json", "w"), indent=1)
