import os, sys, subprocess, itertools, collections, time
import os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from groups import *

SOLVER = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'solver')


def canon(seq):
    """canonical form under rotation, reversal and variable relabeling"""
    L = len(seq)
    best = None
    for rev in (False, True):
        s = seq[::-1] if rev else seq
        for r in range(L):
            t = s[r:] + s[:r]
            mp = {}
            out = []
            for v in t:
                if v not in mp:
                    mp[v] = len(mp)
                out.append(mp[v])
            out = tuple(out)
            if best is None or out < best:
                best = out
    return best


def gen_sequences(n, L, profiles=None, mmin=2):
    """canonical label sequences of length L using exactly n variables, each >= mmin times,
    no two cyclically adjacent equal labels.  profiles: optional set of sorted multiplicity tuples."""
    res = set()
    seq = []
    cnt = [0] * n

    def rec(i, maxlab):
        if i == L:
            if maxlab != n - 1:
                return
            if seq[0] == seq[-1]:
                return
            if any(c < mmin for c in cnt):
                return
            if profiles is not None and tuple(sorted(cnt)) not in profiles:
                return
            res.add(canon(tuple(seq)))
            return
        # remaining positions must be able to fill deficits
        rem = L - i
        deficit = sum(max(0, mmin - cnt[v]) for v in range(maxlab + 1)) + mmin * (n - 1 - maxlab)
        if deficit > rem:
            return
        for v in range(min(maxlab + 2, n)):
            if i > 0 and seq[-1] == v:
                continue
            seq.append(v)
            cnt[v] += 1
            rec(i + 1, max(maxlab, v))
            cnt[v] -= 1
            seq.pop()

    seq.append(0)
    cnt[0] = 1
    rec(1, 0)
    return sorted(res)


def group_input(G, nv, allowed=None):
    lines = [f"{G.N} {G.id}"]
    for i in range(G.N):
        lines.append(" ".join(str(int(x)) for x in G.mul[i]))
    lines.append(" ".join(str(int(x)) for x in G.inv))
    lines.append(" ".join(str(int(x)) for x in G.aut_cls_of))
    reps = [c[0] for c in G.aut_cls]
    lines.append(f"{len(reps)} " + " ".join(map(str, reps)))
    # orbit representatives of all elements under the stabilizer (in the overgroup) of each rep
    blocks = []
    for r in reps:
        R = G.elems[r]
        stab = [u for u in G.over if pmul(pmul(u, R), pinv(u)) == R]
        seen = set()
        orb = []
        for g in range(G.N):
            if g in seen:
                continue
            orb.append(g)
            Gm = G.elems[g]
            for u in stab:
                seen.add(G.idx[pmul(pmul(u, Gm), pinv(u))])
        blocks.append(f"{r} {len(orb)} " + " ".join(map(str, orb)))
    lines.append(str(len(blocks)))
    lines.extend(blocks)
    lines.append(str(nv))
    for j in range(nv):
        if allowed is None:
            flags = [1] * G.N
        else:
            flags = [1 if g in allowed[j] else 0 for g in range(G.N)]
        lines.append(" ".join(map(str, flags)))
    return "\n".join(lines) + "\n"


def run(G, n, seqs, allowed=None, maxex=0, timeout=None, maxsol=0):
    inp = group_input(G, n, allowed)
    inp += f"{len(seqs)} {maxex} {maxsol}\n"
    for s in seqs:
        inp += f"{len(s)} " + " ".join(map(str, s)) + "\n"
    out = subprocess.run([SOLVER], input=inp, capture_output=True, text=True, timeout=timeout).stdout
    results = []
    cur_ex = []
    for line in out.splitlines():
        if line.startswith("SEQ"):
            cur_ex = []
        elif line.startswith("EX"):
            cur_ex.append(tuple(int(x) for x in line.split()[1:]))
        elif line.startswith("RES"):
            parts = line.split()
            sid = int(parts[1]); cnt = int(parts[2])
            hist = {int(a): int(b) for a, b in (p.split(':') for p in parts[3:])}
            results.append((seqs[sid], cnt, hist, cur_ex))
    return results


def profile(seq, n):
    return tuple(sorted(collections.Counter(seq)[v] for v in range(n)))


def min_length(G, n, Lmax, allowed=None, verbose=True):
    for L in range(2 * n, Lmax + 1):
        seqs = gen_sequences(n, L)
        t0 = time.time()
        res = run(G, n, seqs, allowed)
        good = [(s, c, h) for s, c, h, _ in res if c > 0]
        if verbose:
            profs = collections.Counter(profile(s, n) for s, c, h in good)
            print(f"  {G.name} n={n} L={L}: {len(seqs)} label classes, {len(good)} with solutions "
                  f"{dict(profs)}  ({time.time()-t0:.1f}s)")
        if good:
            return L, good
    return None, []
