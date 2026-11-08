"""Search for minimal 'relative AND' programs w.r.t. a subgroup K:
   f(S) in K for every proper subset S, f(full) not in K."""
import os, sys, subprocess, collections, time
import os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from groups import *

SOLVER = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'solver_rel')


def canon_lin(seq):
    best = None
    for s in (seq, seq[::-1]):
        mp = {}
        out = []
        for v in s:
            if v not in mp:
                mp[v] = len(mp)
            out.append(mp[v])
        out = tuple(out)
        if best is None or out < best:
            best = out
    return best


def gen_lin(n, L, mmin=1):
    res = set()
    seq = []
    cnt = [0] * n

    def rec(i, maxlab):
        if i == L:
            if maxlab != n - 1 or any(c < mmin for c in cnt):
                return
            res.add(canon_lin(tuple(seq)))
            return
        rem = L - i
        deficit = sum(max(0, mmin - cnt[v]) for v in range(maxlab + 1)) + mmin * (n - 1 - maxlab)
        if deficit > rem:
            return
        for v in range(min(maxlab + 2, n)):
            if seq and seq[-1] == v:
                continue
            seq.append(v); cnt[v] += 1
            rec(i + 1, max(maxlab, v))
            cnt[v] -= 1; seq.pop()
    rec(0, -1)
    return sorted(res)


def rel_input(G, nv, K, allowed=None):
    K = set(K)
    # coset index of gK
    cos = {}
    cosof = [0] * G.N
    for g in range(G.N):
        key = frozenset(G.m(g, k) for k in K)
        if key not in cos:
            cos[key] = len(cos)
        cosof[g] = cos[key]
    # symmetry group: automorphisms (overgroup conjugations) stabilising K
    U = [u for u in G.over if set(G.apply_aut(u, k) for k in K) == K]
    # classes under U
    seen = set(); reps = []; acls = [0] * G.N
    for g in range(G.N):
        if g in seen:
            continue
        orb = set(G.apply_aut(u, g) for u in U)
        for x in orb:
            acls[x] = len(reps)
        seen |= orb
        reps.append(g)
    lines = [f"{G.N} {G.id}"]
    for i in range(G.N):
        lines.append(" ".join(str(int(x)) for x in G.mul[i]))
    lines.append(" ".join(str(int(x)) for x in G.inv))
    lines.append(" ".join(map(str, cosof)))
    lines.append(" ".join(map(str, acls)))
    lines.append(f"{len(reps)} " + " ".join(map(str, reps)))
    blocks = []
    for r in reps:
        R = G.elems[r]
        stab = [u for u in U if G.apply_aut(u, r) == r]
        s2 = set(); orb = []
        for g in range(G.N):
            if g in s2:
                continue
            orb.append(g)
            for u in stab:
                s2.add(G.apply_aut(u, g))
        blocks.append(f"{r} {len(orb)} " + " ".join(map(str, orb)))
    lines.append(str(len(blocks)))
    lines.extend(blocks)
    lines.append(str(nv))
    for j in range(nv):
        flags = [1] * G.N if allowed is None else [1 if g in allowed[j] else 0 for g in range(G.N)]
        lines.append(" ".join(map(str, flags)))
    return "\n".join(lines) + "\n"


def run_rel(G, n, K, seqs, allowed=None, maxex=1, maxsol=1):
    inp = rel_input(G, n, K, allowed)
    inp += f"{len(seqs)} {maxex} {maxsol}\n"
    for s in seqs:
        inp += f"{len(s)} " + " ".join(map(str, s)) + "\n"
    out = subprocess.run([SOLVER], input=inp, capture_output=True, text=True).stdout
    results = []
    cur = []
    for line in out.splitlines():
        if line.startswith("SEQ"):
            cur = []
        elif line.startswith("EX"):
            cur.append(tuple(int(x) for x in line.split()[1:]))
        elif line.startswith("RES"):
            p = line.split()
            results.append((seqs[int(p[1])], int(p[2]), cur))
    return results


def check_rel(G, prog, n, K):
    f = eval_program(G, prog, n)
    full = (1 << n) - 1
    return all(int(f[S]) in K for S in range(full)) and int(f[full]) not in K


def min_rel(G, n, K, Lmax, label=""):
    for L in range(n, Lmax + 1):
        seqs = gen_lin(n, L)
        t0 = time.time()
        res = run_rel(G, n, K, seqs)
        good = [(s, c, ex) for s, c, ex in res if c > 0]
        for s, c, ex in good:
            assert check_rel(G, list(zip(s, ex[0])), n, set(K)), "verification failed"
        profs = collections.Counter(tuple(sorted(collections.Counter(s).values())) for s, _, _ in good)
        print(f"  {label} n={n} L={L}: {len(seqs)} seqs, {len(good)} realizable {dict(profs)} ({time.time()-t0:.1f}s)", flush=True)
        if good:
            return L, good
    return None, []


if __name__ == '__main__':
    G = A5()
    FIVE = [a for a in range(G.N) if G.ctype(a) == (5,)]
    w = FIVE[0]
    Z5 = [x for x in range(G.N) if G.comm(x, w) == G.id and (x == G.id or G.ctype(x) == (5,))]
    D5 = [g for g in range(G.N) if all(G.conj(g, z) in Z5 for z in Z5)]
    invs = [a for a in range(G.N) if G.ctype(a) == (2, 2, 1)]
    t = invs[0]
    V4 = [x for x in range(G.N) if G.comm(x, t) == G.id]
    A4 = [g for g in range(G.N) if all(G.conj(g, v) in V4 for v in V4)]
    c3 = [a for a in range(G.N) if G.ctype(a) == (3, 1, 1)][0]
    Z3 = [x for x in range(G.N) if G.comm(x, c3) == G.id]
    S3g = [g for g in range(G.N) if all(G.conj(g, v) in Z3 for v in Z3)]
    print("orders:", len(Z5), len(D5), len(V4), len(A4), len(Z3), len(S3g))
    nmax = int(sys.argv[1]) if len(sys.argv) > 1 else 3
    Lmax = int(sys.argv[2]) if len(sys.argv) > 2 else 9
    for name, K in [("Z5", Z5), ("D5", D5), ("V4", V4), ("A4", A4), ("Z3", Z3), ("S3", S3g)]:
        for n in range(2, nmax + 1):
            L, good = min_rel(G, n, K, Lmax, label=name)
            print(f"R_{name}({n}) = {L}")
