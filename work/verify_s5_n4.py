"""Stand-alone check of the length-12 programs over S5 computing AND_4 found by the search
(witnesses printed by review/solver_ref.exe S5 first).  A program is a list of (variable, z) with z
a permutation of {0..4} given as a list p, p[j] = image of j; P(S) = product, in program order, of
the z whose variable is in S, with (p*q)(j) = p(q(j)).  It computes AND_4 iff P(S) is the identity
for every proper subset S and not the identity for S = all four variables.
Writes data/programs_s5_n4.json (programs normalised to this convention)."""
import json, itertools, os, sys
here = os.path.dirname(os.path.abspath(__file__))
rows = [json.loads(l) for l in open(os.path.join(here, 's5', 'L12_surv.jsonl')) if l.strip()]
E = (0, 1, 2, 3, 4)
mul = lambda p, q: tuple(p[i] for i in q)          # (p*q)(j) = p(q(j))


def computes_and(prog, n=4):
    for S in range(1 << n):
        v = E
        for var, z in prog:
            if (S >> var) & 1:
                v = mul(v, z)
        if (v == E) != (S != (1 << n) - 1):
            return False
    return True


def parity(p):
    return sum(1 for i in range(5) for j in range(i) if p[j] > p[i]) % 2


out = []
for r in rows:
    if not r['realizable']:
        continue
    prog = [(int(c), tuple(z)) for c, z in zip(r['seq'], r['witness'])]
    if not computes_and(prog):
        prog = prog[::-1]                       # other composition convention = reversed program
    assert computes_and(prog), r['seq']
    assert all(z != E for _, z in prog)
    reads = sorted(sum(1 for v, _ in prog if v == k) for k in range(4))
    odd = sum(parity(z) for _, z in prog)
    out.append({'labels': "".join(str(v) for v, _ in prog), 'reads': reads, 'odd_elements': odd,
                'program': [[v, list(z)] for v, z in prog]})
    print(f"{out[-1]['labels']}  reads {reads}  odd permutations used: {odd} of 12  -> computes AND_4 on all 16 inputs")
print(len(out), "programs of length 12 over S5 verified")
assert all(o['odd_elements'] > 0 for o in out)
json.dump({"convention": "program = list of [variable, permutation p of {0..4}], p[j] = image of j; "
           "(p*q)(j) = p(q(j)); P(S) = product in program order of the permutations whose variable is in S; "
           "P(S) = identity for every proper subset S of the four variables, not the identity for all four",
           "programs": out}, open(os.path.join(here, '..', 'data', 'programs_s5_n4.json'), 'w'), indent=1)
