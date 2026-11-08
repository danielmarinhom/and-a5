import sys, json, pickle
import os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from gadgets import *
from exponent import rule_children
import spine
# policy programs
fam = build_family([(ONE, classmask((5,))), (ONE, classmask((3,1,1))), (ONE, classmask((2,2,1)))], cap=10000, verbose=False)
P = pickle.load(open('policy.pkl', 'rb'))
for j in range(len(fam.rules)):
    fam.rules[j] = [P['pol'][j]] if j in P['pol'] else []
C, choice = dp(fam, 64)
con = Constructor(fam, C, choice)
root = P['root']
out = {"convention": "permutation p of {0,1,2,3,4} given as list with p[j] = image of j; the product of a sequence (z_1,...,z_k) is the map j -> z_1(z_2(...z_k(j)...)); program value P(S) = product, in program order, of the z_i whose variable is in S",
       "policy": {}, "spine": {}}
for n in range(1, 17):
    prog = con.build(root, n)
    out["policy"][n] = [[v, list(G.elems[z])] for v, z in prog]
B = spine.Builder(64)
for n in range(1, 17):
    prog = B.build_A(n)
    out["spine"][n] = [[v, list(G.elems[z])] for v, z in prog]
json.dump(out, open('programs.json', 'w'))
# policy system for certificate
sysd = []
idx = {j: i for i, j in enumerate(P['reach'])}
for j in P['reach']:
    r = P['pol'][j]
    sysd.append({"type": idx[j], "rule": r[0], "children": [[idx[c], m] for c, m in rule_children(r)]})
json.dump({"types": sysd, "u_certificate": "18153/50000"}, open('policy_system.json', 'w'), indent=1)
print({n: len(out["policy"][n]) for n in out["policy"]})
print({n: len(out["spine"][n]) for n in out["spine"]})
