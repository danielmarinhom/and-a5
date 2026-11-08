import sys
import os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from groups import *

G = A5()
print(G.name, G.N, "aut classes sizes:", [len(c) for c in G.aut_cls], "conj classes:", [len(c) for c in G.cls])
five = [a for a in range(G.N) if G.ctype(a) == (5,)]
print("#5-cycles", len(five))

# Barrington commutator for AND_2 with 5-cycle output
found = None
for a in five:
    for b in five:
        c = G.comm(a, b)
        if G.ctype(c) == (5,):
            found = (a, b, c)
            break
    if found:
        break
a, b, c = found
P2 = [(0, a), (1, b), (0, int(G.inv[a])), (1, int(G.inv[b]))]
print("AND_2 commutator:", check_AND(G, P2, 2), "len", len(P2))

# nested [[x1,x2],x3] length 10
for d in five:
    out = G.comm(c, d)
    if G.ctype(out) == (5,):
        break
inner = P2
P3 = inner + [(2, d)] + inverse_program(G, inner) + [(2, int(G.inv[d]))]
print("AND_3 nested commutator:", check_AND(G, P3, 3), "len", len(P3))

# conjugation-commutator template [x y x^-1, w], y in <w>
w = five[0]
y = w
sols = []
for x in five:
    yx = G.conj(x, y)
    out = G.comm(yx, w)
    if out != G.id:
        sols.append((x, G.ctype(out)))
print("template [x y x^-1, w] with y=w: #x giving nontrivial output:", len(sols),
      "output types:", sorted(set(t for _, t in sols)))
x = [s for s, t in sols if t == (5,)][0]
xi = int(G.inv[x]); yi = int(G.inv[y]); wi = int(G.inv[w])
T = [(0, x), (1, y), (0, xi), (2, w), (0, x), (1, yi), (0, xi), (2, wi)]
print("AND_3 template:", check_AND(G, T, 3), "len", len(T), "mult", multiplicities(T, 3))

# S3 version
H = S3()
ok = False
for cc in range(H.N):
    for bb in range(H.N):
        if H.comm(cc, bb) != H.id:
            continue
        for aa in range(H.N):
            if H.comm(cc, H.conj(aa, bb)) != H.id:
                prog = [(2, cc), (0, aa), (1, bb), (0, int(H.inv[aa])), (2, int(H.inv[cc])),
                        (0, aa), (1, int(H.inv[bb])), (0, int(H.inv[aa]))]
                r = check_AND(H, prog, 3)
                print("S3 length-8 AND_3:", r, [H.elems[z] for _, z in prog])
                ok = True
                break
        if ok:
            break
    if ok:
        break
