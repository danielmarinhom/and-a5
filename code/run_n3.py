import sys
import os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from driver import *
# validate solver on known small cases
for G in [S3(), D4(), Q8(), A4(), S4(), A5()]:
    # centralizer normality
    nonnormal = False
    for c in range(G.N):
        C = set(G.centralizer(c))
        for g in range(G.N):
            if any(G.conj(g, h) not in C for h in C):
                nonnormal = True; break
        if nonnormal: break
    print(G.name, "order", G.N, "has non-normal centralizer:", nonnormal)
    L, good = min_length(G, 2, 6)
    print("   min L(AND_2) =", L)
    L, good = min_length(G, 3, 10)
    print("   min L(AND_3) =", L, " profiles:", sorted(set(profile(s,3) for s,_,_ in good)))
