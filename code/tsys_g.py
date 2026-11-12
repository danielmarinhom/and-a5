r"""
Generic version of tsys.py: the same typed-template engine for a group chosen by the environment
variable PAPR_GROUP (A5 or S5).  It is used for S5, i.e. for width-5 permutation branching programs
that may use odd permutations; tsys.py (A5, 60-bit masks) is kept unchanged so that the A5 results
are reproduced bit for bit.

Differences from tsys.py: sets are Python integers of NE bits (NE = 120 for S5), the canonical form
is the lexicographically least packed image over all affine maps with 1 in K, and the classes of
absolute types are all conjugacy classes of non-identity elements (NCLS of them; ROOTCLS is the
class of 5-cycles).  For S5 every automorphism is inner, so the twisted templates of tsys.py are
not needed.  An absolute program on at least two variables has an even output (each variable
carries an even number of odd elements), so absolute types with odd output have no rules.
"""
import sys, os, time, itertools
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import groups
from groups import eval_program

GROUP = os.environ.get('PAPR_GROUP', 'A5')
G = groups.S5() if GROUP == 'S5' else groups.A5()
NE = G.N
ID = G.id
MUL = G.mul.astype(np.int64)
INV = G.inv.astype(np.int64)
AUT = np.array([[G.apply_aut(u, g) for g in range(NE)] for u in G.over], dtype=np.int64)
NA = len(AUT)
SYM = np.concatenate([AUT, AUT[:, INV]], axis=0)     # SYM[s][x]; s >= NA: x -> u x^-1 u^-1
NS = len(SYM)
_symidx = {SYM[s].astype(np.uint8).tobytes(): s for s in range(NS)}
assert len(_symidx) == NS
SYMINVP = np.argsort(SYM, axis=1)
SID = _symidx[np.arange(NE, dtype=np.uint8).tobytes()]
SINV = _symidx[INV.astype(np.uint8).tobytes()]
IS_INVERTING = np.arange(NS) >= NA
NB = (NE + 7) // 8
_cts = sorted(set(G.ctype(g) for g in range(NE) if g != ID))
CLS3 = np.array([_cts.index(G.ctype(g)) if g != ID else -1 for g in range(NE)])
NCLS = len(_cts)
ROOTCLS = _cts.index((5,))
CLSNAME = ["".join(str(v) for v in c) for c in _cts]
PARITY = np.array([sum(1 for i in range(len(p)) for j in range(i) if p[j] > p[i]) % 2 for p in G.elems])

# ------------------------------------------------------------------ affine maps  a = s*NE + c


def aff_perm(a):
    return MUL[SYM[a // NE], a % NE]


def aff_from_perm(p):
    c = int(p[ID])
    return _symidx[MUL[p, INV[c]].astype(np.uint8).tobytes()] * NE + c


_comp_cache = {}


def aff_comp(a1, a2):
    r = _comp_cache.get((a1, a2))
    if r is None:
        r = aff_from_perm(aff_perm(a1)[aff_perm(a2)])
        _comp_cache[(a1, a2)] = r
    return r


def aff_inv(a):
    return aff_from_perm(np.argsort(aff_perm(a)))


def aff_of_sym(s):
    return s * NE + ID


AFF_ID = aff_of_sym(SID)

# ------------------------------------------------------------------ sets as integers / packed rows


def mask_of(B):
    return int.from_bytes(np.packbits(B, bitorder='little').tobytes(), 'little')


def bool_of(m):
    return np.unpackbits(np.frombuffer(int(m).to_bytes(NB, 'little'), dtype=np.uint8),
                         bitorder='little')[:NE].astype(bool)


def pack_rows(B):
    return np.packbits(B, axis=1, bitorder='little')


def ints_of_packed(P):
    return [int.from_bytes(r.tobytes(), 'little') for r in P]


def _lexmin_row(R):
    cand = np.arange(len(R))
    for col in range(R.shape[1]):
        v = R[cand, col]
        cand = cand[v == v.min()]
        if len(cand) == 1:
            break
    return int(cand[0])


def canon_full(Km, Tm):
    """(Kc, Tc, s, c): (Kc, Tc) = image of (K, T) under x -> SYM[s][x c], the least packed image
    over all affine maps whose image of K contains the identity."""
    K, T = bool_of(Km), bool_of(Tm)
    cs = INV[np.flatnonzero(K)]
    idx = MUL[SYMINVP[:, :, None], INV[cs][None, None, :]]         # (NS, NE, ncs) preimages
    idx = idx.transpose(0, 2, 1).reshape(-1, NE)
    R = np.concatenate([pack_rows(K[idx]), pack_rows(T[idx])], axis=1)
    r = _lexmin_row(R)
    s, ci = divmod(r, len(cs))
    return (int.from_bytes(R[r, :NB].tobytes(), 'little'), int.from_bytes(R[r, NB:].tobytes(), 'little'),
            s, int(cs[ci]))


# ------------------------------------------------------------------ family of types

class Family:
    def __init__(self):
        self.K = []
        self.T = []
        self.index = {}
        self.expanded = []
        self.rows = []         # per type: int32 array (R, 5): c0, c1, e0, e1, template
        self.weakcls = []      # per type: NCLS bools, classes of t k^-1 present
        self.ABS = []
        for cls in range(NCLS):
            d = int(np.flatnonzero(CLS3 == cls)[0])
            self.ABS.append(self.get_idx(1 << ID, 1 << d))

    def __len__(self):
        return len(self.K)

    def _lookup(self, kc, tc):
        idx = self.index.get((kc, tc))
        if idx is None:
            idx = len(self.K)
            self.index[(kc, tc)] = idx
            self.K.append(kc)
            self.T.append(tc)
            self.expanded.append(False)
            self.rows.append(None)
            Kb, Tb = bool_of(kc), bool_of(tc)
            d = MUL[np.ix_(np.flatnonzero(Tb), INV[np.flatnonzero(Kb)])]
            self.weakcls.append([bool((CLS3[d] == c).any()) for c in range(NCLS)])
        return idx

    def get_idx(self, Km, Tm):
        kc, tc, s, c = canon_full(Km, Tm)
        return self._lookup(kc, tc)

    def get(self, Km, Tm):
        """(idx, a): the set pair (K, T) is the image of the representative of class idx under a."""
        kc, tc, s, c = canon_full(Km, Tm)
        return self._lookup(kc, tc), aff_inv(aff_from_perm(SYM[s][MUL[:, c]]))

    def sets(self, idx):
        return bool_of(self.K[idx]), bool_of(self.T[idx])


# ------------------------------------------------------------------ templates
TEMPLATES = [
    ('prod', [(0, SID), (1, SID)]),
    ('conj', [(0, SID), (1, SID), (0, SINV)]),
    ('xyx', [(0, SID), (1, SID), (0, SID)]),
    ('comm', [(0, SID), (1, SID), (0, SINV), (1, SINV)]),
]
if GROUP == 'A5':
    TAU = G.over.index((1, 0, 2, 3, 4))
    TEMPLATES[3:3] = [('conjt', [(0, SID), (1, SID), (0, NA + TAU)]), ('xytx', [(0, SID), (1, SID), (0, TAU)])]


def word_table(occ):
    X = np.arange(NE)[:, None] + np.zeros((1, NE), dtype=np.int64)
    Y = np.arange(NE)[None, :] + np.zeros((NE, 1), dtype=np.int64)
    W = np.full((NE, NE), ID, dtype=np.int64)
    for sl, s in occ:
        W = MUL[W, SYM[s][X if sl == 0 else Y]]
    return W


WT = [word_table(occ) for _, occ in TEMPLATES]
TMULT = []
for _, occ in TEMPLATES:
    m = [0, 0]
    for sl, _s in occ:
        m[sl] += 1
    TMULT.append(tuple(m))
_ks, _ts = np.nonzero(~np.eye(NE, dtype=bool))      # all seeds (k, t), k != t


def _unique_pairs(Kx, Tx):
    P = np.concatenate([pack_rows(Kx), pack_rows(Tx)], axis=1)
    _, first = np.unique(P, axis=0, return_index=True)
    first = np.sort(first)
    return Kx[first], Tx[first]


def _closed_pairs(KW, TW, level=1, cap=3000):
    """KW[x, y], TW[x, y]: word value in K / in T.  Seeds: y of type ({k}, {t}).  Returns bool arrays
    Kx, Tx, Ky, Ty (rows = valid child pairs, closed on the y side)."""
    KWT, TWT = KW.T, TW.T
    Kx = KWT[_ks] & KWT[_ts]
    Tx = KWT[_ks] & TWT[_ts]
    ok = Kx.any(axis=1) & Tx.any(axis=1)
    z = np.zeros((0, NE), dtype=bool)
    if not ok.any():
        return z, z, z, z
    Kx, Tx = _unique_pairs(Kx[ok], Tx[ok])
    for _ in range(level - 1):
        if len(Kx) > cap:
            break
        K2 = (Kx[:, None, :] & Kx[None, :, :]).reshape(-1, NE)
        T2 = (Tx[:, None, :] & Tx[None, :, :]).reshape(-1, NE)
        good = K2.any(axis=1) & T2.any(axis=1)
        Kn, Tn = _unique_pairs(np.concatenate([Kx, K2[good]]), np.concatenate([Tx, T2[good]]))
        if len(Kn) == len(Kx):
            break
        Kx, Tx = Kn, Tn
    nKW = (~KW).astype(np.float32)
    nTW = (~TW).astype(np.float32)
    Kxf, Txf = Kx.astype(np.float32), Tx.astype(np.float32)
    Ky = ((Kxf + Txf) @ nKW) == 0
    Ty = ((Kxf @ nKW) == 0) & ((Txf @ nTW) == 0)
    Kyf, Tyf = Ky.astype(np.float32), Ty.astype(np.float32)
    Kx2 = ((Kyf + Tyf) @ nKW.T) == 0
    Tx2 = ((Kyf @ nKW.T) == 0) & ((Tyf @ nTW.T) == 0)
    diff = (Kx2 != Kx).any(axis=1) | (Tx2 != Tx).any(axis=1)
    return (np.concatenate([Kx2, Kx[diff]]), np.concatenate([Tx2, Tx[diff]]),
            np.concatenate([Ky, Ky[diff]]), np.concatenate([Ty, Ty[diff]]))


def template_pairs(K, T, ti, level=1):
    """generated child pairs for parent sets K, T: list of (Kx, Tx, Ky, Ty) integers, deduplicated."""
    W = WT[ti]
    KW, TW = K[W], T[W]
    a = _closed_pairs(KW, TW, level)
    b = _closed_pairs(KW.T, TW.T, level)
    P = np.concatenate([np.concatenate([pack_rows(a[0]), pack_rows(b[2])]),
                        np.concatenate([pack_rows(a[1]), pack_rows(b[3])]),
                        np.concatenate([pack_rows(a[2]), pack_rows(b[0])]),
                        np.concatenate([pack_rows(a[3]), pack_rows(b[1])])], axis=1)
    if not len(P):
        return []
    P = np.unique(P, axis=0)
    return [tuple(int.from_bytes(r[i * NB:(i + 1) * NB].tobytes(), 'little') for i in range(4)) for r in P]


def expand(fam, idx, templates=None, level=1):
    K, T = fam.sets(idx)
    cache = {}
    rows = []
    for ti in (range(len(TEMPLATES)) if templates is None else templates):
        e0, e1 = TMULT[ti][0] - 1, TMULT[ti][1] - 1
        for r in template_pairs(K, T, ti, level):
            ch = []
            for km, tm in ((r[0], r[1]), (r[2], r[3])):
                j = cache.get((km, tm))
                if j is None:
                    j = fam.get_idx(km, tm)
                    cache[(km, tm)] = j
                ch.append(j)
            rows.append((ch[0], ch[1], e0, e1, ti))
    if rows:
        R = np.array(rows, dtype=np.int32)
        _, first = np.unique(R[:, :4], axis=0, return_index=True)
        R = R[np.sort(first)]
    else:
        R = np.zeros((0, 5), dtype=np.int32)
    fam.rows[idx] = R
    fam.expanded[idx] = True
    return R


def sub_affine(Ks, Ts, KX, TX):
    """an affine index a with a(Ks) inside KX and a(Ts) inside TX, or -1."""
    Kb, Tb, nKX, nTX = bool_of(Ks), bool_of(Ts), ~bool_of(KX), ~bool_of(TX)
    ks, ts = np.flatnonzero(Kb), np.flatnonzero(Tb)
    for s in range(NS):
        ik = MUL[SYM[s][ks][:, None], np.arange(NE)[None, :]]       # (|K|, NE c): image of k under (s, c)
        it = MUL[SYM[s][ts][:, None], np.arange(NE)[None, :]]
        ok = ~nKX[ik].any(axis=0) & ~nTX[it].any(axis=0)
        c = np.flatnonzero(ok)
        if len(c):
            return s * NE + int(c[0])
    return -1


def rule_detail(fam, idx, ti, c0, c1, level=3):
    """occurrence list [(slot, affine index)] of a rule of type idx with template ti and children
    classes (c0, c1); the word is prod_j aff_j(x_slot_j) with x_i the value of the canonical child."""
    K, T = fam.sets(idx)
    for lv in (1, level):
        for r in template_pairs(K, T, ti, lv):
            j0, a0 = fam.get(r[0], r[1])
            if j0 != c0:
                continue
            j1, a1 = fam.get(r[2], r[3])
            if j1 != c1:
                continue
            tr = (a0, a1)
            return [(sl, aff_comp(aff_of_sym(s), tr[sl])) for sl, s in TEMPLATES[ti][1]]
    raise KeyError((idx, ti, c0, c1))


def weak_detail(fam, idx, cls):
    """affine a with a(rep of ABS[cls]) inside the representative of idx."""
    K, T = fam.sets(idx)
    for k in np.flatnonzero(K):
        for t in np.flatnonzero(T):
            if CLS3[MUL[t, INV[k]]] == cls:
                j, a = fam.get(1 << int(k), 1 << int(t))
                assert j == fam.ABS[cls]
                return a
    raise KeyError((idx, cls))


def check_rule_sets(K, T, childsets, occ):
    """exhaustive validity check.  occ: list of (slot, affine index)."""
    k = len(childsets)
    if not (K.any() and T.any() and not (K & T).any()):
        return False
    for (Ki, Ti) in childsets:
        if not (Ki.any() and Ti.any() and not (Ki & Ti).any()):
            return False
    Ks = [np.flatnonzero(Ki) for Ki, Ti in childsets]
    Ts = [np.flatnonzero(Ti) for Ki, Ti in childsets]
    perms = [aff_perm(a) for _, a in occ]
    for pat in itertools.product((0, 1), repeat=k):
        grids = np.meshgrid(*[Ts[i] if pat[i] else Ks[i] for i in range(k)], indexing='ij')
        val = np.full(grids[0].shape, ID, dtype=np.int64)
        for (sl, _a), p in zip(occ, perms):
            val = MUL[val, p[grids[sl]]]
        if not (T[val].all() if all(pat) else K[val].all()):
            return False
    return True


# ------------------------------------------------------------------ explicit programs

def apply_aff_prog(P, a):
    s, c = a // NE, a % NE
    Q = [(v, int(SYM[s][g]), int(SYM[s][h])) for v, g, h in (reversed(P) if IS_INVERTING[s] else P)]
    v, g, h = Q[-1]
    Q[-1] = (v, int(MUL[g, c]), int(MUL[h, c]))
    return Q


def eval_ghprog(P, n):
    M = 1 << n
    f = np.full(M, ID, dtype=np.int64)
    S = np.arange(M)
    for v, g, h in P:
        f = MUL[f, np.where((S >> v) & 1, g, h)]
    return f


def check_type(P, n, K, T):
    f = eval_ghprog(P, n)
    full = (1 << n) - 1
    return bool(K[f[:full]].all()) and bool(T[int(f[full])])


def normal_form(P):
    out = []
    pre = ID
    for v, g, h in P:
        pre = int(MUL[pre, h])
        z = int(MUL[MUL[pre, MUL[INV[h], g]], INV[pre]])
        out.append((v, z))
    return out, pre


def shift(P, off):
    return [(v + off, g, h) for v, g, h in P]
