r"""
Typed-template engine for programs over A5 (generalises gadgets.py).

Programs.  A program on a block of variables is a list of instructions (v, g, h): "if x_v then g
else h" (g, h in A5).  Its value on an input is the product, in order, of the chosen elements.
Pushing the constants h to one end gives the normal form of the paper with the same length.

Types.  A type is a pair (K, T) of disjoint non-empty subsets of A5.  A program has AND-type
(K, T) if its value lies in K on every input that is not all-ones and in T on the all-ones input.

Affine maps.  The 14400 maps  x -> s(x) c,  s one of the 240 automorphisms / anti-automorphisms of
A5 (x -> u x^{+-1} u^-1, u in S5) and c in A5, act on programs without changing the length
(apply s to every instruction, reversing the order if s inverts, and multiply the last instruction
by c).  Types are stored up to this action.

Rules.  A rule for a parent type is a word  W = prod_j a_j(x_{slot_j})  in the values x_0, x_1 of
two child programs on disjoint blocks, each occurrence composed with an affine map a_j.  It is
valid iff  W in K whenever some child value is in its K_i, and W in T when x_i in T_i for all i.
Everything the generators below produce is re-checked by check_rule_sets (plain enumeration).
"""
import sys, os, time, itertools
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from groups import A5, eval_program

G = A5()
NE = G.N
ID = G.id
MUL = G.mul.astype(np.int64)
INV = G.inv.astype(np.int64)
AUT = np.array([[G.apply_aut(u, g) for g in range(NE)] for u in G.over], dtype=np.int64)
NA = len(AUT)                                        # 120
SYM = np.concatenate([AUT, AUT[:, INV]], axis=0)     # SYM[s][x]; s >= NA: x -> u x^-1 u^-1
NS = len(SYM)                                        # 240
_symidx = {SYM[s].astype(np.uint8).tobytes(): s for s in range(NS)}
assert len(_symidx) == NS
SID = _symidx[np.arange(NE, dtype=np.uint8).tobytes()]
SINV = _symidx[INV.astype(np.uint8).tobytes()]
TAU = G.over.index((1, 0, 2, 3, 4))                  # outer automorphism: conjugation by (0 1)
STAU, STAUINV = TAU, NA + TAU
IS_INVERTING = np.arange(NS) >= NA
POW2 = (np.uint64(1) << np.arange(NE, dtype=np.uint64))
CT = {(2, 2, 1): 0, (3, 1, 1): 1, (5,): 2, (1, 1, 1, 1, 1): -1}
CLS3 = np.array([CT[G.ctype(g)] for g in range(NE)])  # 0 involution, 1 three-cycle, 2 five-cycle
CLSNAME = ['inv', '3cyc', '5cyc']
NCLS, ROOTCLS, GROUP = 3, 2, 'A5'

# ------------------------------------------------------------------ affine maps  a = s*NE + c


def aff_perm(a):
    return MUL[SYM[a // NE], a % NE]


def aff_from_perm(p):
    c = int(p[ID])
    return _symidx[MUL[p, INV[c]].astype(np.uint8).tobytes()] * NE + c


_comp_cache = {}


def aff_comp(a1, a2):
    """a1 o a2"""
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

# ------------------------------------------------------------------ bit masks


def mask_of(B):
    return int(POW2[B].sum())


def masks_of_rows(B):
    return (B.astype(np.uint64) * POW2).sum(axis=1)


def bool_of(m):
    return ((int(m) >> np.arange(NE)) & 1).astype(bool) if int(m) < (1 << 62) else \
        np.array([(int(m) >> i) & 1 for i in range(NE)], dtype=bool)


def _build_tabs(perms):
    M = perms.shape[0]
    bit = (np.uint64(1) << perms.astype(np.uint64))
    tabs = np.zeros((8, M, 256), dtype=np.uint64)
    for i in range(8):
        for v in range(1, 256):
            low = v & (-v)
            x = 8 * i + low.bit_length() - 1
            prev = tabs[i, :, v ^ low]
            tabs[i, :, v] = (prev | bit[:, x]) if x < NE else prev
    return tabs


SYMTAB = _build_tabs(SYM)
RTAB = _build_tabs(MUL.T.copy())      # row c: x -> x c


def images(m, tabs):
    m = int(m)
    r = tabs[0, :, m & 255].copy()
    for i in range(1, 8):
        b = (m >> (8 * i)) & 255
        if b:
            r |= tabs[i, :, b]
    return r


def images_multi(ms, tabs):
    ms = np.asarray(ms).astype(np.int64)
    r = tabs[0][:, ms & 255]
    for i in range(1, 8):
        r = r | tabs[i][:, (ms >> (8 * i)) & 255]
    return r


def canon_full(Km, Tm):
    """(Kc, Tc, s, c): (Kc, Tc) = image of (K, T) under x -> SYM[s][x c]; lexicographically minimal
    over all affine images that contain the identity in K."""
    cs = INV[np.flatnonzero(bool_of(Km))]
    Ki = images_multi(images(Km, RTAB)[cs], SYMTAB)       # (240, |K|)
    kmin = Ki.min()
    cand = np.flatnonzero(Ki.ravel() == kmin)
    Ti = images_multi(images(Tm, RTAB)[cs], SYMTAB).ravel()[cand]
    j = int(np.argmin(Ti))
    s, ci = divmod(int(cand[j]), len(cs))
    return int(kmin), int(Ti[j]), s, int(cs[ci])


# ------------------------------------------------------------------ family of types

class Family:
    def __init__(self):
        self.K = []            # canonical representative masks (1 in K)
        self.T = []
        self.index = {}        # (Kc, Tc) -> idx
        self.expanded = []
        self.rows = []         # per type: int32 array (R, 5): c0, c1, e0, e1, template
        self.weakcls = []      # per type: 3 bools, classes of t k^-1 present
        self.ABS = []
        for cls in range(3):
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
            self.weakcls.append([bool((CLS3[d] == c).any()) for c in range(3)])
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
# (name, occurrences (slot, sym) in natural coordinates, multiplicities)
TEMPLATES = [
    ('prod', [(0, SID), (1, SID)]),
    ('conj', [(0, SID), (1, SID), (0, SINV)]),
    ('xyx', [(0, SID), (1, SID), (0, SID)]),
    ('conjt', [(0, SID), (1, SID), (0, STAUINV)]),
    ('xytx', [(0, SID), (1, SID), (0, STAU)]),
    ('comm', [(0, SID), (1, SID), (0, SINV), (1, SINV)]),
]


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


def _rows_of_masks(m):
    return ((m[:, None] >> np.arange(NE, dtype=np.uint64)[None, :]) & np.uint64(1)).astype(bool)


def _closed_pairs(KW, TW, level=1, cap=6000):
    """KW[x, y], TW[x, y]: word value in K / in T.  Seeds: y of type ({k}, {t}); the maximal x-type
    of a seed set is the intersection of those of its singleton seeds, so level 2 adds all pairwise
    intersections (level 3 iterates once more).  Returns bool arrays Kx, Tx, Ky, Ty (rows = valid
    child pairs, each closed on the y side)."""
    KWT, TWT = KW.T, TW.T
    Kx = KWT[_ks] & KWT[_ts]
    Tx = KWT[_ks] & TWT[_ts]
    ok = Kx.any(axis=1) & Tx.any(axis=1)
    z = np.zeros((0, NE), dtype=bool)
    if not ok.any():
        return z, z, z, z
    mk = np.unique(np.stack([masks_of_rows(Kx[ok]), masks_of_rows(Tx[ok])], axis=1), axis=0)
    for _ in range(level - 1):
        if len(mk) > cap:
            break
        a = (mk[:, None, :] & mk[None, :, :]).reshape(-1, 2)
        a = a[(a[:, 0] != 0) & (a[:, 1] != 0)]
        mk2 = np.unique(np.concatenate([mk, a]), axis=0)
        if len(mk2) == len(mk):
            break
        mk = mk2
    Kx, Tx = _rows_of_masks(mk[:, 0]), _rows_of_masks(mk[:, 1])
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
    """all generated child pairs (uint64 masks, rows Kx, Tx, Ky, Ty) for parent sets K, T."""
    W = WT[ti]
    KW, TW = K[W], T[W]
    a = _closed_pairs(KW, TW, level)
    b = _closed_pairs(KW.T, TW.T, level)
    M = np.stack([np.concatenate([masks_of_rows(a[0]), masks_of_rows(b[2])]),
                  np.concatenate([masks_of_rows(a[1]), masks_of_rows(b[3])]),
                  np.concatenate([masks_of_rows(a[2]), masks_of_rows(b[0])]),
                  np.concatenate([masks_of_rows(a[3]), masks_of_rows(b[1])])], axis=1)
    return np.unique(M, axis=0) if len(M) else M


def expand(fam, idx, templates=None, level=1):
    K, T = fam.sets(idx)
    cache = {}
    rows = []
    for ti in (range(len(TEMPLATES)) if templates is None else templates):
        M = template_pairs(K, T, ti, level)
        e0, e1 = TMULT[ti][0] - 1, TMULT[ti][1] - 1
        for r in M:
            ch = []
            for km, tm in ((int(r[0]), int(r[1])), (int(r[2]), int(r[3]))):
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


def all_images(m):
    """(60, 240) uint64: entry [c, s] = image of the set m under x -> SYM[s][x] c."""
    return images_multi(images(m, SYMTAB), RTAB)


def sub_affine(Ks, Ts, KX, TX):
    """an affine index a with a(Ks) inside KX and a(Ts) inside TX (masks), or -1."""
    ok = ((all_images(Ks) & ~np.uint64(KX)) == 0) & ((all_images(Ts) & ~np.uint64(TX)) == 0)
    idx = np.flatnonzero(ok.ravel())
    if not len(idx):
        return -1
    c, sidx = divmod(int(idx[0]), NS)
    return sidx * NE + c


def rule_detail(fam, idx, ti, c0, c1, level=3):
    """occurrence list [(slot, affine index)] of a rule of type idx with template ti and children
    classes (c0, c1); the word is prod_j aff_j(x_slot_j) with x_i the value of the canonical child."""
    K, T = fam.sets(idx)
    for r in template_pairs(K, T, ti, level):
        j0, a0 = fam.get(int(r[0]), int(r[1]))
        if j0 != c0:
            continue
        j1, a1 = fam.get(int(r[2]), int(r[3]))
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
    """program whose value is aff(a) applied to the value of P."""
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
    """paper normal form [(v, z)] and constant C with value(P) = (prod z_i^{x_i}) C."""
    out = []
    pre = ID
    for v, g, h in P:
        pre = int(MUL[pre, h])
        z = int(MUL[MUL[pre, MUL[INV[h], g]], INV[pre]])
        out.append((v, z))
    return out, pre


def shift(P, off):
    return [(v + off, g, h) for v, g, h in P]
