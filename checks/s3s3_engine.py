"""SAM-3 S3S3 (originator: Shawn Dykes) -- exact operator engine on nearly Kahler S^3xS^3 (port of the CP3 engine), extended to all form degrees and to the
G2 cone at rate lam. Builds on checks/s3s3_identity_Y.py (exact su(2)^3 data, same normal ordering).
Sections of the cone at rate lam: a k-form is (a, b), a in Lambda^{k-1}(m), b in Lambda^k(m), meaning e0^a + b in an
orthonormal coframe (e0 = dr); cone d: (a, b) -> (-d a + (lam + k) b, d b)  (vendored SAM-3 convention, KL Lemma 4.38).
phi_C = e0^omega + Psi (Psi = d omega / 3), checked to be a positive G2 form; Theta'(eta) = *((4/3)pi1 + pi7 - pi27) eta."""
import itertools, os, sys
import sympy as sp
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import s3s3_identity_Y as Y
n = 6; nh = Y.nh; adh = Y.adh; Cm = Y.Cm; J = Y.J; om = Y.om; Psi = Y.Psi; ALPHA = Y.ALPHA
LAM = sp.Symbol('lam')
ORIENT = int(os.environ.get('S3S3_ORIENT', '-1'))
perm_sign = Y.perm_sign

# ---------- exterior algebra on m, all degrees ----------
IDX = {k: list(itertools.combinations(range(n), k)) for k in range(n + 1)}
POS = {k: {t: i for i, t in enumerate(IDX[k])} for k in IDX}
DIM = {k: len(IDX[k]) for k in IDX}
def eps(k, i):            # e^i wedge : Lambda^k -> Lambda^{k+1}
    E = sp.zeros(DIM[k + 1] if k < n else 0, DIM[k]) if k < n else None
    if k == n: return sp.zeros(0, DIM[k])
    for j, t in enumerate(IDX[k]):
        if i in t: continue
        u = tuple(sorted(t + (i,))); E[POS[k + 1][u], j] = (-1) ** sum(1 for x in t if x < i)
    return E
EPS = {k: [eps(k, i) for i in range(n)] for k in range(n + 1)}
def iota(k, i): return EPS[k - 1][i].T          # interior e_i : Lambda^k -> Lambda^{k-1}
def wedge(w, p, k):       # (w ^ .) : Lambda^k -> Lambda^{k+p}, w a p-form given as vector
    W = sp.zeros(DIM[k + p], DIM[k]) if k + p <= n else sp.zeros(0, DIM[k])
    if k + p > n: return W
    for a, t in enumerate(IDX[p]):
        if w[a] == 0: continue
        Mt = sp.eye(DIM[k]); kk = k
        for i in reversed(t): Mt = EPS[kk][i] * Mt; kk += 1
        W += w[a] * Mt
    return W
def rho_k(k, A):          # derivation extension of A (on m) to Lambda^k
    R = sp.zeros(DIM[k], DIM[k])
    if k == 0: return R
    for c in range(n):
        for i in range(n):
            if A[c, i] != 0: R += A[c, i] * EPS[k - 1][c] * iota(k, i)
    return R
RHO = {k: [rho_k(k, A) for A in adh] for k in range(n + 1)}
assert all((RHO[1][a] - adh[a]) == sp.zeros(6, 6) for a in range(nh))
assert all((RHO[2][a] - Y.rho[2][a]).applyfunc(sp.simplify) == sp.zeros(15, 15) for a in range(nh))
# Casimir and d_k
def cas(k):
    O = {}
    for i in range(n): Y.add(O, (('m', i), ('m', i)), -sp.eye(DIM[k]))
    for a in range(nh): Y.add(O, (('h', a), ('h', a)), -sp.eye(DIM[k]))
    return O
Lc = []
for c in range(n):
    v = sp.zeros(15, 1)
    for (i, j), t in POS[2].items(): v[t] = -Cm[i][j][c]
    Lc.append(v)
def dk(k):
    O = {}
    for i in range(n): O[(('m', i),)] = EPS[k][i]
    B = sp.zeros(DIM[k + 1], DIM[k])
    if k >= 1:
        for c in range(n): B += wedge(Lc[c], 2, k - 1) * iota(k, c)
    O[()] = B
    return O
D = {k: dk(k) for k in range(n)}
assert all((D[1][w] - Y.d1[w]).applyfunc(sp.simplify) == sp.zeros(15, 6) for w in Y.d1)

# ---------- generalized normal ordering (source degree given by an explicit rho list) ----------
def normal(O, rho_src):
    todo = list(O.items()); out = {}
    while todo:
        w, C = todo.pop()
        if all(x == 0 for x in C): continue
        hs = [p for p, l in enumerate(w) if l[0] == 'h']
        if hs:
            p = hs[-1]; a = w[p][1]
            if p == len(w) - 1: todo.append((w[:-1], -C * rho_src[a])); continue
            v = w[p + 1][1]
            todo.append((w[:p] + (w[p + 1], w[p]) + w[p + 2:], C))
            for c in range(n):
                if adh[a][c, v] != 0: todo.append((w[:p] + (('m', c),) + w[p + 2:], adh[a][c, v] * C))
            continue
        desc = [p for p in range(len(w) - 1) if w[p][1] > w[p + 1][1]]
        if desc:
            p = desc[0]; i, j = w[p][1], w[p + 1][1]
            todo.append((w[:p] + (w[p + 1], w[p]) + w[p + 2:], C))
            for c in range(n):
                if Cm[i][j][c] != 0: todo.append((w[:p] + (('m', c),) + w[p + 2:], Cm[i][j][c] * C))
            for c in range(nh):
                if Y.Dh[i][j][c] != 0: todo.append((w[:p] + (('h', c),) + w[p + 2:], Y.Dh[i][j][c] * C))
            continue
        Y.add(out, w, C)
    res = {}
    for w, C in out.items():
        C2 = C.applyfunc(lambda x: sp.expand(sp.simplify(x)))
        if any(x != 0 for x in C2): res[w] = C2
    return res
comp = Y.comp; lin = Y.lin; const = Y.const
def adj_first(O):   # formal adjoint of first-order operator
    return {w: (-C.T if len(w) == 1 else C.T) for w, C in O.items()}
DS = {k: adj_first(D[k - 1]) for k in range(1, n + 1)}      # d* : Lambda^k -> Lambda^{k-1}

# ---------- R^7 = e0 + m ----------
# Lambda^k(R^7) = e0^Lambda^{k-1}(m) (+) Lambda^k(m): vector (a; b)
def D7(k): return (DIM[k - 1] if k >= 1 else 0) + (DIM[k] if k <= n else 0)
def e0w(k):   # e0 ^ : Lambda^k(R7) -> Lambda^{k+1}(R7): (a,b) -> (b, 0)
    na = DIM[k - 1] if k >= 1 else 0; nb = DIM[k] if k <= n else 0
    nb1 = DIM[k + 1] if k + 1 <= n else 0
    M = sp.zeros(nb + nb1, na + nb)
    for j in range(nb): M[j, na + j] = 1
    return M
def mw(w, p, k):   # (w ^) for w a p-form on m acting on Lambda^k(R7): (a,b) -> ((-1)^p w^a, w^b)
    na = DIM[k - 1] if k >= 1 else 0; nb = DIM[k] if k <= n else 0
    A1 = wedge(w, p, k - 1) if k >= 1 else sp.zeros(DIM[p] if p <= n else 0, 0)
    B1 = wedge(w, p, k) if k <= n else None
    na1 = DIM[k + p - 1] if k + p - 1 <= n else 0; nb1 = DIM[k + p] if k + p <= n else 0
    M = sp.zeros(na1 + nb1, na + nb)
    if k >= 1 and na1: M[:na1, :na] = (-1) ** p * A1
    if nb1 and nb: M[na1:, na:] = B1
    return M
# Hodge star on R7 with orientation e0^e1..e6: basis e0^e_t, e_t
def star7(k):
    rows = D7(7 - k); cols = D7(k); S = sp.zeros(rows, cols)
    def full_index(k_, part, t):   # part 'a' -> e0^e_t ; 'b' -> e_t
        return ((0,) + tuple(x + 1 for x in t)) if part == 'a' else tuple(x + 1 for x in t)
    basis_k = [('a', t) for t in (IDX[k - 1] if k >= 1 else [])] + [('b', t) for t in (IDX[k] if k <= n else [])]
    basis_c = [('a', t) for t in (IDX[6 - k] if 7 - k >= 1 else [])] + [('b', t) for t in (IDX[7 - k] if 7 - k <= n else [])]
    lookup = {full_index(7 - k, pt, t): j for j, (pt, t) in enumerate(basis_c)}
    for j, (pt, t) in enumerate(basis_k):
        I_ = full_index(k, pt, t); comp_ = tuple(x for x in range(7) if x not in I_)
        sgn = ORIENT * perm_sign(I_ + comp_)   # orientation vol_phi = ORIENT e0^e1..e6 (fixed by the positivity check below)
        S[lookup[comp_], j] = sgn
    return S
PHI = sp.Matrix.vstack(om, Psi)                 # 3-form on R7: a = omega (15), b = Psi (20)
PSI7 = star7(3) * PHI
def ip(x, y): return (x.T * y)[0]
assert sp.simplify(ip(PHI, PHI) - 7) == 0
# G2 checks: |iota_v phi|^2 = 3|v|^2 etc. via contraction matrices
def iota7(k, a):   # interior e_a (a=0 is e0) on Lambda^k(R7)
    na = DIM[k - 1] if k >= 1 else 0; nb = DIM[k] if k <= n else 0
    na1 = DIM[k - 2] if k >= 2 else 0; nb1 = DIM[k - 1] if k >= 1 else 0
    M = sp.zeros(na1 + nb1, na + nb)
    if a == 0:
        for j in range(na): M[na1 + j, j] = 1
    else:
        i = a - 1
        if k >= 2 and na: M[:na1, :na] = -iota(k - 1, i)
        if nb and nb1: M[na1:, na:] = iota(k, i)
    return M
IPHI = [iota7(3, a) * PHI for a in range(7)]
IPSI = [iota7(4, a) * PSI7 for a in range(7)]
for a in range(7):
    for b in range(7):
        assert sp.simplify(ip(IPHI[a], IPHI[b]) - (3 if a == b else 0)) == 0
# metric recovery: (iota_a phi)^(iota_b phi)^phi = 6 g_ab vol  -> positivity / orientation check
vol7 = sp.zeros(D7(7), 1); vol7[0] = ORIENT
def w7(x, p, y, q):   # wedge on R7 of a p-form x and q-form y (vectors) -> (p+q)-form
    # build via basis expansion
    res = sp.zeros(D7(p + q), 1)
    bp = [('a', t) for t in (IDX[p - 1] if p >= 1 else [])] + [('b', t) for t in (IDX[p] if p <= n else [])]
    for j, (pt, t) in enumerate(bp):
        if x[j] == 0: continue
        if pt == 'b': res += x[j] * mono(t, q) * y
        else: res += x[j] * e0w(q + len(t)) * mono(t, q) * y
    return res
def mono(t, q):   # e_t ^ : Lambda^q(R7) -> Lambda^{q+|t|}(R7)
    M = sp.eye(D7(q)); kk = q
    for i in reversed(t):
        v = sp.zeros(n, 1); v[i] = 1
        M = mw(v, 1, kk) * M; kk += 1
    return M
for a in range(7):
    val = w7(w7(IPHI[a], 2, IPHI[a], 2), 4, PHI, 3)[0]
    assert sp.simplify(val - 6 * ORIENT) == 0, val   # = 6 g_aa vol_phi with vol_phi = ORIENT e0^..^e6
# projections on Lambda^3(R7)
B7 = sp.Matrix.hstack(*IPSI)                     # basis of Lambda^3_7 (iota_v psi)
G7 = (B7.T * B7).applyfunc(sp.simplify)
P7_3 = (B7 * G7.inv() * B7.T).applyfunc(sp.simplify)
P1_3 = (PHI * PHI.T / 7).applyfunc(sp.simplify)
P27_3 = sp.eye(35) - P7_3 - P1_3
THETA = (star7(3) * (sp.Rational(4, 3) * P1_3 + P7_3 - P27_3)).applyfunc(sp.simplify)   # Lambda^3 -> Lambda^4 (R7)
# Lambda^5_7 = {v ^ psi}: basis
V5 = sp.Matrix.hstack(*[w7(sp.eye(7)[:, a] if True else None, 1, PSI7, 4) for a in range(7)])
G5 = (V5.T * V5).applyfunc(sp.simplify)
COEF5_7 = (G5.inv() * V5.T).applyfunc(sp.simplify)      # 5-form -> coefficients (v0; v1..v6) of its 7-part

# ---------- cone operators on sections ----------
def block_rows(*parts):   # stack operators with same source vertically
    out = {}; offs = 0; tot = sum(r for r, _ in parts)
    for rows, O in parts:
        for w, C in O.items():
            M = sp.zeros(tot, C.shape[1]); M[offs:offs + rows, :] = C; Y.add(out, w, M)
        offs += rows
    return out
def block_cols(*parts):   # place operators with same target side by side
    out = {}; offs = 0; tot = sum(c for c, _ in parts)
    for cols, O in parts:
        for w, C in O.items():
            M = sp.zeros(C.shape[0], tot); M[:, offs:offs + cols] = C; Y.add(out, w, M)
        offs += cols
    return out
def dcone(k, lam):   # (a in Lambda^{k-1}, b in Lambda^k) -> (Lambda^k, Lambda^{k+1})
    na, nb = DIM[k - 1], DIM[k]; nb1 = DIM[k + 1] if k + 1 <= n else 0
    top = block_cols((na, lin((-1, D[k - 1]))), (nb, const((lam + k) * sp.eye(nb))))
    bot = block_cols((na, {(): sp.zeros(nb1, na)}), (nb, D[k] if k < n else {(): sp.zeros(0, nb)}))
    return block_rows((nb, top), (nb1, bot))
RHO7 = {k: [sp.diag(RHO[k - 1][a] if k >= 1 else sp.zeros(0, 0), RHO[k][a] if k <= n else sp.zeros(0, 0)) for a in range(nh)] for k in range(1, 7)}

# psi_C closed on the cone (rate 0, invariant): d on invariant forms = constant part of d_k
Dinv = {k: D[k][()] for k in range(n)}
_a, _b = PSI7[:DIM[3], :], PSI7[DIM[3]:, :]
assert ((-Dinv[3] * _a + 4 * _b).applyfunc(sp.simplify)) == sp.zeros(DIM[4], 1) and (Dinv[4] * _b).applyfunc(sp.simplify) == sp.zeros(DIM[5], 1)
assert ((-Dinv[2] * om + 3 * Psi).applyfunc(sp.simplify)) == sp.zeros(20, 1) and (Dinv[3] * Psi).applyfunc(sp.simplify) == sp.zeros(15, 1)
# star is an isometry with ** = 1 in dim 7
assert (star7(4) * star7(3) - sp.eye(35)).applyfunc(sp.simplify) == sp.zeros(35, 35)
