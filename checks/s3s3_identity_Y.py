"""SAM-3 S3S3-01 (originator: Shawn Dykes): exact identities (I0)-(I3) on nearly Kahler S^3 x S^3 = SU(2)^3 / Delta SU(2),
by normal ordering of SU(2)^3-invariant differential operators. Port of the SAM-3 CP3 script cp3_identity_Y.py (CP3-03) and the
flag-cone identity171.py: only the Lie-algebra data change. g = su(2)+su(2)+su(2) as 6x6 block matrices, h = diagonal su(2),
m = {(X,Y,Z): X+Y+Z = 0}, metric g = KAPPA * (-Re tr), KAPPA = 1/3 (the scale with |Psi|^2 = 4, as in SAM-3 doc 165),
NK structure J = SIGN (2 sigma + 1)/sqrt3 with sigma the cyclic Z3 shift of the factors (outer automorphism, fixes h).
Sections = H-equivariant functions G -> W; d_i = left-invariant derivative along orthonormal m_i; [d_i,d_j] = d_[m_i,m_j];
d_h f = -rho_W(h) f. Normal form = sorted m-words; an operator vanishes iff its normal form vanishes. Everything exact (sympy).
Identities (operators on all 1-forms, hence in every SU(2)^3 sector):
  (I0) d o d = 0 on functions;  (I1) Delta_Hodge = Cas - S, S = J alpha d;  (I2) S - J S J = -4;
  (I3) (S+2)^2 = Cas + 4 - d d* - J d d* J^-1   (the Y-branch identity), tested here on S^3 x S^3.
"""
import itertools, json, os, sys
import sympy as sp

I = sp.I; r3 = sp.sqrt(3); r2 = sp.sqrt(2)
KAPPA = sp.Rational(1, 3)
SIGN = int(os.environ.get("S3S3_JSIGN", "-1"))   # -1: phi = e0^omega + Psi is positive with vol_phi = -e0^..^e6 (CP3 convention; doc 166 also uses -1)
def blk(a, b, c):
    M = sp.zeros(6, 6); M[0:2, 0:2] = a; M[2:4, 2:4] = b; M[4:6, 4:6] = c; return M
tau = [sp.Matrix([[0, I], [I, 0]]), sp.Matrix([[0, 1], [-1, 0]]), sp.Matrix([[I, 0], [0, -I]])]   # i sigma_x, i sigma_y, i sigma_z
Z2 = sp.zeros(2, 2)
u1 = [1 / r2, -1 / r2, 0]; u2 = [1 / sp.sqrt(6), 1 / sp.sqrt(6), -2 / sp.sqrt(6)]
raw_m = [blk(u[0] * t, u[1] * t, u[2] * t) for t in tau for u in (u1, u2)]
raw_h = [blk(t, t, t) for t in tau]
g = lambda X, Y: sp.nsimplify(sp.simplify(-KAPPA * (X * Y).trace()))
def normed(L): return [(X / sp.sqrt(g(X, X))).applyfunc(sp.simplify) for X in L]
M = normed(raw_m); H = normed(raw_h)
n = 6; nh = 3
for X in M + H:
    assert (X + X.H).applyfunc(sp.simplify) == sp.zeros(6)
for a in range(n):
    for b in range(n): assert g(M[a], M[b]) == (1 if a == b else 0)
for a in range(nh):
    for b in range(nh): assert g(H[a], H[b]) == (1 if a == b else 0)
    for b in range(n): assert g(H[a], M[b]) == 0
br = lambda X, Y: X * Y - Y * X
Cm = [[[g(M[c], br(M[a], M[b])) for c in range(n)] for b in range(n)] for a in range(n)]
Dh = [[[g(H[c], br(M[a], M[b])) for c in range(nh)] for b in range(n)] for a in range(n)]
for a in range(n):
    for b in range(n):
        Zr = br(M[a], M[b]) - sum((Cm[a][b][c] * M[c] for c in range(n)), sp.zeros(6)) - sum((Dh[a][b][c] * H[c] for c in range(nh)), sp.zeros(6))
        assert Zr.applyfunc(sp.simplify) == sp.zeros(6)
adh = [sp.Matrix(n, n, lambda c, b: g(M[c], br(Hh, M[b]))) for Hh in H]
for Hh in H:   # [h, m] in m (reductive)
    for b in range(n):
        assert all(g(H2, br(Hh, M[b])) == 0 for H2 in H)
for Ha in H:
    for Hb in H:   # h is a subalgebra
        Zr = br(Ha, Hb) - sum((g(Hc, br(Ha, Hb)) * Hc for Hc in H), sp.zeros(6)); assert Zr.applyfunc(sp.simplify) == sp.zeros(6)
def shift(X): return blk(X[4:6, 4:6], X[0:2, 0:2], X[2:4, 2:4])     # Z3 automorphism sigma
for Hh in H: assert (shift(Hh) - Hh) == sp.zeros(6)

# exterior algebra on m (orthonormal basis e^i)
idx2 = list(itertools.combinations(range(n), 2)); P2 = {p: k for k, p in enumerate(idx2)}
idx3 = list(itertools.combinations(range(n), 3)); P3 = {p: k for k, p in enumerate(idx3)}
def perm_sign(seq):
    s = 1; seq = list(seq)
    for i in range(len(seq)):
        for j in range(i + 1, len(seq)):
            if seq[i] > seq[j]: s = -s
            elif seq[i] == seq[j]: return 0
    return s
def comp2(sig, i, j):   # component sigma_{ij}
    if i == j: return 0
    return sig[P2[(min(i, j), max(i, j))]] * (1 if i < j else -1)
def comp3(ps, i, j, k):
    s = perm_sign((i, j, k))
    return 0 if s == 0 else s * ps[P3[tuple(sorted((i, j, k)))]]

# isotropy action on fibres (derivation extension); functions: 0
rho = {0: [sp.zeros(1, 1)] * nh, 1: adh}
def rho2(A):
    R = sp.zeros(15, 15)
    for (i, j), k in P2.items():
        for c in range(n):
            if A[c, i] != 0:
                s = perm_sign((c, j)); 
                if s: R[P2[tuple(sorted((c, j)))], k] += s * A[c, i]
            if A[c, j] != 0:
                s = perm_sign((i, c));
                if s: R[P2[tuple(sorted((i, c)))], k] += s * A[c, j]
    return R
rho[2] = [rho2(A) for A in adh]
DIM = {0: 1, 1: 6, 2: 15}

# ---------- operator algebra: dict word(tuple of ('m',i)/('h',a)) -> Matrix(target x source) ----------
def add(O, w, C):
    if w in O: O[w] = O[w] + C
    else: O[w] = C
def comp(O1, O2):
    out = {}
    for w1, C1 in O1.items():
        for w2, C2 in O2.items(): add(out, w1 + w2, C1 * C2)
    return out
def lin(*pairs):
    out = {}
    for s, O in pairs:
        for w, C in O.items(): add(out, w, s * C)
    return out
def normal(O, src):
    """normal-order; src = degree of the source bundle (for rho)"""
    todo = list(O.items()); out = {}
    while todo:
        w, C = todo.pop()
        if C == sp.zeros(*C.shape): continue
        hs = [p for p, l in enumerate(w) if l[0] == 'h']
        if hs:
            p = hs[-1]; a = w[p][1]
            if p == len(w) - 1:
                # C d_u ... d_h f = -C rho(h) d_u ... f
                todo.append((w[:-1], -C * rho[src][a])); continue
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
                if Dh[i][j][c] != 0: todo.append((w[:p] + (('h', c),) + w[p + 2:], Dh[i][j][c] * C))
            continue
        add(out, w, C)
    return {w: C.applyfunc(sp.simplify) for w, C in out.items() if C.applyfunc(sp.simplify) != sp.zeros(*C.shape)}
def const(Cmat): return {(): Cmat}

# ---------- d and d* ----------
d0 = {(('m', i),): sp.Matrix(n, 1, lambda r, c: 1 if r == i else 0) for i in range(n)}
d1 = {}
for i in range(n):
    Ci = sp.zeros(15, n)
    for j in range(n):
        if j != i: Ci[P2[tuple(sorted((i, j)))], j] += perm_sign((i, j))
    d1[(('m', i),)] = Ci
B1 = sp.zeros(15, n)
for (i, j), k in P2.items():
    for c in range(n): B1[k, c] += -Cm[i][j][c]
d1[()] = B1
def adj(O):   # formal adjoint of a first-order operator sum C_i d_i + C0 (d_i^* = -d_i, constants commute)
    return {w: (-C.T if len(w) == 1 else C.T) for w, C in O.items()}
d0s, d1s = adj(d0), adj(d1)
# Casimir -sum_g d_X^2 on bundle of degree k
def cas(k):
    O = {}
    for i in range(n): add(O, (('m', i), ('m', i)), -sp.eye(DIM[k]))
    for a in range(nh): add(O, (('h', a), ('h', a)), -sp.eye(DIM[k]))
    return O

# ---------- nearly Kahler structure from the Z3 shift (exact) ----------
Smat = sp.Matrix(n, n, lambda a, b: g(M[a], shift(M[b]))).applyfunc(sp.simplify)
J = (SIGN * (2 * Smat + sp.eye(n)) / r3).applyfunc(sp.simplify)
assert J * J == -sp.eye(n) and J.T * J == sp.eye(n)
for A in adh: assert (A * J - J * A).applyfunc(sp.simplify) == sp.zeros(n)   # J is H-invariant
om = sp.Matrix(15, 1, lambda k, _: (J * sp.eye(n)[:, idx2[k][0]]).dot(sp.eye(n)[:, idx2[k][1]]))   # omega(e_a,e_b) = g(J e_a, e_b)
def d_inv2(sig):
    out = sp.zeros(20, 1)
    for (i, j, k), t in P3.items():
        out[t] = -sum(Cm[i][j][c] * comp2(sig, c, k) + Cm[j][k][c] * comp2(sig, c, i) + Cm[k][i][c] * comp2(sig, c, j) for c in range(n))
    return out.applyfunc(sp.simplify)
Psi = d_inv2(om) / 3
nrm = sum(x ** 2 for x in Psi); assert sp.simplify(nrm - 4) == 0, nrm
for (i, j, k) in idx3:
    Ji = J[:, i]; Jj = J[:, j]
    val = sum(Ji[a] * Jj[b] * comp3(Psi, a, b, k) for a in range(n) for b in range(n))
    assert sp.simplify(val + comp3(Psi, i, j, k)) == 0
# alpha: 2-forms -> vectors, alpha(sigma)_k = lam sum_{i<j} sigma_ij Psi_ijk, normalised by alpha(X _| Psi) = 2X
def contr(X):   # X _| Psi as 2-form
    return sp.Matrix(15, 1, lambda t, _: sum(X[a] * comp3(Psi, a, idx2[t][0], idx2[t][1]) for a in range(n)))
Araw = sp.Matrix(n, 15, lambda k, t: comp3(Psi, idx2[t][0], idx2[t][1], k))
lam = sp.nsimplify(2 / (Araw * contr(sp.eye(n)[:, 0]))[0])
ALPHA = (lam * Araw).applyfunc(sp.simplify)
for a in range(n): assert ALPHA * contr(sp.eye(n)[:, a]) == 2 * sp.eye(n)[:, a]
# alpha kills (1,1)-forms: sigma(J.,J.) = sigma
for X in [sp.eye(n)[:, a] for a in range(n)]:
    for Y in [sp.eye(n)[:, b] for b in range(n)]:
        sig = sp.Matrix(15, 1, lambda t, _: X[idx2[t][0]] * Y[idx2[t][1]] - X[idx2[t][1]] * Y[idx2[t][0]])
        sigJ = sp.Matrix(15, 1, lambda t, _: (J * X)[idx2[t][0]] * (J * Y)[idx2[t][1]] - (J * X)[idx2[t][1]] * (J * Y)[idx2[t][0]])
        assert (ALPHA * (sig + sigJ)).applyfunc(sp.simplify) == sp.zeros(n, 1)

def report():
    res = {}
    z = lambda O, k: normal(O, k) == {}
    res["I0_dd0"] = z(comp(d1, d0), 0)

    S = comp(const(J * ALPHA), d1)
    hodge1 = lin((1, comp(d1s, d1)), (1, comp(d0, d0s)))
    res["I1_hodge_eq_cas_minus_S"] = z(lin((1, hodge1), (-1, cas(1)), (1, S)), 1)
    JSJ = comp(const(J), comp(S, const(J)))
    res["I2_S_minus_JSJ_eq_-4"] = z(lin((1, S), (-1, JSJ), (4, const(sp.eye(n)))), 1)
    Sm = lin((1, S), (2, const(sp.eye(n))))
    dds = comp(d0, d0s)
    JddJ = comp(const(J), comp(dds, const(-J)))
    rhs = lin((1, cas(1)), (4, const(sp.eye(n))), (-1, dds), (-1, JddJ))
    res["I3_Sminus_sq"] = z(lin((1, comp(Sm, Sm)), (-1, rhs)), 1)
    # control: a wrong constant must fail
    res["control_wrong_constant_fails"] = not z(lin((1, comp(Sm, Sm)), (-1, rhs), (-1, const(sp.eye(n)))), 1)
    res["control_without_JddJ_fails"] = not z(lin((1, comp(Sm, Sm)), (-1, rhs), (-1, JddJ)), 1)
    return res

if __name__ == "__main__":
    r = report(); print(r)
    out = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "results", "s3s3_identity_Y.json")
    json.dump(dict(label="SAM-3 S3S3-01", J_sign=SIGN, originator="Shawn Dykes", identities=r, alpha_normalisation=str(lam)), open(out, "w"), indent=1)
