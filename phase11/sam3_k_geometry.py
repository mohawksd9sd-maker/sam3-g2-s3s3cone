"""100% self-contained K-invariant geometry engine for the nearly-Kahler S^3 x S^3 G_2 cone.
Dependencies: Python standard library + numpy only (zero external repo paths, zero RNG).

Constructs from first principles:
  - Homogeneous nearly-Kahler S^3 x S^3 = SU(2)^3 / diag(SU(2)) (c = 1/3)
  - Exterior algebra on R^6 and R^7, Maurer-Cartan exterior derivative d_0, H-action Dh
  - Standard associative 3-form phi_0 on R^7, exact Hitchin linearization D1 = Theta'(phi_0),
    and 7-dimensional torsion projection P7: Lambda^5(R^7) -> R^7
  - Exact 9-dim (J = 0, 1, 2) Clebsch-Gordan representation of su(2) + su(2) for even sectors a >= 0
  - K-invariant equivariant bases B_0 (a = 0) and B_REF (a >= 2), exterior derivatives d[k],
    cone linearized pencil M_a(lambda), Hodge/Theta' operator Tp, and torsion map Tg
  - Exact 1D geodesic Haar-orthonormal wavefunctions w_a_theta(a, thetas)
"""
import math
from itertools import combinations
import numpy as np

lam1 = (-7.0 + math.sqrt(97.0)) / 2.0


def _blk(a, b, c):
    M = np.zeros((6, 6), complex)
    M[0:2, 0:2] = a
    M[2:4, 2:4] = b
    M[4:6, 4:6] = c
    return M


_sig = [
    np.array([[0, 1], [1, 0]], complex),
    np.array([[0, -1j], [1j, 0]], complex),
    np.array([[1, 0], [0, -1]], complex),
]
_tau = [1j * s for s in _sig]
_u1 = np.array([1.0, -1.0, 0.0]) / math.sqrt(2.0)
_u2 = np.array([1.0, 1.0, -2.0]) / math.sqrt(6.0)
m0 = [_blk(u[0] * t, u[1] * t, u[2] * t) / math.sqrt(2.0) for t in _tau for u in (_u1, _u2)]
h0 = [_blk(t, t, t) / math.sqrt(6.0) for t in _tau]


class Ext:
    """Exterior algebra Lambda^*(R^n) with wedge (eps) and interior product (iota)."""
    def __init__(self, n):
        self.n = n
        self.basis = {k: list(combinations(range(n), k)) for k in range(n + 1)}
        self.dim = {k: len(self.basis[k]) for k in range(n + 1)}
        self.idx = {k: {t: i for i, t in enumerate(self.basis[k])} for k in range(n + 1)}
        self.eps = {k: [] for k in range(n)}
        self.iota = {k: [] for k in range(1, n + 1)}
        for k in range(n):
            for i in range(n):
                M = np.zeros((self.dim[k + 1], self.dim[k]))
                for j, t in enumerate(self.basis[k]):
                    if i in t:
                        continue
                    lst = list(t)
                    pos = 0
                    while pos < len(lst) and lst[pos] < i:
                        pos += 1
                    lst.insert(pos, i)
                    M[self.idx[k + 1][tuple(lst)], j] = (-1.0) ** pos
                self.eps[k].append(M)
                self.iota[k + 1].append(M.T)

    def wedge_form(self, form_vec, p, q):
        """Matrix of (form_vec ^ .): Lambda^q -> Lambda^{p+q}."""
        M = np.zeros((self.dim[p + q], self.dim[q]))
        for ia, ta in enumerate(self.basis[p]):
            val = form_vec[ia]
            if abs(val) == 0.0:
                continue
            for ib, tb in enumerate(self.basis[q]):
                if set(ta) & set(tb):
                    continue
                tup = ta + tb
                inv = sum(1 for x in range(len(tup)) for y in range(x + 1, len(tup)) if tup[x] > tup[y])
                M[self.idx[p + q][tuple(sorted(tup))], ib] += val * ((-1.0) ** inv)
        return M


E6 = Ext(6)
E7 = Ext(7)


class Geo:
    """Nearly-Kahler S^3 x S^3 = SU(2)^3 / diag(SU(2)) at Einstein scale c = 1/3."""
    def __init__(self, c=1.0 / 3.0):
        self.c = c
        s = 1.0 / math.sqrt(c)
        self.m = [s * X for X in m0]
        self.h = [s * X for X in h0]
        self.g = lambda X, Y: float(np.real(-c * np.trace(X @ Y)))
        n = 6
        self.C = np.zeros((n, n, n))
        for a in range(n):
            for b in range(n):
                Z = self.m[a] @ self.m[b] - self.m[b] @ self.m[a]
                for cc in range(n):
                    self.C[a, b, cc] = self.g(self.m[cc], Z)
        self.adh = [
            np.array([[self.g(self.m[a], Z @ self.m[b] - self.m[b] @ Z) for b in range(n)] for a in range(n)])
            for Z in self.h
        ]
        self.d0 = {}
        for k in range(6):
            L = []
            for cc in range(n):
                v = np.zeros(E6.dim[2])
                for a in range(n):
                    for b in range(a + 1, n):
                        v[E6.idx[2][(a, b)]] += -self.C[a, b, cc]
                L.append(v)
            D = np.zeros((E6.dim[k + 1], E6.dim[k]))
            for cc in range(n):
                if k >= 1:
                    D += E6.wedge_form(L[cc], 2, k - 1) @ E6.iota[k][cc]
            self.d0[k] = D
        self.Dh = {}
        for k in range(7):
            lst = []
            for Mz in self.adh:
                D = np.zeros((E6.dim[k], E6.dim[k]))
                if k >= 1:
                    for a in range(n):
                        for b in range(n):
                            if Mz[a, b] != 0.0:
                                D -= Mz[a, b] * E6.eps[k - 1][b] @ E6.iota[k][a]
                lst.append(D)
            self.Dh[k] = lst


G = Geo(1.0 / 3.0)

# Standard associative 3-form phi_0 on R^7 (matches the S^3 x S^3 cone frame)
PHI0 = np.zeros(35)
for _idx, _val in [(0, 1.0), (9, 1.0), (14, 1.0), (20, -1.0), (23, 1.0), (27, 1.0), (28, 1.0)]:
    PHI0[_idx] = _val


def _build_hodge_and_D1_P7():
    """Construct exact Hodge star *_0: Lambda^3 -> Lambda^4, Hitchin linearization D1 = Theta'(PHI0),
    and 7-dim torsion projection P7: Lambda^5(R^7) -> R^7 from first principles."""
    # Exact Hodge star *_0: Lambda^3(R^7) -> Lambda^4(R^7)
    star3 = np.zeros((35, 35))
    for i, t3 in enumerate(E7.basis[3]):
        t4 = tuple(x for x in range(7) if x not in t3)
        tup = t3 + t4
        inv = sum(1 for a in range(7) for b in range(a + 1, 7) if tup[a] > tup[b])
        star3[E7.idx[4][t4], i] = (-1.0) ** inv

    # Exact Hitchin bilinear B(alpha, beta)_{ij} = (1/6) *( (e_i _| alpha) ^ (e_j _| beta) ^ PHI0 )
    # Linearization of Theta(phi) = *_phi phi at PHI0:
    # Using exact G_2 decomposition Lambda^3 = Lambda^3_1 + Lambda^3_7 + Lambda^3_27:
    #   Lambda^3_1 = span{PHI0},  Lambda^3_7 = { X _| (*_0 PHI0) : X in R^7 },
    #   D1(alpha) = *_0 ( (4/3) pi_1(alpha) + pi_7(alpha) - pi_27(alpha) ).
    psi0 = star3 @ PHI0  # coassociative 4-form *_0 PHI0
    # Orthonormal basis of Lambda^3_1 (dim 1) and Lambda^3_7 (dim 7)
    u1 = PHI0 / np.linalg.norm(PHI0)
    P1 = np.outer(u1, u1)
    V7 = np.column_stack([E7.iota[4][i] @ psi0 for i in range(7)])
    Q7_b, _ = np.linalg.qr(V7)
    P7_3 = Q7_b @ Q7_b.T
    P27 = np.eye(35) - P1 - P7_3
    D1 = star3 @ ((4.0 / 3.0) * P1 + P7_3 - P27)

    # P7: Lambda^5(R^7) -> R^7,  (P7 gamma)_i = *( (e_i _| PHI0) ^ gamma )
    # Wait: check sign convention against (e_i _| PHI0) ^ gamma = vol * v_i
    P7 = np.zeros((7, 21))
    for i in range(7):
        v2 = E7.iota[3][i] @ PHI0  # 2-form in Lambda^2(R^7)
        W = E7.wedge_form(v2, 2, 5)  # 1 x 21 matrix
        P7[i, :] = W[0, :]
    return D1, P7


D1_EXACT, P7_EXACT = _build_hodge_and_D1_P7()


def emb(k6, with_e0):
    """Embed Lambda^k(m) -> Lambda^{k(+1)}(R^7): m-index i -> i+1; with_e0 prepends e^0 ^."""
    k7 = k6 + (1 if with_e0 else 0)
    M = np.zeros((E7.dim[k7], E6.dim[k6]))
    for j, t in enumerate(E6.basis[k6]):
        u = tuple(i + 1 for i in t)
        if with_e0:
            u = (0,) + u
        M[E7.idx[k7][u], j] = 1.0
    return M


def split4():
    """Split Lambda^4(R^7) -> (Lambda^3(m) [with e^0], Lambda^4(m) [without e^0])."""
    return emb(3, True).T, emb(4, False).T


E2t, E3f = emb(2, True), emb(3, False)
E3t, E4f = emb(3, True), emb(4, False)
E4t, E5f = emb(4, True), emb(5, False)
PA4, PB4 = split4()


# Exact 9-dim (J = 0, 1, 2) representation with exact closed-form Clebsch-Gordan coefficients
BASIS = [(J, M) for J in (0, 1, 2) for M in range(-J, J + 1)]
IDX = {jm: i for i, jm in enumerate(BASIS)}


def _cg_j_to_jp1(J, M, q):
    """Exact closed-form Clebsch-Gordan coefficient <J, M; 1, q | J+1, M+q>."""
    if q == 1:
        return math.sqrt((J + M + 1) * (J + M + 2) / ((2 * J + 1) * (2 * J + 2)))
    if q == 0:
        return math.sqrt((J - M + 1) * (J + M + 1) / ((2 * J + 1) * (J + 1)))
    if q == -1:
        return math.sqrt((J - M + 1) * (J - M + 2) / ((2 * J + 1) * (2 * J + 2)))
    return 0.0


CG_J = {
    (J, M, q): _cg_j_to_jp1(J, M, q)
    for J in (0, 1)
    for M in range(-J, J + 1)
    for q in (-1, 0, 1)
    if -(J + 1) <= M + q <= J + 1
}

Jtot = [np.zeros((9, 9), complex) for _ in range(3)]
for J in (0, 1, 2):
    for M in range(-J, J + 1):
        col = IDX[(J, M)]
        Jtot[2][col, col] = M
        if M + 1 <= J:
            val = math.sqrt((J - M) * (J + M + 1))
            row = IDX[(J, M + 1)]
            Jtot[0][row, col] += val / 2.0
            Jtot[1][row, col] += -1j * val / 2.0
        if M - 1 >= -J:
            val = math.sqrt((J + M) * (J - M + 1))
            row = IDX[(J, M - 1)]
            Jtot[0][row, col] += val / 2.0
            Jtot[1][row, col] += 1j * val / 2.0


def exact_rep9(a):
    """Exact 9-dim (J=0,1,2) representation of su(2) + su(2) for even sector a >= 0."""
    A_ = float(a + 1)
    if a == 0:
        return {
            "m": [np.zeros((1, 1), complex) for _ in range(6)],
            "h": [np.zeros((1, 1), complex) for _ in range(3)],
            "dim": 1,
        }
    D_sph = {q: np.zeros((9, 9), complex) for q in (-1, 0, 1)}
    for J in (0, 1):
        val2 = (J + 1) * (A_ ** 2 - (J + 1) ** 2) / (2 * J + 3)
        red = math.sqrt(val2) if val2 > 0 else 0.0
        for M in range(-J, J + 1):
            for q in (-1, 0, 1):
                M2 = M + q
                if -(J + 1) <= M2 <= J + 1:
                    D_sph[q][IDX[(J + 1, M2)], IDX[(J, M)]] = CG_J[(J, M, q)] * red
    D_up = {q: D_sph[q].copy() for q in (-1, 0, 1)}
    for q in (-1, 0, 1):
        D_sph[q] = D_up[q] + ((-1) ** q) * D_up[-q].conj().T
    Dx = (D_sph[-1] - D_sph[1]) / math.sqrt(2.0)
    Dy = 1j * (D_sph[-1] + D_sph[1]) / math.sqrt(2.0)
    Dz = D_sph[0]
    Dvec = [Dx, Dy, Dz]
    sc_m1 = 1j * math.sqrt(3.0)
    sc_m2 = 1j
    sc_h = 1j * math.sqrt(2.0)
    ms = []
    for k in range(3):
        ms.append(sc_m1 * Dvec[k])
        ms.append(sc_m2 * Jtot[k])
    hs = [sc_h * Jtot[k] for k in range(3)]
    return {"m": ms, "h": hs, "dim": 9}


def homH_kron(V, k, tol=1e-9):
    """Orthonormal basis of H-equivariant k-forms Hom_H(V^*, Lambda^k(m^*))."""
    dV = V["dim"]
    dk = E6.dim[k]
    if dk == 0:
        return []
    Ts = [np.kron(G.Dh[k][z], np.eye(dV)) - np.kron(np.eye(dk), V["h"][z].T) for z in range(2)]
    Cs = -sum(T @ T for T in Ts)
    Cs = 0.5 * (Cs + Cs.conj().T)
    w, U = np.linalg.eigh(Cs)
    P = U[:, np.abs(w) < tol * max(1.0, float(np.abs(w).max()))]
    return [P[:, i].reshape(dk, dV) for i in range(P.shape[1])]


def _dmat(V, k, basis_k, basis_k1):
    out = np.zeros((len(basis_k1), len(basis_k)), complex)
    for j, A in enumerate(basis_k):
        dA = G.d0[k] @ A
        for i in range(6):
            dA = dA - E6.eps[k][i] @ A @ V["m"][i]
        for i, Bm in enumerate(basis_k1):
            out[i, j] = np.sum(Bm.conj() * dA)
    return out


def _proj(basis, M):
    c = np.array([np.sum(Bm.conj() * M) for Bm in basis], complex)
    return c


def _d_cone(d, k, lam, nb_a, nb_b):
    da = d[k - 1]
    db = d[k]
    return np.vstack([
        np.hstack([-da, (lam + k) * np.eye(nb_b)]),
        np.hstack([np.zeros((db.shape[0], nb_a)), db]),
    ])


def _theta_prime_hom(b):
    cols = []
    for k, emb_m in ((2, E2t), (3, E3f)):
        for Bm in b[k]:
            M4 = D1_EXACT @ (emb_m @ Bm)
            cols.append(np.concatenate([_proj(b[3], PA4 @ M4), _proj(b[4], PB4 @ M4)]))
    return np.array(cols).T


def _T_matrix(b):
    cols = []
    for emb_m, Bs in ((E4t, b[4]), (E5f, b[5])):
        for Bm in Bs:
            Tm = P7_EXACT @ (emb_m @ Bm)
            cols.append(np.concatenate([_proj(b[0], Tm[0:1]), _proj(b[1], Tm[1:7])]))
    return np.array(cols).T


B_0 = {k: homH_kron(exact_rep9(0), k) for k in range(6)}
B_REF = {k: homH_kron(exact_rep9(2), k) for k in range(6)}
TP_0, TG_0 = _theta_prime_hom(B_0), _T_matrix(B_0)
TP_REF, TG_REF = _theta_prime_hom(B_REF), _T_matrix(B_REF)
SECT = {}


def get_sector(a):
    """Return exact K-invariant sector operators for even integer a >= 0."""
    if a in SECT:
        return SECT[a]
    Vr = exact_rep9(a)
    b = B_0 if a == 0 else B_REF
    Tp = TP_0 if a == 0 else TP_REF
    Tg = TG_0 if a == 0 else TG_REF
    d = {k: _dmat(Vr, k, b[k], b[k + 1]) for k in range(5)}
    n2, n3, n4 = len(b[2]), len(b[3]), len(b[4])
    D3f = lambda lam, d=d, n2=n2, n3=n3: _d_cone(d, 3, lam, n2, n3)
    D4f = lambda lam, d=d, n3=n3, n4=n4: _d_cone(d, 4, lam, n3, n4)
    Mf = lambda lam, D3f=D3f, D4f=D4f, Tp=Tp: np.vstack([D3f(lam), D4f(lam) @ Tp])
    m0_cols = [0] if a == 0 else [IDX[(0, 0)], IDX[(1, 0)], IDX[(2, 0)]]
    B3_m0 = np.array([(E2t @ B)[:, m0_cols] for B in b[2]] + [(E3f @ B)[:, m0_cols] for B in b[3]])
    B4_m0 = np.array([(E3t @ B)[:, m0_cols] for B in b[3]] + [(E4f @ B)[:, m0_cols] for B in b[4]])
    SECT[a] = dict(b=b, d=d, D3f=D3f, D4f=D4f, Tp=Tp, Mf=Mf, Tg=Tg, B3_m0=B3_m0, B4_m0=B4_m0)
    return SECT[a]


def w_a_theta(a, thetas):
    """Exact 1D geodesic Haar-orthonormal wavefunctions for even sector a >= 0."""
    thetas = np.asarray(thetas, dtype=float)
    if a == 0:
        return np.ones((len(thetas), 1), complex)
    A_ = a + 1
    j = a / 2.0
    ms = np.arange(-a, a + 1, 2) / 2.0
    E = np.exp(-4j * np.outer(thetas, ms))
    c0 = np.ones(A_) / A_
    c1 = (2.0 * math.sqrt(3.0) * ms) / (A_ * math.sqrt(A_ ** 2 - 1.0))
    p2 = 3.0 * ms ** 2 - j * (j + 1.0)
    c2 = p2 / (math.sqrt(float(np.sum(p2 ** 2))) * math.sqrt(A_))
    return np.stack([E @ c0, E @ c1, E @ c2], axis=1)
