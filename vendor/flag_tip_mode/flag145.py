"""Doc 145: harmonic analysis on the nearly-Kahler flag manifold F = SU(3)/T^2 with the same API as doc 137b's nk_cp3
(Geo object with m, h, d0, Dh, Ext; homH, dmat, rep_from, irreps). Criteria: code/flag_tip_mode/criteria145.json
(pushed before any code, commit 4246b91). Originator: Shawn Dykes. Free, local."""
import sys, os, math, itertools
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "cp3_mode_scan"))
from nk_cp3 import Ext, fock, gs   # generic exterior algebra / Fock reps (doc 137b, validated there)


def herm_ip(X, Y): return -np.trace(X @ Y).real


def Emat(i, j):
    M = np.zeros((3, 3), complex); M[i, j] = 1; return M


PAIRS = [(0, 1), (1, 2), (2, 0)]
M_RAW = []
for (i, j) in PAIRS: M_RAW += [Emat(i, j) - Emat(j, i), 1j * (Emat(i, j) + Emat(j, i))]
H_RAW = [1j * np.diag([1, -1, 0]).astype(complex), 1j * np.diag([1, 1, -2]).astype(complex) / math.sqrt(3)]
m0 = gs(M_RAW, herm_ip); h0 = gs(H_RAW, herm_ip)
B = m0 + h0          # orthonormal basis of su(3) for -tr
assert len(m0) == 6 and len(h0) == 2


class Geo:
    def __init__(self, c):
        self.c = c; s = 1 / math.sqrt(c)
        self.m = [s * X for X in m0]; self.h = [s * X for X in h0]; self.all = self.m + self.h
        self.g = lambda X, Y: c * herm_ip(X, Y)
        n = 6
        self.C = np.zeros((n, n, n))
        for a in range(n):
            for b in range(n):
                Z = self.m[a] @ self.m[b] - self.m[b] @ self.m[a]
                for cc in range(n): self.C[a, b, cc] = self.g(self.m[cc], Z)
        self.adh = []
        for Z in self.h:
            self.adh.append(np.array([[self.g(self.m[a], Z @ self.m[b] - self.m[b] @ Z) for b in range(n)] for a in range(n)]))
        self.ext = Ext(6)
        self.d0 = {}
        for k in range(6):
            L = []
            for cc in range(n):
                v = np.zeros(self.ext.dim[2])
                for a in range(n):
                    for b in range(a + 1, n): v[self.ext.idx[2][(a, b)]] += -self.C[a, b, cc]
                L.append(v)
            D = np.zeros((self.ext.dim[k + 1], self.ext.dim[k]))
            for cc in range(n):
                if k >= 1: D += self.ext.wedge_form(L[cc], 2, k - 1) @ self.ext.iota[k][cc]
            self.d0[k] = D
        self.Dh = {}
        for k in range(7):
            lst = []
            for Mz in self.adh:
                D = np.zeros((self.ext.dim[k], self.ext.dim[k]))
                if k >= 1:
                    for a in range(n):
                        for b in range(n):
                            if Mz[a, b] != 0: D -= Mz[a, b] * self.ext.eps[k - 1][b] @ self.ext.iota[k][a]
                lst.append(D)
            self.Dh[k] = lst


C_METRIC = 0.5
G = Geo(C_METRIC)
E = G.ext


def nk_structure(sign=1):
    w = np.exp(2j * np.pi / 3)
    s = np.diag([1, w, w * w])
    S = np.array([[G.g(G.m[a], s @ G.m[b] @ s.conj().T) for b in range(6)] for a in range(6)])
    J = sign * (2 * S + np.eye(6)) / math.sqrt(3)
    om = np.zeros(15)
    for a in range(6):
        for b in range(a + 1, 6):
            om[E.idx[2][(a, b)]] = G.g(sum(J[c, a] * G.m[c] for c in range(6)), G.m[b])
    reO = -G.d0[2] @ om / 3

    def ev3(f, X, Y, Z):
        tot = 0
        for (i, j, k), idx in E.idx[3].items():
            for perm, sg in [((i, j, k), 1), ((j, k, i), 1), ((k, i, j), 1), ((j, i, k), -1), ((i, k, j), -1), ((k, j, i), -1)]:
                tot += sg * f[idx] * X[perm[0]] * Y[perm[1]] * Z[perm[2]]
        return tot
    imO = np.zeros(20); I6 = np.eye(6)
    for (i, j, k), idx in E.idx[3].items():
        imO[idx] = -ev3(reO, J @ I6[i], I6[j], I6[k])
    return J, om, reO, imO


# ---------------- SU(3) irreps V_{k,l} ----------------
def conj_fock(p):
    f, d = fock(3, p)
    return (lambda X: f(X.conj())), d


def make(k, l):
    """Sym^k C^3 (x) Sym^l conj(C^3)"""
    rA, dA = fock(3, k); rB, dB = conj_fock(l)
    if l == 0: return rA, dA
    if k == 0: return rB, dB
    return (lambda X: np.kron(rA(X), np.eye(dB)) + np.kron(np.eye(dA), rB(X))), dA * dB


def cas_formula(k, l): return 4.0 / 3.0 * (k * k + k * l + l * l + 3 * k + 3 * l)


def dim_formula(k, l): return (k + 1) * (l + 1) * (k + l + 2) // 2


def irrep(k, l):
    """top-Casimir irreducible piece V_{k,l} of Sym^k (x) Sym^l-bar, orthonormal basis; returns (V dict, label, cas)"""
    if (k, l) == (0, 0):
        z = np.zeros((1, 1), complex)
        return {"m": [z] * 6, "h": [z] * 2, "dim": 1, "f": lambda X: np.zeros((1, 1), complex)}, (0, 0), 0.0
    r, dW = make(k, l)
    mats = [r(X) for X in G.all]
    Cas = -sum(M @ M for M in mats); Cas = (Cas + Cas.conj().T) / 2
    w, U = np.linalg.eigh(Cas); top = w.max(); S = U[:, np.abs(w - top) < 1e-6]
    assert S.shape[1] == dim_formula(k, l), (k, l, S.shape)
    return rep_from(r, S), (k, l), float(top)


def rep_from(rho, S):
    f = lambda X: S.conj().T @ rho(X) @ S
    return {"m": [f(X) for X in G.m], "h": [f(X) for X in G.h], "dim": S.shape[1], "f": f}


# ---------------- Hom_T, d ----------------
def homH_kron(V, k, tol=1e-9):
    """way 1 (doc 137b route): null space of the Kronecker equivariance operator"""
    dV = V["dim"]; dk = E.dim[k]
    if dk == 0: return []
    Ts = [np.kron(G.Dh[k][z], np.eye(dV)) - np.kron(np.eye(dk), V["h"][z].T) for z in range(2)]
    Cs = -sum(T @ T for T in Ts); Cs = (Cs + Cs.conj().T) / 2
    w, U = np.linalg.eigh(Cs)
    P = U[:, np.abs(w) < tol * max(1, np.abs(w).max())]
    return [P[:, i].reshape(dk, dV) for i in range(P.shape[1])]


def _weights(ops):
    """simultaneous eigenbasis of commuting anti-Hermitian ops; returns list of (weight tuple, orthonormal columns)"""
    Hs = [(-1j * O + (-1j * O).conj().T) / 2 for O in ops]
    Hm = Hs[0] * math.pi + Hs[1] * math.e
    w, U = np.linalg.eigh(Hm)
    out = {}
    for val in np.unique(np.round(w, 7)):
        P = U[:, np.abs(w - val) < 1e-6]
        key = tuple(round(float(np.real(np.trace(P.conj().T @ H @ P)) / P.shape[1]), 5) for H in Hs)
        out[key] = P
    return out


def homH(V, k):
    """way 2 (fast): T is abelian, so Hom_T(V, Lambda^k) = sum over matching weights of u w^dagger"""
    dk = E.dim[k]
    if dk == 0: return []
    if "_wt" not in V:
        V["_wt"] = _weights(V["h"]) if V["dim"] > 1 else {(0.0, 0.0): np.ones((1, 1), complex)}
    WL = _weights([D.astype(complex) for D in G.Dh[k]])
    out = []
    for key, UL in WL.items():
        if key not in V["_wt"]: continue
        UW = V["_wt"][key]
        for a in range(UL.shape[1]):
            for b in range(UW.shape[1]):
                out.append(np.outer(UL[:, a], UW[:, b].conj()))
    return out


def dmat(V, k, basis_k, basis_k1):
    out = np.zeros((len(basis_k1), len(basis_k)), complex)
    for j, A in enumerate(basis_k):
        dA = G.d0[k] @ A
        for i in range(6):
            dA = dA - E.eps[k][i] @ A @ V["m"][i]
        for i, Bm in enumerate(basis_k1):
            out[i, j] = np.sum(Bm.conj() * dA)
    return out
