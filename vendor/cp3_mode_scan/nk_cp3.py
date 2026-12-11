"""Doc 137b: Sp(2) harmonic analysis on nearly-Kahler CP3 = Sp(2)/U(1)Sp(1). Originator: Shawn Dykes. Free, local."""
import numpy as np, itertools, math, sys
import os
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "lib"))
from sp2_tools import sp2_basis, GEN

def herm_ip(X, Y): return -np.trace(X @ Y).real
B = sp2_basis()
# orthonormalise sp(2) w.r.t. -tr
def gs(vs, ip):
    out = []
    for v in vs:
        w = v.copy()
        for u in out: w = w - ip(u, w) * u
        n = math.sqrt(ip(w, w))
        if n > 1e-10: out.append(w / n)
    return out
B = gs(B, herm_ip)
e1 = np.array([1, 0, 0, 0], complex)
# h = stabiliser of the line C e1
M = np.array([np.concatenate([(b @ e1)[1:].real, (b @ e1)[1:].imag]) for b in B]).T
_, s, Vt = np.linalg.svd(M); null = Vt[(s > 1e-10).sum():]
h = gs([sum(c * b for c, b in zip(v, B)) for v in null], herm_ip)
def proj_out(vs, sub, ip):
    res = []
    for v in vs:
        w = v - sum(ip(u, v) * u for u in sub); res.append(w)
    return gs(res, ip)
m = proj_out(B, h, herm_ip)
assert len(h) == 4 and len(m) == 6

class Geo:
    def __init__(self, c):
        # metric g = c * (-tr) on sp(2); orthonormal bases scaled by 1/sqrt(c)
        self.c = c; s = 1 / math.sqrt(c)
        self.m = [s * X for X in m]; self.h = [s * X for X in h]; self.all = self.m + self.h
        self.g = lambda X, Y: c * herm_ip(X, Y)
        n = 6
        # structure: [e_a, e_b]_m = sum_c C[a,b,c] e_c
        self.C = np.zeros((n, n, n))
        for a in range(n):
            for b in range(n):
                Z = self.m[a] @ self.m[b] - self.m[b] @ self.m[a]
                for cc in range(n): self.C[a, b, cc] = self.g(self.m[cc], Z)
        # ad_Z on m for Z in h
        self.adh = []
        for Z in self.h:
            Mz = np.array([[self.g(self.m[a], Z @ self.m[b] - self.m[b] @ Z) for b in range(n)] for a in range(n)])
            self.adh.append(Mz)
        self.ext = Ext(6)
        self.d0 = {}
        for k in range(6):
            L = []
            for cc in range(n):
                v = np.zeros(self.ext.dim[2])
                for a in range(n):
                    for b in range(n):
                        if a < b: v[self.ext.idx[2][(a, b)]] += -self.C[a, b, cc]
                L.append(v)
            # d0 = sum_c L(e^c) wedge iota(e_c)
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

class Ext:
    def __init__(self, n):
        self.n = n; self.basis = {k: list(itertools.combinations(range(n), k)) for k in range(n + 1)}
        self.idx = {k: {t: i for i, t in enumerate(self.basis[k])} for k in self.basis}
        self.dim = {k: len(self.basis[k]) for k in self.basis}; self.dim[n + 1] = 0; self.dim[-1] = 0
        self.eps = {k: [self._eps(k, i) for i in range(n)] for k in range(n + 1)}
        self.iota = {k: [self.eps[k - 1][i].T if k >= 1 else None for i in range(n)] for k in range(n + 1)}
    def _eps(self, k, i):
        E = np.zeros((self.dim.get(k + 1, 0) if k + 1 <= self.n else 0, self.dim[k]))
        if k + 1 > self.n: return E
        for j, t in enumerate(self.basis[k]):
            if i in t: continue
            u = tuple(sorted(t + (i,))); sgn = (-1) ** sum(1 for x in t if x < i)
            E[self.idx[k + 1][u], j] = sgn
        return E
    def wedge_form(self, w, p, k):
        # matrix of (w wedge .) : Lambda^k -> Lambda^{k+p}, w a p-form
        W = np.zeros((self.dim[k + p], self.dim[k]))
        for a, t in enumerate(self.basis[p]):
            if w[a] == 0: continue
            Mt = np.eye(self.dim[k])
            for i in reversed(t):
                pass
            # build as successive eps: e^{t0} ^ e^{t1} ^ ... ^ x = eps_{t0} eps_{t1} ... x
            Mt = np.eye(self.dim[k]); kk = k
            for i in reversed(t):
                Mt = self.eps[kk][i] @ Mt; kk += 1
            W += w[a] * Mt
        return W


# ---------------- representations ----------------

def fock(n, p):
    basis = [a for a in itertools.product(range(p + 1), repeat=n) if sum(a) == p]
    idx = {a: i for i, a in enumerate(basis)}
    def rho(M):
        R = np.zeros((len(basis), len(basis)), complex)
        for j, a in enumerate(basis):
            for i1 in range(n):
                for j1 in range(n):
                    if M[i1, j1] == 0 or a[j1] == 0: continue
                    b = list(a); b[j1] -= 1; b[i1] += 1; b = tuple(b)
                    R[idx[b], j] += M[i1, j1] * math.sqrt(a[j1] * (a[i1] + 1 if i1 != j1 else a[i1]))
        return R
    return rho, len(basis)

def fund(X): return X

def v5():
    # Lambda^2 C^4 minus invariant
    pairs = list(itertools.combinations(range(4), 2))
    E = []
    for (i, j) in pairs:
        A = np.zeros((4, 4), complex); A[i, j] = 1 / math.sqrt(2); A[j, i] = -1 / math.sqrt(2); E.append(A)
    def r6(X):
        return np.array([[np.sum(E[a].conj() * (X @ E[b] + E[b] @ X.T)) for b in range(6)] for a in range(6)])
    Ms = [r6(X) for X in B]
    S = np.vstack(Ms); _, s, Vt = np.linalg.svd(S); inv = Vt[(s > 1e-10).sum():].conj()
    # orthonormal complement
    Q, _ = np.linalg.qr(np.hstack([inv.T, np.eye(6)]))
    comp = Q[:, inv.shape[0]:6]
    return lambda X: comp.conj().T @ r6(X) @ comp

V5 = v5()

def tensor(r1, d1, r2, d2):
    return lambda X: np.kron(r1(X), np.eye(d2)) + np.kron(np.eye(d1), r2(X)), d1 * d2

def sym_of(rbase, dbase, q):
    f, d = fock(dbase, q)
    return (lambda X: f(rbase(X))), d

def make(p, q):
    """Sym^p(C^4) (x) Sym^q(V5)"""
    rA, dA = fock(4, p)
    rB, dB = sym_of(V5, 5, q)
    if q == 0: return rA, dA
    if p == 0: return rB, dB
    return tensor(rA, dA, rB, dB)

def irreps(rho, d, geo, want_cas=None, tol=1e-6):
    """split into irreducible pieces via Casimir + highest weight; returns list of (cas, basis)"""
    mats = [rho(X) for X in geo.all]
    Cas = -sum(M @ M for M in mats)
    Cas = (Cas + Cas.conj().T) / 2
    w, U = np.linalg.eigh(Cas)
    out = []
    vals = np.unique(np.round(w, 6))
    H1 = rho(np.diag([1j, 0, -1j, 0])); H2 = rho(np.diag([0, 1j, 0, -1j]))
    for v in vals:
        if want_cas is not None and v not in want_cas: continue
        P = U[:, np.abs(w - v) < 1e-5]
        # highest weight vector in this isotypic block
        h1 = P.conj().T @ (-1j * H1) @ P; h2 = P.conj().T @ (-1j * H2) @ P
        a1, Q1 = np.linalg.eigh((h1 + h1.conj().T) / 2)
        top = a1.max(); Psub = P @ Q1[:, np.abs(a1 - top) < 1e-6]
        h2s = Psub.conj().T @ (-1j * H2) @ Psub; a2, Q2 = np.linalg.eigh((h2s + h2s.conj().T) / 2)
        hw = Psub @ Q2[:, [np.argmax(a2)]]
        # generate module
        S = hw / np.linalg.norm(hw)
        while True:
            new = np.hstack([S] + [M @ S for M in mats])
            Uq, sq, _ = np.linalg.svd(new, full_matrices=False)
            S2 = Uq[:, sq > tol * sq[0]]
            if S2.shape[1] == S.shape[1]: break
            S = S2
        out.append((float(v), S, (round(top, 6), round(float(a2.max()), 6))))
    return out


# ---------------- operators ----------------
C_METRIC = 0.5
G = Geo(C_METRIC)
E = G.ext

def nk_structure(sign=1):
    s = np.diag(np.exp(2j * np.pi / 3 * np.array([1, 0, -1, 0])))
    S = np.array([[G.g(G.m[a], s @ G.m[b] @ s.conj().T) for b in range(6)] for a in range(6)])
    J = sign * (2 * S + np.eye(6)) / math.sqrt(3)
    om = np.zeros(15)
    for a in range(6):
        for b in range(a + 1, 6):
            om[E.idx[2][(a, b)]] = G.g(sum(J[c, a] * G.m[c] for c in range(6)), G.m[b])   # g(J e_a, e_b)
    reO = -G.d0[2] @ om / 3
    # ImOmega(X,Y,Z) = -ReOmega(JX,Y,Z)
    def ev3(f, X, Y, Z):
        tot = 0
        for (i, j, k), idx in E.idx[3].items():
            for perm, sg in [((i, j, k), 1), ((j, k, i), 1), ((k, i, j), 1), ((j, i, k), -1), ((i, k, j), -1), ((k, j, i), -1)]:
                tot += sg * f[idx] * X[perm[0]] * Y[perm[1]] * Z[perm[2]]
        return tot
    imO = np.zeros(20)
    I6 = np.eye(6)
    for (i, j, k), idx in E.idx[3].items():
        imO[idx] = -ev3(reO, J @ I6[i], I6[j], I6[k])
    return J, om, reO, imO

def homH(V, k, tol=1e-9):
    """orthonormal basis of Hom_H(V, Lambda^k) as matrices (dimLk x dimV); V: list of rho over G.all"""
    rho_h = V["h"]; dV = V["dim"]; dk = E.dim[k]
    # T_Z vec(A) = D_Z A - A rho(Z);  vec row-major: A[i,j] -> i*dV + j
    Ts = [np.kron(G.Dh[k][z], np.eye(dV)) - np.kron(np.eye(dk), rho_h[z].T) for z in range(4)]
    # U(1) centre: find generator commuting with all of h
    Cs = -sum(T @ T for T in Ts); Cs = (Cs + Cs.conj().T) / 2
    w, U = np.linalg.eigh(Cs)
    P = U[:, np.abs(w) < tol * max(1, np.abs(w).max())]
    return [P[:, i].reshape(dk, dV) for i in range(P.shape[1])]

def dmat(V, k, basis_k, basis_k1):
    """matrix of d: Hom_H(V,L^k) -> Hom_H(V,L^{k+1}) in given orthonormal bases"""
    out = np.zeros((len(basis_k1), len(basis_k)), complex)
    for j, A in enumerate(basis_k):
        dA = G.d0[k] @ A
        for i in range(6):
            dA = dA - E.eps[k][i] @ A @ V["m"][i]
        for i, Bm in enumerate(basis_k1):
            out[i, j] = np.sum(Bm.conj() * dA)
    return out

def rep_from(rho, S):
    """restrict rep rho to orthonormal invariant subspace S"""
    f = lambda X: S.conj().T @ rho(X) @ S
    return {"m": [f(X) for X in G.m], "h": [f(X) for X in G.h], "dim": S.shape[1], "f": f}
