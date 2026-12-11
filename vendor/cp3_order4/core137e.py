"""Doc 137e core: sections of the cone over nearly-Kahler CP3 as sampled Sp(2)-equivariant functions, exact power series of
Hitchin's map along polynomial paths, Frobenius projection onto irreducible sectors, and a fast Hom_H basis.
Criteria: code/cp3_order4/criteria137e.json (pushed before any code, commit 308f18e). Originator: Shawn Dykes. Free, local."""
import sys, os, math
import numpy as np
from scipy.linalg import expm
from scipy.sparse.linalg import expm_multiply
HERE = os.path.dirname(os.path.abspath(__file__))
for d in ("cp3_order3", "cp3_order2", "cp3_mode_scan", "lib"):
    sys.path.insert(0, os.path.join(HERE, "..", d))
import g2alg as A
import second137c as S2
R = S2.R; nk = S2.nk; G = nk.G
PHI0 = S2.PHI0
EPS = A.eps7()


# ---------- fast Hom_H(W, Lambda^k): restrict to the h-Casimir eigenspaces that occur in Lambda^k ----------
def homH_fast(V, k, tol=1e-9):
    dV = V["dim"]; dk = nk.E.dim[k]
    if dk == 0: return []
    Dz = G.Dh[k]; rh = V["h"]
    CL = -sum(D @ D for D in Dz); cl = np.unique(np.round(np.linalg.eigvalsh((CL + CL.T) / 2), 6))
    CW = -sum(r @ r for r in rh); CW = (CW + CW.conj().T) / 2
    w, U = np.linalg.eigh(CW)
    keep = np.zeros(len(w), bool)
    for c in cl: keep |= np.abs(w - c) < 1e-6
    Q = U[:, keep]; r = Q.shape[1]
    if r == 0: return []
    rq = [Q.conj().T @ x @ Q for x in rh]
    Ts = [np.kron(Dz[z], np.eye(r)) - np.kron(np.eye(dk), rq[z].T) for z in range(4)]
    Cs = -sum(T @ T for T in Ts); Cs = (Cs + Cs.conj().T) / 2
    ev, Ue = np.linalg.eigh(Cs)
    P = Ue[:, np.abs(ev) < tol * max(1, np.abs(ev).max())]
    return [P[:, i].reshape(dk, r) @ Q.conj().T for i in range(P.shape[1])]


def link_ops(V, kmax=5):
    b = {k: homH_fast(V, k) for k in range(kmax + 1)}
    d = {k: nk.dmat(V, k, b[k], b[k + 1]) for k in range(kmax)}
    return b, d


# ---------- exact power series of Theta along phi(t) = sum_k t^k P_k ----------
def _B(P, Q, Rr):
    return np.einsum('iab,jcd,efg,abcdefg->ij', P, Q, Rr, EPS, optimize=True) / 144.0


def _C(M1, M2, M3, F):
    T = np.einsum('ia,jb,kc,abc->ijk', M1, M2, M3, F, optimize=True)
    return A.compress(np.einsum('ijk,ijklmno->lmno', T, EPS, optimize=True) / 6.0, 4)


def full3(p):
    p = np.asarray(p)
    if np.iscomplexobj(p): return A.full(p.real, 3) + 1j * A.full(p.imag, 3)
    return A.full(p, 3)


def series_poly(phis, order):
    """coefficients Theta_0..Theta_order of Theta(sum_k t^k phis[k]); phis[0] real and nondegenerate; others may be complex."""
    P = [full3(p) for p in phis] + [np.zeros((7, 7, 7))] * (order + 1)
    K = len(phis)
    Bk = []
    for n in range(order + 1):
        acc = np.zeros((7, 7), complex)
        for i in range(min(n, K - 1) + 1):
            for j in range(min(n - i, K - 1) + 1):
                k = n - i - j
                if k < K: acc = acc + _B(P[i], P[j], P[k])
        Bk.append(acc)
    B0i = np.linalg.inv(Bk[0].real)
    Bi = [B0i.astype(complex)]
    for n in range(1, order + 1):
        Bi.append(-B0i @ sum(Bk[k] @ Bi[n - k] for k in range(1, n + 1)))
    L = [math.log(np.linalg.det(Bk[0].real))] + [sum(k * np.trace(Bi[n - k] @ Bk[k]) for k in range(1, n + 1)) / n for n in range(1, order + 1)]
    a = 4.0 / 9.0; s = [math.exp(a * L[0])]
    for n in range(1, order + 1):
        s.append(sum(k * a * L[k] * s[n - k] for k in range(1, n + 1)) / n)
    C = [np.zeros(35, complex) for _ in range(order + 1)]
    for i in range(order + 1):
        for j in range(order + 1 - i):
            for k in range(order + 1 - i - j):
                for m in range(min(order - i - j - k, K - 1) + 1):
                    C[i + j + k + m] = C[i + j + k + m] + _C(Bi[i], Bi[j], Bi[k], P[m])
    return [sum(s[p] * C[n - p] for p in range(n + 1)) for n in range(order + 1)]


# ---------- irreps, invariants, samples ----------
_IRR = {}
def irrep_fast(p, q):
    """top-Casimir irreducible piece of Sym^p C^4 (x) Sym^q V5 (same piece as doc 137b irrep(), generated only once)"""
    if (p, q) == (0, 0): return R.irrep(0, 0)
    r, dW = nk.make(p, q)
    mats = [r(X) for X in G.all]
    Cas = -sum(M @ M for M in mats); Cas = (Cas + Cas.conj().T) / 2
    w, U = np.linalg.eigh(Cas); top = w.max(); P = U[:, np.abs(w - top) < 1e-5]
    H1 = r(np.diag([1j, 0, -1j, 0])); H2 = r(np.diag([0, 1j, 0, -1j]))
    h1 = P.conj().T @ (-1j * H1) @ P; a1, Q1 = np.linalg.eigh((h1 + h1.conj().T) / 2)
    Ps = P @ Q1[:, np.abs(a1 - a1.max()) < 1e-6]
    h2 = Ps.conj().T @ (-1j * H2) @ Ps; a2, Q2 = np.linalg.eigh((h2 + h2.conj().T) / 2)
    hw = Ps @ Q2[:, [np.argmax(a2)]]
    S = hw / np.linalg.norm(hw); frontier = S
    while frontier.shape[1]:
        new = np.hstack([M @ frontier for M in mats]); new = new - S @ (S.conj().T @ new); new = new - S @ (S.conj().T @ new)
        Uq, sq, _ = np.linalg.svd(new, full_matrices=False); keep = Uq[:, sq > 1e-9 * max(1.0, sq[0] if sq.size else 1.0)]
        S = np.hstack([S, keep]); frontier = keep
    lab = (int(round((a1.max() + a2.max()) / 2)), int(round((a1.max() - a2.max()) / 2)))
    return nk.rep_from(r, S), lab, float(top)


def irrep_by_pq(p, q):
    if (p, q) not in _IRR:
        V, lab, cas = irrep_fast(p, q)
        N = R.null(np.vstack([V["f"](X) for X in R.CS])) if V["dim"] > 1 else np.ones((1, 1), complex)
        _IRR[(p, q)] = dict(V=V, lab=lab, cas=cas, inv=N, pq=(p, q))
    return _IRR[(p, q)]


def sample_points(n, seed, scale=1.0):
    rng = np.random.default_rng(seed)
    return [scale * sum(c * b for c, b in zip(rng.normal(size=10), nk.B)) for _ in range(n)]


class Sampler:
    """rho_W(g_s)^{-1} N_W for the orthonormal U(2)-invariant basis N_W of each irrep, cached."""
    def __init__(self, Xs):
        self.Xs = Xs; self.cache = {}
    def rinvN(self, irr):
        key = irr["pq"]
        if key not in self.cache:
            f = irr["V"]["f"]; N = irr["inv"]
            self.cache[key] = [expm_multiply(-f(X), N) if irr["V"]["dim"] > 1 else N.copy() for X in self.Xs]
        return self.cache[key]


class Section:
    """sum of terms (irr, A [35 x dW], c [m_W]) = A rho_W(g)^{-1} (N_W c)"""
    def __init__(self, terms=None): self.terms = list(terms or [])
    def values(self, smp):
        out = np.zeros((len(smp.Xs), 35), complex)
        for irr, Am, c in self.terms:
            Ri = smp.rinvN(irr)
            for s in range(len(smp.Xs)): out[s] += Am @ (Ri[s] @ c)
        return out


def fit(F, smp, cands, ops):
    """Frobenius least squares of 4-form samples F (ns x 35) on sum_W Hom_H(W,L3)+Hom_H(W,L4) (x) W^{U(2)}.
    returns per pq: list over invariant directions j of (s3, s4) coefficients; plus relative fit residual."""
    Pa, Pb = A.split(4)
    cols, idx = [], []
    for irr in cands:
        b = ops[irr["pq"]][0]; Ri = smp.rinvN(irr); N = irr["inv"]
        for j in range(N.shape[1]):
            vs = [Ri[s][:, j] for s in range(len(smp.Xs))]
            for kk, part in ((3, Pa), (4, Pb)):
                for i, Bm in enumerate(b[kk]):
                    col = np.zeros((len(smp.Xs), 35), complex)
                    for s in range(len(smp.Xs)):
                        v = Bm @ vs[s]
                        if kk == 3: col[s] = np.concatenate([v, np.zeros(15)])
                        else: col[s] = np.concatenate([np.zeros(20), v])
                    cols.append(col.reshape(-1)); idx.append((irr["pq"], j, kk, i))
    Fs = np.hstack([F @ Pa.T, F @ Pb.T]).reshape(-1)
    Mx = np.array(cols).T
    c, *_ = np.linalg.lstsq(Mx, Fs, rcond=None)
    res = float(np.linalg.norm(Mx @ c - Fs) / max(np.linalg.norm(Fs), 1e-300))
    sv = np.linalg.svd(Mx, compute_uv=False); cond = float(sv[0] / sv[-1])
    out = {}
    for (pq, j, kk, i), ci in zip(idx, c):
        irr = _IRR[pq]; b = ops[pq][0]
        rec = out.setdefault(pq, {}).setdefault(j, {3: np.zeros(len(b[3]), complex), 4: np.zeros(len(b[4]), complex)})
        rec[kk][i] = ci
    return out, res, cond


def section_norm(Zlist, dW):
    """L2(G) norm of sum_j A_j rho(g^{-1}) y_j  =  ||sum_j A_j (x) y_j||_F / sqrt(dW)  (Schur orthogonality)"""
    Z = sum(np.einsum('ka,b->kab', Am, y) for Am, y in Zlist)
    return float(np.linalg.norm(Z) / math.sqrt(dW))


def solve_sector(irr, ops, D1, lam, s3, s4, n_random=0, rng=None):
    """rate-lam equation d eta = 0, d(Theta' eta + S) = 0 in one sector; returns hom of eta (35 x dW) and diagnostics"""
    b, d = ops[irr["pq"]]
    n2, n3, n4 = len(b[2]), len(b[3]), len(b[4])
    D3 = S2.d_cone(d, 3, lam, n2, n3); D4 = S2.d_cone(d, 4, lam, n3, n4)
    Tp = theta_prime_hom(b, D1)
    M = np.vstack([D3, D4 @ Tp])
    rhs = np.concatenate([np.zeros(D3.shape[0]), -D4 @ np.concatenate([s3, s4])])
    r1, r2 = S2.solvable(M, rhs)
    x, *_ = np.linalg.lstsq(M, rhs, rcond=None)
    sv = np.linalg.svd(M, compute_uv=False); rk = int((sv > 1e-9 * sv.max()).sum())
    rec = dict(residual_lstsq=r1, residual_leftnull=r2, source_norm=float(np.linalg.norm(rhs)), kernel_dim=int(M.shape[1] - rk), cokernel_dim=int(M.shape[0] - rk))
    if r1 > 1e-8 or r2 > 1e-8:
        Mp = np.vstack([S2.d_cone_dlam(d, 3, n2, n3), S2.d_cone_dlam(d, 4, n3, n4) @ Tp])
        big = np.vstack([np.hstack([M, Mp]), np.hstack([np.zeros_like(M), M])])
        rl1, rl2 = S2.solvable(big, np.concatenate([rhs, np.zeros_like(rhs)]))
        rec.update(log_residual_lstsq=rl1, log_residual_leftnull=rl2)
    if n_random:
        rec["random_source_residuals"] = [S2.solvable(M, np.concatenate([np.zeros(D3.shape[0]), -D4 @ (rng.normal(size=n3 + n4) + 1j * rng.normal(size=n3 + n4))]))[0]
                                          for _ in range(n_random)]
    Am = A.emb(2, True) @ S2.to_hom(b[2], x[:n2]) + A.emb(3, False) @ S2.to_hom(b[3], x[n2:])
    return Am, rec, dict(M=M, rhs=rhs, x=x)


def theta_prime_hom(b, D1):
    Pa, Pb = A.split(4); cols = []
    for k, emb in ((2, A.emb(2, True)), (3, A.emb(3, False))):
        for Bm in b[k]:
            M4 = D1 @ (emb @ Bm); cols.append(np.concatenate([S2.proj(b[3], Pa @ M4)[0], S2.proj(b[4], Pb @ M4)[0]]))
    return np.array(cols).T


# ---------- Hom_H(W, Lambda^k) from highest-weight vectors of H = U(1) x Sp(1) (no Kronecker eigenproblem) ----------
def _h_structure():
    Hb = G.h; n = len(Hb)
    co = lambda X: np.array([G.g(h, X) for h in Hb])          # coordinates in the orthonormal h basis
    M = np.vstack([np.array([co(Hb[i] @ h - h @ Hb[i]) for h in Hb]).T for i in range(n)])
    _, s, vt = np.linalg.svd(M); z = vt[-1]                       # centre
    der = np.array([co(Hb[i] @ Hb[j] - Hb[j] @ Hb[i]) for i in range(n) for j in range(i + 1, n)])
    u, s2, vt2 = np.linalg.svd(der); sp1 = vt2[:3]                # derived algebra sp(1)
    t3 = sp1[0]
    X3 = sum(c * h for c, h in zip(t3, Hb))
    ad = np.array([co(X3 @ sum(c * h for c, h in zip(v, Hb)) - sum(c * h for c, h in zip(v, Hb)) @ X3) @ sp1.T for v in sp1]).T
    w, U = np.linalg.eig(ad)
    ip = int(np.argmax(w.imag)); im = int(np.argmin(w.imag))
    ep = U[:, ip] @ sp1; em = U[:, im] @ sp1
    return z.real, t3, ep, em, float(w[ip].imag)

HZ, HT3, HEP, HEM, KAPPA = _h_structure()


def _hw_spaces(ops_h, tol=1e-7):
    """ops_h: list of rep matrices of the orthonormal h basis. returns {(q, m): orthonormal hw basis}, Em operator"""
    lin = lambda c: sum(ci * O for ci, O in zip(c, ops_h))
    Zq = -1j * lin(HZ); T3 = -1j * lin(HT3); Ep = lin(HEP); Em = lin(HEM)
    Hm = (Zq + Zq.conj().T) / 2 * math.pi + (T3 + T3.conj().T) / 2 * math.e    # generic combination of commuting Hermitian ops
    w, U = np.linalg.eigh(Hm)
    out = {}
    for val in np.unique(np.round(w, 6)):
        P = U[:, np.abs(w - val) < 1e-6]
        q = float(np.real(np.trace(P.conj().T @ Zq @ P)) / P.shape[1]); m = float(np.real(np.trace(P.conj().T @ T3 @ P)) / P.shape[1])
        EP = Ep @ P; Gm = EP.conj().T @ EP; ev, Ue = np.linalg.eigh((Gm + Gm.conj().T) / 2)
        N = Ue[:, ev < tol * max(1.0, float(np.abs(Ep).max())) ** 2]
        if N.shape[1]:
            out[(round(q, 5), round(m, 5))] = P @ N
    return out, Em


def homH_hw(V, k):
    dk = nk.E.dim[k]
    if dk == 0: return []
    hwL, EmL = _hw_spaces([D.astype(complex) for D in G.Dh[k]])
    if "_hw" not in V: V["_hw"] = _hw_spaces(V["h"]) if V["dim"] > 1 else ({(0.0, 0.0): np.ones((1, 1), complex)}, np.zeros((1, 1)))
    hwW, EmW = V["_hw"]
    out = []
    for tau, UL in hwL.items():
        if tau not in hwW: continue
        UW = hwW[tau]
        for a in range(UW.shape[1]):
            for b in range(UL.shape[1]):
                w = UW[:, a]; u = UL[:, b]; Am = np.zeros((dk, V["dim"]), complex); nrm = 0
                while np.linalg.norm(w) > 1e-9:
                    s = np.linalg.norm(w); Am += np.outer(u / s, (w / s).conj()); nrm += 1
                    w = EmW @ w; u = EmL @ u
                out.append(Am / math.sqrt(nrm))
    return out


def link_ops_hw(V, kmax=5):
    b = {k: homH_hw(V, k) for k in range(kmax + 1)}
    d = {k: nk.dmat(V, k, b[k], b[k + 1]) for k in range(kmax)}
    return b, d
