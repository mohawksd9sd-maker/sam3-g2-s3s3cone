"""Doc 137c: pointwise G2 algebra on R^7 = R e0 + m (cone orthonormal frame). Originator: Shawn Dykes."""
import itertools, math, sys, os
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "cp3_mode_scan"))
import nk_cp3 as nk

E7 = nk.Ext(7)
E6 = nk.E


def emb(k6, with_e0):
    """matrix Lambda^k(m) -> Lambda^{k(+1)}(R^7); m index i -> 7d index i+1; with_e0 gives e0 ^ (.)"""
    k7 = k6 + (1 if with_e0 else 0)
    M = np.zeros((E7.dim[k7], E6.dim[k6]))
    for j, t in enumerate(E6.basis[k6]):
        u = tuple(i + 1 for i in t)
        if with_e0: u = (0,) + u
        M[E7.idx[k7][u], j] = 1
    return M


def split(k7):
    """returns (Pa, Pb): Lambda^k7(R^7) -> Lambda^{k7-1}(m) (e0 part) and Lambda^{k7}(m)"""
    A = emb(k7 - 1, True) if k7 >= 1 else None
    B = emb(k7, False) if k7 <= 6 else None
    return (A.T if A is not None else None), (B.T if B is not None else None)


def full(form, k):
    T = np.zeros((7,) * k)
    for idx, t in enumerate(E7.basis[k]):
        if form[idx] == 0: continue
        for perm in itertools.permutations(range(k)):
            sgn = np.linalg.det(np.eye(k)[list(perm)])
            T[tuple(t[p] for p in perm)] = sgn * form[idx]
    return T


def compress(T, k):
    return np.array([T[t] for t in E7.basis[k]])


EPS7 = None
def eps7():
    global EPS7
    if EPS7 is None:
        EPS7 = np.zeros((7,) * 7)
        for perm in itertools.permutations(range(7)):
            EPS7[perm] = round(np.linalg.det(np.eye(7)[list(perm)]))
    return EPS7


def metric(phi, orient=1):
    P = full(phi, 3)
    # B_ij vol = (1/6) (e_i _| phi) ^ (e_j _| phi) ^ phi ; coefficient via epsilon
    e = eps7()
    Bm = np.einsum('iab,jcd,efg,abcdefg->ij', P, P, P, e, optimize=True) / 144.0 * orient
    det = np.linalg.det(Bm)
    g = Bm / det ** (1 / 9) if det > 0 else None
    return g, Bm


def hodge(form, k, g):
    T = full(form, k); gi = np.linalg.inv(g); sq = math.sqrt(np.linalg.det(g))
    Tu = T
    for ax in range(k):
        Tu = np.moveaxis(np.tensordot(gi, Tu, axes=([1], [ax])), 0, ax)
    e = eps7()
    letters = 'abcdefg'
    sub_in = letters[:k]; sub_out = letters[k:]
    S = np.einsum(sub_in + ',' + sub_in + sub_out + '->' + sub_out, Tu, e) * sq / math.factorial(k)
    return compress(S, 7 - k)


def Theta(phi, orient=1):
    g, _ = metric(phi, orient)
    return hodge(phi, 3, g)


def derivs(phi0, h):
    n = len(phi0); f0 = Theta(phi0)
    D1 = np.zeros((35, n)); H = np.zeros((35, n, n))
    I = np.eye(n)
    fp = [Theta(phi0 + h * I[a]) for a in range(n)]; fm = [Theta(phi0 - h * I[a]) for a in range(n)]
    for a in range(n):
        D1[:, a] = (fp[a] - fm[a]) / (2 * h)
        H[:, a, a] = (fp[a] - 2 * f0 + fm[a]) / h ** 2
    for a in range(n):
        for b in range(a + 1, n):
            v = Theta(phi0 + h * (I[a] + I[b])) + Theta(phi0 - h * (I[a] + I[b]))
            uu = (v - 2 * f0) / h ** 2           # = H_aa + 2 H_ab + H_bb
            H[:, a, b] = H[:, b, a] = (uu - H[:, a, a] - H[:, b, b]) / 2
    return f0, D1, H


def derivs_rich(phi0, h=2e-3):
    f0, D1a, Ha = derivs(phi0, h); _, D1b, Hb = derivs(phi0, h / 2)
    return f0, (4 * D1b - D1a) / 3, (4 * Hb - Ha) / 3, (np.abs(D1a - D1b).max(), np.abs(Ha - Hb).max())
