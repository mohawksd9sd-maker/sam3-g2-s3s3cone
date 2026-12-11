"""Small sp(2) helpers shared by the C(CP^3) and flag-cone check code.

GEN generates the circle U(1) = diag(i, i, -i, -i) in Sp(2) whose centraliser is U(2);
sp2_basis() returns a real basis of sp(2) = u(4) ∩ sp(4, C) with respect to the symplectic form OM;
centraliser() returns a basis of the centraliser of GEN in sp(2) (dimension 4, i.e. u(2)).
Author: Shawn Dykes. License: MIT.
"""
import numpy as np

GEN = np.diag([1j, 1j, -1j, -1j])
OM = np.block([[np.zeros((2, 2)), np.eye(2)], [-np.eye(2), np.zeros((2, 2))]])


def sp2_basis():
    # sp(2) = u(4) cap sp(4,C) w.r.t. OM; real basis by solving linear constraints on the 32 real parameters
    basis = []
    for k in range(32):
        X = np.zeros(16, complex); X[k % 16] = 1 if k < 16 else 1j; basis.append(X.reshape(4, 4))

    def cons(X):
        a = X + X.conj().T; b = X.T @ OM + OM @ X
        return np.concatenate([a.real.ravel(), a.imag.ravel(), b.real.ravel(), b.imag.ravel()])
    Mx = np.array([cons(B) for B in basis]).T
    _, s, Vt = np.linalg.svd(Mx)
    null = Vt[(s > 1e-10).sum():]
    return [sum(c * B for c, B in zip(v, basis)) for v in null]


def centraliser():
    B = sp2_basis()
    C = np.array([np.concatenate([(b @ GEN - GEN @ b).real.ravel(), (b @ GEN - GEN @ b).imag.ravel()]) for b in B]).T
    _, s, Vt = np.linalg.svd(C)
    null = Vt[(s > 1e-10).sum():]
    return [sum(c * b for c, b in zip(v, B)) for v in null], B
