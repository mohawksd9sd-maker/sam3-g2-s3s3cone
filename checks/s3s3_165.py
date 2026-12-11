"""Doc 165: harmonic analysis on the nearly-Kahler S^3 x S^3 = SU(2)^3/diag SU(2), plugged into the doc 145 / 137b mode scan
(stageA145.analyse) by swapping the flag geometry for this one. Originator: Shawn Dykes. Free, local, light."""
import sys, os, math, json, time, itertools
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "vendor", "flag_tip_mode")); sys.path.insert(0, os.path.join(HERE, "..", "vendor", "cp3_mode_scan"))
import flag145 as FL
from nk_cp3 import fock, gs

def blk(a, b, c):
    M = np.zeros((6, 6), complex); M[0:2, 0:2] = a; M[2:4, 2:4] = b; M[4:6, 4:6] = c; return M
sig = [np.array([[0, 1], [1, 0]], complex), np.array([[0, -1j], [1j, 0]], complex), np.array([[1, 0], [0, -1]], complex)]
tau = [1j * s for s in sig]
u1 = np.array([1, -1, 0]) / math.sqrt(2); u2 = np.array([1, 1, -2]) / math.sqrt(6)
m0 = [blk(u[0] * t, u[1] * t, u[2] * t) / math.sqrt(2) for t in tau for u in (u1, u2)]
h0 = [blk(t, t, t) / math.sqrt(6) for t in tau]

def perm(M): return blk(M[4:6, 4:6], M[0:2, 0:2], M[2:4, 2:4])

class Geo(FL.Geo):
    def __init__(self, c):
        import types
        FL.m0, FL.h0 = m0, h0
        # reuse FL.Geo.__init__ with our bases (it reads module-level m0,h0 and herm_ip for -tr)
        n_h = 3
        self.c = c; s = 1 / math.sqrt(c)
        self.m = [s * X for X in m0]; self.h = [s * X for X in h0]; self.all = self.m + self.h
        self.g = lambda X, Y: c * FL.herm_ip(X, Y)
        n = 6
        self.C = np.zeros((n, n, n))
        for a in range(n):
            for b in range(n):
                Z = self.m[a] @ self.m[b] - self.m[b] @ self.m[a]
                for cc in range(n): self.C[a, b, cc] = self.g(self.m[cc], Z)
        self.adh = [np.array([[self.g(self.m[a], Z @ self.m[b] - self.m[b] @ Z) for b in range(n)] for a in range(n)]) for Z in self.h]
        self.ext = FL.Ext(6); self.d0 = {}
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

def nk_structure_for(G, E, sign=1):
    S = np.array([[G.g(G.m[a], perm(G.m[b])) for b in range(6)] for a in range(6)])
    J = sign * (2 * S + np.eye(6)) / math.sqrt(3)
    om = np.zeros(15)
    for a in range(6):
        for b in range(a + 1, 6):
            om[E.idx[2][(a, b)]] = G.g(sum(J[c, a] * G.m[c] for c in range(6)), G.m[b])
    reO = -G.d0[2] @ om / 3
    def ev3(f, X, Y, Z):
        tot = 0
        for (i, j, k), idx in E.idx[3].items():
            for p, sg in [((i, j, k), 1), ((j, k, i), 1), ((k, i, j), 1), ((j, i, k), -1), ((i, k, j), -1), ((k, j, i), -1)]:
                tot += sg * f[idx] * X[p[0]] * Y[p[1]] * Z[p[2]]
        return tot
    imO = np.zeros(20); I6 = np.eye(6)
    for (i, j, k), idx in E.idx[3].items(): imO[idx] = -ev3(reO, J @ I6[i], I6[j], I6[k])
    return J, om, reO, imO

def nk_checks(G, E, sign=1):
    J, om, reO, imO = nk_structure_for(G, E, sign)
    n2 = float(np.sum(reO ** 2)); dim = float(np.abs(G.d0[3] @ reO).max())
    # d imO = 2 omega^2 (flag convention of doc 137b)
    w2 = E.wedge_form(om, 2, 2) @ om
    return dict(normRe2=n2, d_reO=dim, dimO_minus_2w2=float(np.abs(G.d0[3] @ imO - 2 * w2).max()), dimO_plus_2w2=float(np.abs(G.d0[3] @ imO + 2 * w2).max()),
                J2=float(np.abs(J @ J + np.eye(6)).max()), d2=float(np.abs(G.d0[3] @ G.d0[2]).max()))

def find_c():
    lo, hi = 0.05, 5.0
    for _ in range(14):
        mid = math.sqrt(lo * hi); g = Geo(mid); n2 = nk_checks(g, g.ext)["normRe2"]
        if n2 > 4: lo = mid
        else: hi = mid
    return math.sqrt(lo * hi)

def irrep(a, b, c, G):
    fa, da = fock(2, a); fb, db = fock(2, b); fc, dc = fock(2, c)
    Ia, Ib, Ic = np.eye(da), np.eye(db), np.eye(dc)
    def f(X):
        return (np.kron(np.kron(fa(X[0:2, 0:2]), Ib), Ic) + np.kron(np.kron(Ia, fb(X[2:4, 2:4])), Ic) + np.kron(np.kron(Ia, Ib), fc(X[4:6, 4:6])))
    mats = [f(X) for X in G.all]
    Cas = -sum(M @ M for M in mats); Cas = (Cas + Cas.conj().T) / 2
    return {"m": [f(X) for X in G.m], "h": [f(X) for X in G.h], "dim": da * db * dc, "f": f}, float(np.linalg.eigvalsh(Cas)[0])

if __name__ == "__main__":
    c = find_c(); G = Geo(c)
    print("c =", c); print(json.dumps(nk_checks(G, G.ext), indent=1))
    for lab in [(0, 0, 0), (1, 1, 0), (2, 0, 0), (1, 1, 2), (2, 2, 2), (3, 3, 0), (4, 4, 4)]:
        V, cas = irrep(*lab, G); print(lab, V["dim"], "cas", round(cas, 5))
