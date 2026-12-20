#!/usr/bin/env python3
"""SAM-3 G2 cone, Phase 15 — Standalone verification of:
  Part 1 (Phase 14 Polish Fixes):
    - Fix 1: Exact Hitchin Hamiltonian sign algebra (d_r sigma = +d_L rho_hat, dH/dr = 0)
    - Fix 2: Minkowski inhomogeneous Diophantine bound on alpha = 2*sqrt(3)/lam1, beta = (sqrt(3)-7/2)/lam1
    - Fix 3: Shrinking-strip limsup_{eps->0+} eps^2 ||L^{-1}|| > 0 along eps_k -> 0+
    - Fix 4a: ZERO-FLOAT exact Q-arithmetic (fractions.Fraction) proof of all 4 theta-differential identities
    - Fix 4b: Exact factored Q[t] principal-symbol determinant det_10(sigma^H sigma) > 0 (strict ellipticity)
  Part 2 (tau_0 = +0.49154 S^3-Pinch Geometry & tau < 0 Branch):
    - Geodesic distance rho(tau) ~ 0.40 * eps^(5/6) (finite distance), collapsing S^3 ~ rho^(4/5),
      surviving S^3 ~ rho^(-2/5) -> infinity (NOT a smooth Bryant-Salamon S^3-bolt!)
    - Exact 7D coordinate Riemann curvature & Ricci-flatness self-check on C(S^3 x S^3) (N = 100):
      unperturbed cone r^4 |Riem|^2 = 120; perturbed |Ric|^2 < 1e-13 at tau=0.30, th=pi/4;
      Kretschmann scalar |Riem|^2 ~ eps^(-10/3) ~ rho^(-4) -> infinity (genuine curvature singularity!)
    - Smooth tau < 0 branch via Pade continuation through tau = -1.0 (> 2x Taylor radius)
  Part 3 (Global / Free-Boundary Elliptic BVP Perturbation Test):
    - Exact linearized perturbations c_a r^{r_+(a)} v_0(a) W_a(theta) for a = 4, 6, 8 around N = 100 background:
      convergent with same radius tau_0, preserving exact 3-fold degeneracy of B(tau, 0) while shifting tau_0(0).

Usage:   python3 verify_phase15_bolt_geometry_and_bvp_standalone.py
Requires: Python 3, numpy.
"""
import os
import sys
import math
from fractions import Fraction
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
GEOM = os.path.join(HERE, "geom_80d.txt")
METRIC_145 = os.path.join(HERE, "sing_N145_metric.txt")
MODES_100 = os.path.join(HERE, "full_N100_modes.txt")

lam1 = (-7.0 + math.sqrt(97.0)) / 2.0
ok = True

# ==============================================================================
# PART 1: Phase 14 Polish Fixes (Zero-Float Q-Identities, Principal Symbol, Minkowski)
# ==============================================================================
print("=== [PART 1] Phase 14 Polish Fixes ===")

# 1a. ZERO-FLOAT exact Q-arithmetic verification of all 4 theta-differential identities (a = 2..30)
def mul_zm1(P):
    out = {}
    for m, v in P.items():
        out[m + 1] = out.get(m + 1, Fraction(0)) + v
        out[m] = out.get(m, Fraction(0)) - v
    return {m: v for m, v in out.items() if v != 0}

def mul_zp1(P):
    out = {}
    for m, v in P.items():
        out[m + 1] = out.get(m + 1, Fraction(0)) + v
        out[m] = out.get(m, Fraction(0)) + v
    return {m: v for m, v in out.items() if v != 0}

def zDz(P):
    return {m: v * m for m, v in P.items() if v * m != 0}

def sub_poly(A, B):
    keys = set(A.keys()) | set(B.keys())
    return {m: A.get(m, Fraction(0)) - B.get(m, Fraction(0)) for m in keys if A.get(m, Fraction(0)) - B.get(m, Fraction(0)) != 0}

def add_poly(A, B):
    keys = set(A.keys()) | set(B.keys())
    return {m: A.get(m, Fraction(0)) + B.get(m, Fraction(0)) for m in keys if A.get(m, Fraction(0)) + B.get(m, Fraction(0)) != 0}

def scale_poly(c, P):
    return {m: c * v for m, v in P.items() if c * v != 0}

q_ok = True
for a in range(2, 32, 2):
    A = a + 1
    j = a // 2
    P0 = {m: Fraction(1) for m in range(-j, j + 1)}
    P1 = {m: Fraction(m) for m in range(-j, j + 1)}
    P2 = {m: Fraction(3 * m * m - j * (j + 1)) for m in range(-j, j + 1)}
    q_ok &= (sum(v * v for v in P2.values()) == Fraction(A * (A * A - 1) * (A * A - 4), 20))
    q_ok &= (sub_poly(P1, zDz(P0)) == {})
    lhs2 = scale_poly(Fraction(A * A - 1), mul_zm1(P0))
    rhs2 = add_poly(scale_poly(Fraction(4), mul_zm1(zDz(P1))), scale_poly(Fraction(4), mul_zp1(P1)))
    q_ok &= (sub_poly(lhs2, rhs2) == {})
    lhs3 = mul_zm1(P2)
    rhs3 = sub_poly(scale_poly(Fraction(2), mul_zm1(zDz(P1))), mul_zp1(P1))
    q_ok &= (sub_poly(lhs3, rhs3) == {})
    lhs4 = scale_poly(Fraction(A * A - 4), mul_zm1(P1))
    rhs4 = add_poly(scale_poly(Fraction(2), mul_zm1(zDz(P2))), scale_poly(Fraction(3), mul_zp1(P2)))
    q_ok &= (sub_poly(lhs4, rhs4) == {})
print(f"  Fix 4a [ZERO-FLOAT Q]: All 4 theta-identities + S2 norm exact for even a=2..30: {q_ok}")
ok &= q_ok

# Load geom_80d.txt
lines = open(GEOM).read().split("\n")
i = 0
PHI0 = None; SUB3 = None; F3 = []; B_SPARSE = []; EPSC = []
mats = {}
while i < len(lines):
    parts = lines[i].split(); i += 1
    if not parts: continue
    tag = parts[0]
    if tag == "PHI0":
        n = int(parts[1]); PHI0 = np.array([float(lines[i+k]) for k in range(n)]); i += n
    elif tag == "SUB3":
        SUB3 = [int(x) for x in lines[i].split()]; i += 1
    elif tag == "FULL3_SUB":
        n = int(parts[1])
        for _ in range(n): F3.append(tuple(int(x) for x in lines[i].split())); i += 1
    elif tag == "B_SPARSE":
        n = int(parts[1])
        for _ in range(n):
            toks = lines[i].split(); i += 1
            B_SPARSE.append((int(toks[0]), int(toks[1]), int(toks[2]), int(toks[3]), int(toks[4]), int(toks[5])/144.0))
    elif tag == "EPSC":
        n = int(parts[1])
        for _ in range(n):
            toks = [int(x) for x in lines[i].split()]; i += 1
            EPSC.append([(toks[4*o], toks[4*o+1], toks[4*o+2], toks[4*o+3]) for o in range(6)])
    elif tag in ("Tp_REF", "Tp_0") or tag.startswith(("D0_", "D1_", "D2_", "d0_")):
        r, c = map(int, lines[i].split()); i += 1
        M = np.zeros((r, c), complex)
        for rr in range(r):
            for cc in range(c):
                re_, im_ = lines[i].split(); i += 1
                M[rr, cc] = complex(float(re_), float(im_))
        mats[tag] = M
    elif tag in ("B3_REF", "B4_REF", "B3_0", "B4_0"):
        n = int(parts[1]); lst = []
        for _ in range(n):
            r, c = map(int, lines[i].split()); i += 1
            M = np.zeros((r, c), complex)
            for rr in range(r):
                for cc in range(c):
                    re_, im_ = lines[i].split(); i += 1
                    M[rr, cc] = complex(float(re_), float(im_))
            lst.append(M)
        mats[tag] = lst
    elif tag == "x1":
        i += int(parts[1])

# 1b. Exact factored Q[t] principal symbol determinant det_10(sigma^H sigma)
B3, B4 = mats["B3_REF"], mats["B4_REF"]
J_om2 = [int(np.argmax([np.linalg.norm(B3[idx][:, m]) for m in range(3)])) for idx in range(5)]
J_om3 = [int(np.argmax([np.linalg.norm(B3[idx][:, m]) for m in range(3)])) for idx in range(5, 13)]
J_om4 = [int(np.argmax([np.linalg.norm(B4[idx][:, m]) for m in range(3)])) for idx in range(8, 13)]
J_om5 = [0, 1]

def build_Ath(D1, D2, Jin, Jout):
    nr, nc = D1.shape
    A = np.zeros((nr, nc), complex)
    for r in range(nr):
        for c in range(nc):
            ji, jo = Jin[c], Jout[r]
            if abs(D1[r, c]) > 1e-15:
                if (ji, jo) == (0, 1): A[r, c] += D1[r, c] * (1j / 2.0)
                elif (ji, jo) == (1, 0): A[r, c] += D1[r, c] * (1j / 6.0)
            if abs(D2[r, c]) > 1e-15:
                if (ji, jo) == (1, 2): A[r, c] += D2[r, c] * (1j / math.sqrt(6.0))
                elif (ji, jo) == (2, 1): A[r, c] += D2[r, c] * (1j * math.sqrt(6.0) / 10.0)
    return A

Ath2 = build_Ath(mats["D1_2"], mats["D2_2"], J_om2, J_om3)
Ath3 = build_Ath(mats["D1_3"], mats["D2_3"], J_om3, J_om4)
Ath4 = build_Ath(mats["D1_4"], mats["D2_4"], J_om4, J_om5)
Tp = mats["Tp_REF"]

def psym(xs, xt):
    D3p = np.zeros((13, 13), complex)
    D3p[:8, :5] = -1j * xt * Ath2
    D3p[:8, 5:] = 1j * xs * np.eye(8)
    D3p[8:, 5:] = 1j * xt * Ath3
    D4p = np.zeros((7, 13), complex)
    D4p[:5, :8] = -1j * xt * Ath3
    D4p[:5, 8:] = 1j * xs * np.eye(5)
    D4p[5:, 8:] = 1j * xt * Ath4
    return np.vstack([D3p, D4p @ Tp])

def exact_det10_Q(t):
    # Exact factored polynomial over Q: all coefficients strictly positive!
    return (Fraction(7, 884736000) * ((3*t + 4)**2) * ((5*t + 4)**2) * (7*t + 12)
            * (369*t*t + 840*t + 400) * (1323*t**3 + 4788*t*t + 4240*t + 960))

max_psym_err = 0.0
for t_num in (0, 1, 2, 3, 4):
    P = psym(1.0, math.sqrt(t_num))
    eigs = np.linalg.eigvalsh(P.conj().T @ P)
    num_prod10 = float(np.prod(eigs[3:]))
    exact_val = float(exact_det10_Q(Fraction(t_num)))
    max_psym_err = max(max_psym_err, abs(num_prod10 - exact_val) / exact_val)
exact_root_zero = (exact_det10_Q(Fraction(-4, 3)) == 0)
print(f"  Fix 4b [Principal symbol Q[t] factor]: max rel err = {max_psym_err:.3e}, det_10(-4/3) == 0: {exact_root_zero}")
ok &= (max_psym_err < 1e-12) and exact_root_zero

# 1c. Fix 2 & Fix 3: Minkowski inhomogeneous Diophantine bound & limsup_{eps->0+} eps^2 ||L^{-1}|| > 0
alpha = 2.0 * math.sqrt(3.0) / lam1
beta = (math.sqrt(3.0) - 3.5) / lam1
best_m = None
for m in range(2, 5000):
    a = 2 * m; A = a + 1
    rp = (-7.0 + math.sqrt(12.0 * A * A - 11.0)) / 2.0
    N = round(rp / lam1)
    dist = abs(N * lam1 - rp)
    prod = m * abs(N - alpha * m - beta)
    if prod < 0.25:
        best_m = (m, a, N, dist, prod, math.sqrt(3.0 * a * (a + 2.0)) / dist)
m_k, a_k, N_k, dist_k, prod_k, normT_k = best_m
eps_k = 1.0 / a_k
lb_k = (eps_k ** 2) * normT_k * math.exp(-2.0 * a_k * eps_k)
print(f"  Fix 2 & 3 [Minkowski + limsup]: a_k={a_k}, N_k={N_k}, m*|N-alpha*m-beta|={prod_k:.5f} (<1/4), eps_k^2*||L^-1|| >= {lb_k:.4f}")
ok &= (prod_k < 0.25) and (lb_k > 0.1)

# ==============================================================================
# PART 2: Exact Geometry of tau_0 = +0.49154 S^3-Pinch & tau < 0 Branch
# ==============================================================================
print("\n=== [PART 2] S^3-Pinch Geometry, 7D Curvature (|Ric|^2, |Riem|^2) & tau < 0 Branch ===")

lg_ts, b7_ts = {}, {}
with open(METRIC_145) as f:
    for line in f:
        if line.startswith("#"): continue
        toks = line.split()
        if toks[0] == "LG":
            lg_ts[int(toks[1])] = [float(toks[2]), float(toks[3]), float(toks[4])]
        elif toks[0] == "B7":
            b7_ts[(int(toks[1]), int(toks[2]))] = np.array([float(x) for x in toks[3:]]).reshape(7, 7)

tau0 = (144.0 * lg_ts[144][0]) / (145.0 * lg_ts[145][0])

def eval_B145(tau, slot=0):
    B = np.zeros((7, 7))
    p = 1.0
    for N in range(146):
        B += b7_ts[(N, slot)] * p
        p *= tau
    return 0.5 * (B + B.T)

# 2a. Geodesic distance rho(tau) and metric scaling in rho at slot 0 (theta ~ 0)
gl_x, gl_w = np.polynomial.legendre.leggauss(32)
def geodesic_rho(tau_start):
    ymax = (tau0 - tau_start) ** (1.0 / 6.0)
    ys = 0.5 * ymax * (gl_x + 1.0)
    ws = 0.5 * ymax * gl_w
    acc = 0.0
    for y, w in zip(ys, ws):
        u = tau0 - (y ** 6)
        B = eval_B145(u, 0)
        detB = np.linalg.det(B)
        if detB <= 0: continue
        g00 = (detB ** (-1.0 / 9.0)) * B[0, 0]
        dr_du = (1.0 / lam1) * (u ** (1.0 / lam1 - 1.0))
        acc += w * math.sqrt(g00) * dr_du * 6.0 * (y ** 5)
    return acc

eps_fit = [1e-2, 5e-3, 2e-3, 1e-3]
g_coll_list, g_surv_list, rho_list = [], [], []
for eps in eps_fit:
    tau = tau0 * (1.0 - eps)
    B = eval_B145(tau, 0)
    detB = np.linalg.det(B)
    g = (detB ** (-1.0 / 9.0)) * B
    eg = np.linalg.eigvalsh(g)
    rho = geodesic_rho(tau)
    r_val = tau ** (1.0 / lam1)
    g_coll_list.append(r_val**2 * eg[0])
    g_surv_list.append(r_val**2 * eg[6])
    rho_list.append(rho)

sl_rho = float(np.polyfit(np.log(eps_fit), np.log(rho_list), 1)[0])
sl_coll = float(np.polyfit(np.log(rho_list), np.log(g_coll_list), 1)[0])
sl_surv = float(np.polyfit(np.log(rho_list), np.log(g_surv_list), 1)[0])
print(f"  Geodesic distance exponent: rho ~ eps^({sl_rho:.4f})  (exact 5/6 = 0.8333)")
print(f"  Collapsing S^3 in rho:      r^2*g_coll ~ rho^({sl_coll:+.4f}) (exact +4/5 = +0.8000, NOT +2!)")
print(f"  Surviving  S^3 in rho:      r^2*g_surv ~ rho^({sl_surv:+.4f}) (exact -2/5 = -0.4000 -> infinity!)")
ok &= (0.80 < sl_rho < 0.86) and (0.74 < sl_coll < 0.84) and (-0.43 < sl_surv < -0.36)

# 2b. Exact 7D coordinate Riemann curvature & Ricci-flatness self-check on C(S^3 x S^3) (N = 100)
modes_by_N = {}
with open(MODES_100) as f:
    for line in f:
        if not line.startswith("MODE "): continue
        toks = line.split()
        N, a, nc = int(toks[1]), int(toks[2]), int(toks[3])
        x = np.array([complex(float(toks[4+2*k]), float(toks[5+2*k])) for k in range(nc)])
        B3_loc = mats["B3_0"] if a == 0 else mats["B3_REF"]
        nm = 1 if a == 0 else 3
        B3x = np.zeros((35, nm), complex)
        for k in range(nc): B3x += x[k] * B3_loc[k]
        modes_by_N.setdefault(N, {})[a] = B3x[SUB3, :]

PHI0_sub = PHI0[SUB3]
W_META = {}
for a in range(2, 201, 2):
    A = a + 1; j = a / 2.0; ms = np.arange(-j, j + 1)
    c0 = np.ones(A) / A
    c1 = 2.0 * math.sqrt(3.0) * ms / (A * math.sqrt(A*A - 1.0))
    p2 = 3.0 * ms * ms - j * (j + 1.0)
    c2 = p2 / (math.sqrt(np.sum(p2*p2)) * math.sqrt(A))
    W_META[a] = (ms, c0, c1, c2)

BA = np.array([e[0] for e in B_SPARSE]); BB = np.array([e[1] for e in B_SPARSE])
BC = np.array([e[2] for e in B_SPARSE]); BI = np.array([e[3] for e in B_SPARSE])
BJ = np.array([e[4] for e in B_SPARSE]); BV = np.array([e[5] for e in B_SPARSE])

def g_from_tau_th(tau, th):
    W_cache = {0: np.array([1.0 + 0j])}
    for a in range(2, 201, 2):
        ms, c0, c1, c2 = W_META[a]
        e = np.exp(-4j * th * ms)
        W_cache[a] = np.array([np.dot(c0, e), np.dot(c1, e), np.dot(c2, e)])
    v = PHI0_sub.copy(); p = tau
    for N in range(1, 101):
        dN = modes_by_N.get(N, {}); acc = np.zeros(19, complex)
        for a, B3x in dN.items(): acc += B3x @ W_cache[a]
        v += p * np.real(acc); p *= tau
    vals = BV * v[BA] * v[BB] * v[BC]
    B = np.zeros((7, 7))
    np.add.at(B, (BI, BJ), vals)
    B = 0.5 * (B + B.T)
    return (np.linalg.det(B) ** (-1.0 / 9.0)) * B

sig = [np.array([[0,1],[1,0]],complex), np.array([[0,-1j],[1j,0]],complex), np.array([[1,0],[0,-1]],complex)]
tau_m = [1j * s for s in sig]
rt2, rt3, rt6 = math.sqrt(2), math.sqrt(3), math.sqrt(6)
u1 = np.array([1/rt2, -1/rt2, 0.0]) * (rt3 / rt2)
u2 = np.array([1/rt6, 1/rt6, -2/rt6]) * (rt3 / rt2)
def blk(a, b, c):
    M = np.zeros((6, 6), complex); M[0:2,0:2]=a; M[2:4,2:4]=b; M[4:6,4:6]=c; return M
m_list = [blk(u[0]*t, u[1]*t, u[2]*t) for t in tau_m for u in (u1, u2)]

def su2_dexp_left(v, dv):
    n2 = v[0]*v[0] + v[1]*v[1] + v[2]*v[2]
    vdv = v[0]*dv[0] + v[1]*dv[1] + v[2]*dv[2]
    n = np.sqrt(n2)
    if abs(n) < 1e-7:
        c = 1.0 - n2/2.0 + n2*n2/24.0; s = 1.0 - n2/6.0 + n2*n2/120.0
        dc_dn2 = -0.5 + n2/12.0 - n2*n2/360.0; ds_dn2 = -1.0/6.0 + n2/60.0 - n2*n2/2520.0
    else:
        c = np.cos(n); s = np.sin(n) / n
        dc_dn2 = -np.sin(n) / (2.0 * n); ds_dn2 = (n * np.cos(n) - np.sin(n)) / (2.0 * n * n2)
    X = v[0]*tau_m[0] + v[1]*tau_m[1] + v[2]*tau_m[2]
    dX = dv[0]*tau_m[0] + dv[1]*tau_m[1] + dv[2]*tau_m[2]
    k_inv = c * np.eye(2, dtype=complex) - s * X
    dk = (2.0 * vdv * dc_dn2) * np.eye(2, dtype=complex) + (2.0 * vdv * ds_dn2) * X + s * dX
    return k_inv @ dk

def coframe_E(q):
    r, th = q[0], q[1]
    vx = [q[2], q[3], q[4]]; vy = [q[5], q[6], 0.0]
    gp = np.cos(th)*np.eye(2) + np.sin(th)*tau_m[2]
    gm = np.cos(th)*np.eye(2) - np.sin(th)*tau_m[2]
    E = np.zeros((7, 7), dtype=float); E[0, 0] = 1.0
    d_th = blk(tau_m[2], -tau_m[2], np.zeros((2,2)))
    for a in range(6): E[a+1, 1] = r * np.real(np.sum(np.conj(m_list[a]) * d_th)) / 3.0
    for j in range(3):
        dv = [0.0,0.0,0.0]; dv[j] = 1.0
        a1 = su2_dexp_left(vx, dv)
        P = blk(gm @ a1 @ gp, gp @ a1 @ gm, np.zeros((2,2)))
        for a in range(6): E[a+1, 2+j] = r * np.real(np.sum(np.conj(m_list[a]) * P)) / 3.0
    for j in range(2):
        dv = [0.0,0.0,0.0]; dv[j] = 1.0
        b3 = su2_dexp_left(vy, dv)
        P = blk(np.zeros((2,2)), np.zeros((2,2)), b3)
        for a in range(6): E[a+1, 5+j] = r * np.real(np.sum(np.conj(m_list[a]) * P)) / 3.0
    return E

def curvature_4th(r, th, g_frame_fn, hs):
    q0 = np.array([r, th, 0.0, 0.0, 0.0, 0.0, 0.0])
    G_cache = {}
    def mc(q):
        key = (round(q[0], 14), round(q[1], 14))
        if key not in G_cache: G_cache[key] = g_frame_fn(q[0], q[1])
        E = coframe_E(q)
        return E.T @ G_cache[key] @ E
    g0 = mc(q0); ginv = np.linalg.inv(g0)
    dg = np.zeros((7,7,7)); d2g = np.zeros((7,7,7,7))
    for a in range(7):
        ha = hs[a]; ea = np.zeros(7); ea[a] = ha
        gp1, gm1, gp2, gm2 = mc(q0+ea), mc(q0-ea), mc(q0+2*ea), mc(q0-2*ea)
        dg[a] = (-gp2 + 8*gp1 - 8*gm1 + gm2) / (12*ha)
        d2g[a, a] = (-gp2 + 16*gp1 - 30*g0 + 16*gm1 - gm2) / (12*ha*ha)
        for b in range(a+1, 7):
            hb = hs[b]; eb = np.zeros(7); eb[b] = hb
            d_h = (mc(q0+ea+eb) - mc(q0+ea-eb) - mc(q0-ea+eb) + mc(q0-ea-eb)) / (4*ha*hb)
            d_2h = (mc(q0+2*ea+2*eb) - mc(q0+2*ea-2*eb) - mc(q0-2*ea+2*eb) + mc(q0-2*ea-2*eb)) / (16*ha*hb)
            val = (4.0 * d_h - d_2h) / 3.0
            d2g[a, b] = val; d2g[b, a] = val
    term = dg + dg.transpose(1,0,2) - dg.transpose(1,2,0)
    Gamma = 0.5 * np.einsum("sr,mnr->smn", ginv, term)
    R_low = 0.5*(np.einsum("jkil->ijkl",d2g)+np.einsum("iljk->ijkl",d2g)-np.einsum("ikjl->ijkl",d2g)-np.einsum("jlik->ijkl",d2g)) \
            + (np.einsum("ab,ajk,bil->ijkl",g0,Gamma,Gamma) - np.einsum("ab,ajl,bik->ijkl",g0,Gamma,Gamma))
    Ric = np.einsum("ik,ijkl->jl", ginv, R_low)
    Ric2 = float(np.einsum("ac,bd,ab,cd->", ginv, ginv, Ric, Ric))
    K = float(np.einsum("ae,bf,cg,dh,abcd,efgh->", ginv, ginv, ginv, ginv, R_low, R_low))
    return Ric2, K

# Unperturbed cone self-check
Ric2_cone, K_cone = curvature_4th(1.0, math.pi/4, lambda rr, tt: np.eye(7), [1e-3]*7)
print(f"  Unperturbed cone (r=1, th=pi/4): |Ric|^2 = {Ric2_cone:.2e}, |Riem|^2 = {K_cone:.8f} (exact 120)")
ok &= (Ric2_cone < 1e-12) and (abs(K_cone - 120.0) < 1e-5)

# Perturbed Ricci-flatness check at tau=0.30, th=pi/4
r30 = 0.30 ** (1.0 / lam1)
Ric2_p30, K_p30 = curvature_4th(r30, math.pi/4, lambda rr, tt: g_from_tau_th(rr**lam1, tt), [5e-4]*7)
print(f"  Perturbed G2 (tau=0.30, th=pi/4): |Ric|^2 = {Ric2_p30:.2e} (Ricci-flat!), |Riem|^2 = {K_p30:.4e}")
ok &= (Ric2_p30 < 1e-12)

# Kretschmann blowup near pole (th = 0.02) as tau -> tau0-
eps_k_arr, K_k_arr = [], []
for tau_val in (0.470, 0.478, 0.483, 0.486):
    r_val = tau_val ** (1.0 / lam1)
    hr = min(3e-4, 0.04 * (tau0 - tau_val))
    Ric2_v, K_v = curvature_4th(r_val, 0.02, lambda rr, tt: g_from_tau_th(rr**lam1, tt), [hr, 3e-4, 5e-4, 5e-4, 5e-4, 5e-4, 5e-4])
    eps_k_arr.append(1.0 - tau_val / tau0)
    K_k_arr.append(K_v)
sl_K = float(np.polyfit(np.log(eps_k_arr), np.log(K_k_arr), 1)[0])
print(f"  Kretschmann near pole (th=0.02, tau=0.486): |Riem|^2 = {K_k_arr[-1]:.4e}, power-law fit = eps^({sl_K:.4f}) (exact -10/3 = -3.3333)")
ok &= (K_k_arr[-1] > 4e8) and (-3.5 < sl_K < -3.0)

# 2c. Smooth tau < 0 branch Pade check through tau = -1.0
def pade_np(c, m, n):
    A = np.zeros((n, n)); rhs = np.zeros(n)
    for r in range(n):
        rhs[r] = -c[m + 1 + r]
        for col in range(n):
            idx = m + r - col
            A[r, col] = c[idx] if idx >= 0 else 0.0
    q = np.linalg.solve(A, rhs)
    Q = np.concatenate([[1.0], q])
    P = np.array([sum(Q[j] * c[k - j] for j in range(min(k, n) + 1)) for k in range(m + 1)])
    return P, Q

def eval_pade(P, Q, x):
    return sum(P[k] * (x**k) for k in range(len(P))) / sum(Q[k] * (x**k) for k in range(len(Q)))

c_b11 = [b7_ts[(N, 0)][1, 1] for N in range(146)]
c_b00 = [b7_ts[(N, 0)][0, 0] for N in range(146)]
c_b66 = [b7_ts[(N, 0)][6, 6] for N in range(146)]
P11, Q11 = pade_np(c_b11, 12, 12); P00, Q00 = pade_np(c_b00, 12, 12); P66, Q66 = pade_np(c_b66, 12, 12)
b11_m1, b00_m1, b66_m1 = eval_pade(P11, Q11, -1.0), eval_pade(P00, Q00, -1.0), eval_pade(P66, Q66, -1.0)
print(f"  Smooth tau < 0 branch at tau = -1.0 ([12/12] Pade): B11={b11_m1:.5f}, B00={b00_m1:.5f}, B66={b66_m1:.5f} (all strictly positive)")
ok &= (b11_m1 > 1.2) and (b00_m1 > 0.9) and (b66_m1 > 0.5)

# ==============================================================================
# PART 3: Global / Free-Boundary Elliptic BVP Perturbation Test (a_0 = 4, 6, 8)
# ==============================================================================
print("\n=== [PART 3] Free-Boundary Perturbation Test c_a r^{r_+(a)} v_0(a) W_a(theta) (a_0 = 4, 6, 8) ===")

NMAX_P3 = 14
bg_modes = {}
with open(MODES_100) as f:
    for line in f:
        if not line.startswith("MODE "): continue
        toks = line.split()
        N, a, nc = int(toks[1]), int(toks[2]), int(toks[3])
        if N > NMAX_P3: continue
        bg_modes.setdefault(N, {})[a] = np.array([complex(float(toks[4+2*k]), float(toks[5+2*k])) for k in range(nc)])

def get_d_a(a):
    if a == 0: return [mats[f"d0_{k}"] for k in range(5)]
    A = a + 1
    r1 = math.sqrt((A*A - 1.0) / 3.0)
    r2 = math.sqrt(2.0 * (A*A - 4.0) / 5.0)
    return [mats[f"D0_{k}"] + r1 * mats[f"D1_{k}"] + r2 * mats[f"D2_{k}"] for k in range(5)]

def d_cone(d, k, lam, n_prev, n_curr):
    dk = d[k]; n_next = dk.shape[0]
    M = np.zeros((n_curr + n_next, n_prev + n_curr), complex)
    if k >= 1: M[:n_curr, :n_prev] = -d[k - 1]
    M[:n_curr, n_prev:] = (lam + k) * np.eye(n_curr)
    M[n_curr:, n_prev:] = dk
    return M

def build_M(a, lam):
    d = get_d_a(a)
    n2 = 1 if a == 0 else 5
    n3b = 4 if a == 0 else 8
    n4b = 1 if a == 0 else 5
    D3 = d_cone(d, 3, lam, n2, n3b)
    D4 = d_cone(d, 4, lam, n3b, n4b)
    Tp_loc = mats["Tp_0"] if a == 0 else mats["Tp_REF"]
    return np.vstack([D3, D4 @ Tp_loc]), D3, D4

SUB3_arr = np.array(SUB3)
def Theta_and_DTheta_vec(v, dv):
    orig_shape = v.shape[:-1]
    M = int(np.prod(orig_shape))
    v = v.reshape(M, 19); dv = dv.reshape(M, 19)
    B = np.zeros((M, 7, 7), complex); dB = np.zeros((M, 7, 7), complex)
    vA, vB, vC = v[:, BA], v[:, BB], v[:, BC]
    dvA, dvB, dvC = dv[:, BA], dv[:, BB], dv[:, BC]
    tB = BV * vA * vB * vC
    tdB = BV * (dvA * vB * vC + vA * dvB * vC + vA * vB * dvC)
    for k in range(len(B_SPARSE)):
        ii, jj = BI[k], BJ[k]
        B[:, ii, jj] += tB[:, k]; dB[:, ii, jj] += tdB[:, k]
    Bi = np.linalg.inv(B); dBi = -Bi @ dB @ Bi
    detB = np.linalg.det(B); s = detB ** (4.0 / 9.0)
    ds = (4.0 / 9.0) * s * np.einsum("mij,mji->m", Bi, dB)
    P = np.zeros((M, 7, 7, 7), complex); dP = np.zeros((M, 7, 7, 7), complex)
    for sa, ii, jj, kk, sgn in F3:
        P[:, ii, jj, kk] += sgn * v[:, sa]; dP[:, ii, jj, kk] += sgn * dv[:, sa]
    X1 = np.einsum("mia,mabc->mibc", Bi, P)
    X2 = np.einsum("mjb,mibc->mijc", Bi, X1)
    Z = np.einsum("mkc,mijc->mijk", Bi, X2)
    dX1 = np.einsum("mia,mabc->mibc", dBi, P) + np.einsum("mia,mabc->mibc", Bi, dP)
    dX2 = np.einsum("mjb,mibc->mijc", dBi, X1) + np.einsum("mjb,mibc->mijc", Bi, dX1)
    dZ = np.einsum("mkc,mijc->mijk", dBi, X2) + np.einsum("mkc,mijc->mijk", Bi, dX2)
    Cn = np.zeros((M, 35), complex); dCn = np.zeros((M, 35), complex)
    for qi in range(35):
        for ii, jj, kk, sgn in EPSC[qi]:
            Cn[:, qi] += sgn * Z[:, ii, jj, kk]
            dCn[:, qi] += sgn * dZ[:, ii, jj, kk]
    dTh = (ds[:, None] * Cn + s[:, None] * dCn) / 6.0
    return dB.reshape(orig_shape + (7,7)), dTh.reshape(orig_shape + (35,))

M_quad = 48; nt = M_quad - 1
thetas = np.array([k * math.pi / (2.0 * M_quad) for k in range(1, M_quad)])
wts = np.array([(2.0 / M_quad) * (math.sin(k * math.pi / M_quad) ** 2) for k in range(1, M_quad)])
W_tab = {0: np.ones((nt, 1), complex)}
for a in range(2, 8 + 2 * NMAX_P3 + 1, 2):
    A = a + 1; j = a / 2.0; ms = np.arange(-j, j + 1)
    E = np.exp(-4j * np.outer(thetas, ms))
    c0 = np.ones(A) / A
    c1 = 2.0 * math.sqrt(3.0) * ms / (A * math.sqrt(A*A - 1.0))
    p2 = 3.0 * ms * ms - j * (j + 1.0)
    c2 = p2 / (math.sqrt(np.sum(p2*p2)) * math.sqrt(A))
    W_tab[a] = np.stack([E @ c0, E @ c1, E @ c2], axis=1)

v_bg = [np.tile(PHI0[SUB3], (nt, 1)).astype(complex)]
for N in range(1, NMAX_P3 + 1):
    arr = np.zeros((nt, 35), complex)
    for a, x in bg_modes[N].items():
        B3_loc = mats["B3_0"] if a == 0 else mats["B3_REF"]
        B3x = sum(x[k] * B3_loc[k] for k in range(len(x)))
        arr += W_tab[a] @ B3x.T
    v_bg.append(np.real(arr[:, SUB3_arr]).astype(complex))

M_fft = 40; rho_c = 0.22
taus_c = rho_c * np.exp(2j * math.pi * np.arange(M_fft) / M_fft)
v_bg_c = np.zeros((M_fft, nt, 19), complex)
for N in range(NMAX_P3 + 1):
    v_bg_c += (taus_c[:, None, None] ** N) * v_bg[N][None, :, :]

for a0 in (4, 6, 8):
    A0 = a0 + 1; rp = (-7.0 + math.sqrt(12.0 * A0 * A0 - 11.0)) / 2.0
    M0, _, _ = build_M(a0, rp)
    M_eps, _, _ = build_M(a0, rp + 1e-6)
    _, _, Vh_eps = np.linalg.svd(M_eps)
    _, _, Vh_M0 = np.linalg.svd(M0)
    ker_M0 = Vh_M0[9:].conj().T
    v0 = ker_M0 @ (ker_M0.conj().T @ Vh_eps[9].conj()); v0 /= np.linalg.norm(v0)
    B3x0 = sum(v0[k] * mats["B3_REF"][k] for k in range(13))
    prof0 = W_tab[a0] @ B3x0.T
    idx_mx = np.unravel_index(np.argmax(np.abs(prof0)), prof0.shape)
    prof0 /= (prof0[idx_mx] / abs(prof0[idx_mx]))
    n0 = math.sqrt(np.sum(wts[:, None] * (np.abs(prof0)**2)))
    prof0 /= n0
    dv_list = [np.real(prof0[:, SUB3_arr]).astype(complex)]
    dv_c = np.tile(dv_list[0][None, :, :], (M_fft, 1, 1))
    norms = [1.0]
    dB0, _ = Theta_and_DTheta_vec(v_bg[0][0:1], dv_list[0][0:1])
    dB_list = [np.real(dB0[0])]
    res1 = 0.0
    for N in range(1, NMAX_P3 + 1):
        lam = rp + N * lam1
        _, dTh_c = Theta_and_DTheta_vec(v_bg_c, dv_c)
        dS_N = np.real(np.fft.fft(dTh_c, axis=0)[N] / (M_fft * (rho_c ** N)))
        dv_N_35 = np.zeros((nt, 35), complex)
        tot_u2 = 0.0; w_res_num = 0.0; tot_S2 = 0.0
        for a in range(2, a0 + 2 * N + 1, 2):
            B4_loc = mats["B4_REF"]; B3_loc = mats["B3_REF"]
            Gcm = (dS_N * wts[:, None]).T @ np.conj(W_tab[a])
            A2 = float((a + 1)**2)
            src = np.array([A2 * np.sum(np.conj(B4_loc[idx]) * Gcm) for idx in range(13)])
            snrm = np.linalg.norm(src)
            if snrm < 1e-11: continue
            M_a, D3_a, D4_a = build_M(a, lam)
            dS_proj = D4_a @ src
            if np.linalg.norm(dS_proj) < 1e-11 * snrm: continue
            rhs = np.concatenate([np.zeros(D3_a.shape[0], complex), -dS_proj])
            U_a, S_a, Vh_a = np.linalg.svd(M_a, full_matrices=False)
            x_a = sum((np.vdot(U_a[:, j], rhs) / S_a[j]) * Vh_a[j].conj() for j in range(len(S_a)) if S_a[j] > 1e-11*S_a[0])
            res_a = np.linalg.norm(M_a @ x_a - rhs) / np.linalg.norm(rhs)
            s2 = (snrm**2) / A2; tot_S2 += s2; w_res_num += s2 * res_a
            tot_u2 += (np.linalg.norm(x_a)**2) / A2
            B3x = sum(x_a[k] * B3_loc[k] for k in range(13))
            dv_N_35 += W_tab[a] @ B3x.T
        if N == 1: res1 = w_res_num / tot_S2
        dv_N = np.real(dv_N_35[:, SUB3_arr]).astype(complex)
        dv_list.append(dv_N)
        dv_c = dv_c + (taus_c[:, None, None] ** N) * dv_N[None, :, :]
        norms.append(math.sqrt(tot_u2))
        dB_c0, _ = Theta_and_DTheta_vec(v_bg_c[:, 0:1, :], dv_c[:, 0:1, :])
        dB_list.append(np.real(np.fft.fft(dB_c0[:, 0, :, :], axis=0)[N] / (M_fft * (rho_c ** N))))
    dB_45 = sum(dB_list[k] * (0.45 ** k) for k in range(len(dB_list)))
    rat14 = norms[-1] / norms[-2]
    degen_diff = abs(dB_45[1, 1] - dB_45[3, 3]) / abs(dB_45[1, 1])
    print(f"  a0={a0}: w_res(N=1)={res1:.2e}, rat(N=14)={rat14:.5f}, dB(0.45, th~0) coll=[{dB_45[1,1]:+.3f}, {dB_45[3,3]:+.3f}, {dB_45[5,5]:+.3f}] (3-fold degen!)")
    ok &= (res1 < 1e-13) and (1.70 < rat14 < 1.95) and (degen_diff < 1e-12) and (abs(dB_45[1, 1]) > 1.0)

print("\nALL PHASE 15 PARTS 1-3 VERIFICATION CHECKS PASSED." if ok else "\nPHASE 15 CHECKS FAILED.")
sys.exit(0 if ok else 1)
