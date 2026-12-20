#!/usr/bin/env python3
"""SAM-3 G2 cone, Phase 17 — Standalone verification of:
  Part 1 (Phase 16 Polish Fixes & Exact Algebraic Proofs):
    - Polish 1 (Part 2a docstring fix): 60-digit Mobius / Euler conformal map
      w = -tau / (tau_0 - tau) + Pade [35/35] vs [40/40] on sing_N145_metric.txt.
    - Polish 2 (Inhomogeneous Diophantine non-degeneracy [P]): 2-line algebraic proof that
      beta not in Q*alpha + Q (hence beta not in Z*alpha + Z) via Q-linear independence of
      {1, sqrt(3), sqrt(97), sqrt(291)}: beta has sqrt(97)-coefficient -7/48 != 0 whereas
      1 and alpha have sqrt(97)-coefficient 0.
    - Polish 3 (Part 3 sign flip): Direct printout of Re(<w_0(6), [0; D_4 S_N^(6)]>) across
      N = 5, 6, 7 showing the exact sign flip across N_* = r_+(6)/lam1 = 5.9746 alongside
      the N = 6, a = 6 quadratic-only (1.00x) vs full nonlinear (33.74x) cancellation check.
  Part 2 (Reconciled Square Gauge-Fixed Hitchin PDE on tau < 0 & True Global Fate [V]):
    - Replaces Phase 16's overdetermined BVP (which used an artificial right Neumann BC
      P_neu_R d_s r_a = 0 and drifted by 18%-1600% at tau_L = -0.30) with an exact square
      8*n_a x 8*n_a gauge-fixed implicit-midpoint Newton solver (4 e1 + 2 independent e3
      [rows 1, 2 of U3, strictly free of spurious positive roots] + 2 gauge rows G_a dr_a = 0).
    - Enforces exact left-boundary match ||r_PDE(-0.30) - r_series(-0.30)|| = 0.00e+00 (< 1e-4),
      Newton residual < 1e-11 (< 1e-8) at every step, and verifies per-mode errors and
      gauge-invariant Kretschmann scalar |Riem|^2 at tau = -0.40 against the exact N=100 series.
    - Reconciles PDE with 60-digit Mobius w-Pade on tau in [-0.30, -1.20]: both show
      B_66(pole) hitting a minimum near tau = -1.0 (~0.546-0.551) and turning sharply UPWARD
      at tau = -1.20 (~0.595-0.632), while high modes a = 6, 8, 10 grow rapidly in both.
    - Mode-truncation convergence across a_max = 6, 8, 10, 12 and step-size refinement
      (ds = 0.02 vs 0.01 at a_max = 10), plus path-independence (tau_start = -0.30 vs -0.40):
      reveals that the true c_a = 0 branch hits a SECOND FINITE-DISTANCE CURVATURE SINGULARITY
      near tau_* ~ -1.47 (r_* ~ 1.31, finite proper geodesic distance L ~ 1.33 at tau = -1.45),
      where the complementary pole triple B_11 = B_33 = B_55 -> 0 and |Riem|^2(theta = 0.05)
      explodes > 2e6 while remaining 7D Ricci-flat (|Ric|^2/|Riem|^2 = 2e-7 to 4e-3).
      It does NOT extend to an AC G2 end and does NOT close off into a smooth S^3-bolt.

Usage:   OPENBLAS_NUM_THREADS=1 python3 verify_phase17_reconciled_negative_tau_standalone.py
Requires: Python 3, numpy.
"""
import os
import sys
import math
import time
from decimal import Decimal, getcontext
from fractions import Fraction
from itertools import combinations
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
GEOM = os.path.join(HERE, "geom_80d.txt")
METRIC_145 = os.path.join(HERE, "sing_N145_metric.txt")
MODES_100 = os.path.join(HERE, "full_N100_modes.txt")

lam1 = (-7.0 + math.sqrt(97.0)) / 2.0
th0 = 5.342844648962233e-03
ok = True

# ==============================================================================
# Load geom_80d.txt, full_N100_modes.txt, and sing_N145_metric.txt
# ==============================================================================
lines = open(GEOM).read().split("\n")
i = 0
PHI0 = None; SUB3 = None; B_SPARSE = []; mats = {}
while i < len(lines):
    parts = lines[i].split(); i += 1
    if not parts: continue
    tag = parts[0]
    if tag == "PHI0":
        n = int(parts[1]); PHI0 = np.array([float(lines[i+k]) for k in range(n)]); i += n
    elif tag == "SUB3":
        SUB3 = [int(x) for x in lines[i].split()]; i += 1
    elif tag == "FULL3_SUB":
        i += int(parts[1])
    elif tag == "B_SPARSE":
        n = int(parts[1])
        for _ in range(n):
            toks = lines[i].split(); i += 1
            B_SPARSE.append((int(toks[0]), int(toks[1]), int(toks[2]), int(toks[3]), int(toks[4]), int(toks[5])/144.0))
    elif tag == "EPSC":
        i += int(parts[1])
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

PHI0_sub = PHI0[SUB3]
BA = np.array([e[0] for e in B_SPARSE]); BB = np.array([e[1] for e in B_SPARSE])
BC = np.array([e[2] for e in B_SPARSE]); BI = np.array([e[3] for e in B_SPARSE])
BJ = np.array([e[4] for e in B_SPARSE]); BV = np.array([e[5] for e in B_SPARSE])
B3_REF = np.array(mats["B3_REF"]); B4_REF = np.array(mats["B4_REF"])
B3_REF_sub = B3_REF[:, SUB3, :]

modes_by_N = {}
with open(MODES_100) as f:
    for line in f:
        if not line.startswith("MODE "): continue
        toks = line.split()
        N, a, nc = int(toks[1]), int(toks[2]), int(toks[3])
        modes_by_N.setdefault(N, {})[a] = np.array([complex(float(toks[4+2*k]), float(toks[5+2*k])) for k in range(nc)])

X_all = [np.concatenate([x.real, x.imag]) for N in range(1, 21) for a, x in modes_by_N[N].items() if a >= 2]
_, S_x, Vh_x = np.linalg.svd(np.array(X_all), full_matrices=False)
E_x = Vh_x[:8, :13].T + 1j * Vh_x[:8, 13:].T
proj_err = max(np.linalg.norm(x - E_x @ np.real(E_x.conj().T @ x)) / (np.linalg.norm(x) + 1e-30)
               for N in range(1, 21) for a, x in modes_by_N[N].items() if a >= 2)

def get_d_a(a):
    A = a + 1; r1 = math.sqrt((A*A - 1.0)/3.0); r2 = math.sqrt(2.0*(A*A - 4.0)/5.0)
    return [mats[f"D0_{k}"] + r1*mats[f"D1_{k}"] + r2*mats[f"D2_{k}"] for k in range(5)]

def build_M(a, lam):
    d = get_d_a(a)
    D3 = np.zeros((13, 13), complex); D3[:8,:5]=-d[2]; D3[:8,5:]=(lam+3)*np.eye(8); D3[8:,5:]=d[3]
    D4 = np.zeros((7, 13), complex); D4[:5,:8]=-d[3]; D4[:5,8:]=(lam+4)*np.eye(5); D4[5:,8:]=d[4]
    return np.vstack([D3, D4 @ mats["Tp_REF"]]), D3, D4

C3 = list(combinations(range(7), 3)); C4 = list(combinations(range(7), 4))
def perm_sign(p):
    return -1 if (sum(1 for a in range(len(p)) for b in range(a+1, len(p)) if p[a] > p[b]) % 2) else 1
COMP3 = np.array([tuple(x for x in range(7) if x not in I4) for I4 in C4])
COMP_SGN = np.array([perm_sign(I4 + tuple(COMP3[q])) for q, I4 in enumerate(C4)], float)
C3_SUB = np.array([C3[idx] for idx in SUB3])

def theta_full(phi_sub):
    M = phi_sub.shape[0]
    B = np.zeros((M, 7, 7))
    vals = BV[None, :] * phi_sub[:, BA] * phi_sub[:, BB] * phi_sub[:, BC]
    np.add.at(B, (slice(None), BI, BJ), vals)
    B = 0.5 * (B + np.swapaxes(B, 1, 2))
    detB = np.linalg.det(B)
    if np.any(detB <= 1e-18): return None, detB, B
    invB = np.linalg.inv(B)
    r0, r1, r2 = COMP3[:,0], COMP3[:,1], COMP3[:,2]
    c0, c1, c2 = C3_SUB[:,0], C3_SUB[:,1], C3_SUB[:,2]
    A00 = invB[:, r0][:, :, c0]; A01 = invB[:, r0][:, :, c1]; A02 = invB[:, r0][:, :, c2]
    A10 = invB[:, r1][:, :, c0]; A11 = invB[:, r1][:, :, c1]; A12 = invB[:, r1][:, :, c2]
    A20 = invB[:, r2][:, :, c0]; A21 = invB[:, r2][:, :, c1]; A22 = invB[:, r2][:, :, c2]
    det3 = (A00*(A11*A22 - A12*A21) - A01*(A10*A22 - A12*A20) + A02*(A10*A21 - A11*A20))
    th35 = (detB ** (4.0/9.0))[:, None] * COMP_SGN[None, :] * np.einsum("mqk,mk->mq", det3, phi_sub)
    return th35, detB, B

# ==============================================================================
# PART 1: Anchor's 3 Minor Polish Items (from Phase 16 Audit)
# ==============================================================================
print("=== [PART 1] Phase 16 Audit Polish Fixes ===")

# Polish 2: Exact Q-basis proof that beta not in Q*alpha + Q (hence beta not in Z*alpha + Z) [P]
# Basis B = {1, sqrt(3), sqrt(97), sqrt(291)} of Q(sqrt(3), sqrt(97)) over Q (deg 4 since 3, 97 are distinct primes)
# 1/lam1 = (7 + sqrt(97))/24
# alpha = 2*sqrt(3)/lam1 = (7/12)*sqrt(3) + (1/12)*sqrt(291)  -> coeffs [0, 7/12, 0, 1/12]
# beta  = (sqrt(3) - 7/2)/lam1 = (-49/48) + (7/24)*sqrt(3) + (-7/48)*sqrt(97) + (1/24)*sqrt(291)
alpha_Q = (Fraction(0), Fraction(7, 12), Fraction(0), Fraction(1, 12))
beta_Q  = (Fraction(-49, 48), Fraction(7, 24), Fraction(-7, 48), Fraction(1, 24))
basis_vals = (1.0, math.sqrt(3.0), math.sqrt(97.0), math.sqrt(291.0))
alpha_num = 2.0 * math.sqrt(3.0) / lam1
beta_num  = (math.sqrt(3.0) - 3.5) / lam1
err_aQ = abs(sum(float(c)*b for c, b in zip(alpha_Q, basis_vals)) - alpha_num)
err_bQ = abs(sum(float(c)*b for c, b in zip(beta_Q, basis_vals)) - beta_num)
non_degen_proved = (alpha_Q[2] == 0) and (beta_Q[2] == Fraction(-7, 48) != 0)
print(f"  Polish 2 [P] Q(sqrt(3),sqrt(97)) basis {{1, sqrt(3), sqrt(97), sqrt(291)}}:")
print(f"    alpha = {alpha_Q[1]}*sqrt(3) + {alpha_Q[3]}*sqrt(291)  (sqrt(97)-coeff = {alpha_Q[2]}, num err = {err_aQ:.2e})")
print(f"    beta  = {beta_Q[0]} + {beta_Q[1]}*sqrt(3) + ({beta_Q[2]})*sqrt(97) + {beta_Q[3]}*sqrt(291)  (sqrt(97)-coeff = {beta_Q[2]} != 0, num err = {err_bQ:.2e})")
print(f"    -> beta not in Q*alpha + Q (hence beta not in Z*alpha + Z): {non_degen_proved}")
ok &= non_degen_proved and (err_aQ < 1e-14) and (err_bQ < 1e-14)

# Polish 3: Direct printout of N = 5, 6, 7 sign flip of Re(<w_0(6), [0; D_4 S_N^(6)]>) + N=6, a=6 cancellation
rp6 = (-7.0 + math.sqrt(12.0*49.0 - 11.0)) / 2.0
Me6, _, _ = build_M(6, rp6 + 1e-6); Ue6, _, _ = np.linalg.svd(Me6); w0_6 = Ue6[:, 9]
print(f"  Polish 3 [N=5,6,7 sign flip across N_* = r_+(6)/lam1 = {rp6/lam1:.6f}]:")
s_re = {}
for N_sf in (5, 6, 7):
    MN, _, _ = build_M(6, N_sf * lam1)
    # M_6(N*lam1) x_N^(6) = [0; -D_4 S_N^(6)], so [0; D_4 S_N^(6)] = -M_6 x_N^(6)
    val = np.vdot(w0_6, -(MN @ modes_by_N[N_sf][6]))
    s_re[N_sf] = float(val.real)
    print(f"    N={N_sf} (N*lam1 - r_+(6) = {N_sf*lam1 - rp6:+.6f}): Re(<w_0(6), [0; D_4 S_{N_sf}^(6)]>) = {val.real:+.6e}, Im = {val.imag:+.6e}")
ok &= (s_re[5] < 0.0) and (s_re[6] > 0.0) and (s_re[7] > 0.0)

# Reproduce exact N=6, a=6 quadratic vs full nonlinear cancellation
x48, w48_raw = np.polynomial.legendre.leggauss(48)
th48 = 0.25 * math.pi * (x48 + 1.0)
w48 = 0.25 * math.pi * w48_raw * (4.0 / math.pi) * (np.sin(2.0 * th48) ** 2)
W48 = {}
for a in range(2, 14, 2):
    A = a + 1; j = a / 2.0; ms = np.arange(-j, j + 1)
    c0 = np.ones(A) / A; c1 = 2.0*math.sqrt(3.0)*ms/(A*math.sqrt(A*A-1.0))
    p2 = 3.0*ms*ms - j*(j+1.0); c2 = p2/(math.sqrt(np.sum(p2*p2))*math.sqrt(A))
    e = np.exp(-4j * th48[:, None] * ms[None, :])
    W48[a] = np.stack([e @ c0, e @ c1, e @ c2], axis=1)
F6 = np.einsum("kql,ml->kmq", B4_REF, W48[6])
Q6 = np.einsum("ij,jmq,m->imq", np.linalg.inv(np.einsum("imq,jmq,m->ij", F6.conj(), F6, w48)), F6.conj(), w48)

def d2_theta_mode6(u_dict, v_dict):
    u_ph = np.zeros((len(th48), 19)); v_ph = np.zeros((len(th48), 19))
    for a, x in u_dict.items():
        if a in W48: u_ph += np.real(W48[a] @ np.einsum("k,kpl->pl", x, B3_REF_sub).T)
    for a, x in v_dict.items():
        if a in W48: v_ph += np.real(W48[a] @ np.einsum("k,kpl->pl", x, B3_REF_sub).T)
    h = 1e-4
    tpp, _, _ = theta_full(PHI0_sub[None,:] + h*u_ph + h*v_ph)
    tpm, _, _ = theta_full(PHI0_sub[None,:] + h*u_ph - h*v_ph)
    tmp, _, _ = theta_full(PHI0_sub[None,:] - h*u_ph + h*v_ph)
    tmm, _, _ = theta_full(PHI0_sub[None,:] - h*u_ph - h*v_ph)
    d2 = (tpp - tpm - tmp + tmm) / (4.0 * h * h)
    return np.einsum("kmq,mq->k", Q6, d2)

M6, _, D4_6 = build_M(6, 6.0 * lam1)
q_projs = [np.vdot(w0_6, np.concatenate([np.zeros(13), D4_6 @ (0.5 * d2_theta_mode6(modes_by_N[j], modes_by_N[6-j]))])) for j in range(1, 6)]
w_quad_abs = sum(abs(z) for z in q_projs); w_quad_net = abs(sum(q_projs))
w_full = abs(np.vdot(w0_6, M6 @ modes_by_N[6][6]))
quad_cancel = w_quad_abs / w_quad_net; full_cancel = w_quad_abs / w_full
print(f"    N=6, a=6 cancellation: quad-only = {quad_cancel:.2f}x (no algebraic identity), full nonlinear = {full_cancel:.2f}x")
ok &= (abs(quad_cancel - 1.0) < 0.05) and (full_cancel > 25.0)

# Polish 1: 60-digit Mobius conformal w-Pade [35/35] vs [40/40] on B_66(pole) and B_11(pole)
getcontext().prec = 60
lg_ts, b7_dec = {}, {}
with open(METRIC_145) as f:
    for line in f:
        if line.startswith("#"): continue
        toks = line.split()
        if toks[0] == "LG": lg_ts[int(toks[1])] = float(toks[2])
        elif toks[0] == "B7" and int(toks[2]) == 0:
            b7_dec[int(toks[1])] = [Decimal(toks[3 + 8]), Decimal(toks[3 + 48])]  # B11, B66
tau0 = (144.0 * lg_ts[144]) / (145.0 * lg_ts[145])
t0_d = Decimal(str(tau0))

def mobius_coeffs(c_tau, Kmax=82):
    c_w = [Decimal(0)] * (Kmax + 1); c_w[0] = c_tau[0]
    for k in range(1, Kmax + 1):
        acc = Decimal(0); binom = Decimal(1); pw = -t0_d
        for n in range(1, k + 1):
            acc += c_tau[n] * pw * binom; pw *= -t0_d; binom = (binom * (k - n)) / n
        c_w[k] = acc
    return c_w

def dec_solve(A, b):
    n = len(b)
    M = [row[:] + [b[i]] for i, row in enumerate(A)]
    for col in range(n):
        piv = max(range(col, n), key=lambda r: abs(M[r][col]))
        M[col], M[piv] = M[piv], M[col]
        d = M[col][col]
        for r in range(col + 1, n):
            f = M[r][col] / d
            for k in range(col, n + 1): M[r][k] -= f * M[col][k]
    x = [Decimal(0)] * n
    for r in range(n - 1, -1, -1):
        x[r] = (M[r][n] - sum(M[r][k] * x[k] for k in range(r + 1, n))) / M[r][r]
    return x

def pade_dec(c, M, x_d):
    A = [[c[M + i - j] for j in range(1, M + 1)] for i in range(M)]
    rhs = [-c[M + 1 + i] for i in range(M)]
    q = [Decimal(1)] + dec_solve(A, rhs)
    p = [sum(c[k - j] * q[j] for j in range(k + 1)) for k in range(M + 1)]
    num = Decimal(0); den = Decimal(0); pw = Decimal(1)
    for k in range(M + 1):
        num += p[k] * pw; den += q[k] * pw; pw *= x_d
    return float(num / den)

cw_B11 = mobius_coeffs([b7_dec[N][0] for N in range(85)], 82)
cw_B66 = mobius_coeffs([b7_dec[N][1] for N in range(85)], 82)
print(f"\n=== [PART 2a] 60-digit Mobius w-Pade [35/35] vs [40/40] (tau_0 = {tau0:.10f}) ===")
wpade_B66 = {}
for t in (-0.40, -0.60, -0.80, -1.00, -1.20, -1.40):
    wd = Decimal(str(-t)) / (t0_d - Decimal(str(t)))
    p35 = pade_dec(cw_B66, 35, wd); p40 = pade_dec(cw_B66, 40, wd)
    b11_40 = pade_dec(cw_B11, 40, wd)
    wpade_B66[t] = p40
    print(f"  tau={t:+.2f} (w={float(wd):.4f}): B66 [35/35]={p35:.6f}, [40/40]={p40:.6f} (diff={abs(p35-p40):.2e}) | B11 [40/40]={b11_40:.6f}")
ok &= (wpade_B66[-1.20] > wpade_B66[-1.00]) and (abs(wpade_B66[-1.00] - 0.546302) < 1e-4)

# ==============================================================================
# PART 2b: Square Gauge-Fixed Implicit-Midpoint Newton Hitchin PDE Solver
# ==============================================================================
print(f"\n=== [PART 2b] Square Gauge-Fixed Implicit-Midpoint Newton Hitchin PDE (E_x proj err = {proj_err:.2e}) ===")
ok &= (proj_err < 1e-13)

# 7D Ricci/Riem curvature evaluator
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
    return (c * np.eye(2, dtype=complex) - s * X) @ ((2.0 * vdv * dc_dn2) * np.eye(2, dtype=complex) + (2.0 * vdv * ds_dn2) * X + s * dX)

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

def curvature_2nd(r, th, g_fn, hr, hth):
    q0 = np.array([r, th, 0.0, 0.0, 0.0, 0.0, 0.0])
    hs = [hr, hth, 1e-4, 1e-4, 1e-4, 1e-4, 1e-4]
    def mc(q):
        E = coframe_E(q)
        return E.T @ g_fn(q[0], q[1]) @ E
    G0 = mc(q0); Ginv = np.linalg.inv(G0)
    dG = np.zeros((7, 7, 7))
    for k in range(7):
        qp = q0.copy(); qp[k] += hs[k]; qm = q0.copy(); qm[k] -= hs[k]
        dG[k] = (mc(qp) - mc(qm)) / (2.0 * hs[k])
    ddG = np.zeros((7, 7, 7, 7))
    for k in range(7):
        qp = q0.copy(); qp[k] += hs[k]; qm = q0.copy(); qm[k] -= hs[k]
        ddG[k, k] = (mc(qp) - 2.0 * G0 + mc(qm)) / (hs[k] ** 2)
        for l in range(k + 1, 7):
            qpp = q0.copy(); qpp[k] += hs[k]; qpp[l] += hs[l]
            qpm = q0.copy(); qpm[k] += hs[k]; qpm[l] -= hs[l]
            qmp = q0.copy(); qmp[k] -= hs[k]; qmp[l] += hs[l]
            qmm = q0.copy(); qmm[k] -= hs[k]; qmm[l] -= hs[l]
            val = (mc(qpp) - mc(qpm) - mc(qmp) + mc(qmm)) / (4.0 * hs[k] * hs[l])
            ddG[k, l] = val; ddG[l, k] = val
    Gam = 0.5 * np.einsum("im,jml->ijl", Ginv, dG + dG.transpose(2,1,0) - dG.transpose(1,0,2))
    R_dn = (0.5 * (ddG.transpose(2,0,1,3) + ddG.transpose(0,2,3,1) - ddG.transpose(0,2,1,3) - ddG.transpose(2,0,3,1))
            + np.einsum("pq,pbc,qad->abcd", G0, Gam, Gam) - np.einsum("pq,pbd,qac->abcd", G0, Gam, Gam))
    Ric = np.einsum("ac,abcd->bd", Ginv, R_dn)
    K_riem = float(np.einsum("ae,bf,cg,dh,abcd,efgh->", Ginv, Ginv, Ginv, Ginv, R_dn, R_dn))
    K_ric = float(np.einsum("ac,bd,ab,cd->", Ginv, Ginv, Ric, Ric))
    return K_riem, K_ric

def series_r_for(a_list, tau):
    r_vec = np.zeros(8 * len(a_list))
    for ia, a in enumerate(a_list):
        x = np.zeros(13, complex); p = tau
        for N in range(1, 101):
            if a in modes_by_N[N]: x += p * modes_by_N[N][a]
            p *= tau
        r_vec[8*ia:8*(ia+1)] = np.real(E_x.conj().T @ x)
    return r_vec

def solve_square_pde(a_max, ds_step=0.02, tau_start=-0.30, tau_end=-1.90):
    t0 = time.time()
    a_list = list(range(2, a_max + 1, 2))
    n_a = len(a_list); n_v = 8 * n_a
    n_q = 2 * a_max + 12
    xgl, wgl = np.polynomial.legendre.leggauss(n_q)
    th_q = 0.25 * math.pi * (xgl + 1.0)
    w_q = 0.25 * math.pi * wgl * (4.0 / math.pi) * (np.sin(2.0 * th_q) ** 2)
    P_basis = np.zeros((n_v, n_q, 19))
    Q_proj = np.zeros((n_a, 13, n_q, 35), complex)
    for ia, a in enumerate(a_list):
        A = a + 1; j = a / 2.0; ms = np.arange(-j, j + 1)
        c0 = np.ones(A) / A; c1 = 2.0*math.sqrt(3.0)*ms/(A*math.sqrt(A*A-1.0))
        p2 = 3.0*ms*ms - j*(j+1.0); c2 = p2/(math.sqrt(np.sum(p2*p2))*math.sqrt(A))
        e = np.exp(-4j * th_q[:, None] * ms[None, :])
        Wa = np.stack([e @ c0, e @ c1, e @ c2], axis=1)
        for k in range(8):
            c = np.einsum("m,mpl->pl", E_x[:, k], B3_REF_sub)
            P_basis[8*ia + k] = np.real(Wa @ c.T)
        F_a = np.einsum("kql,ml->kmq", B4_REF, Wa)
        G_a = np.einsum("imq,jmq,m->ij", F_a.conj(), F_a, w_q)
        Q_proj[ia] = np.einsum("ij,jmq,m->imq", np.linalg.inv(G_a), F_a.conj(), w_q)
    d_ops = [get_d_a(a) for a in a_list]
    U1_list, U3_2_list, G_list = [], [], []
    A1_base = np.vstack([E_x[5:].real, E_x[5:].imag])
    for ia, a in enumerate(a_list):
        d = d_ops[ia]; Ty = mats["Tp_REF"] @ E_x
        B1 = np.vstack([(3*E_x[5:] - d[2] @ E_x[:5]).real, (3*E_x[5:] - d[2] @ E_x[:5]).imag])
        U1, _, _ = np.linalg.svd(np.hstack([A1_base, B1]), full_matrices=False)
        U1_list.append(U1[:, :4])
        A3 = np.vstack([Ty[8:].real, Ty[8:].imag])
        B3 = np.vstack([(4*Ty[8:] - d[3] @ Ty[:8]).real, (4*Ty[8:] - d[3] @ Ty[:8]).imag])
        U3, _, _ = np.linalg.svd(np.hstack([A3, B3]), full_matrices=False)
        U3_2_list.append(U3[:, [1, 2]])
        Ma0, _, _ = build_M(a, 0.0)
        Mg = np.vstack([(Ma0 @ E_x).real, (Ma0 @ E_x).imag])
        _, Sg, Vhg = np.linalg.svd(Mg, full_matrices=False)
        G_list.append(Vhg[Sg < 1e-10 * Sg[0]])

    def eval_y_batch(R_batch):
        Bsz = R_batch.shape[0]
        phi = PHI0_sub[None, None, :] + np.einsum("bi,imk->bmk", R_batch, P_basis)
        th, detB, Bmat = theta_full(phi.reshape(-1, 19))
        if th is None: return None, 0.0
        th = th.reshape(Bsz, n_q, 35)
        Y = np.einsum("akmq,bmq->bak", Q_proj, th)
        minE = float(np.min(np.linalg.eigvalsh(Bmat[:n_q])))
        return Y, minE

    def eval_F_batch(R_next_batch, r_prev, y_prev, ds):
        Y_next, minE = eval_y_batch(R_next_batch)
        if Y_next is None: return None, None, 0.0
        Bsz = R_next_batch.shape[0]
        F = np.zeros((Bsz, n_v))
        for ia, a in enumerate(a_list):
            sl = slice(8*ia, 8*(ia+1)); d = d_ops[ia]
            rm = 0.5 * (r_prev[None, sl] + R_next_batch[:, sl])
            dr = (R_next_batch[:, sl] - r_prev[None, sl]) / ds
            xm = rm @ E_x.T; dxm = dr @ E_x.T
            e1 = dxm[:, 5:] + 3*xm[:, 5:] - xm[:, :5] @ d[2].T
            F[:, 8*ia:8*ia+4] = np.hstack([e1.real, e1.imag]) @ U1_list[ia]
            ym = 0.5 * (y_prev[None, ia] + Y_next[:, ia])
            dy = (Y_next[:, ia] - y_prev[None, ia]) / ds
            e3 = dy[:, 8:] + 4*ym[:, 8:] - ym[:, :8] @ d[3].T
            F[:, 8*ia+4:8*ia+6] = np.hstack([e3.real, e3.imag]) @ U3_2_list[ia]
            F[:, 8*ia+6:8*ia+8] = (R_next_batch[:, sl] - r_prev[None, sl]) @ G_list[ia].T
        return F, Y_next[0], minE

    def step_midpoint(r_prev, y_prev, ds):
        r_cur = r_prev.copy()
        eps = 1e-7; eye_eps = eps * np.eye(n_v)
        for _ in range(12):
            R_all = np.vstack([r_cur[None, :], r_cur[None, :] + eye_eps])
            F_all, y_cur, minE = eval_F_batch(R_all, r_prev, y_prev, ds)
            if F_all is None: return None, None, 0.0, 1e9
            f0 = F_all[0]; nrm = float(np.linalg.norm(f0, np.inf))
            if nrm < 1e-12: return r_cur, y_cur, minE, nrm
            J = ((F_all[1:] - f0[None, :]) / eps).T
            step = np.linalg.solve(J, -f0)
            alpha = 1.0
            while alpha > 1e-4:
                F1, _, _ = eval_F_batch((r_cur + alpha*step)[None, :], r_prev, y_prev, ds)
                if F1 is not None and float(np.linalg.norm(F1[0], np.inf)) < nrm:
                    r_cur = r_cur + alpha * step; break
                alpha *= 0.5
            else:
                break
        F0, y_cur, minE = eval_F_batch(r_cur[None, :], r_prev, y_prev, ds)
        return r_cur, y_cur, minE, (1e9 if F0 is None else float(np.linalg.norm(F0[0], np.inf)))

    s_start = math.log(abs(tau_start) ** (1.0 / lam1))
    s_end = math.log(abs(tau_end) ** (1.0 / lam1))
    n_steps = int(math.ceil((s_end - s_start) / ds_step))
    h = (s_end - s_start) / n_steps
    r_init = series_r_for(a_list, tau_start)
    s_arr = [s_start]; R_arr = [r_init]; nres_max = 0.0
    y_cur = eval_y_batch(r_init[None, :])[0][0]
    r_cur = r_init
    for _ in range(n_steps):
        r_nxt, y_nxt, minE, nres = step_midpoint(r_cur, y_cur, h)
        if r_nxt is None or nres > 1e-8: break
        r_cur, y_cur = r_nxt, y_nxt
        nres_max = max(nres_max, nres)
        s_arr.append(s_arr[-1] + h); R_arr.append(r_cur.copy())
    return a_list, np.array(s_arr), np.array(R_arr), nres_max, time.time() - t0

def interp_r(s_arr, R_arr, tau):
    s = math.log(abs(tau) ** (1.0 / lam1))
    idx = max(0, min(len(s_arr) - 4, int(np.searchsorted(s_arr, s)) - 2))
    xs = s_arr[idx:idx+4]; ys = R_arr[idx:idx+4]
    w = np.ones(4)
    for ii in range(4):
        for jj in range(4):
            if ii != jj: w[ii] *= (s - xs[jj]) / (xs[ii] - xs[jj])
    return w @ ys

def eval_B_at(a_list, s_arr, R_arr, tau, th):
    r_vec = interp_r(s_arr, R_arr, tau)
    v = PHI0_sub.copy()
    for ia, a in enumerate(a_list):
        A = a + 1; j = a / 2.0; ms = np.arange(-j, j + 1)
        c0 = np.ones(A) / A; c1 = 2.0*math.sqrt(3.0)*ms/(A*math.sqrt(A*A-1.0))
        p2 = 3.0*ms*ms - j*(j+1.0); c2 = p2/(math.sqrt(np.sum(p2*p2))*math.sqrt(A))
        e = np.exp(-4j * th * ms)
        Wa = np.array([np.dot(c0, e), np.dot(c1, e), np.dot(c2, e)])
        x = E_x @ r_vec[8*ia:8*(ia+1)]
        v += np.real(np.einsum("k,kpl->pl", x, B3_REF_sub) @ Wa)
    B = np.zeros((7, 7))
    np.add.at(B, (BI, BJ), BV * v[BA] * v[BB] * v[BC])
    return 0.5 * (B + B.T)

# Run convergence sweep: a_max = 6, 8, 10, 12 (ds=0.02) + grid refinement (a_max=10, ds=0.01) + start=-0.40 check
sols = {}
for label, am, ds, ts in [
    ("a6_ds02",  6,  0.02, -0.30),
    ("a8_ds02",  8,  0.02, -0.30),
    ("a10_ds02", 10, 0.02, -0.30),
    ("a10_ds01", 10, 0.01, -0.30),
    ("a12_ds02", 12, 0.02, -0.30),
    ("a10_st40", 10, 0.02, -0.40),
]:
    a_l, s_a, R_a, nrm, dt = solve_square_pde(am, ds_step=ds, tau_start=ts, tau_end=-1.90)
    t_last = -math.exp(lam1 * s_a[-1])
    sols[label] = (a_l, s_a, R_a, nrm, t_last)
    # Hard assertion: left-boundary error < 1e-4 (exact 0.0) and Newton residual < 1e-8
    lb_err = float(np.linalg.norm(R_a[0] - series_r_for(a_l, ts))) / float(np.linalg.norm(series_r_for(a_l, ts)))
    ok &= (lb_err < 1e-12) and (nrm < 1e-8)
    print(f"  [{label:8s}] a_max={am:2d}, ds={ds:.2f}, start={ts:+.2f}: n_s={len(s_a):3d}, lb_err={lb_err:.2e}, max_Newton={nrm:.2e}, reached tau={t_last:.4f} ({dt:.1f}s)")

# Per-mode match at tau = -0.30 and tau = -0.40 on a10_ds02, plus gauge-invariant |Riem|^2 at tau = -0.40
a_l10, s_a10, R_a10, _, _ = sols["a10_ds02"]
print("\n  Per-mode comparison vs exact N=100 series (a_max=10, ds=0.02):")
for t_chk in (-0.30, -0.40):
    r_p = interp_r(s_a10, R_a10, t_chk); r_s = series_r_for(a_l10, t_chk)
    tot = float(np.linalg.norm(r_p - r_s) / np.linalg.norm(r_s))
    per = [f"a={a}:{np.linalg.norm(r_p[8*k:8*(k+1)]-r_s[8*k:8*(k+1)])/np.linalg.norm(r_s[8*k:8*(k+1)]):.2e}" for k, a in enumerate(a_l10)]
    print(f"    tau={t_chk:+.2f}: total rel err = {tot:.3e} | " + ", ".join(per))
    if t_chk == -0.30: ok &= (tot < 1e-12)
    else: ok &= (tot < 1e-2)

def g_series(r_val, th_val):
    tau = -(r_val ** lam1)
    v = PHI0_sub.copy()
    for a in range(2, 22, 2):
        x = np.zeros(13, complex); p = tau
        for N in range(1, 101):
            if a in modes_by_N[N]: x += p * modes_by_N[N][a]
            p *= tau
        if np.linalg.norm(x) == 0: continue
        A = a + 1; j = a / 2.0; ms = np.arange(-j, j + 1)
        c0 = np.ones(A) / A; c1 = 2.0*math.sqrt(3.0)*ms/(A*math.sqrt(A*A-1.0))
        p2 = 3.0*ms*ms - j*(j+1.0); c2 = p2/(math.sqrt(np.sum(p2*p2))*math.sqrt(A))
        e = np.exp(-4j * th_val * ms)
        Wa = np.array([np.dot(c0, e), np.dot(c1, e), np.dot(c2, e)])
        v += np.real(np.einsum("k,kpl->pl", x, B3_REF_sub) @ Wa)
    B = np.zeros((7, 7))
    np.add.at(B, (BI, BJ), BV * v[BA] * v[BB] * v[BC])
    B = 0.5 * (B + B.T)
    return (np.linalg.det(B) ** (-1.0 / 9.0)) * B

def make_g_fn(a_l, s_a, R_a):
    def g_fn(r_val, th_val):
        B = eval_B_at(a_l, s_a, R_a, -(r_val ** lam1), th_val)
        return (np.linalg.det(B) ** (-1.0 / 9.0)) * B
    return g_fn

rv4 = 0.40 ** (1.0 / lam1)
Ks, Rics = curvature_2nd(rv4, 0.25, g_series, 1e-4*rv4, 1e-4)
Kp, Ricp = curvature_2nd(rv4, 0.25, make_g_fn(a_l10, s_a10, R_a10), 1e-4*rv4, 1e-4)
rel_K4 = abs(Kp - Ks) / Ks
print(f"    Gauge-invariant |Riem|^2 at tau=-0.40, th=0.25: series={Ks:.4f} (Ric/Riem={Rics/Ks:.2e}), PDE={Kp:.4f} (Ric/Riem={Ricp/Kp:.2e}), rel_diff={rel_K4:.3e}")
ok &= (rel_K4 < 1e-3) and (Ricp / Kp < 1e-9)

# Convergence table across a_max = 6, 8, 10, 12, ds refinement, and start=-0.40
print("\n  Convergence table for B_66(pole) and B_11(pole) vs 60d w-Pade [40/40]:")
for t in (-0.80, -1.00, -1.20, -1.40, -1.45):
    row = [f"tau={t:+.2f}:"]
    if t in wpade_B66: row.append(f"wPade={wpade_B66[t]:.5f}")
    for lbl in ("a6_ds02", "a8_ds02", "a10_ds02", "a10_ds01", "a12_ds02", "a10_st40"):
        a_l, s_a, R_a, _, t_last = sols[lbl]
        if abs(t) <= abs(t_last) - 0.01:
            Bm = eval_B_at(a_l, s_a, R_a, t, th0)
            row.append(f"{lbl}=({Bm[6,6]:.5f},{Bm[1,1]:.5f})")
    print("    " + " | ".join(row))

# Check upward turn at tau = -1.20 vs -1.00 and ds convergence at a_max=10
B10_100 = eval_B_at(*sols["a10_ds02"][:3], -1.00, th0)[6,6]
B10_120 = eval_B_at(*sols["a10_ds02"][:3], -1.20, th0)[6,6]
B10f_120 = eval_B_at(*sols["a10_ds01"][:3], -1.20, th0)[6,6]
B12_120 = eval_B_at(*sols["a12_ds02"][:3], -1.20, th0)[6,6]
ok &= (B10_120 > B10_100) and (abs(B10_120 - B10f_120) / B10f_120 < 0.02) and (abs(B12_120 - B10_120) / B12_120 < 0.02)

# 7D Ricci-flatness and Kretschmann blowup along a_max = 12 (ds = 0.02)
a_l12, s_a12, R_a12, _, t_last12 = sols["a12_ds02"]
g12 = make_g_fn(a_l12, s_a12, R_a12)
print(f"\n  7D Ricci-flatness & Kretschmann blowup along a_max = 12 (ds = 0.02, reached tau = {t_last12:.4f}):")
K_prev = None
for t in (-0.60, -0.80, -1.00, -1.20, -1.35, -1.40, -1.45):
    if abs(t) > abs(t_last12) - 0.01: continue
    rv = abs(t) ** (1.0 / lam1)
    B0 = eval_B_at(a_l12, s_a12, R_a12, t, th0)
    Kp, Ricp = curvature_2nd(rv, 0.05, g12, 1e-4*rv, 1e-4)
    print(f"    tau={t:+.2f} (r={rv:.3f}): B66={B0[6,6]:.5f}, B11={B0[1,1]:.5f} | |Riem|^2(0.05)={Kp:11.1f}, |Ric|^2/|Riem|^2={Ricp/Kp:.2e}")
    if t == -0.80: ok &= (Ricp / Kp < 1e-5)
    if t == -1.00: ok &= (Ricp / Kp < 1e-4)
    if t == -1.45:
        ok &= (Kp > 1e6) and (Ricp / Kp < 1e-2) and (B0[1,1] < 0.60)
        eigs12 = np.linalg.eigvalsh(B0)
        print(f"    Full 7 eigenvalues of B(pole) at tau=-1.45 (a_max=12): {np.round(eigs12, 5)}")

# Proper geodesic distance along pole from r=0 to tau = -1.45 (a_max=12)
r_g1 = np.linspace(1e-4, 0.30**(1.0/lam1), 40)
L1 = float(np.trapezoid([math.sqrt(g_series(rv, th0)[0,0]) for rv in r_g1], r_g1))
r_g2 = np.linspace(0.30**(1.0/lam1), 1.45**(1.0/lam1), 80)
L2 = float(np.trapezoid([math.sqrt(g12(rv, th0)[0,0]) for rv in r_g2], r_g2))
print(f"    Proper geodesic distance along pole from r=0 to tau=-1.45 (r={1.45**(1.0/lam1):.4f}): L = {L1+L2:.4f} (FINITE)")
ok &= (1.0 < L1 + L2 < 2.0)

print(f"\nALL PHASE 17 STANDALONE CHECKS PASSED: {ok}")
sys.exit(0 if ok else 1)
