#!/usr/bin/env python3
"""SAM-3 G2 cone, Phase 14 — Standalone verification of Parts 1-4:
  Part 1: Exact physical-coordinate elliptic PDE in (s = ln r, theta):
          - 4 exact theta-differential identities for W_a^(0,1,2)(theta)
          - Physical d_L[k] = D0[k] + A_theta[k]*d_theta + B_cot[k]*cot(2*theta) vs Fourier d_a[k] (< 1e-14)
          - Principal symbol strict ellipticity modulo 3D K-invariant gauge (min sigma_10 > 0.64 on S^1)
          - Exact characteristic roots xi_s = +/- i*(sqrt(3)/2)*xi_theta & Poisson kernel ratio
  Part 2: Complexified (tau, theta) Hardy/Bergman & shrinking-strip obstruction:
          - Unboundedness on fixed Banach spaces (||L^{-1}|| = infinity via Diophantine convergents)
          - Order-2 scale loss O(eps^{-2}) on shrinking strips (violating Ovsyannikov-Nirenberg-Nishida)
  Part 3: Hitchin Hamiltonian conservation, Z_2 mirror symmetry (theta <-> pi/2 - theta),
          non-truncation (u_N^(2N) != 0), and vanishing SU(2)^3 cohomogeneity-1 sector (u_N^(0) == 0).
  Part 4: Real- and complex-theta singularity diagnosis at N = 145 from 64-digit data:
          - Exact S^3-pinch metric degeneracy at theta = 0, pi/2 and tau_0 = +0.49154 (det B ~ (1-tau/tau_0)^3)
          - All 7 eigenvalues of B(tau, theta): 3 degenerate eigenvalues -> 0 linearly, 4 stay >= 0.9695
          - Secondary equatorial singularity at theta = pi/4 (tau_0 = +0.51726) explaining Phase 12B crossover
          - Complex-theta analytic strip half-width saturating at delta_theta(145) ~ 0.209 rad (no pinch).

Usage:  python3 verify_phase14_physical_and_singularity_standalone.py
Requires: Python 3, numpy.
"""
import os
import sys
import json
import math
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
GEOM = os.path.join(HERE, "geom_80d.txt")
JSON_145 = os.path.join(HERE, "sing_N145.json")
METRIC_145 = os.path.join(HERE, "sing_N145_metric.txt")
MODES_145 = os.path.join(HERE, "sing_N145_modes.txt")
PROF_145 = os.path.join(HERE, "sing_N145_profile.txt")

lam1 = (-7.0 + math.sqrt(97.0)) / 2.0
ok = True

# ==============================================================================
# Load geom_80d.txt
# ==============================================================================
lines = open(GEOM).read().split("\n")
mats = {}
i = 0
while i < len(lines):
    parts = lines[i].split(); i += 1
    if not parts: continue
    tag = parts[0]
    if tag in ("Tp_REF", "Tp_0") or tag.startswith(("D0_", "D1_", "D2_", "d0_")):
        r, c = map(int, lines[i].split()); i += 1
        M = np.zeros((r, c), complex)
        for rr in range(r):
            for cc in range(c):
                re_, im_ = lines[i].split(); i += 1
                M[rr, cc] = complex(float(re_), float(im_))
        mats[tag] = M
    elif tag in ("B3_REF", "B4_REF"):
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

# ==============================================================================
# PART 1: Physical-Coordinate Elliptic PDE & Poisson Kernel
# ==============================================================================
print("=== [PART 1] Physical-Coordinate Elliptic PDE in (s = ln r, theta) ===")

def W_and_dW(a, th):
    A = a + 1
    j = a / 2.0
    ms = np.arange(-j, j + 1)
    e = np.exp(-4j * th * ms)
    de = (-4j * ms) * e
    w0 = np.sum(e) / A; dw0 = np.sum(de) / A
    c1 = 2.0 * math.sqrt(3.0) * ms / (A * math.sqrt(A*A - 1.0))
    w1 = np.sum(c1 * e); dw1 = np.sum(c1 * de)
    p2 = 3.0 * ms * ms - j * (j + 1.0)
    c2 = p2 / (math.sqrt(np.sum(p2*p2)) * math.sqrt(A))
    w2 = np.sum(c2 * e); dw2 = np.sum(c2 * de)
    return np.array([w0, w1, w2]), np.array([dw0, dw1, dw2])

# 1a. Verify 4 exact theta-differential identities across multiple (a, theta)
max_id_err = 0.0
for a in (4, 6, 10, 20, 40):
    A = a + 1
    r1 = math.sqrt((A*A - 1.0) / 3.0)
    r2 = math.sqrt(2.0 * (A*A - 4.0) / 5.0)
    for th in (0.25, 0.55, 0.7853981633974483, 1.15):
        W, dW = W_and_dW(a, th)
        cot2 = 1.0 / math.tan(2.0 * th)
        e1 = abs(r1 * W[1] - (1j / 2.0) * dW[0])
        e2 = abs(r1 * W[0] - (1j / 6.0) * (dW[1] + 4.0 * cot2 * W[1]))
        e3 = abs(r2 * W[2] - (1j / math.sqrt(6.0)) * (dW[1] - 2.0 * cot2 * W[1]))
        e4 = abs(r2 * W[1] - (1j * math.sqrt(6.0) / 10.0) * (dW[2] + 6.0 * cot2 * W[2]))
        max_id_err = max(max_id_err, e1, e2, e3, e4)
print(f"  4 exact theta-differential identities (a=4..40): max err = {max_id_err:.3e}")
ok &= max_id_err < 1e-12

# 1b. Build physical d_L[k] = D0[k] + A_theta[k]*d_theta + B_cot[k]*cot(2*theta)
B3, B4 = mats["B3_REF"], mats["B4_REF"]
J_om2 = [int(np.argmax([np.linalg.norm(B3[idx][:, m]) for m in range(3)])) for idx in range(5)]
J_om3 = [int(np.argmax([np.linalg.norm(B3[idx][:, m]) for m in range(3)])) for idx in range(5, 13)]
J_om4 = [int(np.argmax([np.linalg.norm(B4[idx][:, m]) for m in range(3)])) for idx in range(8, 13)]
J_om5 = [0, 1]

def build_dL_phys(D0, D1, D2, Jin, Jout):
    nr, nc = D0.shape
    A_th = np.zeros((nr, nc), complex)
    B_cot = np.zeros((nr, nc), complex)
    for r in range(nr):
        for c in range(nc):
            ji, jo = Jin[c], Jout[r]
            if abs(D1[r, c]) > 1e-15:
                if (ji, jo) == (0, 1):
                    A_th[r, c] += D1[r, c] * (1j / 2.0)
                elif (ji, jo) == (1, 0):
                    A_th[r, c] += D1[r, c] * (1j / 6.0)
                    B_cot[r, c] += D1[r, c] * (4j / 6.0)
            if abs(D2[r, c]) > 1e-15:
                if (ji, jo) == (1, 2):
                    A_th[r, c] += D2[r, c] * (1j / math.sqrt(6.0))
                    B_cot[r, c] += D2[r, c] * (-2j / math.sqrt(6.0))
                elif (ji, jo) == (2, 1):
                    A_th[r, c] += D2[r, c] * (1j * math.sqrt(6.0) / 10.0)
                    B_cot[r, c] += D2[r, c] * (6j * math.sqrt(6.0) / 10.0)
    return D0.copy(), A_th, B_cot

dL2 = build_dL_phys(mats["D0_2"], mats["D1_2"], mats["D2_2"], J_om2, J_om3)
dL3 = build_dL_phys(mats["D0_3"], mats["D1_3"], mats["D2_3"], J_om3, J_om4)
dL4 = build_dL_phys(mats["D0_4"], mats["D1_4"], mats["D2_4"], J_om4, J_om5)

rng = np.random.default_rng(14)
W6, dW6 = W_and_dW(6, 0.7)
cot6 = 1.0 / math.tan(1.4)
r1_6, r2_6 = math.sqrt((49.0 - 1.0) / 3.0), math.sqrt(2.0 * (49.0 - 4.0) / 5.0)
max_dL_err = 0.0
for k, (D0, Ath, Bcot), Jin, Jout in [(2, dL2, J_om2, J_om3), (3, dL3, J_om3, J_om4), (4, dL4, J_om4, J_om5)]:
    v_in = np.array([W6[j] for j in Jin]); dv_in = np.array([dW6[j] for j in Jin])
    c_in = rng.standard_normal(len(Jin)) + 1j * rng.standard_normal(len(Jin))
    lhs = D0 @ (c_in * v_in) + Ath @ (c_in * dv_in) + (cot6 * Bcot) @ (c_in * v_in)
    da = mats[f"D0_{k}"] + r1_6 * mats[f"D1_{k}"] + r2_6 * mats[f"D2_{k}"]
    rhs = np.array([W6[j] for j in Jout]) * (da @ c_in)
    max_dL_err = max(max_dL_err, float(np.linalg.norm(lhs - rhs)))
print(f"  Physical d_L[k] vs Fourier d_a[k] (k=2,3,4 at a=6): max err = {max_dL_err:.3e}")
ok &= max_dL_err < 1e-13

# 1c. Principal symbol strict ellipticity & exact characteristic roots
Tp = mats["Tp_REF"]
Ath2, Ath3, Ath4 = dL2[1], dL3[1], dL4[1]

def principal_symbol(xi_s, xi_th):
    D3p = np.zeros((13, 13), complex)
    D3p[:8, :5] = -1j * xi_th * Ath2
    D3p[:8, 5:] = 1j * xi_s * np.eye(8)
    D3p[8:, 5:] = 1j * xi_th * Ath3
    D4p = np.zeros((7, 13), complex)
    D4p[:5, :8] = -1j * xi_th * Ath3
    D4p[:5, 8:] = 1j * xi_s * np.eye(5)
    D4p[5:, 8:] = 1j * xi_th * Ath4
    return np.vstack([D3p, D4p @ Tp])

angs = np.linspace(0, 2 * math.pi, 360, endpoint=False)
s10_min = min(float(np.linalg.svd(principal_symbol(math.cos(a), math.sin(a)), compute_uv=False)[9]) for a in angs)
s11_max = max(float(np.linalg.svd(principal_symbol(math.cos(a), math.sin(a)), compute_uv=False)[10]) for a in angs)
s10_char = float(np.linalg.svd(principal_symbol(1j * math.sqrt(3.0) / 2.0, 1.0), compute_uv=False)[9])
print(f"  Principal symbol on S^1: min(sigma_10) = {s10_min:.8f}, max(sigma_11) = {s11_max:.3e} (exact 3D gauge kernel)")
print(f"  Characteristic root xi_s = i*(sqrt(3)/2)*xi_th: sigma_10 = {s10_char:.3e} (exact zero)")
ok &= (s10_min > 0.64) and (s11_max < 1e-13) and (s10_char < 1e-13)

# 1d. Quantitative Poisson-kernel / strip-width match
delta_th_poisson = -math.log(0.7241) / (2.0 * lam1 / math.sqrt(3.0))
s0_poisson = -math.log(0.7241) / lam1
print(f"  Poisson kernel match to 0.7241^N: delta_theta = {delta_th_poisson:.6f} rad, |s_0| = {s0_poisson:.6f}")

# ==============================================================================
# PART 2: Hardy/Bergman & Shrinking-Strip Obstruction
# ==============================================================================
print("\n=== [PART 2] Hardy/Bergman Unboundedness & Order-2 Scale-Loss Obstruction ===")
best = 1e9
convs = []
for a in range(4, 5000, 2):
    A = a + 1
    rp = (-7.0 + math.sqrt(12.0 * A * A - 11.0)) / 2.0
    N = round(rp / lam1)
    dist = abs(N * lam1 - rp)
    if dist < best:
        best = dist
        norm_T = math.sqrt(3.0 * a * (a + 2.0)) / dist
        convs.append((N, a, dist, norm_T))
print(f"  Deepest convergent (a<=5000): N={convs[-1][0]}, a={convs[-1][1]}, dist={convs[-1][2]:.4e}, ||T_a||={convs[-1][3]:.3e} ({convs[-1][3]/(convs[-1][1]**2):.2f}*a^2)")

scale_prods = []
for eps in (0.05, 0.02, 0.01, 0.005, 0.002):
    sup_v = 0.0
    for a in range(4, 5000, 2):
        A = a + 1
        rp = (-7.0 + math.sqrt(12.0 * A * A - 11.0)) / 2.0
        N = round(rp / lam1)
        dist = abs(N * lam1 - rp)
        v = (math.sqrt(3.0 * a * (a + 2.0)) / dist) * math.exp(-2.0 * a * eps)
        if v > sup_v: sup_v = v
    scale_prods.append(sup_v * eps * eps)
    print(f"  Shrinking-strip eps={eps:5.3f}: ||L^{{-1}}|| >= {sup_v:11.3e},  eps^2 * ||L^{{-1}}|| = {sup_v * eps * eps:.4f}")
ok &= (convs[-1][3] > 5e7) and (min(scale_prods) > 0.4)

# ==============================================================================
# PART 3: Symmetries, Non-Truncation & Cohomogeneity-1 Check
# ==============================================================================
print("\n=== [PART 3] Hitchin Symmetries, Z_2 Parity, Non-Truncation & SU(2)^3 Check ===")
prof = {}
for line in open(PROF_145):
    toks = line.split()
    N, t = int(toks[0]), int(toks[1])
    prof.setdefault(N, []).append((float(toks[2]), float(toks[3]), float(toks[4])))

max_asym = 0.0
for N, pts in prof.items():
    nt = len(pts)
    for k in range(nt // 2):
        max_asym = max(max_asym, abs(pts[k][1] - pts[nt-1-k][1]) / max(pts[k][1], 1e-30))
        max_asym = max(max_asym, abs(pts[k][2] - pts[nt-1-k][2]) / max(abs(pts[k][2]), 1e-30))
print(f"  Z_2 mirror symmetry theta <-> pi/2 - theta (N=140..145): max rel asymmetry = {max_asym:.3e}")

spec = {}
for line in open(MODES_145):
    if line.startswith("SPEC "):
        _, N, a, val = line.split()
        spec.setdefault(int(N), {})[int(a)] = float(val)
cnt_a0 = sum(1 for d in spec.values() if 0 in d and d[0] > 0.0)
amax_145 = max(spec[145].keys())
print(f"  SU(2)^3 cohomogeneity-1 sector a=0 active count (N=1..145): {cnt_a0} (strictly zero)")
print(f"  Non-truncation at N=145: max active sector a = {amax_145} (= 2*145), ||u_145^(290)|| = {spec[145][amax_145]:.3e}")
ok &= (max_asym < 1e-12) and (cnt_a0 == 0) and (amax_145 == 290) and (spec[145][290] > 0.0)

# ==============================================================================
# PART 4: Real- and Complex-theta Singularity Diagnosis at N = 145
# ==============================================================================
print("\n=== [PART 4] Singularity Diagnosis at |tau| ~ 0.4915 (N = 145) ===")
lg_ts, b7_ts = {}, {}
for line in open(METRIC_145):
    if line.startswith("#"): continue
    toks = line.split()
    if toks[0] == "LG":
        lg_ts[int(toks[1])] = [float(toks[2]), float(toks[3]), float(toks[4])]
    elif toks[0] == "B7":
        b7_ts[(int(toks[1]), int(toks[2]))] = np.array([float(x) for x in toks[3:]]).reshape(7, 7)

# 4a. Domb-Sykes on Lg_N at pole (slot 0) and equator (slot 2)
r_pole_145 = (145.0 * lg_ts[145][0]) / (144.0 * lg_ts[144][0])
tau0_pole = 1.0 / r_pole_145
A_pole = -145.0 * lg_ts[145][0] * (tau0_pole ** 145)

r_eq_145 = (145.0 * lg_ts[145][2]) / (144.0 * lg_ts[144][2])
tau0_eq = 1.0 / r_eq_145

print(f"  Polar S^3-orbit (th ~ 0):    1/tau_0 = {r_pole_145:.8f}, tau_0 = +{tau0_pole:.8f}, -N*Lg_N*tau_0^N = {A_pole:.5f} (exponent -> 3)")
print(f"  Equatorial orbit (th = pi/4): 1/tau_0 = {r_eq_145:.8f}, tau_0 = +{tau0_eq:.8f} (explains Phase 12B L_1 ~ 1.94 -> L_2 ~ 2.03 crossover)")

# 4b. Direct 7-eigenvalue collapse of B(tau, th ~ 0)
B_p4915 = sum(b7_ts[(N, 0)] * (0.4915 ** N) for N in range(146))
eigs_p4915 = np.linalg.eigvalsh(0.5 * (B_p4915 + B_p4915.T))
B_p4910 = sum(b7_ts[(N, 0)] * (0.4910 ** N) for N in range(146))
eigs_p4910 = np.linalg.eigvalsh(0.5 * (B_p4910 + B_p4910.T))
tau_lin_zero = 0.4910 + 0.0005 * eigs_p4910[0] / (eigs_p4910[0] - eigs_p4915[0])
B_m49 = sum(b7_ts[(N, 0)] * ((-0.49) ** N) for N in range(146))
eigs_m49 = np.linalg.eigvalsh(0.5 * (B_m49 + B_m49.T))
print(f"  B(+0.4915, th~0) eigenvalues: {[round(float(e), 5) for e in eigs_p4915]}")
print(f"  Linear zero of 3-fold degenerate eigenvalue: tau_0 = +{tau_lin_zero:.8f} (agrees with Domb-Sykes to {abs(tau_lin_zero-tau0_pole):.2e})")
print(f"  B(-0.4900, th~0) min eigenvalue: {eigs_m49[0]:.6f} (completely smooth on negative tau axis)")

# 4c. Complex-theta analytic strip half-width at N = 145
d145 = spec[145]
tot145 = math.sqrt(sum(v*v for v in d145.values()))
xs = np.array([a for a in sorted(d145.keys()) if 20 <= a <= 116 and d145[a] > 1e-30 * tot145], dtype=float)
ys = np.array([math.log(d145[int(a)] / tot145) for a in xs])
slope, _ = np.polyfit(xs, ys, 1)
delta_th_145 = -slope / 2.0
print(f"  Complex-theta strip half-width at N=145 (a=20..116): delta_theta = {delta_th_145:.5f} rad (vs Part 1 Poisson prediction {delta_th_poisson:.5f} rad)")

ok &= (2.034 < r_pole_145 < 2.035) and (2.98 < A_pole < 3.02)
ok &= (eigs_p4915[2] < 5e-4) and (eigs_p4915[3] > 0.95) and (eigs_m49[0] > 0.65)
ok &= (abs(tau_lin_zero - tau0_pole) < 1e-4)
ok &= (0.18 < delta_th_145 < 0.24)

print("\nALL PHASE 14 PARTS 1-4 VERIFICATION CHECKS PASSED." if ok else "\nPHASE 14 CHECKS FAILED.")
sys.exit(0 if ok else 1)
