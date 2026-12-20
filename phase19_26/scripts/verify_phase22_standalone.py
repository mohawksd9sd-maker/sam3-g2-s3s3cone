#!/usr/bin/env python3
"""SAM-3 G2 cone, Phase 22 -- standalone verification of Open Problem C results.

Recomputes every computed number and verifies every proof constant quoted in
REPORT_PHASE22_OPEN_PROBLEM_C.md:
  Part 1  Lemma B: Local c_a = 3a^2 algebraic Diophantine bound
          |Delta_lc(N,a)| >= 4/(1983 N^3) and Nonlinear Siegel-Bryuno
          Separation Lemma N_1 - N_2 >= 0.23 * delta^(-1/6) [P]/[V].
  Part 2  Theorem 1: Exact Fuchsian Beltrami Straightening at fixed kappa = 1
          -- analytic KAM constant verification, 60-digit Linear Beltrami
          convergence vs N! positive majorant, and 5-step quadratic KAM
          straightening convergence to 1.23e-29 [P]/[V].
  Part 3  Theorem 2: Analytic Invertibility of the Linearized Quasilinear
          Operator L(u) at fixed kappa = 1 for BOTH local S^1 (c_a = 3a^2)
          and true S^3 zonal Laplacian (c_a = 3a(a+2)) -- exact isothermal
          coordinate elimination of 6*u*d_theta^2, exact S^3 -> S^1 identity
          sin(theta)*Delta_{S^3} h = (d_theta^2 + 1)(sin(theta)*h), linear
          Bryuno chain constant, and numerical verification of L(u)^{-1}
          geometric convergence & tame scaling vs N! original majorant [P]/[V].
  Part 4  Full 35-component G2 system: verification that a = 0 solution mode
          vanishes identically across N = 1..100 (full_N100_modes.txt and
          exact 64-digit g2_qd_kappa N = 2..6 check) and Fuchsian leading
          symbol at t = 0 is unperturbed [V]/[P].

Usage:  OPENBLAS_NUM_THREADS=1 python3 verify_phase22_standalone.py
"""
import os, math, subprocess
from decimal import Decimal, getcontext
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))

def find_file(name):
    for d in (HERE, os.path.join(HERE, "..", "convergence-phase20"), os.path.join(HERE, "..", "convergence-phase21")):
        p = os.path.join(d, name)
        if os.path.exists(p):
            return p
    return None

ok = True
def check(cond, msg):
    global ok
    if not cond:
        ok = False
        print("CHECK FAILED:", msg)

getcontext().prec = 80
D = Decimal
lam1_d = (D(-7) + D(97).sqrt()) / D(2)
s3_d = D(3).sqrt()
alpha_d = lam1_d / s3_d
lam1 = float(lam1_d)
s3 = float(s3_d)
alpha = float(alpha_d)

# ============================================================ PART 1
print("=" * 78)
print("PART 1  Lemma B: Local c_a = 3a^2 Diophantine Bound & Separation Lemma [P]/[V]")
print("=" * 78)

# Verify I_lc(N, 2k) = U_lc^2 - 97*V_lc^2 != 0 and 16 | I_lc for all 1<=N<=300, 1<=k<=300
zeros_lc = 0
bad_div16 = 0
gcd_lc = 0
for N in range(1, 301):
    for k in range(1, 301):
        a = 2 * k
        U = 146 * N * N - 98 * N + 48 - 12 * a * a
        V = 14 * N * (N - 1)
        I = U * U - 97 * V * V
        if I == 0:
            zeros_lc += 1
        if I % 16 != 0:
            bad_div16 += 1
        gcd_lc = math.gcd(gcd_lc, abs(I))

print(f"I_lc(N, 2k) over 1<=N,k<=300: zeros={zeros_lc}, bad_div16={bad_div16}, gcd={gcd_lc}")
check(zeros_lc == 0 and bad_div16 == 0 and gcd_lc == 384, "Lemma B divisibility & nonvanishing")

c_PQ = D(4) * lam1_d + D(8)
c_UV = c_PQ + D(28) * D(97).sqrt()
c_den = c_PQ * c_UV
c_lc = D(4) / D(1983)
print(f"Lemma B denominator constants: c_PQ = {float(c_PQ):.6f} < 13.70, c_UV = {float(c_UV):.6f} < 289.47")
print(f"  product = {float(c_den):.4f} < 3966 => |Delta_lc(N, a)| >= 4/(1983 N^3) = {float(c_lc):.8f}/N^3")
check(c_den < D(3966), "Lemma B denominator < 3966")

# Scan 1 <= N <= 5000 for worst-case N^3 |Delta_lc(N, a)|
min_N3d = D(10**30)
worst_lc = None
for N in range(1, 5001):
    a_approx = int(round(float(D(N) * alpha_d) / 2.0)) * 2
    for a in (max(2, a_approx - 2), max(2, a_approx), max(2, a_approx + 2)):
        rp = (D(-7) + (D(1) + D(12) * D(a) * D(a)).sqrt()) / D(2)
        dl = abs(D(N) * lam1_d - rp)
        val = (D(N) ** 3) * dl
        if val < min_N3d:
            min_N3d = val
            worst_lc = (N, a, float(dl), float(val))
print(f"Scan 1<=N<=5000: min N^3*|Delta_lc| = {worst_lc[3]:.6f} at (N={worst_lc[0]}, a={worst_lc[1]}) >> {float(c_lc):.6f}")
check(min_N3d > c_lc, "Scan agrees with Lemma B")

# Local Nonlinear Siegel-Bryuno Separation Lemma constants
c_a2 = (lam1_d / s3_d) * ((D(4) / D(1983)) ** (D(1) / D(3)))
c_m = (lam1_d + D("0.52")) / s3_d
c_err = c_m / (D(8) * s3_d * c_a2 * c_a2)
c_lin = D(96) / D(2243)
b1 = ((c_lin / D(4)) ** (D(1) / D(3))) * (D(4) ** (D(1) / D(6)))
b2 = (c_lin / (D(2) * c_err)) ** (D(1) / D(4))
c_sep_lc = min(b1, b2)
print(f"Local Separation Lemma: branch1 = {float(b1):.6f}, branch2 = {float(b2):.6f} => N_1 - N_2 >= 0.23 * delta^(-1/6) [P]")
check(c_sep_lc > D("0.23"), "Local separation constant > 0.23")

# ============================================================ PART 2
print("\n" + "=" * 78)
print("PART 2  Theorem 1: Fuchsian Beltrami Straightening at Fixed kappa = 1 [P]/[V]")
print("=" * 78)

# Verify exact Theorem 1 KAM constants
c1_d = D(96) / (D(2243) * s3_d)
K_kam = D(32) / c1_d
print(f"Homological lower bound: |N*alpha - a| >= c1/N^3 with c1 = 96/(2243*sqrt(3)) = {float(c1_d):.8f}")
print(f"Quadratic KAM constant: 32/c1 = 2243*sqrt(3)/3 = {float(K_kam):.4f} < 1295")
check(c1_d > D("0.02471") and K_kam < D(1295), "Theorem 1 KAM constants")

# Check elementary sum bounds: sum_{N>=1} N^3 e^{-d N} = (2*cosh(d)+4)/(2*sinh(d/2))^4 <= 8/d^4
# and sum_{a in 2Z} e^{-d|a|} = coth(d) <= 2/d for all 0 < d <= 1
max_r1 = 0.0
max_r2 = 0.0
for d in [1e-4, 1e-3, 1e-2, 0.05, 0.1, 0.25, 0.5, 1.0]:
    ed = math.exp(-d)
    s1 = ed * (1.0 + 4.0 * ed + ed * ed) / ((1.0 - ed) ** 4)
    s2 = (1.0 + math.exp(-2.0 * d)) / (1.0 - math.exp(-2.0 * d))
    max_r1 = max(max_r1, s1 * (d ** 4) / 8.0)
    max_r2 = max(max_r2, s2 * d / 2.0)
print(f"Elementary sum bounds over d in (0, 1]: max(s1*d^4/8) = {max_r1:.8f} <= 1, max(s2*d/2) = {max_r2:.8f} <= 1")
check(max_r1 <= 1.0 and max_r2 <= 1.0, "Theorem 1 elementary sum bounds")

# 60-digit Linear Beltrami check: d_zbar h = t*cos(2theta)*(1 + d_z h)
getcontext().prec = 60
lam1_60 = (D(-7) + D(97).sqrt()) / D(2)
alpha_60 = lam1_60 / D(3).sqrt()
HALF, QTR = D("0.5"), D("0.25")

h = {2: HALF / (HALF * (alpha_60 - D(2))), -2: HALF / (HALF * (alpha_60 + D(2)))}
beltrami_roots = {}
for N in range(2, 101):
    hN = {}
    Na, Nm1a = D(N) * alpha_60, D(N - 1) * alpha_60
    for a in range(-2 * N, 2 * N + 1, 2):
        rhs = D(0)
        if (a - 2) in h: rhs += QTR * (Nm1a + D(a - 2)) * h[a - 2]
        if (a + 2) in h: rhs += QTR * (Nm1a + D(a + 2)) * h[a + 2]
        if rhs != 0:
            hN[a] = rhs / (HALF * (Na - D(a)))
    h = hN
    if N in (10, 20, 40, 60, 80, 100):
        mx = max(abs(v) for v in h.values())
        beltrami_roots[N] = math.exp(float(mx.ln()) / N)

# Capped positive majorant of Linear Beltrami (|denom| >= 1)
w = {2: abs(HALF / (HALF * (alpha_60 - D(2)))), -2: abs(HALF / (HALF * (alpha_60 + D(2))))}
beltrami_wcap = {}
for N in range(2, 61):
    wN = {}
    Na, Nm1a = D(N) * alpha_60, D(N - 1) * alpha_60
    for a in range(-2 * N, 2 * N + 1, 2):
        rhs = D(0)
        if (a - 2) in w: rhs += QTR * abs(Nm1a + D(a - 2)) * w[a - 2]
        if (a + 2) in w: rhs += QTR * abs(Nm1a + D(a + 2)) * w[a + 2]
        if rhs != 0:
            wN[a] = rhs / max(abs(HALF * (Na - D(a))), D(1))
    w = wN
    if N in (10, 20, 40, 60):
        mx = max(w.values())
        beltrami_wcap[N] = math.exp(float(mx.ln()) / N)

print("\n60-digit Linear Beltrami |h_N|^(1/N) (convergent) vs W_cap^(1/N) (N! divergent):")
for N in (10, 20, 40, 60, 80, 100):
    wc_str = f"{beltrami_wcap[N]:10.5f} (W/N={beltrami_wcap[N]/N:.5f})" if N in beltrami_wcap else "       ---"
    print(f"  N={N:3d}: |h_N|^(1/N) = {beltrami_roots[N]:.6f}   W_cap^(1/N) = {wc_str}")
check(beltrami_roots[100] < 2.5 and beltrami_wcap[60] / 60.0 > 0.21, "Linear Beltrami convergence vs N! majorant")

# Direct 5-step quadratic KAM straightening of X = alpha*t*d_t + i*sqrt(1 + 2*t*cos(2theta))*d_theta
NMAX_KAM = 32
M_TH = 128
freqs = np.fft.fftfreq(M_TH, d=1.0 / M_TH)
theta = np.linspace(0, 2 * np.pi, M_TH, endpoint=False)
c2 = np.cos(2.0 * theta)

def solve_homological(f_hat):
    phi_hat = np.zeros_like(f_hat, dtype=np.complex128)
    for N in range(1, NMAX_KAM + 1):
        phi_hat[N] = (-1j * f_hat[N]) / (N * alpha - freqs)
    return phi_hat

def eval_series_compose(g_grid, inv_shift_grid):
    min_N = next((N for N in range(1, NMAX_KAM + 1) if np.max(np.abs(inv_shift_grid[N])) > 1e-15), NMAX_KAM + 1)
    if min_N > NMAX_KAM:
        return g_grid.copy()
    max_m = NMAX_KAM // min_N
    out = g_grid.copy()
    d_pow = np.zeros((NMAX_KAM + 1, M_TH), dtype=np.complex128)
    d_pow[0] = 1.0
    g_deriv = g_grid.copy()
    fact = 1.0
    for m in range(1, max_m + 1):
        fact *= m
        new_dp = np.zeros((NMAX_KAM + 1, M_TH), dtype=np.complex128)
        for N in range(m * min_N, NMAX_KAM + 1):
            acc = np.zeros(M_TH, dtype=np.complex128)
            for k in range(min_N, N - (m - 1) * min_N + 1):
                acc += inv_shift_grid[k] * d_pow[N - k]
            new_dp[N] = acc
        d_pow = new_dp
        g_deriv = np.fft.ifft(np.fft.fft(g_deriv, axis=1) * (1j * freqs[None, :]), axis=1)
        for N in range(m * min_N, NMAX_KAM + 1):
            acc = np.zeros(M_TH, dtype=np.complex128)
            for k in range(m * min_N, N + 1):
                acc += d_pow[k] * g_deriv[N - k]
            out[N] += acc / fact
    return out

def invert_theta_map(phi_grid):
    inv_s = -phi_grid.copy()
    for _ in range(NMAX_KAM + 2):
        new_s = -eval_series_compose(phi_grid, inv_s)
        if np.max(np.abs(new_s - inv_s)) < 1e-13:
            return new_s
        inv_s = new_s
    return inv_s

# f_0(t, theta) = sqrt(1 + 2*t*cos(2theta)) - 1
f_grid = np.zeros((NMAX_KAM + 1, M_TH), dtype=np.complex128)
coeff = 1.0
for N in range(1, NMAX_KAM + 1):
    coeff *= (0.5 - (N - 1)) / N * 2.0
    f_grid[N] = coeff * (c2 ** N)

print("\n5-step Quadratic KAM Straightening of X = alpha*t*d_t + i*sqrt(1+2t*cos(2theta))*d_theta:")
kam_norms = []
for step in range(6):
    norms = [np.max(np.abs(f_grid[N])) for N in range(NMAX_KAM + 1)]
    first_nz = next((N for N in range(NMAX_KAM + 1) if norms[N] > 1e-12), None)
    wnorm = sum(norms[N] * (0.1 ** N) for N in range(NMAX_KAM + 1))
    kam_norms.append((step, first_nz, wnorm))
    print(f"  step {step}: first nonzero order = {first_nz:2d}, weighted norm (R=0.1) = {wnorm:.4e}")
    if first_nz is None:
        break
    f_hat = np.fft.fft(f_grid, axis=1)
    phi_hat = solve_homological(f_hat)
    phi_grid = np.fft.ifft(phi_hat, axis=1)
    dtheta_phi = np.fft.ifft(phi_hat * (1j * freqs[None, :]), axis=1)
    prod = np.zeros((NMAX_KAM + 1, M_TH), dtype=np.complex128)
    for N in range(2 * first_nz, NMAX_KAM + 1):
        acc = np.zeros(M_TH, dtype=np.complex128)
        for k in range(first_nz, N - first_nz + 1):
            acc += f_grid[k] * dtheta_phi[N - k]
        prod[N] = acc
    f_grid = eval_series_compose(prod, invert_theta_map(phi_grid))

check(kam_norms[0][1] == 1 and kam_norms[5][1] == 32 and kam_norms[5][2] < 1e-25, "KAM quadratic convergence")

# ============================================================ PART 3
print("\n" + "=" * 78)
print("PART 3  Theorem 2: Linearized Quasilinear Operator L(u) -- S^1 & S^3 [P]/[V]")
print("=" * 78)

# 3A. Verify exact S^3 -> S^1 identity: sin(theta) * Delta_{S^3}(chi_a) = (d_theta^2 + 1)(sin(theta) * chi_a)
# where chi_a(theta) = sin((a+1)*theta)/sin(theta) and Delta_{S^3} = d_theta^2 + 2*cot(theta)*d_theta
th_test = np.linspace(0.2, np.pi - 0.2, 17)
max_s3_err = 0.0
for a in [2, 4, 6, 8, 12]:
    m = a + 1
    # Exact analytical derivatives of chi_a(theta) = sin(m*theta)/sin(theta)
    s = np.sin(th_test); c = np.cos(th_test)
    sm = np.sin(m * th_test); cm = np.cos(m * th_test)
    chi = sm / s
    dchi = (m * cm * s - sm * c) / (s * s)
    d2chi = (-m * m * sm * s * s - 2 * m * cm * s * c + sm * (s * s + 2 * c * c)) / (s ** 3)
    lap_s3 = d2chi + 2.0 * (c / s) * dchi
    lhs = s * lap_s3
    rhs = (-(m * m) + 1.0) * sm  # (d_theta^2 + 1)(sin(m*theta))
    max_s3_err = max(max_s3_err, float(np.max(np.abs(lhs - rhs))))
print(f"Exact S^3 identity sin(theta)*Delta_S3(chi_a) = (d_theta^2+1)(sin(theta)*chi_a): max err = {max_s3_err:.3e}")
check(max_s3_err < 1e-12, "S^3 -> S^1 identity")

# 3B. Verify linear Bryuno chain constant C'_Bryuno for both nonlocal (c_sep = 0.21) and local (c_sep = 0.23)
getcontext().prec = 80
q = D(2) ** (-D(1) / D(6))
# sum_{p=0}^inf (p+1) * q^p = 1 / (1 - q)^2
s_bry = D(1) / ((D(1) - q) ** 2)
C_bry_nl = (D(3) * D(2).ln() / D("0.21")) * s_bry
C_bry_lc = (D(3) * D(2).ln() / D("0.23")) * s_bry
print(f"Linear Bryuno chain sum sum_{{p>=0}} (p+1)*2^(-p/6) = {float(s_bry):.6f}")
print(f"  C'_Bryuno (S^3 nonlocal, c_sep=0.21) = {float(C_bry_nl):.4f}")
print(f"  C'_Bryuno (S^1 local,    c_sep=0.23) = {float(C_bry_lc):.4f}")
check(C_bry_nl < D(900) and C_bry_lc < D(820), "Bryuno chain constants")

# 3C. Compare original L(u) positive majorant (N!) vs isothermal L_0 + R_1 positive majorant (bounded)
# AND verify true signed L(u)^{-1} geometric convergence for BOTH local S^1 and true S^3 zonal Laplacian!
NMAX = 80
eps = 0.2
lam2 = 2 * lam1

# Positive majorants (eps = 0.2, g = t^2 e_2)
w_orig = [None] * (NMAX + 1)
w_iso = [None] * (NMAX + 1)
h_s1 = [None] * (NMAX + 1)
h_s3 = [None] * (NMAX + 1)
for arr, ca2 in [(w_orig, 12.0), (w_iso, 12.0), (h_s1, 12.0), (h_s3, 24.0)]:
    arr[2] = np.zeros(2 * NMAX + 4)
    arr[2][2] = 1.0 / ((lam2 + 3.0) * (lam2 + 4.0) - ca2)

for N in range(3, NMAX + 1):
    lam = N * lam1
    wo = np.zeros(2 * NMAX + 4); wi = np.zeros(2 * NMAX + 4)
    hs1 = np.zeros(2 * NMAX + 4); hs3 = np.zeros(2 * NMAX + 4)
    for a in range(2, 2 * N + 1, 2):
        ca_s1 = 3.0 * a * a
        den_s1 = (lam + 3.0) * (lam + 4.0) - ca_s1
        wo[a] = (2.0 * ca_s1 * eps * 0.5 * (w_orig[N-1][abs(a-2)] + w_orig[N-1][a+2])) / abs(den_s1)
        wi[a] = ((N + a + 1.0) * eps * 0.5 * (w_iso[N-1][abs(a-2)] + w_iso[N-1][a+2])) / abs(den_s1)
        hs1[a] = (2.0 * ca_s1 * eps * 0.5 * (h_s1[N-1][abs(a-2)] + h_s1[N-1][a+2])) / den_s1

        ca_s3 = 3.0 * a * (a + 2)
        den_s3 = (lam + 3.0) * (lam + 4.0) - ca_s3
        hs3[a] = (2.0 * ca_s3 * (eps / 3.0) * (h_s3[N-1][a-2] + h_s3[N-1][a] + h_s3[N-1][a+2])) / den_s3
    w_orig[N], w_iso[N], h_s1[N], h_s3[N] = wo, wi, hs1, hs3

print("\nLinearized L(u)^{-1} (eps=0.2, N=10..80): Original W_orig (N!) vs Isothermal W_iso vs Signed S^1 & S^3:")
print(f"{'N':>4} {'W_orig^(1/N)':>13} {'W_iso^(1/N)':>13} {'|h_S1|^(1/N)':>13} {'|h_S3|^(1/N)':>13}")
for N in [10, 20, 40, 60, 79, 80]:
    ro = np.max(w_orig[N]) ** (1.0 / N)
    ri = np.max(w_iso[N]) ** (1.0 / N)
    r1 = np.max(np.abs(h_s1[N])) ** (1.0 / N)
    r3 = np.max(np.abs(h_s3[N])) ** (1.0 / N)
    print(f"{N:4d} {ro:13.5f} {ri:13.5f} {r1:13.5f} {r3:13.5f}")

check(np.max(w_orig[80])**(1.0/80) / 80.0 > 0.05, "Original L(u) positive majorant grows linearly with N")
check(np.max(w_iso[80])**(1.0/80) < 0.08, "Isothermal L_0 + R_1 positive majorant bounded")
check(np.max(np.abs(h_s1[80]))**(1.0/80) < 0.65, "Signed S^1 L(u)^{-1} geometrically bounded")
check(np.max(np.abs(h_s3[80]))**(1.0/80) < 0.60, "Signed S^3 L(u)^{-1} geometrically bounded")

# ============================================================ PART 4
print("\n" + "=" * 78)
print("PART 4  Full 35-Component G2 System: a = 0 Mode & Fuchsian Leading Symbol [V]/[P]")
print("=" * 78)

f100_path = find_file("full_N100_modes.txt")
check(f100_path is not None, "full_N100_modes.txt found")
a0_count = 0
total_spec = 0
with open(f100_path) as f:
    for line in f:
        if line.startswith("SPEC "):
            total_spec += 1
            _, Ns, a_s, _ = line.split()
            if int(a_s) == 0:
                a0_count += 1
print(f"full_N100_modes.txt: {total_spec} nonzero (N, a) modes across N=1..100, a=0 count = {a0_count}")
check(a0_count == 0 and total_spec > 2000, "Zero a=0 modes in full_N100_modes.txt")

# Direct 64-digit g2_qd_kappa verification at a = 0 for N = 2..6
csrc = find_file("g2_qd_kappa.c")
geom = find_file("geom_80d.txt")
check(csrc is not None and geom is not None, "g2_qd_kappa.c and geom_80d.txt found")
bin_g2 = os.path.join(HERE, "g2_qd_kappa")
if not os.path.exists(bin_g2):
    subprocess.check_call(["gcc", "-O3", "-fno-fast-math", "-fno-associative-math", "-fopenmp", csrc, "-o", bin_g2, "-lm"])
for N in range(2, 7):
    out = subprocess.check_output([bin_g2, str(N), "0", "1", geom, "0"], text=True).splitlines()[0]
    print(f"  {out}")
    check("||u||=0.0" in out, f"Full G2 a=0 solution mode vanishes at N={N}")

print("\n" + "=" * 78)
print(f"ALL PHASE 22 STANDALONE CHECKS PASSED: {ok}")
print("=" * 78)
if not ok:
    raise SystemExit(1)
