#!/usr/bin/env python3
"""SAM-3 G2 cone, Phase 21 -- standalone verification of Open Problem C results.

Recomputes every computed number and verifies every proof constant quoted in
REPORT_PHASE21_OPEN_PROBLEM_C.md:
  Part 1  Attack A: Diophantine scan to N = 10^7 (128-bit quadmath), algebraic
          linear-form bound (Lemma A), and Nonlinear Siegel-Bryuno Separation
          Lemma (Theorem 1) verification.
  Part 2  Attack B1/B2: Theorem 2 (Semilinear & pure-small-divisor convergence
          via Bryuno tree counting) + 4-way majorant decomposition (u, W, W_cap,
          W_noN) for nonlocal 3a(a+2), local 3a^2, and semilinear control.
  Part 3  Attack B3: Theorem 3 (Impossibility of purely positive majorants for
          quasilinear PDE) -- explicit active resonant walk & factorial bound.
  Part 4  Attack C: Convolution cancellation anatomy (within-k vs across-k) and
          full G2 linear operator norm ||T_{a*(N)}(N*lam1)||_2 across N = 2..100.

Usage:  OPENBLAS_NUM_THREADS=1 python3 verify_phase21_standalone.py
"""
import os, math, subprocess, tempfile
from decimal import Decimal, getcontext
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
CSRC = os.path.join(HERE, "attack_a_diophantine.c")
GEOM = os.path.join(HERE, "geom_80d.txt")
if not os.path.exists(GEOM):
    raise FileNotFoundError("geom_80d.txt not found next to this script")

ok = True
def check(cond, msg):
    global ok
    if not cond:
        ok = False
        print("CHECK FAILED:", msg)

getcontext().prec = 80
D = Decimal
lam1 = (-7.0 + math.sqrt(97.0)) * 0.5
lam1_d = (D(-7) + D(97).sqrt()) / D(2)

def r_plus(a, local_a2=False):
    ca = 3.0 * a * a if local_a2 else 3.0 * a * (a + 2)
    return (-7.0 + math.sqrt(1.0 + 4.0 * ca)) * 0.5

# ============================================================ PART 1
print("=" * 78)
print("PART 1  Attack A: Diophantine scan (N<=10^7), Lemma A, and Theorem 1 [P]/[V]")
print("=" * 78)

build_dir = tempfile.mkdtemp(prefix="p21_build_")
bin_a = os.path.join(build_dir, "attack_a_diophantine")
subprocess.check_call(["gcc", "-O3", CSRC, "-o", bin_a, "-lquadmath", "-lm"])
out_a = subprocess.check_output([bin_a], text=True)
# Print key lines of the N<=10^7 scan
for line in out_a.splitlines():
    if line.startswith("#") or line.startswith("N ") or line.startswith("SUMMARY") or line.startswith("min "):
        print(line)
    elif any(line.startswith(tok) for tok in ("2 ", "6 ", "62 ", "79 ", "383 ", "4009 ", "227797 ", "629040 ")):
        print(line)

# Verify exact 80-digit Decimal values at (629040, 517320)
N_rec, a_rec = 629040, 517320
rp_rec = (D(-7) + (D(12) * D(a_rec + 1)**2 - D(11)).sqrt()) / D(2)
d_rec = abs(D(N_rec) * lam1_d - rp_rec)
Nd_rec = D(N_rec) * d_rec
print(f"\n80-digit Decimal check at (629040, 517320): |Delta| = {float(d_rec):.10e}, N*|Delta| = {float(Nd_rec):.10e}")
check(abs(float(d_rec) - 1.0623996541e-7) < 1e-15, "629040 |Delta| check")
check(abs(float(Nd_rec) - 6.6829187840e-2) < 1e-10, "629040 N*|Delta| check")

# Continued fraction of gamma = lam1 / (2*sqrt(3))
gamma_d = lam1_d / (D(2) * D(3).sqrt())
cf = []
x_cf = gamma_d
for _ in range(25):
    ai = int(x_cf)
    cf.append(ai)
    x_cf = D(1) / (x_cf - D(ai))
print(f"gamma = lam1/(2*sqrt(3)) = {str(gamma_d)[:30]}")
print(f"Continued fraction (25 terms): {cf}")

# Lemma A exact algebraic identity & inequality checks
bad_id = 0
g_all = 0
for n in range(1, 100):
    for k in range(1, 120):
        m = 2 * k
        U0 = 146 * n * n - 12 * m * m
        V0 = 14 * n * n
        I0 = U0 * U0 - 97 * V0 * V0
        I0_fact = 192 * (12 * k**4 - 73 * k**2 * n**2 + 12 * n**4)
        if I0 != I0_fact or I0 == 0:
            bad_id += 1
        g_all = math.gcd(g_all, abs(I0))
print(f"\nLemma A identity I0 = 192*(12k^4 - 73k^2 n^2 + 12n^4): bad={bad_id}, gcd={g_all}")
check(bad_id == 0 and g_all == 192, "Lemma A identity and gcd=192")

# Verify every analytic constant in Lemma A and Theorem 1 in 80-digit Decimal
c_P0Q0 = D(4) * lam1_d + D(2)  # < 7.70
c_UV = D(2) * c_P0Q0 + D(28) * D(97).sqrt()  # < 291.2
c_denom = c_P0Q0 * c_UV  # < 2243
c_lin = D(96) / D(2243)
print(f"Lemma A constants: 4*lam1+2 = {float(c_P0Q0):.6f} < 7.70, 2(4lam1+2)+28sqrt(97) = {float(c_UV):.6f} < 291.2")
print(f"  product = {float(c_denom):.4f} < 2243 => |n*lam1 - sqrt(3)*m| >= 96/(2243 n^3) = {float(c_lin):.8f}/n^3")
check(c_P0Q0 < D("7.70") and c_UV < D("291.2") and c_denom < D(2243), "Lemma A denominator bounds")

# Theorem 1 nonlinear error constants
Dprime_max = D(60) / D(17) + D(2) * D(3).sqrt()  # < 7.00
D_min_coeff = D(17) / D(5) + D(2) * D(3).sqrt()  # > 6.864
c_E1 = (D(11) / D(2)) * Dprime_max / (D_min_coeff ** 2)  # < 0.82
c_A_lb = lam1_d / D(3).sqrt()  # > 0.822
c_m_ub = (lam1_d + D("0.5")) / D(3).sqrt()  # < 1.112
c_E = c_E1 * c_m_ub / (c_A_lb ** 2)  # < 1.35
c_19 = D(384) / D(7931)  # Phase 19 proved bound
# Case split threshold: 1.35 * n / N2^2 <= (c_lin / 2) / n^3 => N2 >= sqrt(2.70 / c_lin) * n^2
c_star = (D("2.70") / c_lin).sqrt()
c_case1 = (c_lin / D(4)) ** (D(1) / D(3))
c_case2 = ((c_19 ** (D(1) / D(3))) / c_star).sqrt()
c_sep = min(c_case1, c_case2)
print(f"Theorem 1 constants: D'_max={float(Dprime_max):.5f}<7.00, D_min={float(D_min_coeff):.5f}>6.864, c_E={float(c_E):.5f}<1.35")
print(f"  c_star={float(c_star):.5f}, Case 1 coeff={float(c_case1):.6f}, Case 2 coeff={float(c_case2):.6f} => c_sep >= 0.21")
check(Dprime_max < D(7) and D_min_coeff > D("6.864") and c_E < D("1.35"), "Theorem 1 error constants")
check(c_case1 > D("0.21") and c_case2 > D("0.21"), "Theorem 1 c_sep > 0.21")

# Empirical check of Theorem 1 over all near-resonances |Delta| < 0.05 for N <= 5000
hits = []
for N in range(2, 5001):
    x = N * lam1
    a_est = math.sqrt(((2*x + 7)**2 + 11) / 12.0) - 1.0
    a0 = max(4, int(round(a_est / 2.0)) * 2)
    for a in (a0 - 2, a0, a0 + 2):
        if a < 4: continue
        d = abs(x - r_plus(a))
        if d < 0.05:
            hits.append((N, a, d))

min_sep_16 = 1e100
min_sep_13 = 1e100
for i in range(len(hits)):
    N2, a2, d2 = hits[i]
    for j in range(i + 1, len(hits)):
        N1, a1, d1 = hits[j]
        delta = max(d1, d2)
        n = N1 - N2
        min_sep_16 = min(min_sep_16, n * (delta ** (1.0/6.0)))
        min_sep_13 = min(min_sep_13, n * (delta ** (1.0/3.0)))
print(f"Empirical check ({len(hits)} hits, N<=5000, |Delta|<0.05): min (N1-N2)*delta^(1/6) = {min_sep_16:.6f} (bound >= 0.21), min (N1-N2)*delta^(1/3) = {min_sep_13:.6f}")
check(min_sep_16 >= 0.21, "Theorem 1 empirical separation check")

# ============================================================ PART 2
print("\n" + "=" * 78)
print("PART 2  Attack B1/B2: Theorem 2 (Semilinear Convergence) & 4-Way Majorants [P]/[V]")
print("=" * 78)

# Closed-form evaluation of Bryuno sum S = sum_{k=2}^infty (k+1) * 2^(-k/6)
q = D(2) ** (-D(1) / D(6))
# sum_{k=2}^inf (k+1) q^k = q^2 * (3 - 2q) / (1 - q)^2
bryuno_sum = (q * q * (D(3) - D(2) * q)) / ((D(1) - q) ** 2)
# Check against direct partial sum to k=2000
direct_sum = sum(D(k + 1) * (q ** k) for k in range(2, 2001))
check(abs(bryuno_sum - direct_sum) < D("1e-50"), "Bryuno sum closed form")
log_B = math.log(4.0) + (2.0 * math.log(2.0) / 0.21) * float(bryuno_sum)
print(f"Theorem 2 Bryuno sum sum_{{k>=2}} (k+1)*2^(-k/6) = {float(bryuno_sum):.10f}")
print(f"  Exact proved lower bound on radius of convergence: log(1/R) <= log(4) + log(B) = {math.log(4.0) + log_B:.4f}")
print(f"  (Explicit strictly positive bound R_semilin >= exp(-{math.ceil((math.log(4.0) + log_B) * 100.0) / 100.0:.2f}) > 0 [P])")

def conv_step(arr, N):
    max_a = 2 * N
    src = np.zeros(max_a + 1)
    for k in range(1, N):
        ak = arr[k][:2*k+1:2]
        ank = arr[N-k][:2*(N-k)+1:2]
        cp = np.convolve(ak, ank)
        cr = np.correlate(ak, ank, mode='full')
        c0 = len(ank) - 1
        src[::2][:len(cp)] += 0.5 * cp
        for d in range(1, len(ak)):
            if c0 + d < len(cr): src[2*d] += 0.5 * cr[c0 + d]
        for d in range(1, len(ank)):
            if c0 - d >= 0: src[2*d] += 0.5 * cr[c0 - d]
    return src

def run_majorant_suite(NMAX=120, local_a2=False, rhs_ca=True):
    u = [None]*(NMAX+1); w = [None]*(NMAX+1); wc = [None]*(NMAX+1); wn = [None]*(NMAX+1)
    for arr in (u, w, wc, wn):
        arr[1] = np.zeros(2*NMAX + 2)
        arr[1][2] = 1.0
    for N in range(2, NMAX + 1):
        su = conv_step(u, N); sw = conv_step(w, N)
        swc = conv_step(wc, N) if rhs_ca else None
        swn = conv_step(wn, N) if rhs_ca else None
        lam = N * lam1
        uN = np.zeros(2*N+1); wN = np.zeros(2*N+1)
        wcN = np.zeros(2*N+1) if rhs_ca else None
        wnN = np.zeros(2*N+1) if rhs_ca else None
        for a in range(2, 2*N + 1, 2):
            ca = (3.0*a*a) if local_a2 else (3.0*a*(a+2))
            rp = (-7.0 + math.sqrt(1.0 + 4.0*ca))*0.5
            rm = (-7.0 - math.sqrt(1.0 + 4.0*ca))*0.5
            d = lam - rp
            denom = (lam + 3.0)*(lam + 4.0) - ca
            num = ca if rhs_ca else 1.0
            M = num / denom
            uN[a] = M * su[a]
            wN[a] = abs(M) * sw[a]
            if rhs_ca:
                M_cap = ca / (max(abs(d), 1.0) * abs(lam - rm))
                M_noN = (1.0 / abs(d)) if abs(d) < 1.0 else min(abs(M), 2.0)
                wcN[a] = M_cap * swc[a]
                wnN[a] = M_noN * swn[a]
        u[N], w[N] = uN, wN
        if rhs_ca: wc[N], wn[N] = wcN, wnN
    return u, w, wc, wn

u_nl, w_nl, wc_nl, wn_nl = run_majorant_suite(120, local_a2=False, rhs_ca=True)
u_lc, w_lc, wc_lc, wn_lc = run_majorant_suite(120, local_a2=True, rhs_ca=True)
u_sm, w_sm, _, _ = run_majorant_suite(120, local_a2=False, rhs_ca=False)

print("\nNonlocal c_a=3a(a+2), WITH c_a on RHS (N=10..120):")
print(f"{'N':>4} {'|u|^(1/N)':>11} {'W^(1/N)':>11} {'W_cap^(1/N)':>12} {'W_noN^(1/N)':>12} {'W_cap/N':>9}")
for N in [10, 20, 40, 60, 79, 100, 120]:
    ur = np.max(np.abs(u_nl[N]))**(1.0/N)
    wr = np.max(w_nl[N])**(1.0/N)
    wcr = np.max(wc_nl[N])**(1.0/N)
    wnr = np.max(wn_nl[N])**(1.0/N)
    print(f"{N:4d} {ur:11.5f} {wr:11.5f} {wcr:12.5f} {wnr:12.5f} {wcr/N:9.5f}")

print("\nLocal c_a=3a^2, WITH c_a on RHS (N=10..120):")
print(f"{'N':>4} {'|u|^(1/N)':>11} {'W^(1/N)':>11} {'W_cap^(1/N)':>12} {'W_noN^(1/N)':>12} {'W_cap/N':>9}")
for N in [10, 20, 40, 60, 79, 100, 120]:
    ur = np.max(np.abs(u_lc[N]))**(1.0/N)
    wr = np.max(w_lc[N])**(1.0/N)
    wcr = np.max(wc_lc[N])**(1.0/N)
    wnr = np.max(wn_lc[N])**(1.0/N)
    print(f"{N:4d} {ur:11.5f} {wr:11.5f} {wcr:12.5f} {wnr:12.5f} {wcr/N:9.5f}")

print("\nSemilinear control (nonlocal c_a=3a(a+2), NO c_a on RHS, N=10..120):")
print(f"{'N':>4} {'|u|^(1/N)':>11} {'W^(1/N)':>11}")
for N in [10, 20, 40, 60, 79, 100, 120]:
    print(f"{N:4d} {np.max(np.abs(u_sm[N]))**(1.0/N):11.6f} {np.max(w_sm[N])**(1.0/N):11.6f}")

check(np.max(w_sm[120])**(1.0/120) < 0.06, "Semilinear positive majorant bounded")
check(np.max(wn_nl[120])**(1.0/120) < 6.0, "W_noN bounded at N=120")
check(np.max(wc_nl[120])**(1.0/120) / 120.0 > 0.20, "W_cap nonlocal grows linearly with N")
check(np.max(wc_lc[120])**(1.0/120) / 120.0 > 0.20, "W_cap local grows linearly with N")

# ============================================================ PART 3
print("\n" + "=" * 78)
print("PART 3  Attack B3: Theorem 3 Active Resonant Walk & Factorial Lower Bound [P]/[V]")
print("=" * 78)

slope = lam1 / math.sqrt(3.0)
for label, local_a2, wc_arr in [("Nonlocal 3a(a+2)", False, wc_nl), ("Local 3a^2", True, wc_lc)]:
    a_walk = [0, 2]
    max_dev_all = 0.0
    max_dev_ge3 = 0.0
    min_Mcap_over_k = 1e100
    worst_k = None
    for k in range(2, 10001):
        prev = a_walk[-1]
        cand1 = prev + 2
        cand2 = abs(prev - 2)
        if cand2 < 2:
            ak = cand1
        else:
            ak = cand1 if abs(cand1 - slope * k) <= abs(cand2 - slope * k) else cand2
        a_walk.append(ak)
        check(ak % 4 == (2 * k) % 4 and ak >= 2, f"Active walk parity at k={k}")
        dev = abs(ak - slope * k)
        max_dev_all = max(max_dev_all, dev)
        if k >= 3: max_dev_ge3 = max(max_dev_ge3, dev)
        ca = (3.0*ak*ak) if local_a2 else (3.0*ak*(ak+2))
        lam = k * lam1
        rp = (-7.0 + math.sqrt(1.0 + 4.0*ca))*0.5
        rm = (-7.0 - math.sqrt(1.0 + 4.0*ca))*0.5
        M_cap = ca / (max(abs(lam - rp), 1.0) * abs(lam - rm))
        if M_cap / k < min_Mcap_over_k:
            min_Mcap_over_k = M_cap / k
            worst_k = (k, ak, abs(lam - rp), M_cap)
    # Direct verification that W_cap[N][a_N] >= 0.5 * prod_{k=2}^N M_cap(k, a_k) >= 0.5 * c0^(N-1) * N!
    c0 = min_Mcap_over_k
    log_fact = 0.0
    ok_lb = True
    for N in range(2, 121):
        log_fact += math.log(N)
        lb_log = math.log(0.5) + (N - 1) * math.log(c0) + log_fact
        actual_log = math.log(wc_arr[N][a_walk[N]])
        if actual_log < lb_log - 1e-9:
            ok_lb = False
    print(f"{label}: max |a_k - (lam1/sqrt(3))k| (3<=k<=10000) = {max_dev_ge3:.6f} <= 2.0 (k=2: {max_dev_all:.6f})")
    print(f"  min M_cap(k,a_k)/k = {c0:.6f} at k={worst_k[0]}, a_k={worst_k[1]}, |Delta|={worst_k[2]:.4f}, M_cap={worst_k[3]:.4f}")
    print(f"  Stirling linear slope c0/e = {c0/math.e:.6f}; W_cap[N][a_N] >= 0.5*c0^(N-1)*N! for all N=2..120: {ok_lb}")
    check(max_dev_ge3 <= 2.0 and max_dev_all < 2.4 and c0 > 0.06 and ok_lb, f"Theorem 3 walk check ({label})")

# ============================================================ PART 4
print("\n" + "=" * 78)
print("PART 4  Attack C: Cancellation Anatomy & Full G2 ||T_{a*(N)}||_2 Check [V]")
print("=" * 78)

for label, u_arr, Nt, at in [
    ("Nonlocal (79, 66)", u_nl, 79, 66),
    ("Local (70, 60)", u_lc, 70, 60),
]:
    by_k = []
    for k in range(1, Nt):
        uk, unk = u_arr[k], u_arr[Nt - k]
        sk, spk = 0.0, 0.0
        for a1 in range(2, 2*k + 1, 2):
            v1 = uk[a1]
            if v1 == 0.0: continue
            for a2 in (at - a1, a1 - at, a1 + at):
                if 2 <= a2 <= 2*(Nt - k):
                    t = 0.5 * v1 * unk[a2]
                    sk += t; spk += abs(t)
        by_k.append((k, sk, spk))
    tot = sum(x[1] for x in by_k)
    tot_pos = sum(x[2] for x in by_k)
    tot_k_abs = sum(abs(x[1]) for x in by_k)
    print(f"{label}: src={tot:+.6e}, sum|terms|={tot_pos:.6e}, within-k={tot_k_abs/tot_pos:.4e}, across-k={abs(tot)/tot_k_abs:.4e}")

# Full G2 operator norm check from geom_80d.txt
lines = open(GEOM).read().splitlines()
mats = {}
idx = 0
while idx < len(lines):
    parts = lines[idx].split(); idx += 1
    if not parts: continue
    tag = parts[0]
    if tag in ("Tp_REF",) or tag.startswith(("D0_", "D1_", "D2_")):
        r, c = map(int, lines[idx].split()); idx += 1
        M = np.zeros((r, c), complex)
        for rr in range(r):
            for cc in range(c):
                re_, im_ = lines[idx].split(); idx += 1
                M[rr, cc] = complex(float(re_), float(im_))
        mats[tag] = M

def d_blocks(a):
    A = float(a + 1)
    r1 = math.sqrt((A*A - 1)/3.0); r2 = math.sqrt(2.0*(A*A - 4)/5.0)
    return [mats["D0_%d" % k] + r1*mats["D1_%d" % k] + r2*mats["D2_%d" % k] for k in range(5)]

def d_cone(d, k, lam, n_prev, n_curr):
    dk = d[k]; n_next = dk.shape[0]
    M = np.zeros((n_curr + n_next, n_prev + n_curr), complex)
    if k >= 1: M[:n_curr, :n_prev] = -d[k - 1]
    for r in range(n_curr): M[r, n_prev + r] = lam + k
    M[n_curr:, n_prev:] = dk
    return M

def T_norm(a, lam):
    d = d_blocks(a)
    M = np.vstack([d_cone(d, 3, lam, 5, 8), d_cone(d, 4, lam, 8, 5) @ mats["Tp_REF"]])
    D4 = d_cone(d, 4, lam, 8, 5)
    T = np.linalg.pinv(M, rcond=1e-13) @ np.vstack([np.zeros((13, 13)), -D4])
    return float(np.linalg.svd(T, compute_uv=False)[0])

min_T_over_N = 1e100
max_pole_err_15 = 0.0
log_prod_T = 0.0
log_prod_T_cap = 0.0
print("\nFull G2 ||T_{a*(N)}(N*lam1)||_2 across N = 2..100:")
print(f"{'N':>4} {'a*':>4} {'|Delta|':>10} {'||T||_2':>11} {'sqrt(ca)/|D|':>12} {'ratio':>7} {'(prod T)^(1/N)':>14} {'(prod Tcap)^(1/N)':>17}")
for N in range(2, 101):
    x = N * lam1
    a_est = math.sqrt(((2*x + 7)**2 + 11) / 12.0) - 1.0
    a0 = max(4, int(round(a_est / 2.0)) * 2)
    best_a, best_d = a0, abs(x - r_plus(a0))
    for a in (a0 - 2, a0, a0 + 2):
        if a >= 4 and abs(x - r_plus(a)) < best_d:
            best_a, best_d = a, abs(x - r_plus(a))
    tn = T_norm(best_a, x)
    sca = math.sqrt(3.0 * best_a * (best_a + 2))
    pole_approx = sca / best_d
    tn_cap = tn * (best_d / max(best_d, 1.0))
    min_T_over_N = min(min_T_over_N, tn_cap / N)
    if N >= 15:
        max_pole_err_15 = max(max_pole_err_15, abs(tn / pole_approx - 1.0))
    log_prod_T += math.log(tn)
    log_prod_T_cap += math.log(tn_cap)
    if N in [6, 15, 28, 45, 62, 79, 100]:
        print(f"{N:4d} {best_a:4d} {best_d:10.3e} {tn:11.3e} {pole_approx:12.3e} {tn/pole_approx:7.4f} {math.exp(log_prod_T/N):14.3f} {math.exp(log_prod_T_cap/N):17.3f}")

print(f"\nFull G2 summary (N=2..100): min ||T_cap||_2/N = {min_T_over_N:.6f}, max |ratio-1| (N>=15) = {max_pole_err_15:.5f}")
check(min_T_over_N > 0.85, "Full G2 ||T_cap||_2/N >= 0.85")
check(max_pole_err_15 < 0.03, "Full G2 pole ratio within 3% for N>=15")

print("\n" + "=" * 78)
print("ALL PHASE 21 STANDALONE CHECKS PASSED:", ok)
print("=" * 78)
if not ok:
    raise SystemExit(1)
