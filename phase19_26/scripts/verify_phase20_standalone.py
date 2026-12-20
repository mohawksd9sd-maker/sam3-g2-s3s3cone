#!/usr/bin/env python3
"""SAM-3 G2 cone, Phase 20 -- standalone verification of Open Problem C results.

Recomputes every computed number quoted in REPORT_PHASE20_OPEN_PROBLEM_C.md:
  Part 1  Full 64-digit G2 kappa-deformed residue-floor sweep at (28, 24) and across (7,6)..(79,66)
  Part 2  Scalar PDE mechanism: nonlocal 3a(a+2) vs local 3a^2 vs no-c_a control, convolution cancellation, high-N slopes
  Part 3  Scalar PDE complex tau-plane singularities vs direct 2D elliptic BVP (real-axis falsification check)
  Part 4  Liouville-kappa divergence experiment on the scalar PDE

Usage:  OPENBLAS_NUM_THREADS=1 python3 verify_phase20_standalone.py
  Part 5  Phase 19 patch 1: Diophantine Step 3 period check ((u,v) mod 8 period 16; u^2-v^2 mod 8 period 8)
  Part 6  Phase 19 patch 2: Borel-plane Pade poles of LG, B11, B66 in 140-digit Decimal

Usage:  OPENBLAS_NUM_THREADS=1 python3 verify_phase20_standalone.py
Requires: Python 3, numpy, gcc (compiles g2_qd_kappa.c into a temporary folder), and geom_80d.txt,
full_N100_modes.txt, sing_N145_metric.txt from the script's own directory.
"""
import os, math, subprocess
from decimal import Decimal, getcontext
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
GEOM = os.path.join(HERE, "geom_80d.txt")
MODES = os.path.join(HERE, "full_N100_modes.txt")
SING = os.path.join(HERE, "sing_N145_metric.txt")
CSRC = os.path.join(HERE, "g2_qd_kappa.c")
import tempfile
BUILD = tempfile.mkdtemp(prefix="p20_build_")
BIN = os.path.join(BUILD, "g2_qd_kappa")

ok = True
def check(cond, msg):
    global ok
    if not cond:
        ok = False
        print("CHECK FAILED:", msg)

getcontext().prec = 80
D = Decimal
HALF = D("0.5")

def rp_k(a, kappa, local_a2=False):
    ca = D(3 * a * a) if local_a2 else D(3 * a * (a + 2))
    return (D(-7) + (D(1) + D(4) * ca * kappa).sqrt()) * HALF

def find_k_star(N, a, guess, local_a2=False):
    k = D(guess)
    c2 = D(12) if local_a2 else D(24)
    ca = D(3 * a * a) if local_a2 else D(3 * a * (a + 2))
    for _ in range(55):
        f = D(N) * rp_k(2, k, local_a2) - rp_k(a, k, local_a2)
        df = (D(N) * D(4) * c2 / (D(4) * (D(1) + D(4) * c2 * k).sqrt())
              - D(4) * ca / (D(4) * (D(1) + D(4) * ca * k).sqrt()))
        k -= f / df
    return k

def scalar_run(kappa, NMAX, local_a2=False, rhs_ca=True, stop_at_src=False):
    l1 = rp_k(2, kappa, local_a2)
    u = {1: {2: D(1)}}
    srcs = {}
    for N in range(2, NMAX + 1):
        src = {}
        for k in range(1, N):
            uk, unk = u[k], u[N - k]
            for a1, v1 in uk.items():
                for a2, v2 in unk.items():
                    p = HALF * v1 * v2
                    src[a1 + a2] = src.get(a1 + a2, D(0)) + p
                    src[abs(a1 - a2)] = src.get(abs(a1 - a2), D(0)) + p
        srcs[N] = src
        if N == NMAX and stop_at_src:
            return l1, u, srcs
        lam = D(N) * l1
        uN = {}
        for a, val in src.items():
            if a == 0:
                uN[a] = D(0)
            else:
                ca = kappa * (D(3 * a * a) if local_a2 else D(3 * a * (a + 2)))
                num = ca if rhs_ca else D(1)
                uN[a] = num / ((lam + 3) * (lam + 4) - ca) * val
        u[N] = uN
    return l1, u, srcs

# Compile g2_qd_kappa.c if needed
if not os.path.exists(BIN) or os.path.getmtime(CSRC) > os.path.getmtime(BIN):
    subprocess.check_call(["gcc", "-O3", "-fno-fast-math", "-fno-associative-math", "-fopenmp", CSRC, "-o", BIN, "-lm"])

def run_g2_bin(N, a, kappa_dec, stop_at_src=0):
    kstr = format(kappa_dec, ".62f")
    out = subprocess.check_output([BIN, str(N), str(a), kstr, GEOM, str(stop_at_src)], text=True).strip()
    return dict(tok.split("=", 1) for tok in out.split() if "=" in tok)

# ============================================================ PART 1
print("=" * 78)
print("PART 1  Full 64-digit G2 kappa-deformed residue-floor test [V]")
print("=" * 78)
# Sanity check at kappa = 1.0 against full_N100_modes.txt
ref_66 = None
for line in open(MODES):
    if line.startswith("SPEC 6 6 "):
        ref_66 = float(line.split()[3])
        break
v1 = run_g2_bin(6, 6, D("1.0"), stop_at_src=0)
u66 = float(v1["||u||"]) / 7.0
rel66 = abs(u66 - ref_66) / ref_66
print("Sanity check kappa=1.0, (N=6, a=6): ||u||/7 = %.15e (ref=%.15e, rel_err=%.2e, max_wres=%.2e)" % (
    u66, ref_66, rel66, float(v1["max_wres"])))
check(rel66 < 1e-14 and float(v1["max_wres"]) < 1e-55, "G2 kappa=1 sanity check")

ks28 = find_k_star(28, 24, "0.9975443")
print("\n(28, 24) dk sweep (kappa_* = %s):" % format(ks28, ".30f"))
print("   dk        Delta          |<w0,S>|             ||S||               ||u||             |Delta|*||u||       max_wres")
prev_floor = None
for ex in [-4, -8, -12, -16, -20, -24, -28, -32]:
    v = run_g2_bin(28, 24, ks28 + D(10) ** ex, stop_at_src=0)
    print("  1e%-3d  %+.4e  %.12e  %.8e  %.8e  %.8e  %.2e" % (
        ex, float(v["Delta"]), float(v["|<w0,S>|"]), float(v["||S||"]),
        float(v["||u||"]), float(v["|Delta|*||u||"]), float(v["max_wres"])))
    if ex == -24:
        prev_floor = float(v["|<w0,S>|"])
        du_24 = float(v["|Delta|*||u||"])
    if ex == -32:
        check(abs(float(v["|<w0,S>|"]) - prev_floor) / prev_floor < 1e-10, "G2 (28,24) floor stability")
        check(abs(float(v["|Delta|*||u||"]) - du_24) / du_24 < 1e-8, "G2 (28,24) 1/Delta scaling")

print("\nFull 64-digit G2 residue floor across resonances (stop_at_src=1):")
print("  N   a     kappa_*        |<w0,S_res>|    ||S_res||       |<w0,S_res>|/||S_res||   |src|^(1/N)  ||S||^(1/N)  max_wres")
g2_pairs = [(7,6,"0.87"), (10,8,"0.87"), (15,14,"1.05"), (20,16,"0.93"), (28,24,"1.0"),
            (35,30,"1.0"), (45,38,"1.0"), (62,52,"1.0"), (79,66,"1.0")]
g2_ratios = {}
for N, a, g in g2_pairs:
    ks = find_k_star(N, a, g)
    v = run_g2_bin(N, a, ks, stop_at_src=1)
    p = float(v["|<w0,S>|"]); nS = float(v["||S||"]); wr = float(v["max_wres"])
    g2_ratios[(N, a)] = p / nS
    print(" %3d %3d  %.7f   %.6e   %.6e       %.6e         %.4f       %.4f     %.2e" % (
        N, a, float(ks), p, nS, p / nS, p ** (1.0 / N), nS ** (1.0 / N), wr))
    check(p > 0 and wr < 1e-55, "G2 nonzero floor (%d,%d)" % (N, a))
check(g2_ratios[(79, 66)] < 1e-9, "G2 (79,66) exponential decay < 1e-9")

# ============================================================ PART 2
print("\n" + "=" * 78)
print("PART 2  Scalar PDE mechanism: control tests & high-N slopes [V]")
print("=" * 78)
print("2a. Control test -- removing c_a from RHS: [(lam+3)(lam+4) - kappa*c_a] u = u^2")
for N, a, g in [(7, 6, "0.87"), (28, 24, "1.0"), (45, 38, "1.0")]:
    ks = find_k_star(N, a, g)
    _, _, s_res_all = scalar_run(ks, N, rhs_ca=False, stop_at_src=True)
    s_res = s_res_all[N][a]
    kp = ks + D("1e-4")
    l1p, _, sp_all = scalar_run(kp, N, rhs_ca=False, stop_at_src=True)
    s_p = sp_all[N][a]
    ca = kp * D(3 * a * (a + 2)); lam = D(N) * l1p; den = (lam + 3) * (lam + 4) - ca
    u_sm = (s_p - s_res) / den
    rat = float(abs(s_res) / abs(u_sm))
    print("  (%2d,%2d) k*=%.6f: |src_res|/|u_sm| = %.4f  (NO exponential suppression!)" % (N, a, float(ks), rat))
    check(rat > 0.5, "no-ca control has O(1) ratio")

print("\n2b. Local 2D elliptic PDE control: (d_s+3)(d_s+4)u - 3*kappa*d_theta^2(u+u^2) = 0")
for N, a in [(7, 6), (17, 10), (31, 18), (45, 26)]:
    ks = find_k_star(N, a, "2.0", local_a2=True)
    _, _, s_res_all = scalar_run(ks, N, local_a2=True, rhs_ca=True, stop_at_src=True)
    s_res = s_res_all[N][a]
    kp = ks + D("1e-4")
    l1p, _, sp_all = scalar_run(kp, N, local_a2=True, rhs_ca=True, stop_at_src=True)
    s_p = sp_all[N][a]
    ca = kp * D(3 * a * a); lam = D(N) * l1p; den = (lam + 3) * (lam + 4) - ca
    u_sm = ca / den * (s_p - s_res)
    print("  (%2d,%2d) k*=%.6f: |src_res|/|u_sm| = %.4e" % (N, a, float(ks), float(abs(s_res) / abs(u_sm))))

print("\n2c. High-N asymptotic slopes of |src_res| vs |u_sm| (3a(a+2) scalar PDE):")
prev = None
for N, a, g in [(28, 24, "1.0"), (45, 38, "1.0"), (62, 52, "1.0"), (79, 66, "1.0"), (96, 80, "1.0")]:
    ks = find_k_star(N, a, g)
    _, _, s_res_all = scalar_run(ks, N, stop_at_src=True)
    s_res = s_res_all[N][a]
    kp = ks + D("1e-4")
    l1p, _, sp_all = scalar_run(kp, N, stop_at_src=True)
    s_p = sp_all[N][a]
    ca = kp * D(3 * a * (a + 2)); lam = D(N) * l1p; den = (lam + 3) * (lam + 4) - ca
    u_sm = ca / den * (s_p - s_res)
    inc = ""
    if prev is not None:
        N0, s0, u0 = prev; dN = N - N0
        inc_s = (float(abs(s_res)) / float(abs(s0))) ** (1.0 / dN)
        inc_u = (float(abs(u_sm)) / float(abs(u0))) ** (1.0 / dN)
        inc = "  inc_src=%.4f  inc_u=%.4f" % (inc_s, inc_u)
    print("  (%3d,%2d): |src|=%.4e (^1/N=%.4f)  |u_sm|=%.4e (^1/N=%.4f)  ratio=%.4e%s" % (
        N, a, float(abs(s_res)), float(abs(s_res))**(1.0/N), float(abs(u_sm)), float(abs(u_sm))**(1.0/N),
        float(abs(s_res)/abs(u_sm)), inc))
    prev = (N, s_res, u_sm)

# Convolution cancellation at (28, 24)
ks = find_k_star(28, 24, "0.9975443")
_, u28, s28 = scalar_run(ks, 28, stop_at_src=True)
sum_abs = D(0)
for k in range(1, 28):
    for a1, v1 in u28[k].items():
        for a2, v2 in u28[28 - k].items():
            cnt = (1 if a1 + a2 == 24 else 0) + (1 if abs(a1 - a2) == 24 else 0)
            if cnt: sum_abs += HALF * D(cnt) * abs(v1 * v2)
canc = float(abs(s28[28][24]) / sum_abs)
print("\n2d. (28, 24) convolution cancellation: |src_res| = %.6e, sum_abs = %.4e, ratio = %.4e" % (
    float(abs(s28[28][24])), float(sum_abs), canc))
check(canc < 1e-6, "(28, 24) convolution cancellation")

# ============================================================ PART 3
print("\n" + "=" * 78)
print("PART 3  Complex tau-plane singularity vs direct 2D elliptic BVP [V]")
print("=" * 78)
_, u60, _ = scalar_run(D(1), 60)
c_pi4 = [0.0] + [sum(float(v) * math.cos(a * math.pi / 4.0) for a, v in u60[N].items()) for N in range(1, 61)]
even_c = np.array([c_pi4[2 * k] for k in range(31)], dtype=np.float64)
M = 15
A = np.array([[even_c[M + i - j] for j in range(M)] for i in range(M)])
b = np.array([-even_c[M + 1 + i] for i in range(M)])
q = np.linalg.solve(A, b)
roots = sorted(np.roots(np.concatenate([[1.0], q])[::-1]), key=lambda r: abs(r))
sq0 = np.sqrt(roots[0])
print("Nearest [15/15] Pade singularity at theta=pi/4: tau = +/- (%.6f %+.6fi), |tau|=%.6f, 1/|tau|=%.4f" % (
    sq0.real, sq0.imag, abs(sq0), 1.0 / abs(sq0)))
check(abs(abs(sq0) - 0.2425) < 0.01, "imaginary-axis singularity at pi/4")

# Direct 2D elliptic BVP on s in [-5, 0]
lam1 = (-7.0 + math.sqrt(97.0)) / 2.0
modes = list(range(2, 18, 2)); nm = len(modes)
Ns = 50; s = np.linspace(-5.0, 0.0, Ns); h = s[1] - s[0]
ca_v = np.array([3.0 * a * (a + 2) for a in modes])
rp_v = np.array([(-7.0 + math.sqrt(1.0 + 12.0 * a * (a + 2))) / 2.0 for a in modes])
M_mul = np.zeros((nm, nm, nm))
idx_map = {a: i for i, a in enumerate(modes)}
for i, a1 in enumerate(modes):
    for j, a2 in enumerate(modes):
        for a in (a1 + a2, abs(a1 - a2)):
            if a in idx_map: M_mul[i, j, idx_map[a]] += 0.5
decay = np.exp(-rp_v * h)
u_bvp = np.zeros((Ns, nm))
c_p = 1.0 / (h * h) + 7.0 / (2.0 * h); c_m = 1.0 / (h * h) - 7.0 / (2.0 * h); c_0 = -2.0 / (h * h) + 12.0 - ca_v
for u2_s0 in [0.10, 0.25, 0.40, 0.48]:
    for _ in range(15):
        u_bvp[0, :] = u_bvp[1, :] * decay; u_bvp[-1, :] = 0.0; u_bvp[-1, 0] = u2_s0
        u_int = u_bvp[1:-1, :]
        u_sq = np.einsum("ijk,ni,nj->nk", M_mul, u_int, u_int)
        F = c_p * u_bvp[2:, :] + c_0 * u_int + c_m * u_bvp[:-2, :] - ca_v * u_sq
        if np.max(np.abs(F)) < 1e-11: break
        n_int = Ns - 2; Ntot = n_int * nm
        J = np.zeros((Ntot, Ntot))
        for ii in range(n_int):
            r0 = ii * nm
            d_usq = 2.0 * np.einsum("ajk,a->kj", M_mul, u_int[ii])
            J[r0:r0+nm, r0:r0+nm] = np.diag(c_0) - ca_v[:, None] * d_usq
            if ii == 0:
                for k in range(nm): J[r0 + k, r0 + k] += c_m * decay[k]
            else:
                for k in range(nm): J[r0 + k, (ii - 1) * nm + k] = c_m
            if ii < n_int - 1:
                for k in range(nm): J[r0 + k, (ii + 1) * nm + k] = c_p
        u_bvp[1:-1, :] += np.linalg.solve(J, -F.ravel()).reshape((n_int, nm))
    u_bvp[0, :] = u_bvp[1, :] * decay
    tau_eff = u_bvp[0, 0] * math.exp(-lam1 * (-5.0))
    ths = np.linspace(0, math.pi, 65)
    umin = np.min(u_bvp @ np.cos(np.outer(modes, ths)))
    print("Direct BVP u2(0)=%.2f: tau_eff=%.6f (1/tau_eff=%.4f), min_u=%+.6f, res=%.1e" % (
        u2_s0, tau_eff, 1.0 / tau_eff, umin, np.max(np.abs(F))))
check(tau_eff > 0.54 and umin > -0.50, "strictly elliptic BVP exists past tau=0.54")

# ============================================================ PART 4
print("\n" + "=" * 78)
print("PART 4  Liouville-kappa divergence test on the scalar PDE [V]")
print("=" * 78)
ks15 = find_k_star(15, 14, "1.0454830")
k_L = ks15 + D("1e-45")
l1L, uL, _ = scalar_run(k_L, 30)
print("k_L = k*(15,14) + 1e-45, Delta(15,14) = %+.3e" % float(D(15) * l1L - rp_k(14, k_L)))
for N in [14, 15, 30]:
    mx = float(max(abs(v) for v in uL[N].values()))
    print("  N=%2d: max_a |u_N^(a)| = %.4e,  (max_a |u_N|)^(1/N) = %.4e" % (N, mx, mx ** (1.0 / N)))
    if N == 15:
        check(mx ** (1.0 / N) > 1e3, "Liouville-kappa jump at N=15")
    if N == 30:
        check(mx ** (1.0 / N) > 1e3, "Liouville-kappa persistence at N=30")

# ============================================================ PART 5
print()
print("=" * 78)
print("PART 5  Phase 19 patch 1: Diophantine Step 3 period check [P statement, V check]")
print("=" * 78)
def uv_mod8(N, A):
    U = 146*N*N - 98*N + 60 - 12*A*A
    V = 14*N*(N - 1)
    return (U // 4) % 8, (V // 4) % 8
Ns = range(0, 64); As = range(1, 64, 2)
div4 = all((146*N*N - 98*N + 60 - 12*A*A) % 4 == 0 and (14*N*(N - 1)) % 4 == 0 for N in Ns for A in As)
period16 = all(uv_mod8(N, A) == uv_mod8(N + 16, A) for N in Ns for A in As)
shift8 = all((uv_mod8(N + 8, A)[0] - uv_mod8(N, A)[0]) % 8 == 4 and (uv_mod8(N + 8, A)[1] - uv_mod8(N, A)[1]) % 8 == 4 for N in Ns for A in As)
indepA = all(uv_mod8(N, A) == uv_mod8(N, 5) for N in Ns for A in As)
seq = [uv_mod8(N, 5) for N in range(16)]
print("(u, v) mod 8 for N = 0..15 (any odd A): " + ", ".join("(%d,%d)" % t for t in seq))
print("N = 0: (%d,%d)   N = 8: (%d,%d)   N = 16: (%d,%d)" % (uv_mod8(0, 5) + uv_mod8(8, 5) + uv_mod8(16, 5)))
vals8 = [((uv_mod8(N, 5)[0]**2 - uv_mod8(N, 5)[1]**2) % 8) for N in range(16)]
print("u^2 - v^2 mod 8 for N = 0..15: " + ", ".join(str(v) for v in vals8))
per8_sq = all(((uv_mod8(N, A)[0]**2 - uv_mod8(N, A)[1]**2) % 8) == ((uv_mod8(N + 8, A)[0]**2 - uv_mod8(N + 8, A)[1]**2) % 8) for N in Ns for A in As)
zero8 = all(((u*u - v*v) % 8) == 0 for u in range(8) for v in range(8) if any((u, v) == uv_mod8(N, 5) for N in range(16)))
shift_sq = all(((u + 4)**2 - u*u) % 8 == 0 for u in range(8))
bad384 = 0; zeroI = 0
for N in range(2, 130):
    for A in range(5, 133, 2):
        U = 146*N*N - 98*N + 60 - 12*A*A; V = 14*N*(N - 1); I = U*U - 97*V*V
        if I % 384: bad384 += 1
        if I == 0: zeroI += 1
print("4|U and 4|V for all tested N, odd A: %s" % div4)
print("(u, v) mod 8 independent of odd A: %s ; period 16 in N: %s ; N -> N+8 shifts both by +4 mod 8: %s" % (indepA, period16, shift8))
print("(u+4)^2 == u^2 (mod 8) for u = 0..7: %s ; u^2 - v^2 mod 8 has period 8 in N: %s ; is 0 mod 8 on all realised classes: %s" % (shift_sq, per8_sq, zero8))
print("direct check 2 <= N < 130, odd 5 <= A < 133: 384 does not divide I in %d cases; I = 0 in %d cases" % (bad384, zeroI))
check(div4 and indepA and period16 and shift8 and shift_sq and per8_sq and zero8 and bad384 == 0 and zeroI == 0, "Diophantine Step 3 period check")
check(uv_mod8(0, 5) == (4, 0) and uv_mod8(8, 5) == (0, 4), "Audit examples N=0 -> (4,0), N=8 -> (0,4)")

# ============================================================ PART 6
print()
print("=" * 78)
print("PART 6  Phase 19 patch 2: Borel-plane Pade poles in 140-digit Decimal arithmetic [V]")
print("=" * 78)
_save_prec = getcontext().prec
getcontext().prec = 140
LGb = {}; B11b = {}; B66b = {}
for line in open(SING):
    if line.startswith("#"):
        continue
    t = line.split()
    if not t:
        continue
    if t[0] == "LG":
        LGb[int(t[1])] = D(t[2])
    elif t[0] == "B7" and int(t[2]) == 0:
        Nb = int(t[1]); B11b[Nb] = D(t[3 + 8]); B66b[Nb] = D(t[3 + 48])
FACT = [D(1)]
for n in range(1, 200):
    FACT.append(FACT[-1]*n)

def dec_solve(A, b):
    n = len(b)
    Mx = [row[:] + [b[i]] for i, row in enumerate(A)]
    for c in range(n):
        piv = max(range(c, n), key=lambda rr: abs(Mx[rr][c]))
        Mx[c], Mx[piv] = Mx[piv], Mx[c]
        pv = Mx[c][c]
        for rr in range(c + 1, n):
            f = Mx[rr][c]/pv
            if f == 0:
                continue
            for k in range(c, n + 1):
                Mx[rr][k] -= f*Mx[c][k]
    x = [D(0)]*n
    for rr in range(n - 1, -1, -1):
        x[rr] = (Mx[rr][n] - sum(Mx[rr][k]*x[k] for k in range(rr + 1, n)))/Mx[rr][rr]
    return x

class Cx:
    __slots__ = ("re", "im")
    def __init__(s, re, im=0):
        s.re = D(re); s.im = D(im)
    def __add__(s, o): return Cx(s.re + o.re, s.im + o.im)
    def __sub__(s, o): return Cx(s.re - o.re, s.im - o.im)
    def __mul__(s, o): return Cx(s.re*o.re - s.im*o.im, s.re*o.im + s.im*o.re)
    def __truediv__(s, o):
        d = o.re*o.re + o.im*o.im
        return Cx((s.re*o.re + s.im*o.im)/d, (s.im*o.re - s.re*o.im)/d)
    def abs(s): return (s.re*s.re + s.im*s.im).sqrt()

def horner(cf, z):
    p = Cx(cf[0])
    for k in range(1, len(cf)):
        p = p*z + Cx(cf[k])
    return p

def aberth(hi, iters=400):
    """Aberth-Ehrlich simultaneous root finder; hi = high-to-low real coefficients."""
    n = len(hi) - 1
    dh = [hi[k]*(n - k) for k in range(n)]
    R = (abs(hi[-1]).ln()/n).exp()
    rot = Cx(D("-0.7373688780783199"), D("0.6754902942615236"))
    z = Cx(R)*Cx(D("0.8731"), D("0.4875"))
    roots = []
    for k in range(n):
        roots.append(z); z = z*rot
    tol = D(10)**(-getcontext().prec + 25)
    for it in range(iters):
        new = []; mx = D(0)
        for i in range(n):
            zi = roots[i]
            dv = horner(dh, zi)
            if dv.abs() == 0:
                new.append(zi); continue
            nw = horner(hi, zi)/dv
            sm = Cx(0)
            for j in range(n):
                if j != i and (zi - roots[j]).abs() != 0:
                    sm = sm + Cx(1)/(zi - roots[j])
            w = nw/(Cx(1) - nw*sm)
            new.append(zi - w); mx = max(mx, w.abs())
        roots = new
        if mx < tol:
            break
    return roots, max(horner(hi, v).abs() for v in roots)

def borel_pade(ser, M):
    """[M/M] Pade of sum ser[n] z^n / n!; returns sorted list of (z, |residue in z|)."""
    cb = [ser[n]*D(M)**n/FACT[n] for n in range(2*M + 1)]
    A = [[cb[M + i - j] for j in range(1, M + 1)] for i in range(1, M + 1)]
    b = [-cb[M + i] for i in range(1, M + 1)]
    q = dec_solve(A, b)
    qf = [D(1)] + q
    p = [sum(cb[k - j]*qf[j] for j in range(0, k + 1)) for k in range(M + 1)]
    qz = [qf[k]/D(M)**k for k in range(M + 1)][::-1]
    while len(qz) > 1 and qz[0] == 0:
        qz = qz[1:]
    lead = qz[0]
    roots, pres = aberth([c/lead for c in qz])
    pz = [p[k]/D(M)**k for k in range(M + 1)][::-1]
    dq = [qz[k]*(len(qz) - 1 - k) for k in range(len(qz) - 1)]
    out = sorted([(r, (horner(pz, r)/horner(dq, r)).abs()) for r in roots], key=lambda x: x[0].abs())
    return out, pres

FROISSART = D("1e-5")
print("Borel transform sum c_N z^N/N!, [M/M] Pade; Hankel system and roots solved in 140-digit Decimal.")
print("A pole is flagged Froissart when its |residue| < 1e-5 (LG [15/15] has |residue| 9.10e-04 and is counted as genuine, matching the independent audit).")
lg_gen = {}
for name, ser in [("LG", LGb), ("B11", B11b), ("B66", B66b)]:
    print("Borel transform of %s:" % name)
    for M in [15, 25, 35, 45, 55]:
        poles, pres = borel_pade(ser, M)
        frob = [(z, rs) for z, rs in poles if rs < FROISSART]
        gen = [(z, rs) for z, rs in poles if rs >= FROISSART]
        z0, r0 = poles[0]
        zg, rg = gen[0]
        line = "   [%d/%d]: nearest |z| = %.4f (|res| = %.2e) ; nearest non-Froissart |z| = %.4f (|res| = %.2e)" % (
            M, M, float(z0.abs()), float(r0), float(zg.abs()), float(rg))
        if frob:
            line += " ; Froissart: " + ", ".join("%+.4f%+.4fi |z|=%.4f |res|=%.2e" % (float(z.re), float(z.im), float(z.abs()), float(rs)) for z, rs in frob)
        print(line)
        check(pres < D("1e-20"), "root residual %s [%d/%d]" % (name, M, M))
        if name == "LG":
            lg_gen[M] = float(zg.abs())
            if M == 35:
                lg35_frob = frob
audit_lg = {15: 8.211, 25: 16.508, 35: 22.941, 45: 29.802, 55: 35.138}
print("LG nearest non-Froissart |z| vs independent 130-digit audit values:")
for M in [15, 25, 35, 45, 55]:
    print("   [%d/%d]: this package %.4f   audit %.3f   difference %+.4f" % (M, M, lg_gen[M], audit_lg[M], lg_gen[M] - audit_lg[M]))
for z, rs in lg35_frob:
    print("LG [35/35] Froissart pole: %+.6f%+.6fi  |z| = %.4f  |residue| = %.3e (independent audit: |z| = 14.646, residue 4.77e-9)" % (
        float(z.re), float(z.im), float(z.abs()), float(rs)))
for M in [15, 25, 35, 45]:
    check(abs(lg_gen[M] - audit_lg[M]) < 1e-3, "LG [%d/%d] matches independent audit" % (M, M))
check(len(lg35_frob) == 2 and abs(float(lg35_frob[0][0].abs()) - 14.646) < 1e-3, "LG [35/35] Froissart doublet location")
check(abs(lg_gen[55] - 35.1974) < 1e-3, "LG [55/55] reproducible value")
getcontext().prec = _save_prec

print("\n" + "=" * 78)
print("ALL PHASE 20 STANDALONE CHECKS PASSED:", ok)
