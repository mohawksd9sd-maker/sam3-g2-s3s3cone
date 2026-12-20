#!/usr/bin/env python3
"""SAM-3 G2 cone, Phase 19 -- standalone verification of Open Problem C diagnostics.

Recomputes every computed number quoted in REPORT_PHASE19_OPEN_PROBLEM_C.md:
  Part 1  Dissection of the (N=79, a=66) near-resonance in the 64-digit G2 data
  Part 2  Angular (a-) profile of ||u_N^(a)|| at fixed N = 62, 79, 96
  Part 3  kappa-tuned local 2D elliptic scalar PDE: residue floor at exact resonance
  Part 4  Diophantine lower bound |N*lam1 - r_+(a)| >= 384/(7931 N^3)
  Part 5  Borel transform and complex tau-plane Pade poles (N <= 145)
  Part 6  Degree-6 zero-offset check of <w_0(a), S_N^(a)>
  Part 7  Re-centred Taylor expansion of B11 about tau = -0.30

Usage:  OPENBLAS_NUM_THREADS=1 python3 verify_phase19_standalone.py
Requires: Python 3 and numpy only.  Reads geom_80d.txt, pole_bracket_N86.txt,
full_N100_modes.txt and sing_N145_metric.txt from the script's own directory.
"""
import os, math
from decimal import Decimal, getcontext
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
GEOM = os.path.join(HERE, "geom_80d.txt")
POLE = os.path.join(HERE, "pole_bracket_N86.txt")
MODES = os.path.join(HERE, "full_N100_modes.txt")
SING = os.path.join(HERE, "sing_N145_metric.txt")

ok = True
def check(cond, msg):
    global ok
    if not cond:
        ok = False
        print("CHECK FAILED:", msg)

lam1 = (-7.0 + math.sqrt(97.0)) / 2.0
def r_plus(a):
    return (-7.0 + math.sqrt(1.0 + 12.0 * a * (a + 2))) / 2.0

# ----------------------------------------------------------------- geometry
lines = open(GEOM).read().split("\n")
mats = {}
i = 0
while i < len(lines):
    parts = lines[i].split(); i += 1
    if not parts:
        continue
    tag = parts[0]
    if tag in ("Tp_REF",) or tag.startswith(("D0_", "D1_", "D2_")):
        r, c = map(int, lines[i].split()); i += 1
        M = np.zeros((r, c), complex)
        for rr in range(r):
            for cc in range(c):
                re_, im_ = lines[i].split(); i += 1
                M[rr, cc] = complex(float(re_), float(im_))
        mats[tag] = M

def d_blocks(a):
    A = float(a + 1)
    r1 = math.sqrt((A*A - 1)/3.0); r2 = math.sqrt(2.0*(A*A - 4)/5.0)
    return [mats["D0_%d" % k] + r1*mats["D1_%d" % k] + r2*mats["D2_%d" % k] for k in range(5)]

def d_cone(d, k, lam, n_prev, n_curr):
    dk = d[k]; n_next = dk.shape[0]
    M = np.zeros((n_curr + n_next, n_prev + n_curr), complex)
    if k >= 1:
        M[:n_curr, :n_prev] = -d[k - 1]
    for r in range(n_curr):
        M[r, n_prev + r] = lam + k
    M[n_curr:, n_prev:] = dk
    return M

def big_M(a, lam):
    d = d_blocks(a)
    return np.vstack([d_cone(d, 3, lam, 5, 8), d_cone(d, 4, lam, 8, 5) @ mats["Tp_REF"]])

def pole_vectors(a):
    d = d_blocks(a); Tp = mats["Tp_REF"]
    rp = r_plus(a); eps = 1e-6
    M = big_M(a, rp + eps)
    U, sv, Vh = np.linalg.svd(eps * np.linalg.pinv(M, rcond=1e-12))
    v0 = U[:, 0]; y0 = Vh[0].conj()
    M1 = np.zeros((20, 13), complex)
    for r in range(8):
        M1[r, 5 + r] = 1.0
    D4_1 = np.zeros((7, 13), complex)
    for r in range(5):
        D4_1[r, 8 + r] = 1.0
    M1[13:, :] = D4_1 @ Tp
    ph = np.vdot(y0, M1 @ v0)
    y0 = y0 * ph / abs(ph)
    ybot = y0[13:]
    sca = math.sqrt(3.0 * a * (a + 2))
    w0 = (d_cone(d, 4, rp, 8, 5).conj().T @ ybot) / sca
    return rp, sca, v0, y0, ybot, w0, D4_1

by_a = {}
for line in open(POLE):
    toks = line.split()
    if len(toks) != 54:
        continue
    N = int(toks[0]); a = int(toks[1])
    src = np.array([complex(float(toks[2 + 2*k]), float(toks[3 + 2*k])) for k in range(13)], complex)
    x = np.array([complex(float(toks[28 + 2*k]), float(toks[29 + 2*k])) for k in range(13)], complex)
    by_a.setdefault(a, {})[N] = (src, x)

# ============================================================ PART 1
print("=" * 78)
print("PART 1  Dissection of near-resonances in the 64-digit G2 data [V]")
print("=" * 78)
print("  N   a      Delta    ||T_a||_2  1/sig_min(M)  ||u||/||S||  |<w0,S>|/||S||  |<v0,u>|/||u||")
near = []
for a in sorted(by_a):
    rp = r_plus(a)
    for N, (S, u) in sorted(by_a[a].items()):
        Dlt = N*lam1 - rp
        if abs(Dlt) < 0.12 or (a == 66 and abs(N - 79) <= 2):
            near.append((N, a, Dlt, S, u))
id_err = 0.0
for N, a, Dlt, S, u in near:
    rp, sca, v0, y0, ybot, w0, D4_1 = pole_vectors(a)
    M = big_M(a, N*lam1)
    D4 = d_cone(d_blocks(a), 4, N*lam1, 8, 5)
    T = np.linalg.pinv(M, rcond=1e-13) @ np.vstack([np.zeros((13, 13)), -D4])
    svM = np.linalg.svd(M, compute_uv=False)
    svM = svM[svM > 1e-10]
    nT = np.linalg.svd(T, compute_uv=False)[0]
    nS = np.linalg.norm(S); nu = np.linalg.norm(u)
    if (N, a) == (79, 66):
        T79 = nT; smin79 = 1.0/svM[-1]; gain79 = nu/nS; wS79 = abs(np.vdot(w0, S))/nS; vU79 = abs(np.vdot(v0, u))/nu
    print("%3d %3d  %+10.6f  %10.2f  %12.4f  %11.6f  %14.6e  %14.6f" % (
        N, a, Dlt, nT, 1.0/svM[-1], nu/nS, abs(np.vdot(w0, S))/nS, abs(np.vdot(v0, u))/nu))
print()
print("a = 66 bracket, exact identity  <v0,u> = -(sqrt(c_a)/Delta) <w0,S> - y_bot^H D4_1 S :")
print("  N     Delta        pole term     regular term    sum = <v0,u>/||S||   |sum|/|pole|")
for N in [77, 78, 79, 80, 81]:
    a = 66
    S, u = by_a[a][N]
    rp, sca, v0, y0, ybot, w0, D4_1 = pole_vectors(a)
    Dlt = N*lam1 - rp
    nS = np.linalg.norm(S)
    tp = (-(sca/Dlt) * np.vdot(w0, S) / nS).real
    tr = (-np.vdot(ybot, D4_1 @ S) / nS).real
    ts = (np.vdot(v0, u) / nS).real
    id_err = max(id_err, abs(tp + tr - ts) / abs(ts))
    if N == 79:
        tp79, tr79, ts79 = tp, tr, ts
    print("  %2d  %+10.6f   %+12.8f   %+12.8f   %+14.8f      %.5f" % (N, Dlt, tp, tr, ts, abs(ts/tp)))
print("max relative error of the identity on this bracket: %.2e" % id_err)
check(id_err < 1e-5, "pole identity")
print("sqrt(c_66) = sqrt(3*66*68) = %.4f" % math.sqrt(3*66*68))
print("(79,66): ||T_66(79 lam1)||_2 / (||u||/||S||) = %.4e   (suppression factor)" % (T79/gain79))
print("(79,66): regular-term cancellation fraction |regular|/|pole| = %.4f" % (abs(tr79)/abs(tp79)))

# ============================================================ PART 2
print()
print("=" * 78)
print("PART 2  Angular profile ||u_N^(a)|| at fixed N [V]")
print("=" * 78)
modes = {}
for line in open(MODES):
    if line.startswith("SPEC "):
        _, Ns, as_, ns = line.split()
        modes.setdefault(int(Ns), {})[int(as_)] = float(ns)
for N in [62, 79, 96]:
    row = modes[N]
    astar = min(row, key=lambda a: abs(N*lam1 - r_plus(a)))
    print("N=%d  a*=%d  Delta=%+.6f" % (N, astar, N*lam1 - r_plus(astar)))
    for a in sorted(row):
        if abs(a - astar) <= 4 and (a - 2) in row:
            mark = "  <-- nearest to resonance" if a == astar else ""
            print("   a=%3d  ||u||=%.6e  ratio(a / a-2)=%.5f%s" % (a, row[a], row[a]/row[a-2], mark))

# ============================================================ PART 3
print()
print("=" * 78)
print("PART 3  kappa-tuned local 2D elliptic scalar PDE  (lam+3)(lam+4)u - kappa*c_a*u = kappa*c_a*u^2  [V]")
print("=" * 78)
getcontext().prec = 65
Dq = Decimal
HALF = Dq("0.5")

def rp_k(a, kappa):
    return (Dq(-7) + (Dq(1) + Dq(12*a*(a + 2))*kappa).sqrt()) * HALF

def find_k_star(N, a, guess):
    k = Dq(guess)
    for _ in range(40):
        f = Dq(N)*rp_k(2, k) - rp_k(a, k)
        df = (Dq(N)*Dq(96)/(Dq(4)*(Dq(1) + Dq(96)*k).sqrt())
              - Dq(12*a*(a + 2))/(Dq(4)*(Dq(1) + Dq(12*a*(a + 2))*k).sqrt()))
        k -= f/df
    return k

def scalar_run(kappa, NMAX, a_target, stop_at_src=False):
    """Return (u[N][a], src[N][a]) dicts up to NMAX; if stop_at_src, the last order returns its source only."""
    l1 = rp_k(2, kappa)
    u = {1: {2: Dq(1)}}
    srcs = {}
    for N in range(2, NMAX + 1):
        src = {}
        for k in range(1, N):
            for a1, v1 in u[k].items():
                for a2, v2 in u[N - k].items():
                    p = HALF*v1*v2
                    for a in (a1 + a2, abs(a1 - a2)):
                        src[a] = src.get(a, Dq(0)) + p
        srcs[N] = src
        if N == NMAX and stop_at_src:
            return l1, u, srcs
        lam = Dq(N)*l1
        uN = {}
        for a, val in src.items():
            if a == 0:
                uN[a] = Dq(0)
            else:
                ca = kappa*Dq(3*a*(a + 2))
                uN[a] = ca/((lam + 3)*(lam + 4) - ca)*val
        u[N] = uN
    return l1, u, srcs

ks79 = find_k_star(79, 66, "1.000042171612706")
print("kappa_* for exact (79,66) resonance: %s   gap = %.1e" % (format(ks79, ".30f"), Dq(79)*rp_k(2, ks79) - rp_k(66, ks79)))
print("   dk        Delta          src_79^(66)        u_79^(66)        Delta*u_79^(66)")
flo = {}
for ex in [-4, -8, -12, -16, -20, -24, -28, -32, -36]:
    k = ks79 + Dq(10)**ex
    l1, u, srcs = scalar_run(k, 79, 66)
    Dlt = Dq(79)*l1 - rp_k(66, k)
    s66 = srcs[79][66]; u66 = u[79][66]
    flo[ex] = (Dlt, s66, u66)
    print("  1e%-4d  %+.4e   %+.8e   %+.8e   %+.8e" % (ex, Dlt, s66, u66, Dlt*u66))
res_floor = flo[-36][1]
check(abs(res_floor) > Dq("1e29"), "residue floor nonzero")

print()
print("Resonant residue floor vs smooth amplitude (scalar PDE), kappa tuned per resonance:")
print("  N   a        kappa_*        |src_res|     |u_smooth|     |src_res|/|u_smooth|")
ratios = {}
for N, a, g in [(7, 6, "0.87"), (10, 8, "0.87"), (15, 14, "1.05"), (20, 16, "0.93"), (28, 24, "1.0"),
                (35, 30, "1.0"), (45, 38, "1.0"), (62, 52, "1.0"), (79, 66, "1.0")]:
    ks = find_k_star(N, a, g)
    _, _, s_res_all = scalar_run(ks, N, a, stop_at_src=True)
    s_res = s_res_all[N].get(a, Dq(0))
    kp = ks + Dq("1e-4")
    l1p, _, sp_all = scalar_run(kp, N, a, stop_at_src=True)
    s_p = sp_all[N].get(a, Dq(0))
    ca = kp*Dq(3*a*(a + 2))
    lam = Dq(N)*l1p
    den = (lam + 3)*(lam + 4) - ca
    u_sm = ca/den*s_p - ca/den*s_res
    ratios[(N, a)] = abs(s_res)/abs(u_sm)
    print(" %3d %3d   %.7f   %.6e   %.6e   %.6e" % (N, a, float(ks), abs(s_res), abs(u_sm), ratios[(N, a)]))

# ============================================================ PART 4
print()
print("=" * 78)
print("PART 4  Diophantine lower bound [P] (proof in the report) with consistency checks")
print("=" * 78)
bad = 0; zero = 0
for N in range(0, 128):
    for A in range(1, 256, 2):
        U = 146*N*N - 98*N + 60 - 12*A*A
        V = 14*N*(N - 1)
        I = U*U - 97*V*V
        if N >= 2 and I == 0:
            zero += 1
        if I % 384 != 0:
            bad += 1
print("exhaustive residue check over a full period (N mod 128, odd A mod 128): 384 does not divide I in %d cases; I = 0 in %d cases (N>=2)" % (bad, zero))
check(bad == 0 and zero == 0, "384 | I")
minratio = float("inf"); minNd = float("inf"); ncase = 0
for N in range(2, 20001):
    a_est = int(round((N*lam1 + 3.5)/math.sqrt(3.0) - 1.0))
    if a_est % 2 == 1:
        a_est += 1
    for a in range(max(4, a_est - 4), a_est + 5, 2):
        d = abs(N*lam1 - r_plus(a))
        lb = 384.0/(7931.0*N**3)
        minratio = min(minratio, d/lb)
        if a == min(range(max(4, a_est - 4), a_est + 5, 2), key=lambda b: abs(N*lam1 - r_plus(b))):
            minNd = min(minNd, N*d)
        ncase += 1
        if d < lb:
            check(False, "bound violated N=%d a=%d" % (N, a))
print("scan N = 2..20000, all even a within +-4 of the nearest: min |Delta| / [384/(7931 N^3)] = %.2f" % minratio)
print("scan N = 2..20000: min over N of  N * min_a |Delta(N,a)| = %.6f" % minNd)
print("proved constant 384/7931 = %.6f ; asymptotic constant 384/(8*lam1*28*sqrt(97)) = %.6f" % (
    384/7931, 384/(8*lam1*28*math.sqrt(97))))
b = math.sqrt(3) - 3.5
print("offset beta = sqrt(3) - 7/2 = %.6f ; r_+(a) - (sqrt(3) a + beta) at a=66: %+.6f" % (b, r_plus(66) - (math.sqrt(3)*66 + b)))

# ============================================================ PART 5
print()
print("=" * 78)
print("PART 5  Borel transform and complex tau-plane Pade poles [V]")
print("=" * 78)
LG = {}; B11 = {}; B66 = {}; B11d = {}
for line in open(SING):
    if line.startswith("#"):
        continue
    toks = line.split()
    if not toks:
        continue
    if toks[0] == "LG":
        LG[int(toks[1])] = float(toks[2])
    elif toks[0] == "B7" and int(toks[2]) == 0:
        N = int(toks[1])
        B11[N] = float(toks[3 + 8]); B66[N] = float(toks[3 + 48])
        B11d[N] = Dq(toks[3 + 8])
NMAX = max(LG)
print("loaded series up to N =", NMAX)

def pade_den_roots(c, m, n):
    c = np.array(c[:m + n + 1], dtype=np.float64)
    scale = abs(c[m + n])**(1.0/(m + n)) if abs(c[m + n]) > 0 else 1.0
    cs = np.array([c[k]/scale**k for k in range(m + n + 1)])
    A = np.zeros((n, n)); bb = np.zeros(n)
    for ii in range(1, n + 1):
        for j in range(1, n + 1):
            idx = m + ii - j
            A[ii - 1, j - 1] = cs[idx] if idx >= 0 else 0.0
        bb[ii - 1] = -cs[m + ii]
    q = np.linalg.lstsq(A, bb, rcond=1e-14)[0]
    poly = np.concatenate([[1.0], q])[::-1]
    while len(poly) > 1 and abs(poly[0]) < 1e-15:
        poly = poly[1:]
    return np.roots(poly)/scale

for name, ser in [("LG", LG), ("B11", B11), ("B66", B66)]:
    print("Borel transform of %s: nearest [M/M] Pade poles (min |z|):" % name)
    row = []
    for M in [15, 25, 35, 45, 55]:
        cb = [ser[Nn]*math.exp(Nn*math.log(float(M)) - math.lgamma(Nn + 1)) for Nn in range(2*M + 1)]
        A = np.zeros((M, M)); bb = np.zeros(M)
        for ii in range(1, M + 1):
            for j in range(1, M + 1):
                A[ii - 1, j - 1] = cb[M + ii - j]
            bb[ii - 1] = -cb[M + ii]
        q = np.linalg.lstsq(A, bb, rcond=1e-13)[0]
        poly = np.concatenate([[1.0], q])[::-1]
        while len(poly) > 1 and abs(poly[0]) < 1e-14:
            poly = poly[1:]
        rz = np.roots(poly)*float(M)
        rz = rz[np.isfinite(rz)]
        row.append((M, np.min(np.abs(rz))))
    print("   " + "   ".join("[%d/%d]: %.2f" % (M, M, v) for M, v in row))
    if name == "LG":
        lg55 = row[-1][1]
    if name == "B11":
        b55 = row[-1][1]

for name, ser in [("LG", LG), ("B11", B11), ("B66", B66)]:
    c = [ser[Nn] for Nn in range(NMAX + 1)]
    print("tau-plane [M/M] Pade poles of %s (8 nearest):" % name)
    for M in [35, 50, 65]:
        rts = sorted(pade_den_roots(c, M, M), key=lambda z: abs(z))[:8]
        print("   [%d/%d]: " % (M, M) + ", ".join("%+.5f%+.5fi" % (z.real, z.imag) for z in rts))

mode_c = {}
for line in open(MODES):
    if line.startswith("MODE "):
        toks = line.split()
        N = int(toks[1]); a = int(toks[2])
        mode_c.setdefault(a, {})[N] = float(toks[4 + 2*3])
print("tau-plane Pade poles of individual a-modes (component index 3, N <= 100), 5 nearest:")
for a in [2, 4, 6, 8]:
    c = [mode_c[a].get(Nn, 0.0) for Nn in range(101)]
    for M in [35, 45]:
        rts = sorted(pade_den_roots(c, M, M), key=lambda z: abs(z))[:5]
        print("   a=%d [%d/%d]: " % (a, M, M) + ", ".join("%+.5f%+.5fi" % (z.real, z.imag) for z in rts))

# ============================================================ PART 6
print()
print("=" * 78)
print("PART 6  Zero of the pole projection <w_0(a), S_N^(a)> vs r_+(a), by interpolation degree [V]")
print("=" * 78)
def lagrange_zero(xs, ys, x0):
    n = len(xs)
    def ev(x):
        val = 0.0; dval = 0.0
        for ii in range(n):
            li = 1.0
            for j in range(n):
                if j != ii:
                    li *= (x - xs[j])/(xs[ii] - xs[j])
            val += ys[ii]*li
            dli = 0.0
            for k in range(n):
                if k == ii:
                    continue
                pr = 1.0/(xs[ii] - xs[k])
                for j in range(n):
                    if j != ii and j != k:
                        pr *= (x - xs[j])/(xs[ii] - xs[j])
                dli += pr
            dval += ys[ii]*dli
        return val, dval
    x = x0
    for _ in range(30):
        f, df = ev(x)
        if abs(df) < 1e-30:
            break
        dx = f/df; x -= dx
        if abs(dx) < 1e-15:
            break
    return x

for a in [20, 38, 52, 66]:
    rp, sca, v0, y0, ybot, w0, D4_1 = pole_vectors(a)
    Ns = sorted(by_a[a])
    xs = [Nn*lam1 for Nn in Ns]
    ys = []; ph = None
    for Nn in Ns:
        S, _ = by_a[a][Nn]
        val = np.vdot(w0, S)/np.linalg.norm(S)
        if ph is None:
            ph = val/abs(val)
        ys.append((val/ph).real)
    out = []
    for deg in [1, 3, 5, len(Ns) - 1]:
        idx = sorted(sorted(range(len(Ns)), key=lambda q: abs(xs[q] - rp))[:deg + 1])
        rs = lagrange_zero([xs[q] for q in idx], [ys[q] for q in idx], rp)
        out.append((deg, abs(rs - rp)))
    print("a=%2d (%d points, N=%d..%d): " % (a, len(Ns), Ns[0], Ns[-1]) + "   ".join("deg=%d: |r_* - r_+| = %.3e" % t for t in out))

# ============================================================ PART 7
print()
print("=" * 78)
print("PART 7  Re-centred Taylor expansion of B11 about tau_1 = -0.30 (55-digit Decimal) [V]")
print("=" * 78)
getcontext().prec = 55
def recenter(coeffs, tc, Kmax):
    N = len(coeffs) - 1
    pw = [Dq(1)]*(N + 1)
    for j in range(1, N + 1):
        pw[j] = pw[j - 1]*tc
    out = []
    for k in range(Kmax + 1):
        s = Dq(0); bn = Dq(1)
        for Nn in range(k, N + 1):
            if Nn > k:
                bn = (bn*Nn)//(Nn - k)
            s += bn*coeffs[Nn]*pw[Nn - k]
        out.append(s)
    return out
c145 = [B11d[n] for n in range(NMAX + 1)]
c125 = c145[:126]
t1 = Dq("-0.30")
b145 = recenter(c145, t1, 50)
b125 = recenter(c125, t1, 50)
print("  k    b_k (from N<=145)        |b_k(N<=145) - b_k(N<=125)|")
for k in [0, 5, 10, 15, 20, 30, 40, 50]:
    print("  %2d   %+.12e        %.2e" % (k, b145[k], abs(b145[k] - b125[k])))

print()
print("=" * 78)
print("ALL PHASE 19 STANDALONE CHECKS PASSED:", ok)
raise SystemExit(0 if ok else 1)
