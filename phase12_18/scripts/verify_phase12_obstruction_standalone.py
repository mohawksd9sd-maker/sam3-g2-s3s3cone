#!/usr/bin/env python3
"""SAM-3 G2 cone, Phase 12 obstruction checks - standalone version.

Reproduces, from this package only (no external project files):
  1. The exact step drifts 5*lam1 - 4*sqrt(3) > 0 and 7*lam1 - 6*sqrt(3) < 0 (50-digit mpmath).
  2. The 500-step bounded-step resonance chain starting at (N, a) = (6, 6),
     with max |N_k*lam1 - r_+(a_k)| < 0.45 and min [sqrt(c_a)/|diff|]/N_k > 3.2.
  3. The residue norm law ||R_a||_2 = sqrt(c_a) = sqrt(3a(a+2)) for the linearized
     solution operator T_a(lam) = M_a(lam)^+ [0; -D_4(lam)], rebuilt directly from the
     80-digit geometry export ./geom_80d.txt (Richardson extrapolation of eps*||T(r_+ + eps)||).

Usage:  python3 verify_phase12_obstruction_standalone.py [geom_80d.txt]
Requires: Python 3, numpy, mpmath.
"""
import os
import sys
import math
import numpy as np
import mpmath as mp

mp.mp.dps = 50
HERE = os.path.dirname(os.path.abspath(__file__))
GEOM = sys.argv[1] if len(sys.argv) > 1 else os.path.join(HERE, "geom_80d.txt")

ok = True

# ---------------- 1 & 2: exact drifts and resonance chain (mpmath) ----------------
lam1 = (-mp.mpf(7) + mp.sqrt(97)) / 2
rt3 = mp.sqrt(3)
d_plus = 5 * lam1 - 4 * rt3
d_minus = 7 * lam1 - 6 * rt3
print(f"5*lam1 - 4*sqrt(3) = {mp.nstr(d_plus, 15)}  (> 0)")
print(f"7*lam1 - 6*sqrt(3) = {mp.nstr(d_minus, 15)}  (< 0)")
ok &= mp.mpf("0.19") < d_plus < mp.mpf("0.20")
ok &= mp.mpf("-0.43") < d_minus < mp.mpf("-0.42")


def r_plus_mp(a):
    return (-mp.mpf(7) + mp.sqrt(12 * (a + 1) ** 2 - 11)) / 2


N, a = 6, 6
max_abs_dist = mp.mpf(0)
min_ratio = mp.mpf(1e9)
for k in range(1, 501):
    if N * lam1 - r_plus_mp(a) <= 0:
        N += 5; a += 4
    else:
        N += 7; a += 6
    diff_new = N * lam1 - r_plus_mp(a)
    max_abs_dist = max(max_abs_dist, abs(diff_new))
    amp = mp.sqrt(3 * a * (a + 2)) / abs(diff_new)
    min_ratio = min(min_ratio, amp / N)

print(f"500-step chain (N up to {N}, a up to {a}):")
print(f"  max |N_k*lam1 - r_+(a_k)| = {mp.nstr(max_abs_dist, 10)}  (expect 0.4379358612, < 0.45)")
print(f"  min (sqrt(c_a) / |diff|) / N_k = {mp.nstr(min_ratio, 10)}  (expect 3.424847314, > 3.2)")
ok &= max_abs_dist < mp.mpf("0.45")
ok &= min_ratio > mp.mpf("3.2")
ok &= abs(max_abs_dist - mp.mpf("0.4379358612")) < mp.mpf("1e-9")
ok &= abs(min_ratio - mp.mpf("3.424847314")) < mp.mpf("1e-9")

# ---------------- 3: residue norm from geom_80d.txt (numpy float64) ----------------
lines = open(GEOM).read().split("\n")
mats = {}
i = 0
while i < len(lines):
    parts = lines[i].split()
    i += 1
    if not parts:
        continue
    tag = parts[0]
    if tag in ("Tp_REF", "Tp_0") or tag.startswith(("D0_", "D1_", "D2_", "d0_")):
        r, c = map(int, lines[i].split()); i += 1
        M = np.zeros((r, c), complex)
        for rr in range(r):
            for cc in range(c):
                re_, im_ = lines[i].split(); i += 1
                M[rr, cc] = complex(float(re_), float(im_))
        mats[tag] = M


def sector_blocks(a):
    """d_a[k] = D0_k + r1 D1_k + r2 D2_k, r1 = sqrt((A^2-1)/3), r2 = sqrt(2(A^2-4)/5), A = a+1."""
    A = float(a + 1)
    r1 = math.sqrt((A * A - 1) / 3)
    r2 = math.sqrt(2 * (A * A - 4) / 5)
    return [mats[f"D0_{k}"] + r1 * mats[f"D1_{k}"] + r2 * mats[f"D2_{k}"] for k in range(5)]


def d_cone(d, k, lam, n_prev, n_curr):
    dk = d[k]
    n_next = dk.shape[0]
    M = np.zeros((n_curr + n_next, n_prev + n_curr), complex)
    if k >= 1:
        M[:n_curr, :n_prev] = -d[k - 1]
    for r in range(n_curr):
        M[r, n_prev + r] = lam + k
    M[n_curr:, n_prev:] = dk
    return M


print("\n=== Residue norm ||R_a||_2 vs sqrt(c_a) = sqrt(3a(a+2)), rebuilt from geom_80d.txt ===")
max_rel = 0.0
for a in (2, 4, 6, 8, 10, 14, 20, 30, 38, 50, 100):
    d = sector_blocks(a)
    Tp = mats["Tp_REF"]
    rp = (-7.0 + math.sqrt(1.0 + 12.0 * a * (a + 2))) / 2.0
    vals = []
    for eps in (1e-5, 2e-5):
        lam = rp + eps
        D3 = d_cone(d, 3, lam, 5, 8)
        D4 = d_cone(d, 4, lam, 8, 5)
        M = np.vstack([D3, D4 @ Tp])
        T = np.linalg.pinv(M, rcond=1e-12)[:, D3.shape[0]:] @ (-D4)
        vals.append(eps * np.linalg.svd(T, compute_uv=False)[0])
    res = 2 * vals[0] - vals[1]
    exact = math.sqrt(3.0 * a * (a + 2))
    err = abs(res - exact) / exact
    max_rel = max(max_rel, err)
    print(f"  a={a:3d}: ||R_a||_2={res:12.7f}  sqrt(c_a)={exact:12.7f}  rel_err={err:.2e}")

print(f"\nMAX RELATIVE ERROR across a=2..100: {max_rel:.2e}  (threshold 1e-8)")
ok &= max_rel < 1e-8

print("\nALL PHASE 12 STANDALONE OBSTRUCTION CHECKS PASSED." if ok else "\nPHASE 12 STANDALONE CHECKS FAILED.")
sys.exit(0 if ok else 1)
