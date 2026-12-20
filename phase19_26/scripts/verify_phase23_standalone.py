#!/usr/bin/env python3
"""
Phase 23 Standalone Verification Script — SAM-3 Open Problem C
==============================================================
Verifies every analytic constant, inequality, exact algebraic identity,
quadratic Newton convergence table (S^1 and S^3), and full 35-component G_2
principal-symbol check reported in REPORT_PHASE23_OPEN_PROBLEM_C.md.

Zero external dependencies beyond Python standard library + numpy.
"""

import os
import math
import time
from decimal import Decimal, getcontext
from itertools import combinations
import numpy as np

t0 = time.time()
all_ok = True

def check(name, cond, detail=""):
    global all_ok
    status = "PASS" if cond else "FAIL"
    if not cond:
        all_ok = False
    print(f"  [{status}] {name}" + (f" ({detail})" if detail else ""))


print("=" * 72)
print("PART 1: Lemma C (Stretched-Exponential Bryuno Chain) & Theorem 3 Constants")
print("=" * 72)

# 1a. Exact C_str constants for S^3 (c_sep = 0.21) and S^1 (c_sep = 0.23)
geom_sum_12 = 1.0 / (1.0 - 2.0 ** (-1.0 / 12.0))
C_str_S3 = (2.0 * math.log(2.0) / math.sqrt(0.21)) * geom_sum_12
C_str_S1 = (2.0 * math.log(2.0) / math.sqrt(0.23)) * geom_sum_12
print(f"  sum_{{p>=0}} 2^(-p/12) = {geom_sum_12:.6f}")
print(f"  C_str (S^3, c_sep=0.21) = {C_str_S3:.6f}")
print(f"  C_str (S^1, c_sep=0.23) = {C_str_S1:.6f}")
check("C_str_S3 < 54.0", C_str_S3 < 54.0, f"{C_str_S3:.6f}")
check("C_str_S1 < 52.0", C_str_S1 < 52.0, f"{C_str_S1:.6f}")

# 1b. AM-GM stretched-exponential sum bound:
#     sum_{r=0}^inf exp(-2^r A - 2^{-r} B) <= 2 exp(-sqrt(A*B)) for A >= 4, B > 0
max_ratio = 0.0
for A in [4.0, 10.0, 50.0, 200.0]:
    for B in [0.01, 0.1, 1.0, 10.0, 100.0, 1000.0]:
        lhs = sum(math.exp(-(2**r) * A - (2**(-r)) * B) for r in range(60) if (2**r)*A < 700)
        rhs = 2.0 * math.exp(-math.sqrt(A * B))
        if rhs > 0:
            max_ratio = max(max_ratio, lhs / rhs)
check("AM-GM stretched-exp sum <= 2*exp(-sqrt(AB))", max_ratio <= 1.0, f"max lhs/rhs = {max_ratio:.6e}")

# 1c. Chain composition sum: sum_{j=1}^inf exp(-c_tilde * sqrt(j)) < 1/4 for c_tilde = 6.0
c_tilde = 6.0
tail_sum = sum(math.exp(-c_tilde * math.sqrt(j)) for j in range(1, 5000))
check("sum_{j>=1} exp(-6*sqrt(j)) < 1/4", tail_sum < 0.25, f"sum = {tail_sum:.6e}")

# 1d. Multiplier max(1/lam1, 1/sqrt(3), 1/3) < 1
lam1_f = (-7.0 + math.sqrt(97.0)) / 2.0
max_mult = max(1.0 / lam1_f, 1.0 / math.sqrt(3.0), 1.0 / 3.0)
check("max(1/lam1, 1/sqrt(3), 1/3) < 1", max_mult < 1.0, f"max = {max_mult:.6f}")

# 1e. Verify quadratic Newton recurrence:
#     eps_{k+1} = A * 2^{18k} * eps_k^2  (with A = C_N * delta_0^{-18})
#     With eps_0 = eta / (A * 2^{18}) (0 < eta <= 1/2), exact induction gives
#     eps_k <= eps_0 * 2^{-18k} * eta^{2^k - 1} for all k >= 0!
C_N = 1e12
d0_val = 0.1
A_N = C_N * (d0_val ** -18)
eta = 0.5
log_eps0 = math.log(eta) - math.log(A_N) - 18.0 * math.log(2.0)
rec_ok = True
log_ek = log_eps0
for k in range(10):
    log_ek_next = math.log(A_N) + 18.0 * k * math.log(2.0) + 2.0 * log_ek
    target = log_eps0 - 18.0 * (k + 1) * math.log(2.0) + ((2 ** (k + 1)) - 1) * math.log(eta)
    if log_ek_next > target + 1e-12:
        rec_ok = False
    log_ek = log_ek_next
check("Quadratic Newton induction eps_k <= eps_0 * 2^(-18k) * eta^(2^k-1)", rec_ok, f"log10(eps_0) = {log_eps0/math.log(10):.2f}")


print("\n" + "=" * 72)
print("PART 2: Exact Isothermal Nonlinear PDE Identity (S^1, 60-digit Decimal)")
print("=" * 72)

getcontext().prec = 60
D = Decimal
lam1 = (-D(7) + D(97).sqrt()) / D(2)

def mul_cs(A, B, pa, pb):
    out = {}
    for a1, v1 in A.items():
        if v1 == 0: continue
        for a2, v2 in B.items():
            if v2 == 0: continue
            p = v1 * v2 / D(2)
            if pa == 'c' and pb == 'c':
                out[a1+a2] = out.get(a1+a2, D(0)) + p
                out[abs(a1-a2)] = out.get(abs(a1-a2), D(0)) + p
            elif pa == 's' and pb == 's':
                out[abs(a1-a2)] = out.get(abs(a1-a2), D(0)) + p
                out[a1+a2] = out.get(a1+a2, D(0)) - p
            elif pa == 'c' and pb == 's':
                out[a1+a2] = out.get(a1+a2, D(0)) + p
                if a2 > a1: out[a2-a1] = out.get(a2-a1, D(0)) + p
                elif a1 > a2: out[a1-a2] = out.get(a1-a2, D(0)) - p
            elif pa == 's' and pb == 'c':
                out[a1+a2] = out.get(a1+a2, D(0)) + p
                if a1 > a2: out[a1-a2] = out.get(a1-a2, D(0)) + p
                elif a2 > a1: out[a2-a1] = out.get(a2-a1, D(0)) - p
    return {k: v for k, v in out.items() if v != 0}

def series_mul(A, B, N, pa='c', pb='c', startA=0, startB=0):
    out = {}
    for k in range(startA, N - startB + 1):
        if k in A and (N - k) in B:
            for a, v in mul_cs(A[k], B[N - k], pa, pb).items():
                out[a] = out.get(a, D(0)) + v
    return out

NISO = 16
u_iso_orig = {1: {2: D(1)}}
for N in range(2, NISO + 1):
    u2 = series_mul(u_iso_orig, u_iso_orig, N, 'c', 'c', 1, 1)
    u_iso_orig[N] = {}
    for a, v in u2.items():
        if v == 0: continue
        denom = (D(N)*lam1 + D(3))*(D(N)*lam1 + D(4)) - D(3*a*a)
        u_iso_orig[N][a] = (D(3*a*a) * v) / denom

U_iso = {1: {2: D(1)}}
st, tht = {}, {}
U_pows = {0: {0: {0: D(1)}}}
inv1p2U = {0: {0: D(1)}}
q_m1, invq_m1 = {}, {}
U_S, U_Th, st_S, st_Th, tht_Th = {}, {}, {}, {}, {}
exp_lst = {0: {0: D(1)}}
cos_2tht = {0: {0: D(1)}}
sin_2tht = {0: {}}
Om_inv = {0: {0: D(1)}}

def update_Upows(N):
    for m in range(1, N + 1):
        if m not in U_pows: U_pows[m] = {}
        U_pows[m][N] = series_mul(U_pows[m-1], U_iso, N, 'c', 'c', m-1, 1)

def get_fU_deg(N, exp_val):
    out = {}
    coeff = D(1)
    for m in range(1, N + 1):
        coeff = coeff * (exp_val - D(m - 1)) / D(m) * D(2)
        for a, v in U_pows[m][N].items():
            out[a] = out.get(a, D(0)) + coeff * v
    return out

for N in range(1, NISO + 1):
    if N >= 2:
        G_ser = {}
        for k in range(2, N + 1):
            g1 = series_mul(U_S, U_S, k, 'c', 'c', 1, 1)
            g2 = series_mul(U_Th, U_Th, k, 's', 's', 1, 1)
            G_ser[k] = dict(g1)
            for a, v in g2.items(): G_ser[k][a] = G_ser[k].get(a, D(0)) + D(3)*v
        term1 = series_mul(G_ser, inv1p2U, N, 'c', 'c', 2, 0)
        t2a = series_mul(st_S, U_S, N, 'c', 'c', 1, 1)
        t2b = series_mul(st_Th, U_Th, N, 's', 's', 1, 1)
        term2 = dict(t2a)
        for a, v in t2b.items(): term2[a] = term2.get(a, D(0)) + D(3)*v
        term3 = series_mul({k: Om_inv[k] for k in range(1, N)}, U_iso, N, 'c', 'c', 1, 1)
        C2 = {}
        for k in range(0, N):
            p1 = mul_cs({2: D(1)}, cos_2tht[k], 'c', 'c')
            p2 = mul_cs({2: D(1)}, sin_2tht[k], 's', 's')
            d = dict(p1)
            for a, v in p2.items(): d[a] = d.get(a, D(0)) - v
            C2[k] = d
        EC = {k: series_mul(exp_lst, C2, k, 'c', 'c', 0, 0) for k in range(0, N)}
        src_N = series_mul(Om_inv, EC, N - 1, 'c', 'c', 0, 0)
        rhs = {}
        for d, mult in [(term1, D(-1)), (term2, D(-7)), (term3, D(-12)), (src_N, D(12))]:
            for a, v in d.items(): rhs[a] = rhs.get(a, D(0)) + mult*v
        U_iso[N] = {}
        for a, v in rhs.items():
            if v == 0: continue
            denom = (D(N)*lam1 + D(3))*(D(N)*lam1 + D(4)) - D(3*a*a)
            U_iso[N][a] = v / denom

    U_S[N] = {a: D(N)*lam1*v for a, v in U_iso[N].items()}
    U_Th[N] = {a: D(-a)*v for a, v in U_iso[N].items() if a != 0}
    update_Upows(N)
    inv1p2U[N] = get_fU_deg(N, D(-1))
    q_m1[N] = get_fU_deg(N, D('0.5'))
    invq_m1[N] = get_fU_deg(N, D('-0.5'))

    rhs1 = dict(invq_m1[N])
    if N >= 2:
        for a, v in series_mul(invq_m1, tht_Th, N, 'c', 'c', 1, 1).items():
            rhs1[a] = rhs1.get(a, D(0)) + v
    rhs2 = {}
    if N >= 2:
        for a, v in series_mul(q_m1, st_Th, N, 'c', 's', 1, 1).items():
            rhs2[a] = D(-3)*v
    st[N], tht[N] = {}, {}
    for a in set(rhs1.keys()) | set(rhs2.keys()):
        r1, r2 = rhs1.get(a, D(0)), rhs2.get(a, D(0))
        det = (D(N)*lam1)**2 - D(3*a*a)
        st[N][a] = (D(N)*lam1*r1 + D(a)*r2) / det
        if a != 0: tht[N][a] = (D(3*a)*r1 + D(N)*lam1*r2) / det
    st_S[N] = {a: D(N)*lam1*v for a, v in st[N].items()}
    st_Th[N] = {a: D(-a)*v for a, v in st[N].items() if a != 0}
    tht_Th[N] = {a: D(a)*v for a, v in tht[N].items() if a != 0}

    d = {a: D(2)*v for a, v in st_S[N].items()}
    if N >= 2:
        for a, v in series_mul(st_S, st_S, N, 'c', 'c', 1, 1).items(): d[a] = d.get(a, D(0)) + v
        for a, v in series_mul(st_Th, st_Th, N, 's', 's', 1, 1).items(): d[a] = d.get(a, D(0)) + D(3)*v
    Om_inv[N] = d
    el = {}
    for k in range(1, N + 1):
        for a, v in mul_cs(st[k], exp_lst[N - k], 'c', 'c').items():
            el[a] = el.get(a, D(0)) + D(k)*lam1*v / D(N)
    exp_lst[N] = el
    c2, s2 = {}, {}
    for k in range(1, N + 1):
        for a, v in mul_cs(tht[k], sin_2tht[N - k], 's', 's').items():
            c2[a] = c2.get(a, D(0)) - D(2*k)*v / D(N)
        for a, v in mul_cs(tht[k], cos_2tht[N - k], 's', 'c').items():
            s2[a] = s2.get(a, D(0)) + D(2*k)*v / D(N)
    cos_2tht[N] = c2; sin_2tht[N] = s2

def dec_cos(x):
    x2 = x*x; s = D(1); term = D(1)
    for k in range(1, 40): term = -term*x2/D((2*k-1)*(2*k)); s += term
    return s
def dec_sin(x):
    x2 = x*x; s = x; term = x
    for k in range(1, 40): term = -term*x2/D((2*k)*(2*k+1)); s += term
    return s
def eval_c(ser, T, Th):
    return sum(T**N * sum(v*dec_cos(D(a)*Th) for a, v in d.items()) for N, d in ser.items())
def eval_s(ser, T, Th):
    return sum(T**N * sum(v*dec_sin(D(a)*Th) for a, v in d.items()) for N, d in ser.items())

T_val, Th_val = D('0.01'), D('0.7')
U_val = eval_c(U_iso, T_val, Th_val)
st_val = eval_c(st, T_val, Th_val)
tht_val = eval_s(tht, T_val, Th_val)
u_val = eval_c(u_iso_orig, T_val*(lam1*st_val).exp(), Th_val + tht_val)
iso_diff = float(abs(U_val - u_val))
print(f"  At (T, Theta) = (0.01, 0.7), N_max = {NISO}: |U(T,Th) - u(t(T,Th), th(T,Th))| = {iso_diff:.3e}")
check("Isothermal nonlinear PDE identity matches to O(T^17)", iso_diff < 1e-22, f"{iso_diff:.3e}")


print("\n" + "=" * 72)
print("PART 3: 80-Digit Quadratic Newton Iteration on Nonlinear S^1 and S^3 PDEs")
print("=" * 72)

getcontext().prec = 80
lam1_80 = (-D(7) + D(97).sqrt()) / D(2)
NMAX = 32

def mul_s1(A, B):
    out = {}
    for a1, v1 in A.items():
        if v1 == 0: continue
        for a2, v2 in B.items():
            if v2 == 0: continue
            p = v1 * v2 / D(2)
            out[a1+a2] = out.get(a1+a2, D(0)) + p
            out[abs(a1-a2)] = out.get(abs(a1-a2), D(0)) + p
    return {k: v for k, v in out.items() if v != 0}

def mul_s3(A, B):
    out = {}
    for a1, v1 in A.items():
        if v1 == 0: continue
        for a2, v2 in B.items():
            if v2 == 0: continue
            p = v1 * v2
            for c in range(abs(a1 - a2), a1 + a2 + 1, 2):
                out[c] = out.get(c, D(0)) + p
    return {k: v for k, v in out.items() if v != 0}

def ser_mul(A, B, mul_fn, maxN):
    out = {}
    for n1, d1 in A.items():
        if not d1: continue
        for n2, d2 in B.items():
            if n1 + n2 > maxN or not d2: continue
            prod = mul_fn(d1, d2)
            if not prod: continue
            tgt = out.setdefault(n1 + n2, {})
            for a, v in prod.items(): tgt[a] = tgt.get(a, D(0)) + v
    return out

def eval_F(u, model, maxN):
    mul_fn = mul_s1 if model == 'S1' else mul_s3
    u2 = ser_mul(u, u, mul_fn, maxN)
    F = {}
    for N in range(1, maxN + 1):
        d = {}
        for a in set(u.get(N, {}).keys()) | set(u2.get(N, {}).keys()):
            ca = D(3*a*a) if model == 'S1' else D(3*a*(a+2))
            lin = (D(N)*lam1_80 + D(3))*(D(N)*lam1_80 + D(4)) - ca
            val = lin * u.get(N, {}).get(a, D(0)) - ca * u2.get(N, {}).get(a, D(0))
            if model == 'S1' and N == 1 and a == 2: val -= D(12)
            if val != 0: d[a] = val
        if d: F[N] = d
    return F

def solve_L(u, rhs, model, maxN):
    mul_fn = mul_s1 if model == 'S1' else mul_s3
    h = {}
    for N in range(1, maxN + 1):
        uh_N = {}
        for k in range(1, N):
            if k in u and (N - k) in h:
                for a, v in mul_fn(u[k], h[N - k]).items():
                    uh_N[a] = uh_N.get(a, D(0)) + v
        d = {}
        for a in set(rhs.get(N, {}).keys()) | set(uh_N.keys()):
            ca = D(3*a*a) if model == 'S1' else D(3*a*(a+2))
            denom = (D(N)*lam1_80 + D(3))*(D(N)*lam1_80 + D(4)) - ca
            if denom == 0: continue
            val = (rhs.get(N, {}).get(a, D(0)) + D(2)*ca*uh_N.get(a, D(0))) / denom
            if val != 0: d[a] = val
        if d: h[N] = d
    return h

def wnorm(ser, R):
    return sum((R**N)*sum(abs(v) for v in d.values()) for N, d in ser.items())

def lead_ord(ser, R, tol=D('1e-60')):
    for N in sorted(ser.keys()):
        if (R**N) * sum(abs(v) for v in ser[N].values()) > tol:
            return N
    return None

for model, init_val, R_eval in [('S1', D(1), D('0.05')), ('S3', D(1)/D(3), D('0.05'))]:
    mul_fn = mul_s1 if model == 'S1' else mul_s3
    u_exact = {1: {2: init_val}}
    for N in range(2, NMAX + 1):
        u2_N = {}
        for k in range(1, N):
            for a, v in mul_fn(u_exact[k], u_exact[N-k]).items():
                u2_N[a] = u2_N.get(a, D(0)) + v
        u_exact[N] = {}
        for a, v in u2_N.items():
            ca = D(3*a*a) if model == 'S1' else D(3*a*(a+2))
            denom = (D(N)*lam1_80 + D(3))*(D(N)*lam1_80 + D(4)) - ca
            u_exact[N][a] = (ca * v) / denom

    u_k = {1: {2: init_val}}
    print(f"  Model {model} (NMAX={NMAX}, R={R_eval}):")
    orders = []
    final_res = None
    final_err = None
    for step in range(6):
        Fk = eval_F(u_k, model, NMAX)
        res_n = float(wnorm(Fk, R_eval))
        lo = lead_ord(Fk, R_eval)
        orders.append(lo)
        err_n = float(sum(
            (R_eval**N) * sum(abs(u_k.get(N, {}).get(a, D(0)) - u_exact.get(N, {}).get(a, D(0)))
                             for a in set(u_exact.get(N, {}).keys()) | set(u_k.get(N, {}).keys()))
            for N in range(1, NMAX + 1)
        ))
        print(f"    step {step}: lead_ord(F)={str(lo):>4s}, ||F(u_k)||_R = {res_n:.3e}, ||u_k - u_exact||_R = {err_n:.3e}")
        final_res, final_err = res_n, err_n
        if step < 5:
            negF = {N: {a: -v for a, v in d.items()} for N, d in Fk.items()}
            hk = solve_L(u_k, negF, model, NMAX)
            for N, d in hk.items():
                tgt = u_k.setdefault(N, {})
                for a, v in d.items(): tgt[a] = tgt.get(a, D(0)) + v
    check(f"{model} Newton leading order doubles 2->4->8->16->32->None", orders == [2, 4, 8, 16, 32, None], str(orders))
    check(f"{model} Newton residual < 1e-70", final_res < 1e-70, f"{final_res:.3e}")
    check(f"{model} Newton matches exact formal series < 1e-70", final_err < 1e-70, f"{final_err:.3e}")


print("\n" + "=" * 72)
print("PART 4 & 5: Full 35-Component G_2 Principal Symbol & 2D Beltrami Coefficient")
print("=" * 72)

geom_path = os.path.join(os.path.dirname(os.path.abspath(__file__)), "geom_80d.txt")
tokens = open(geom_path).read().split()
it = iter(tokens)
def next_f(): return float(next(it))
def next_i(): return int(next(it))

next(it); next_i(); PHI0 = np.array([next_f() for _ in range(35)])
next(it); next_i(); SUB3 = [next_i() for _ in range(19)]
next(it); nF3 = next_i(); F3 = [tuple(next_i() for _ in range(5)) for _ in range(nF3)]
next(it); nB = next_i()
B_sparse = [tuple(next_i() for _ in range(5)) + (next_i()/144.0,) for _ in range(nB)]
next(it); next_i()
I3 = np.zeros((35, 6, 3), dtype=int); SG3 = np.zeros((35, 6), dtype=int)
for qi in range(35):
    for oi in range(6):
        I3[qi, oi, 0] = next_i(); I3[qi, oi, 1] = next_i(); I3[qi, oi, 2] = next_i(); SG3[qi, oi] = next_i()
def read_cmat():
    r, c = next_i(), next_i()
    return np.array([[complex(next_f(), next_f()) for _ in range(c)] for _ in range(r)])

next(it); Tp_REF = read_cmat(); next(it); Tp_0 = read_cmat()
D0 = [(next(it), read_cmat())[1] for _ in range(5)]
D1 = [(next(it), read_cmat())[1] for _ in range(5)]
D2 = [(next(it), read_cmat())[1] for _ in range(5)]
d0 = [(next(it), read_cmat())[1] for _ in range(5)]
next(it); next_i(); B3_REF = np.array([read_cmat() for _ in range(13)])
next(it); next_i(); B4_REF = np.array([read_cmat() for _ in range(13)])
next(it); next_i(); B3_0 = np.array([read_cmat() for _ in range(5)])
next(it); next_i(); B4_0 = np.array([read_cmat() for _ in range(5)])
next(it); next_i(); x1 = np.array([complex(next_f(), next_f()) for _ in range(13)])

F2_IDX = list(combinations(range(7), 2))
F3_IDX = list(combinations(range(7), 3))
F4_IDX = list(combinations(range(7), 4))
F5_IDX = list(combinations(range(7), 5))
F2_MAP = {t: i for i, t in enumerate(F2_IDX)}
F4_MAP = {t: i for i, t in enumerate(F4_IDX)}
F5_MAP = {t: i for i, t in enumerate(F5_IDX)}

TRIP35 = -np.ones((7,7,7), dtype=int); TRIP35_SGN = np.zeros((7,7,7), dtype=int)
for t, (i,j,k) in enumerate(F3_IDX):
    for a,b,c,s in [(i,j,k,1),(j,k,i,1),(k,i,j,1),(j,i,k,-1),(i,k,j,-1),(k,j,i,-1)]:
        TRIP35[a,b,c] = t; TRIP35_SGN[a,b,c] = s

def compute_B_and_Theta(phi35):
    V = phi35[SUB3]
    P35 = np.zeros(35)
    for sa, i, j, k, sgn in F3:
        if i < j < k: P35[TRIP35[i,j,k]] += sgn * V[sa]
    B = np.zeros((7, 7))
    for a, b, c, i, j, val in B_sparse: B[i, j] += V[a]*V[b]*V[c]*val
    Bi = np.linalg.inv(B); detB = np.linalg.det(B); s_fac = detB**(4.0/9.0)
    P = np.zeros((7,7,7))
    for ti, (i,j,k) in enumerate(F3_IDX):
        for a,b,c,sg in [(i,j,k,1),(j,k,i,1),(k,i,j,1),(j,i,k,-1),(i,k,j,-1),(k,j,i,-1)]:
            P[a,b,c] = sg * P35[ti]
    Z = np.einsum('ia,jb,kc,abc->ijk', Bi, Bi, Bi, P)
    Z35 = np.array([Z[i,j,k] for (i,j,k) in F3_IDX])
    Cn = np.array([SG3[qi,0]*TRIP35_SGN[I3[qi,0,0],I3[qi,0,1],I3[qi,0,2]]*Z35[TRIP35[I3[qi,0,0],I3[qi,0,1],I3[qi,0,2]]] for qi in range(35)])
    return B, detB, s_fac * Cn

def jacobian_Theta(phi35, h=1e-7):
    J = np.zeros((35, 35))
    for col in range(35):
        dp = np.zeros(35); dp[col] = h
        J[:, col] = (compute_B_and_Theta(phi35 + dp)[2] - compute_B_and_Theta(phi35 - dp)[2]) / (2*h)
    return J

def perm_sign(seq):
    s = 1; arr = list(seq)
    for i in range(len(arr)):
        for j in range(i+1, len(arr)):
            if arr[i] > arr[j]: arr[i], arr[j] = arr[j], arr[i]; s = -s
    return s

def wedge_k(xi, idx_in, map_out):
    M = np.zeros((len(map_out), len(idx_in)), dtype=complex)
    for col, tup in enumerate(idx_in):
        for idx in range(7):
            if xi[idx] == 0 or idx in tup: continue
            comb = (idx,) + tup
            M[map_out[tuple(sorted(comb))], col] += xi[idx] * perm_sign(comb)
    return M

def interior_k(v, idx_in, map_out):
    M = np.zeros((len(map_out), len(idx_in)), dtype=complex)
    for col, tup in enumerate(idx_in):
        for pos, idx in enumerate(tup):
            if v[idx] == 0: continue
            rem = tup[:pos] + tup[pos+1:]
            M[map_out[rem], col] += v[idx] * ((-1)**pos)
    return M

F3_MAP = {t: i for i, t in enumerate(F3_IDX)}

# 4a. Verify weighted orthonormality and Tp_REF
J0 = jacobian_Theta(PHI0)
wts = [1.0, 3.0, 5.0]
G3_err = np.linalg.norm(sum(wts[m]*(B3_REF[:,:,m].conj() @ B3_REF[:,:,m].T) for m in range(3)) - np.eye(13))
Tp_err = np.linalg.norm(sum(wts[m]*(B4_REF[:,:,m].conj() @ J0 @ B3_REF[:,:,m].T) for m in range(3)) - Tp_REF)
check("Weighted B3_REF orthonormality", G3_err < 1e-14, f"{G3_err:.2e}")
check("Weighted B4^H J0 B3 == Tp_REF", Tp_err < 1e-8, f"{Tp_err:.2e}")

# 4b. Construct real eta1(theta) at theta = 0.7
theta = 0.7
A_val = 3; j_val = 1.0; ms = np.array([-1.0, 0.0, 1.0])
e_ang = np.exp(-4j * theta * ms); p2 = 3*ms**2 - j_val*(j_val+1)
W = np.array([
    np.sum(e_ang)/A_val,
    np.sum((2*np.sqrt(3)*ms / (A_val*np.sqrt(A_val*A_val-1)))*e_ang),
    np.sum((p2 / (np.sqrt(np.sum(p2**2))*np.sqrt(A_val)))*e_ang)
])
eta1_35 = sum(x1[i]*B3_REF[i,:,m]*W[m] for i in range(13) for m in range(3)).real

# 4c. Verify Cartan's identity iota_{g^{-1} xi}(xi ^ .) + xi ^ (iota_{g^{-1} xi} .) = g^{-1}(xi, xi) I_35
Bp_test, detBp_test, _ = compute_B_and_Theta(PHI0 + 0.15 * eta1_35)
ginv_test = np.linalg.inv((detBp_test**(-1.0/9.0)) * Bp_test)
xi_test = np.array([0.7 + 0.3j, 0, 0, 0, 0, 1j, 0], dtype=complex)
v_test = ginv_test @ xi_test
cartan_lhs = interior_k(v_test, F4_IDX, F3_MAP) @ wedge_k(xi_test, F3_IDX, F4_MAP) + \
             wedge_k(xi_test, F2_IDX, F3_MAP) @ interior_k(v_test, F3_IDX, F2_MAP)
cartan_rhs = (xi_test @ v_test) * np.eye(35)
cartan_err = np.linalg.norm(cartan_lhs - cartan_rhs)
check("Cartan identity on perturbed G_2 metric", cartan_err < 1e-14, f"{cartan_err:.2e}")

# 4d & 5. Check full 35-comp & 19-comp SUB3 principal symbol + 2D Beltrami coefficient mu(phi)
for eps in [0.0, 0.05, 0.1, 0.2]:
    phi_p = PHI0 + eps * eta1_35
    Bp, detBp, _ = compute_B_and_Theta(phi_p)
    gp = (detBp**(-1.0/9.0)) * Bp
    ginv = np.linalg.inv(gp)
    Jp = jacobian_Theta(phi_p)

    g00, g05, g55 = ginv[0,0], ginv[0,5], ginv[5,5]
    disc = g00*g55 - g05**2
    z_plus = (-1j*g05 + np.sqrt(disc)) / g00
    z_minus = (-1j*g05 - np.sqrt(disc)) / g00
    mu = (g00 - g55 + 2j*g05) / (g00 + g55 + 2.0*np.sqrt(disc))

    e0 = np.zeros(7, dtype=complex); e0[0] = 1.0
    e5 = np.zeros(7, dtype=complex); e5[5] = 1j
    A_mat = np.vstack([wedge_k(e0, F3_IDX, F4_MAP), wedge_k(e0, F4_IDX, F5_MAP) @ Jp, interior_k(ginv @ e0, F3_IDX, F2_MAP)])
    B_mat = np.vstack([wedge_k(e5, F3_IDX, F4_MAP), wedge_k(e5, F4_IDX, F5_MAP) @ Jp, interior_k(ginv @ e5, F3_IDX, F2_MAP)])
    A_sub, B_sub = A_mat[:, SUB3], B_mat[:, SUB3]

    rk35_gen = int(np.sum(np.linalg.svd(A_mat*(0.3+0.4j) + B_mat, compute_uv=False) > 1e-10))
    rk35_zp  = int(np.sum(np.linalg.svd(A_mat*z_plus + B_mat, compute_uv=False) > 1e-10))
    sv19_zp  = np.linalg.svd(A_sub*z_plus + B_sub, compute_uv=False)
    rk19_gen = int(np.sum(np.linalg.svd(A_sub*(0.3+0.4j) + B_sub, compute_uv=False) > 1e-10))
    rk19_zp  = int(np.sum(sv19_zp > 1e-10))

    min_away = 1e9
    for xr in np.linspace(-2.5, 2.5, 51):
        for xi in np.linspace(-1.5, 1.5, 31):
            z = xr + 1j*xi
            if abs(z - z_plus) < 0.15 or abs(z - z_minus) < 0.15: continue
            smin = np.linalg.svd(A_sub*z + B_sub, compute_uv=False)[-1]
            if smin < min_away: min_away = smin

    print(f"  eps={eps:.2f}: z_+={z_plus.real:.8f}{z_plus.imag:+.8f}i, |mu|={abs(mu):.6f}, "
          f"rk35={rk35_gen}->{rk35_zp}, rk19={rk19_gen}->{rk19_zp} (sv_min={sv19_zp[-1]:.2e}), min_away={min_away:.4f}")
    check(f"eps={eps:.2f} exact single-metric symbol & zero other roots",
          rk35_gen == 35 and rk35_zp == 29 and rk19_gen == 19 and rk19_zp == 17 and sv19_zp[-1] < 1e-14 and min_away > 0.10)

elapsed = time.time() - t0
print("\n" + "=" * 72)
print(f"Elapsed: {elapsed:.2f} s")
print(f"ALL PHASE 23 STANDALONE CHECKS PASSED: {all_ok}")
print("=" * 72)
if not all_ok:
    raise SystemExit(1)
