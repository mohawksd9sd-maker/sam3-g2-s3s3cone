"""SAM-3 S3S3-02 (originator: Shawn Dykes): representation theory of nearly Kahler S^3xS^3 = SU(2)^3/Delta SU(2), exact.
Irreps W = (a,b,c) of SU(2)^3 (doubled spins). Casimir in the metric of checks/s3s3_identity_Y.py (KAPPA = 1/3):
c(a,b,c) = (3/2)[a(a+2) + b(b+2) + c(c+2)]  (checked exactly below against -sum rho(X)^2 on small irreps).
Branching to H = Delta SU(2) by Clebsch-Gordan; isotropy m = 2 x adjoint (checked from adh); n_k = dim Hom_H(W, Lambda^k m (x) C).
Then: gamma multiplicity g = n2 - 2 n1 (branch count, valid for c != 12 and W != trivial; see note S3S3-03), gamma-roots
(lam+3)(lam+4) = c, integer resonances, and the arithmetic for rate 1."""
import os, sys, json, itertools, math
from fractions import Fraction as Fr
import sympy as sp
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.dirname(HERE)
sys.path.insert(0, HERE)
import s3s3_identity_Y as Y
out = dict(label="SAM-3 S3S3-02", originator="Shawn Dykes")
# ---- exact Casimir check on small irreps ----
def spin_mats(a):   # doubled spin a: rep of su(2) on C^{a+1}; returns rho(tau_x), rho(tau_y), rho(tau_z) for tau = i sigma
    j = sp.Rational(a, 2); dim = a + 1; ms = [j - k for k in range(dim)]
    Jz = sp.diag(*ms); Jp = sp.zeros(dim)
    for k in range(1, dim): Jp[k - 1, k] = sp.sqrt(j * (j + 1) - ms[k] * (ms[k] + 1))
    Jm = Jp.T; Jx = (Jp + Jm) / 2; Jy = (Jp - Jm) / (2 * sp.I)
    return [2 * sp.I * Jx, 2 * sp.I * Jy, 2 * sp.I * Jz]     # tau_x = i sigma_x -> 2i J_x etc.
def tau_coords(X2):  # X2 = 2x2 anti-Hermitian traceless = sum c_k tau_k
    return [sp.simplify(-(X2 * t).trace() / 2) for t in Y.tau]
def rho_W(abc, X6):
    mats = []; dims = [x + 1 for x in abc]; tot = sp.zeros(math.prod(dims))
    for f in range(3):
        cf = tau_coords(X6[2 * f:2 * f + 2, 2 * f:2 * f + 2]); R = spin_mats(abc[f])
        Rf = sum((cf[k] * R[k] for k in range(3)), sp.zeros(dims[f]))
        ops = [sp.eye(d) for d in dims]; ops[f] = Rf
        tot += sp.kronecker_product(sp.kronecker_product(ops[0], ops[1]), ops[2])
    return tot
def cas_formula(a, b, c): return Fr(3, 2) * (a * (a + 2) + b * (b + 2) + c * (c + 2))
cas_ok = {}
for abc in [(1, 0, 0), (2, 0, 0), (1, 1, 0), (1, 1, 2), (2, 2, 0), (3, 1, 0)]:
    Cm = -sum((rho_W(abc, X) ** 2 for X in Y.M + Y.H), sp.zeros(math.prod(x + 1 for x in abc))).applyfunc(sp.simplify)
    f = cas_formula(*abc); cas_ok[str(abc)] = bool(Cm == sp.Rational(f.numerator, f.denominator) * sp.eye(Cm.shape[0]))
out["casimir_formula_exact"] = cas_ok
# ---- isotropy rep m = 2 x adjoint: weights of the Cartan element of h on m ----
Hz = [h for h in Y.H]  # basis of h; take the one proportional to blk(tau_z,..)
hz = Y.blk(Y.tau[2], Y.tau[2], Y.tau[2])
coeff = [Y.g(h, hz) for h in Y.H]
A = sum((coeff[i] * Y.adh[i] for i in range(3)), sp.zeros(6))
ev = sorted((sp.simplify(e / sp.I) for e in A.eigenvals(multiple=True)), key=lambda x: float(x))
out["m_weights_of_tau_z_over_i"] = [str(e) for e in ev]      # expect -2,-2,0,0,2,2 -> two copies of spin 1 (doubled weights)
M_W = [-2, -2, 0, 0, 2, 2]
assert [int(e) for e in ev] == M_W
def spins_from_weights(wts):   # weights in doubled units -> dict doubled spin -> multiplicity
    from collections import Counter
    C = Counter(wts); res = {}
    top = max(wts) if wts else 0
    for s in range(top, -1, -1):
        m = C.get(s, 0) - C.get(s + 2, 0)
        if m: res[s] = m
    return res
LAMK = {}
for k in range(7):
    wts = [sum(t) for t in itertools.combinations(M_W, k)]
    LAMK[k] = spins_from_weights(wts)
out["Lambda_k_m_spins"] = {k: {str(s): m for s, m in v.items()} for k, v in LAMK.items()}
def branch(a, b, c):   # doubled spins of W restricted to the diagonal
    res = {}
    for s1 in range(abs(a - b), a + b + 1, 2):
        for s in range(abs(s1 - c), s1 + c + 1, 2): res[s] = res.get(s, 0) + 1
    return res
def homs(a, b, c):
    Bw = branch(a, b, c); return [sum(m * LAMK[k].get(s, 0) for s, m in Bw.items()) for k in range(7)]
out["dims_Lambda_k"] = [sum(m * (s + 1) for s, m in LAMK[k].items()) for k in range(7)]
assert out["dims_Lambda_k"] == [1, 6, 15, 20, 15, 6, 1]
# ---- table over sectors ----
NMAX = 16
tab = {}
for a in range(NMAX + 1):
    for b in range(a + 1):
        for c in range(b + 1):
            if a + b + c > NMAX: continue
            n = homs(a, b, c); cv = cas_formula(a, b, c)
            g = (n[2] - 2 * n[1]) if (n[0] or n[1] or n[2]) and cv not in (0, 12) else None
            lam = (-7 + math.sqrt(1 + 4 * float(cv))) / 2
            tab[f"({a},{b},{c})"] = dict(c=str(cv), homs=n, g=g, gamma_root_pos=(round(lam, 6) if lam > 0 else None))
out["sectors_sorted_a_ge_b_ge_c"] = tab
# parity: forms exist only if a+b+c even
out["odd_total_has_no_forms"] = all(all(x == 0 for x in v["homs"]) for k, v in tab.items() if sum(eval(k)) % 2)
# ---- rate 1 and integer resonances ----
# (k+3)(k+4) = (3/2) sum a(a+2)  <=>  sum (a_i+1)^2 = (2/3)(k+3)(k+4) + 3
out["rate1_possible"] = (2 * 20) % 3 == 0
res_int = []
for k in range(1, 61):
    P = (k + 3) * (k + 4)
    if (2 * P) % 3: continue
    target = 2 * P // 3 + 3
    for x in range(1, int(math.isqrt(target)) + 1):
        for y in range(1, x + 1):
            z2 = target - x * x - y * y
            if z2 < 1: continue
            z = math.isqrt(z2)
            if z * z == z2 and z <= y:
                a, b, c = x - 1, y - 1, z - 1
                if (a + b + c) % 2: continue
                n = homs(a, b, c); g = n[2] - 2 * n[1]
                res_int.append(dict(k=k, sector=[a, b, c], c=str(cas_formula(a, b, c)), homs=n, g=g))
out["integer_gamma_resonances_k_le_60"] = res_int
out["integer_resonances_with_g_pos_k_le_60"] = [(r["k"], r["sector"], r["g"]) for r in res_int if r["g"] > 0]
# lowest genuine positive gamma-roots (g > 0)
low = sorted(((v["gamma_root_pos"], k, v["g"]) for k, v in tab.items() if v["g"] and v["g"] > 0 and v["gamma_root_pos"]), key=lambda t: t[0])
out["lowest_genuine_roots"] = low[:15]
print(json.dumps({k: v for k, v in out.items() if k not in ("sectors_sorted_a_ge_b_ge_c", "integer_gamma_resonances_k_le_60")}, indent=0)[:4000])
json.dump(out, open(os.path.join(ROOT, "results", "s3s3_reptheory.json"), "w"), indent=1)
