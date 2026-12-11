"""Exact arithmetic behind doc 05, each with a control that must fail."""
import json, math, os, sys
import sympy as sp
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(ROOT, "checks"))
import s3s3_reptheory_core as RT
def S(a, b, c): return a * (a + 2) + b * (b + 2) + c * (c + 2)          # Casimir = (3/2) S

def sectors_with_root(k, N=40):   # integer rate k: (k+3)(k+4) = (3/2) S  <=>  2 (k+3)(k+4) = 3 S
    return [(a, b, c) for a in range(N + 1) for b in range(a + 1) for c in range(b + 1) if 2 * (k + 3) * (k + 4) == 3 * S(a, b, c)]

def test_no_rate1_root_and_control():
    assert sectors_with_root(1) == []                 # would need S = 40/3
    assert (4, 4, 0) in sectors_with_root(5)          # control: k = 5 does have a gamma-root sector

def test_integer_roots_need_k_0_or_2_mod_3():
    for k in range(1, 61):
        if k % 3 == 1: assert sectors_with_root(k) == []

def test_integer_resonances_k_le_60_recomputed():
    out = []
    for k in range(1, 61):
        for (a, b, c) in sectors_with_root(k, 60):
            if (a + b + c) % 2: continue
            n = RT.homs(a, b, c); g = n[2] - 2 * n[1]
            if g > 0: out.append([k, [a, b, c], g])
    stored = json.load(open(os.path.join(ROOT, "results", "s3s3_reptheory.json")))["integer_resonances_with_g_pos_k_le_60"]
    assert sorted(map(str, out)) == sorted(map(str, stored)) and len(out) == 42
    assert out[0] == [5, [4, 4, 0], 1]

lam1 = (-7 + sp.sqrt(97)) / 2
def test_lambda1_is_root_of_c24_and_irrational():
    assert sp.expand((lam1 + 3) * (lam1 + 4)) == 24 and sp.Rational(3, 2) * S(2, 2, 0) == 24
    assert sp.sqrt(97).is_rational is False and sp.sqrt(100).is_rational is True     # control
    assert abs(float(lam1) - 1.424429) < 5e-7

def test_lowest_genuine_root_is_lambda1():
    tab = json.load(open(os.path.join(ROOT, "results", "s3s3_reptheory.json")))["sectors_sorted_a_ge_b_ge_c"]
    pos = {k: sp.Rational(v["c"]) for k, v in tab.items() if v["g"]}
    m = min(pos.values()); assert m == 24 and [k for k, v in pos.items() if v == m] == ["(2,2,0)"] and tab["(2,2,0)"]["g"] == 1
    assert sp.Rational(3, 2) * S(6, 0, 0) > 24       # sectors outside the table (label sum > 16, so a label >= 6) have c > 24

def test_no_level_rate_is_a_root():
    for j in range(1, 41):
        x = sp.expand((j * lam1 + 3) * (j * lam1 + 4))
        coeff = x.coeff(sp.sqrt(97))
        if j == 1: assert coeff == 0 and x == 24              # control: the seed itself is a root
        else: assert coeff != 0                               # irrational, so never (3/2) * integer
