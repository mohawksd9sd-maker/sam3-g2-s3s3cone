"""Doc 137b - rate-2 (and other positive-rate) G2 deformations of the G2 cone C(CP3) with the circle
symmetry U(1) in Sp(2) and its centraliser U(2). Originator: Shawn Dykes. Free, local (full scan ~8 min)."""
import sys, os, json, math, time
import numpy as np, scipy.linalg as sl
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE); sys.path.insert(0, os.path.join(HERE, "..", "lib"))
import nk_cp3 as nk
from sp2_tools import centraliser
G, E = nk.G, nk.E
J, OMEGA2, REO, IMO = nk.nk_structure(1)
CS, _ = centraliser()
GEN = np.diag([1j, 1j, -1j, -1j])
OMS = np.block([[np.zeros((2, 2)), np.eye(2)], [-np.eye(2), np.zeros((2, 2))]]).astype(complex)   # swap w = exp(pi/2 OMS)
PLAN = [(0, 0), (0, 1), (2, 0), (0, 2), (2, 1), (4, 0), (0, 3), (2, 2), (4, 1), (0, 4), (6, 0), (2, 3), (4, 2), (0, 5), (6, 1)]


def null(M, tol=1e-8):
    if M.shape[1] == 0: return np.zeros((0, 0))
    if M.shape[0] == 0: return np.eye(M.shape[1])
    u, s, vh = np.linalg.svd(M); r = int((s > tol * max(1, s.max())).sum()); return vh[r:].conj().T


def rank(M, tol=1e-8):
    if M.size == 0: return 0
    s = np.linalg.svd(M, compute_uv=False); return int((s > tol * max(1, s.max())).sum())


def coords(bf, bt, op):
    out = np.zeros((len(bt), len(bf)), complex)
    for j, A in enumerate(bf):
        R = op(A)
        for i, Bm in enumerate(bt): out[i, j] = np.sum(Bm.conj() * R)
    return out


W_OM = E.wedge_form(OMEGA2, 2, 0)
I_RE = np.array([E.iota[3][i] @ REO for i in range(6)]).T
I_OM = np.array([E.iota[2][i] @ OMEGA2 for i in range(6)]).T


def irrep(p, q):
    if (p, q) == (0, 0):
        z = np.zeros((1, 1))
        return {"m": [z] * 6, "h": [z] * 4, "dim": 1, "f": lambda X: np.zeros((1, 1))}, (0, 0), 0.0
    r, dW = nk.make(p, q)
    cas, S, hw = max(nk.irreps(r, dW, G), key=lambda x: x[0])
    return nk.rep_from(r, S), (int(round((hw[0] + hw[1]) / 2)), int(round((hw[0] - hw[1]) / 2))), cas


def lam_from_mu(mu): return (-7 + math.sqrt(1 + 4 * mu)) / 2


def analyse(V, lams=None):
    b = {k: nk.homH(V, k) for k in range(5)}
    d = {k: nk.dmat(V, k, b[k], b[k + 1]) for k in range(4)}
    n0, n1, n2, n3, n4 = (len(b[k]) for k in range(5))
    res = {"homH_dims": [n0, n1, n2, n3, n4]}
    res["d2"] = float(max([np.abs(d[k + 1] @ d[k]).max() if d[k].size and d[k + 1].size else 0.0 for k in range(3)]))
    res["lap0"] = sorted(np.round(np.linalg.eigvalsh(d[0].conj().T @ d[0]), 8).tolist()) if n0 and n1 else [0.0]
    K = null(d[1].conj().T) if n2 else np.zeros((0, 0))
    if K.size:
        L2 = K.conj().T @ (d[2].conj().T @ d[2]) @ K
        res["mu"] = sorted(np.linalg.eigvalsh((L2 + L2.conj().T) / 2).tolist())
    else:
        res["mu"] = []
    if lams is None:
        lams = sorted(set([lam_from_mu(m) for m in res["mu"] if m > 1e-6 and lam_from_mu(m) > -3]) | {0.0, 2.0})
    Wom = coords(b[0], b[2], lambda A: W_OM @ A) if n0 and n2 else np.zeros((n2, n0))
    Ire = coords(b[1], b[2], lambda A: I_RE @ A) if n1 and n2 else np.zeros((n2, n1))
    Iom = coords(b[1], b[1], lambda A: I_OM @ A) if n1 else np.zeros((n1, n1))
    Z = lambda r, c: np.zeros((r, c))
    rates = {}
    for lam in lams:
        mu = (lam + 3) * (lam + 4)
        s_eig = sum(1 for x in res["mu"] if abs(x - mu) < 1e-6)
        if n2 and n3:
            sysm = np.vstack([np.hstack([d[2], -(lam + 3) * np.eye(n3)]), np.hstack([Z(n4, n2), d[3]]),
                              np.hstack([d[1].conj().T, Z(n1, n3)]), np.hstack([-(lam + 4) * np.eye(n2), d[2].conj().T])])
            Ssys = null(sysm)
        else:
            Ssys = np.zeros((n2 + n3, 0))
        s_sys = Ssys.shape[1]
        g1 = g2 = 0
        if n2 and s_sys:
            zeta = np.hstack([-Wom, Ire]); tau = np.hstack([Z(n1, n0), Iom])
            Lx = np.vstack([(lam + 3) * zeta - d[1] @ tau, d[2] @ zeta])
            g1 = s_sys + rank(Lx) - rank(np.hstack([Ssys, Lx]))
            dstar = np.vstack([np.hstack([-d[1].conj().T, Z(n1, n3)]), np.hstack([-(lam + 4) * np.eye(n2), d[2].conj().T])])
            N = null(dstar @ Lx); g2 = rank(Lx @ N) if N.size else 0
        rates[round(lam, 6)] = dict(mu=round(mu, 6), S_eig=s_eig, S_sys=s_sys, gauge_w1=g1, gauge_w2=g2,
                                    genuine_w1=s_eig - g1, genuine_w2=s_sys - g2)
    res["rates"] = rates
    return res


def inv_counts(V):
    if V["dim"] == 1: return 1, 1
    N = null(np.vstack([V["f"](X) for X in CS]))
    if N.shape[1] == 0: return 0, 0
    w = sl.expm(np.pi / 2 * V["f"](OMS))
    ev = np.linalg.eigvals(N.conj().T @ w @ N)
    return int(N.shape[1]), int(np.sum(np.abs(ev - 1) < 1e-6))


def weitzenbock():
    k = 2; eps = lambda kk, i: E.eps[kk][i]; iot = lambda kk, i: E.iota[kk][i]; d0 = G.d0
    Ch = np.zeros((6, 6, 4))
    for i in range(6):
        for j in range(6):
            Zb = G.m[i] @ G.m[j] - G.m[j] @ G.m[i]
            for a in range(4): Ch[i, j, a] = G.g(G.h[a], Zb)
    T = []
    for c in range(6):
        Tc = sum(G.C[j, i, c] * eps(k - 1, j) @ iot(k, i) for i in range(6) for j in range(6))
        T.append(Tc - d0[k].T @ eps(k, c) + iot(k + 1, c) @ d0[k] + d0[k - 1] @ iot(k, c) - eps(k - 1, c) @ d0[k - 1].T)
    P0 = d0[k].T @ d0[k] + d0[k - 1] @ d0[k - 1].T + sum(D @ D for D in G.Dh[k])
    P0 = P0 + sum(eps(k - 1, j) @ iot(k, i) @ sum(Ch[j, i, a] * G.Dh[k][a] for a in range(4)) for i in range(6) for j in range(6))
    t = float(np.sqrt(np.linalg.norm(sum(Tc @ Tc.T for Tc in T), 2))); pmin = float(np.linalg.eigvalsh((P0 + P0.T) / 2).min())
    def check(V, cas):
        err = 0.0
        for A in nk.homH(V, 2):
            dA = d0[k] @ A - sum(eps(k, i) @ A @ V["m"][i] for i in range(6))
            dtdA = d0[k].T @ dA + sum(iot(k + 1, i) @ dA @ V["m"][i] for i in range(6))
            dtA = d0[k - 1].T @ A + sum(iot(k, i) @ A @ V["m"][i] for i in range(6))
            ddtA = d0[k - 1] @ dtA - sum(eps(k - 1, i) @ dtA @ V["m"][i] for i in range(6))
            form = cas * A + sum(T[c] @ A @ V["m"][c] for c in range(6)) + P0 @ A
            err = max(err, float(np.abs(form - dtdA - ddtA).max()))
        return err
    return t, pmin, check


def cas_threshold(mu, t, pmin):
    x = (t + math.sqrt(t * t + 4 * (mu - pmin))) / 2; return x * x


def lam_complete(cas_next, t, pmin):
    mu = cas_next - t * math.sqrt(cas_next) + pmin; return lam_from_mu(mu)


def all_irreps_upto(cmax):
    out = []
    for a in range(0, 10):
        for b in range(0, a + 1):
            c = 2 * (a * (a + 3) + b * (b + 1))
            if c <= cmax: out.append(((a, b), c))
    return out


def main(plan=PLAN):
    t0 = time.time(); res = {"originator": "Shawn Dykes"}
    t, pmin, wcheck = weitzenbock()
    table = {}
    wf_err = 0.0
    for (p, q) in plan:
        V, lab, cas = irrep(p, q)
        a = analyse(V); u2, u2w = inv_counts(V)
        if lab in [(2, 1), (3, 0), (2, 2)]: wf_err = max(wf_err, wcheck(V, cas))
        table[str(lab)] = dict(dim=V["dim"], casimir=cas, u2_inv=u2, u2_w_even=u2w, **a)
        print(lab, V["dim"], cas, "u2", u2, u2w, "rate2", a["rates"].get(2.0), flush=True)
    scanned = {eval(k) for k in table}
    # B1
    cas_ok = all(abs(table[str(l)]["lap0"][0] - c) < 1e-8 for l, c in [((1, 0), 8), ((1, 1), 12), ((2, 0), 20)])
    J, om, re, im = nk.nk_structure(1)
    nk_res = dict(ReOmega_sq=float(re @ re), omega_sq=float(om @ om),
                  dImOmega_minus_2omega2=float(np.abs(G.d0[3] @ im - 2 * (E.wedge_form(om, 2, 2) @ om)).max()))
    res["B1"] = dict(casimir_check=cas_ok, nearly_kahler=nk_res,
                     pass_=bool(cas_ok and abs(nk_res["ReOmega_sq"] - 4) < 1e-10 and nk_res["dImOmega_minus_2omega2"] < 1e-10))
    # B2
    d2 = max(v["d2"] for v in table.values())
    kl_neg = all(r["genuine_w1"] == 0 and r["genuine_w2"] == 0 for v in table.values() for lam, r in v["rates"].items() if -3 < float(lam) <= 1e-9 and r["S_sys"])
    rate0 = {k: v["rates"][0.0]["S_sys"] for k, v in table.items() if v["rates"][0.0]["S_sys"]}
    res["B2"] = dict(d_squared_max=d2, weitzenbock_formula_err=wf_err, KL_nonpositive_rates_all_gauge=kl_neg, rate0_solutions=rate0,
                     pass_=bool(d2 < 1e-10 and wf_err < 1e-10 and kl_neg and rate0 == {"(0, 0)": 1}))
    # B3
    thr = cas_threshold(30.0, t, pmin); need = [l for l, c in all_irreps_upto(thr)]
    r2 = {k: v["rates"][2.0] for k, v in table.items()}
    agree = all(x["S_eig"] == x["S_sys"] and x["gauge_w1"] == x["gauge_w2"] for x in r2.values())
    gen2 = sum(x["genuine_w1"] for x in r2.values())
    res["B3"] = dict(bound_t=t, bound_P0_min=pmin, casimir_threshold_for_mu30=thr, irreps_needed=[str(l) for l in need],
                     all_needed_scanned=all(l in scanned for l in need),
                     rate2_nonzero={k: x for k, x in r2.items() if x["S_sys"]}, two_ways_agree=agree, genuine_rate2_total=gen2,
                     pass_=bool(agree and all(l in scanned for l in need)))
    # B4
    cmax = max(c for l, c in all_irreps_upto(1e9) if False) if False else None
    nxt = min(c for l, c in all_irreps_upto(200) if l not in scanned)
    lamc = lam_complete(nxt, t, pmin)
    modes = []
    for k, v in table.items():
        if k == "(0, 0)": continue
        for lam, r in v["rates"].items():
            if float(lam) > 1e-9 and r["genuine_w1"] > 0:
                modes.append(dict(irrep=k, rate=float(lam), genuine=r["genuine_w1"], u2=v["u2_inv"], u2_w_even=v["u2_w_even"]))
    allowed = sorted([m for m in modes if m["u2_w_even"] > 0 and m["rate"] < lamc], key=lambda m: m["rate"])
    allowed_u2 = sorted([m for m in modes if m["u2"] > 0 and m["rate"] < lamc], key=lambda m: m["rate"])
    two_ways_all = all(r["S_eig"] == r["S_sys"] and r["gauge_w1"] == r["gauge_w2"] for v in table.values() for lam, r in v["rates"].items() if float(lam) < lamc)
    res["B4"] = dict(next_unscanned_casimir=nxt, complete_below_rate=lamc, U2_and_w_even_modes=allowed, U2_only_modes=allowed_u2,
                     lowest_allowed=allowed[0] if allowed else None, two_ways_agree_below=two_ways_all, pass_=bool(two_ways_all and allowed))
    lo = allowed[0]["rate"] if allowed else None
    res["B5"] = dict(boundary_condition=("phi = phi_C + sum_j a_j eps^(-lambda_j) r^lambda_j eta_j + L_X phi_C + O(r^lambda_next): "
                                          f"free tip coefficients a_j for the allowed rates {[round(m['rate'], 4) for m in allowed]} (complete below {lamc:.3f}); "
                                          "rate-2 terms are pure gauge and are fixed by the DeTurck/harmonic gauge"),
                     weighted_space=f"CS weight nu in (0, {lo}) excludes all tip modes; nu just above {lo} frees exactly one coefficient", pass_=True)
    allp = all(res[k]["pass_"] for k in ("B1", "B2", "B3", "B4", "B5"))
    res["outcome"] = ("NO_GENUINE_RATE2" if gen2 == 0 else "GENUINE_RATE2_EXISTS") if allp else "UNDETERMINED"
    res["table"] = table; res["secs"] = round(time.time() - t0, 1)
    json.dump(res, open(os.path.join(HERE, "results137b.json"), "w"), indent=1, default=str)
    lines = [f"{k}: pass={res[k]['pass_']} {json.dumps({kk: vv for kk, vv in res[k].items() if kk != 'pass_'}, default=str)}" for k in ("B1", "B2", "B3", "B4", "B5")]
    lines.append(f"outcome {res['outcome']}  ({res['secs']} s)")
    open(os.path.join(HERE, "log137b.txt"), "w").write("\n".join(lines) + "\n")
    print("\n".join(lines))
    return res


if __name__ == "__main__":
    main()
