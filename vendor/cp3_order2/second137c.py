"""Doc 137c - second-order survival of the allowed tip modes of the G2 cone C(CP3).
Originator: Shawn Dykes. Free, local."""
import sys, os, json, math, time
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE); sys.path.insert(0, os.path.join(HERE, "..", "cp3_mode_scan")); sys.path.insert(0, os.path.join(HERE, "..", "lib"))
import g2alg as A
import rate2_137b as R
nk = R.nk; G = nk.G; E6 = nk.E
J, OM, REO, IMO = nk.nk_structure(1)
PHI0 = A.emb(3, False) @ REO - A.emb(2, True) @ OM
_cache = {}


def theta_derivs():
    if "d" not in _cache:
        _cache["d"] = A.derivs_rich(PHI0)
    return _cache["d"]


def link_ops(V, kmax=5):
    b = {k: nk.homH(V, k) for k in range(kmax + 1)}
    d = {k: nk.dmat(V, k, b[k], b[k + 1]) for k in range(kmax)}
    return b, d


def to_hom(b, c):
    return sum(ci * B for ci, B in zip(c, b))


def proj(b, M):
    if not b: return np.zeros(0), float(np.abs(M).max())
    c = np.array([np.sum(B.conj() * M) for B in b])
    return c, float(np.abs(M - to_hom(b, c)).max())


def mode(V, b, d, lam):
    n1, n2, n3, n4 = len(b[1]), len(b[2]), len(b[3]), len(b[4])
    Z = lambda r, c: np.zeros((r, c))
    sysm = np.vstack([np.hstack([d[2], -(lam + 3) * np.eye(n3)]), np.hstack([Z(n4, n2), d[3]]),
                      np.hstack([d[1].conj().T, Z(n1, n3)]), np.hstack([-(lam + 4) * np.eye(n2), d[2].conj().T])])
    S = R.null(sysm)
    assert S.shape[1] == 1, S.shape
    c = S[:, 0]
    A2 = to_hom(b[2], c[:n2]); A3 = to_hom(b[3], c[n2:])
    return A.emb(2, True) @ A2 + A.emb(3, False) @ A3


def d_cone(d, k, lam, nb_a, nb_b):
    """cone d on k-forms of rate lam, (a in L^{k-1}, b in L^k) -> (L^k, L^{k+1}) at rate lam-1 (KL Lemma 4.38 conventions)"""
    da = d[k - 1]; db = d[k]
    return np.vstack([np.hstack([-da, (lam + k) * np.eye(nb_b)]), np.hstack([np.zeros((db.shape[0], nb_a)), db])])


def d_cone_dlam(d, k, nb_a, nb_b):
    da = d[k - 1]; db = d[k]
    return np.vstack([np.hstack([np.zeros_like(da), np.eye(nb_b)]), np.zeros((db.shape[0], nb_a + nb_b))])


def theta_prime_hom(bU, D1):
    Pa, Pb = A.split(4); cols = []
    for j in range(len(bU[2])):
        M4 = D1 @ (A.emb(2, True) @ bU[2][j]); cols.append(np.concatenate([proj(bU[3], Pa @ M4)[0], proj(bU[4], Pb @ M4)[0]]))
    for j in range(len(bU[3])):
        M4 = D1 @ (A.emb(3, False) @ bU[3][j]); cols.append(np.concatenate([proj(bU[3], Pa @ M4)[0], proj(bU[4], Pb @ M4)[0]]))
    return np.array(cols).T


def first_order_checks(V, b, d, lam, Ahat):
    f0, D1, H, _ = theta_derivs()
    Pa, Pb = A.split(4); Pa3, Pb3 = A.split(3)
    ca, ra = proj(b[3], Pa @ (D1 @ Ahat)); cb, rb = proj(b[4], Pb @ (D1 @ Ahat))
    w1 = float(np.abs(d_cone(d, 4, lam, len(b[3]), len(b[4])) @ np.concatenate([ca, cb])).max())
    c2, _ = proj(b[2], Pa3 @ Ahat); c3, _ = proj(b[3], Pb3 @ Ahat)
    closed = float(np.abs(d_cone(d, 3, lam, len(b[2]), len(b[3])) @ np.concatenate([c2, c3])).max())
    psi0 = A.Theta(PHI0)
    P7 = np.array([A.compress(np.tensordot(np.eye(7)[i], A.full(psi0, 4), axes=([0], [0])), 3) for i in range(7)])
    nrm = float(np.abs(Ahat).max())
    pi1 = float(np.abs(PHI0 @ Ahat).max()) / nrm; pi7 = float(np.abs(P7 @ Ahat).max()) / nrm
    return dict(closed_rel=closed / nrm, dTheta_prime_rel=w1 / nrm, equivariance_residual=max(ra, rb), pi1_rel=pi1, pi7_rel=pi7,
                pass_=bool(closed / nrm < 1e-8 and w1 / nrm < 1e-6 and pi1 < 1e-8 and pi7 < 1e-8))


def solvable(Mm, r):
    if np.linalg.norm(r) < 1e-14: return 0.0, 0.0
    x, *_ = np.linalg.lstsq(Mm, r, rcond=None)
    res1 = np.linalg.norm(Mm @ x - r) / np.linalg.norm(r)
    Ul, sv, _ = np.linalg.svd(Mm)
    rk = int((sv > 1e-9 * sv.max()).sum())
    res2 = np.linalg.norm(Ul[:, rk:].conj().T @ r) / np.linalg.norm(r)
    return float(res1), float(res2)


def second_order(V, Ahat, v0, lam1, n_random=3, seed=0):
    f0, D1, H, _ = theta_derivs()
    dV = V["dim"]
    Q = np.einsum('kab,ai,bj->kij', H, Ahat, Ahat, optimize=True).reshape(35, dV * dV)
    tens, dT = nk.tensor(V["f"], dV, V["f"], dV)
    irr = nk.irreps(tens, dT, G)
    w = np.kron(v0, v0); lam2 = 2 * lam1; rng = np.random.default_rng(seed); out = {}
    covered = 0.0
    for cas, S, hw in irr:
        u = S.conj().T @ w
        covered += float(np.linalg.norm(u) ** 2)
        lab = str((int(round((hw[0] + hw[1]) / 2)), int(round((hw[0] - hw[1]) / 2))))
        if np.linalg.norm(u) < 1e-10: continue
        U = nk.rep_from(tens, S); bU, dU = link_ops(U)
        Pa, Pb = A.split(4); QU = Q @ S
        s3, r3 = proj(bU[3], Pa @ QU); s4, r4 = proj(bU[4], Pb @ QU)
        n2, n3, n4 = len(bU[2]), len(bU[3]), len(bU[4])
        D3 = d_cone(dU, 3, lam2, n2, n3); D4 = d_cone(dU, 4, lam2, n3, n4); Tp = theta_prime_hom(bU, D1)
        M = np.vstack([D3, D4 @ Tp])
        rhs = np.concatenate([np.zeros(D3.shape[0]), -0.5 * D4 @ np.concatenate([s3, s4])])
        r1, r2 = solvable(M, rhs)
        teeth = [solvable(M, np.concatenate([np.zeros(D3.shape[0]), -0.5 * D4 @ (rng.normal(size=n3 + n4) + 1j * rng.normal(size=n3 + n4))]))[0]
                 for _ in range(n_random)]
        rec = dict(irrep=lab, casimir=cas, u_norm=float(np.linalg.norm(u)), source_norm=float(np.linalg.norm(rhs)), equivariance_residual=max(r3, r4),
                   residual_lstsq=r1, residual_leftnull=r2, random_source_residuals=teeth)
        if r1 > 1e-8 or r2 > 1e-8:
            Mp = np.vstack([d_cone_dlam(dU, 3, n2, n3), d_cone_dlam(dU, 4, n3, n4) @ Tp])
            big = np.vstack([np.hstack([M, Mp]), np.hstack([np.zeros_like(M), M])])
            rl1, rl2 = solvable(big, np.concatenate([rhs, np.zeros_like(rhs)]))
            rec.update(log_residual_lstsq=rl1, log_residual_leftnull=rl2)
        out[lab] = rec
    return out, covered


def run_mode(p, q, lam, label):
    V, lab, cas = R.irrep(p, q)
    b, d = link_ops(V)
    Ahat = mode(V, b, d, lam)
    v0 = R.null(np.vstack([V["f"](X) for X in R.CS]))[:, 0]
    fo = first_order_checks(V, b, d, lam, Ahat)
    so, cov = second_order(V, Ahat, v0, lam)
    return dict(label=label, irrep=str(lab), rate=lam, first_order=fo, second_order=so, v0v0_norm_covered=cov)


def ok(so): return all(r["residual_lstsq"] < 1e-8 and r["residual_leftnull"] < 1e-8 for r in so.values())
def logok(so): return all((r["residual_lstsq"] < 1e-8 and r["residual_leftnull"] < 1e-8) or
                          (r.get("log_residual_lstsq", 1) < 1e-8 and r.get("log_residual_leftnull", 1) < 1e-8) for r in so.values())


def main():
    t0 = time.time(); res = {"originator": "Shawn Dykes"}
    f0, D1, H, errs = theta_derivs()
    om2 = E6.wedge_form(OM, 2, 2) @ OM
    psiKL = -A.emb(3, True) @ IMO - A.emb(4, False) @ om2 / 2
    star3 = np.array([A.hodge(np.eye(35)[i], 3, np.eye(7)) for i in range(35)]).T
    ev = np.round(np.linalg.eigvals(np.linalg.solve(star3, D1)).real, 4)
    vals, cnt = np.unique(ev, return_counts=True); types = {float(v): int(c) for v, c in zip(vals, cnt)}
    symm = float(np.abs(H - np.transpose(H, (0, 2, 1))).max())
    e1, e2 = float(np.abs(f0 - psiKL).max()), float(np.abs(f0 + psiKL).max())
    res["C1"] = dict(Theta_phi0_minus_psiKL=e1, Theta_phi0_plus_psiKL=e2, theta_prime_types=types, step_differences=errs, hessian_symmetry=symm,
                     note="Theta(phi_C) = -psi_KL: overall orientation sign only; d Theta = 0 is unaffected",
                     pass_=bool(min(e1, e2) < 1e-10 and max(errs) < 1e-5 and types in ({1.3333: 1, 1.0: 7, -1.0: 27}, {-1.3333: 1, -1.0: 7, 1.0: 27})))
    main_mode = run_mode(0, 2, 1.0, "rate-1 squashing mode (genuine)")
    print("main", json.dumps(main_mode, default=str)[:3000], flush=True)
    Vc, _, _ = R.irrep(0, 2); mus = R.analyse(Vc, [])["mu"]
    targets = [min(mus, key=lambda m: abs(m - t)) for t in (16.753, 26.0)]
    ctrl = [run_mode(0, 2, R.lam_from_mu(mu), f"gauge control mu={mu:.6f}") for mu in targets]
    print("controls", json.dumps(ctrl, default=str)[:3000], flush=True)
    res["C0"] = dict(main=main_mode["first_order"], controls=[c["first_order"] for c in ctrl], pass_=main_mode["first_order"]["pass_"])
    res["C2"] = dict(controls=[{k: c[k] for k in ("label", "rate", "second_order", "v0v0_norm_covered")} for c in ctrl],
                     scaling="(1+t) phi_C exact: Theta''(phi,phi) = (4/9) Theta(phi), closed", pass_=bool(all(ok(c["second_order"]) for c in ctrl)))
    so = main_mode["second_order"]
    res["C3"] = dict(sectors=so, v0v0_norm_covered=main_mode["v0v0_norm_covered"], homogeneous_solvable=ok(so), log_solvable=logok(so),
                     random_sources_can_fail=any(min(r["random_source_residuals"]) > 1e-6 for r in so.values()),
                     two_ways_agree=all((r["residual_lstsq"] < 1e-8) == (r["residual_leftnull"] < 1e-8) for r in so.values()), pass_=True)
    allp = res["C0"]["pass_"] and res["C1"]["pass_"] and res["C2"]["pass_"] and res["C3"]["two_ways_agree"] and abs(main_mode["v0v0_norm_covered"] - 1) < 1e-8
    res["outcome"] = ("SURVIVES_SECOND_ORDER" if ok(so) else "SURVIVES_WITH_LOG" if logok(so) else "OBSTRUCTED_SECOND_ORDER") if allp else "UNDETERMINED"
    res["secs"] = round(time.time() - t0, 1)
    json.dump(res, open(os.path.join(HERE, "results137c.json"), "w"), indent=1, default=str)
    lines = [f"{k}: pass={res[k]['pass_']} {json.dumps({kk: vv for kk, vv in res[k].items() if kk != 'pass_'}, default=str)}" for k in ("C0", "C1", "C2", "C3")]
    lines.append(f"outcome {res['outcome']}  ({res['secs']} s)")
    open(os.path.join(HERE, "log137c.txt"), "w").write("\n".join(lines) + "\n")
    print("\n".join(lines))
    return res


if __name__ == "__main__":
    main()
