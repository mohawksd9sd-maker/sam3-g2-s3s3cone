"""Doc 146 - all-levels argument for the formal expansion of the rate-1 squashing mode at the tip of C(CP3).
Lemma A (Kronecker log lemma), Lemma B (G2-identity compatibility), numerical check of the completeness hypothesis H per sector.
Criteria: code/all_orders/criteria146.json (committed before any code). Originator: Shawn Dykes. Free, local, light."""
import sys, os, json, math, time, pickle, itertools
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ.setdefault(_v, "2")
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "cp3_order4"))
import core137e as C
A = C.A; S2 = C.S2
E7 = A.E7 if hasattr(A, "E7") else None
WORK137E = os.environ.get("WORK137E", "/tmp/g2fc-137e-work")
PROG = "/tmp/g2fc-alllevels-progress.txt"
ZERO, NONZERO = 1e-9, 1e-6


def checkpoint(msg):
    try: open(PROG, "a").write(time.strftime("%Y-%m-%d %H:%M:%S %Z") + " " + msg + "\n")
    except OSError: pass
    print(msg, flush=True)


# ---------------- Lemma A: stacked log system for a general pencil ----------------
def stacked(P0, P1, k, fs, J):
    """P(delta) u = f on E_k: rows j: P(k) x_j + (j+1) P1 x_{j+1} = f_j (j = 0..max(J, d))"""
    Pk = P0 + k * P1; m, n = Pk.shape; d = len(fs) - 1; Q = max(J, d)
    big = np.zeros(((Q + 1) * m, (J + 1) * n), complex); rhs = np.zeros((Q + 1) * m, complex)
    for j in range(Q + 1):
        if j <= J: big[j * m:(j + 1) * m, j * n:(j + 1) * n] = Pk
        if j + 1 <= J: big[j * m:(j + 1) * m, (j + 1) * n:(j + 2) * n] = (j + 1) * P1
        if j <= d: rhs[j * m:(j + 1) * m] = fs[j]
    return big, rhs


def range_residual(big, rhs):
    if np.linalg.norm(rhs) == 0: return 0.0
    U, s, _ = np.linalg.svd(big, full_matrices=True)
    rk = int((s > 1e-10 * s.max()).sum()) if s.size else 0
    return float(np.linalg.norm(U[:, rk:].conj().T @ rhs) / np.linalg.norm(rhs))


def range_residual_many(big, R):
    """max relative residual of the columns of R after projection on range(big)"""
    if R.shape[1] == 0: return 0.0
    U, s, _ = np.linalg.svd(big, full_matrices=True)
    rk = int((s > 1e-10 * s.max()).sum()) if s.size else 0
    W = U[:, rk:].conj().T @ R
    return float(max(np.linalg.norm(W[:, i]) / max(np.linalg.norm(R[:, i]), 1e-300) for i in range(R.shape[1])))


def kronecker_pencil(blocks, rng):
    """random equivalent of a pencil with given Kronecker blocks: ('J', mu, s), ('Leps', e), ('LetaT', e), ('N', s)"""
    P0s, P1s = [], []
    for b in blocks:
        if b[0] == "J":
            _, mu, s = b; P1 = np.eye(s); P0 = -(mu * np.eye(s) + np.eye(s, k=1))
        elif b[0] == "Leps":
            e = b[1]; P0 = np.zeros((e, e + 1)); P1 = np.zeros((e, e + 1))
            for i in range(e): P1[i, i] = 1; P0[i, i + 1] = 1
        elif b[0] == "LetaT":
            e = b[1]; P0 = np.zeros((e + 1, e)); P1 = np.zeros((e + 1, e))
            for i in range(e): P1[i, i] = 1; P0[i + 1, i] = 1
        elif b[0] == "N":
            s = b[1]; P0 = np.eye(s); P1 = np.eye(s, k=1)
        P0s.append(P0); P1s.append(P1)
    from scipy.linalg import block_diag
    P0 = block_diag(*P0s); P1 = block_diag(*P1s)
    U = rng.normal(size=(P0.shape[0],) * 2); V = rng.normal(size=(P0.shape[1],) * 2)
    return U @ P0 @ V, U @ P1 @ V, U


def min_J(P0, P1, k, fs, Jmax=6, tol=1e-8):
    for J in range(Jmax + 1):
        if range_residual(*stacked(P0, P1, k, fs, J)) < tol: return J
    return None


# ---------------- forms on R^7 (complex-safe) ----------------
def fullk(form, k):
    form = np.asarray(form)
    if np.iscomplexobj(form): return A.full(form.real, k) + 1j * A.full(form.imag, k)
    return A.full(form, k)


def wedge_e(Fs, k):
    """full (k+1)-tensor of sum_m dx^m ^ F_m, F_m full k-tensors"""
    out = np.zeros((7,) * (k + 1), complex)
    for pos in range(k + 1):
        sgn = (-1) ** pos
        for m in range(7):
            idx = [slice(None)] * (k + 1); idx[pos] = m
            # place F_m on the remaining axes
            out[tuple(idx)] += sgn * Fs[m]
    return out


def iota_wedge_vol(P, F):
    """v_i = coefficient of (e_i _| P) ^ F against the coordinate volume, P full p-tensor, F full (8-p)-tensor"""
    p = P.ndim; f = F.ndim; L = "abcdefg"
    return np.einsum("i" + L[:p - 1] + "," + L[p - 1:p - 1 + f] + "," + L + "->i", P, F, C.EPS, optimize=True) / (math.factorial(p - 1) * math.factorial(f))


def n1_identity(n_jets=24, seed=0):
    rng = np.random.default_rng(seed); rows_v, rows_w = [], []; teeth = []
    for jet in range(n_jets):
        phi1 = C.PHI0 + 0.15 * rng.normal(size=35)
        cplx = jet % 2 == 1
        As = [rng.normal(size=35) + (1j * rng.normal(size=35) if cplx else 0) for _ in range(7)]
        psi1 = C.series_poly([phi1], 0)[0]
        dpsi_parts = [C.series_poly([phi1, a], 1)[1] for a in As]
        F4 = wedge_e([fullk(a, 3) for a in As], 3)             # d phi
        F5 = wedge_e([fullk(b, 4) for b in dpsi_parts], 4)     # d psi
        v = iota_wedge_vol(fullk(phi1, 3), F5); w = iota_wedge_vol(fullk(psi1, 4), F4)
        rows_v.append(v); rows_w.append(w); teeth.append(np.linalg.norm(v) / max(np.linalg.norm(F5), 1e-300))
    V = np.concatenate(rows_v); W = np.concatenate(rows_w)
    kappa = complex(np.vdot(W, V) / np.vdot(W, W))
    res = float(np.linalg.norm(V - kappa * W) / np.linalg.norm(V))
    # closed jets: A_m = d-compatible (A_m = iota-free: take a closed linear 3-form field phi = phi1 + sum x_m A_m with sum dx^m ^ A_m = 0)
    return dict(kappa=kappa, residual=res, n_jets=n_jets, teeth_min_rel_v=float(min(teeth)))


# ---------------- sectors ----------------
_D1 = None
def D1():
    global _D1
    if _D1 is None:
        f0, d1, H = pickle.load(open(os.path.join(WORK137E, "derivs.pkl"), "rb")); _D1 = d1
    return _D1


def load_ops(p, q):
    rec = pickle.load(open(os.path.join(WORK137E, f"irr_{p}_{q}.pkl"), "rb"))
    if "b" not in rec: return None
    return dict(pq=(p, q), b=rec["b"], d=rec["d"], cas=rec["cas"], dim=rec["dim"], swap=rec["swap"])


_P7 = None
def P7():
    """Lambda^5(R^7) (compressed, 21) -> R^7: v_i = (e_i _| phi_C) ^ gamma"""
    global _P7
    if _P7 is None:
        n5 = A.E7.dim[5] if hasattr(A, "E7") else 21
        Pf = fullk(C.PHI0, 3); cols = []
        for I in range(n5):
            e = np.zeros(n5); e[I] = 1; cols.append(iota_wedge_vol(Pf, A.full(e, 5)))
        _P7 = np.array(cols).T
    return _P7


def T_matrix(op):
    b = op["b"]; cols = []; worst = 0.0
    P = P7()
    for emb, Bs in ((A.emb(4, True), b[4]), (A.emb(5, False), b[5])):
        for Bm in Bs:
            Tm = P @ (emb @ Bm)
            c0, r0 = S2.proj(b[0], Tm[0:1]); c1, r1 = S2.proj(b[1], Tm[1:7])
            worst = max(worst, r0, r1); cols.append(np.concatenate([c0, c1]))
    return np.array(cols).T, worst


def pencil(op):
    b, d = op["b"], op["d"]; n2, n3, n4 = len(b[2]), len(b[3]), len(b[4])
    Tp = C.theta_prime_hom(b, D1())
    D3 = lambda lam: S2.d_cone(d, 3, lam, n2, n3)
    D4 = lambda lam: S2.d_cone(d, 4, lam, n3, n4)
    M = lambda lam: np.vstack([D3(lam), D4(lam) @ Tp])
    return D3, D4, Tp, M


def svals_rank(Mx):
    s = np.linalg.svd(Mx, compute_uv=False) if Mx.size else np.zeros(0)
    if s.size == 0 or s.max() == 0: return 0, False
    r = s / s.max(); grey = bool(((r >= ZERO) & (r <= NONZERO)).any())
    return int((r > NONZERO).sum()), grey


def leftnull(Mx):
    U, s, _ = np.linalg.svd(Mx, full_matrices=True)
    rk = int((s > ZERO * s.max()).sum()) if s.size and s.max() > 0 else 0
    return U[:, rk:].conj().T


def sector_check(op, rates_int=range(1, 13), lam_fit=(1.0, 2.37, 5.0, 7.61)):
    D3, D4, Tp, M = pencil(op); T, tres = T_matrix(op)
    # N2: constant a with a D3(lam) + T D4(lam) Tp = 0 at all lam_fit
    Lhs = np.hstack([D3(l) for l in lam_fit]); Rhs = -np.hstack([T @ D4(l) @ Tp for l in lam_fit])
    aT, *_ = np.linalg.lstsq(Lhs.T, Rhs.T, rcond=None); a = aT.T
    n2res = float(np.linalg.norm(a @ Lhs - Rhs) / max(np.linalg.norm(Rhs), 1e-300))
    nt = D3(1.0).shape[0]; nb = D4(1.0).shape[0]
    def Y(lam):
        Zt = leftnull(D3(lam)); Zb = leftnull(D4(lam))
        rows = [np.hstack([Zt, np.zeros((Zt.shape[0], nb))]), np.hstack([np.zeros((Zb.shape[0], nt)), Zb]), np.hstack([a, T])]
        return np.vstack(rows)
    out = dict(pq=str(op["pq"]), cas=op["cas"], dim=op["dim"], swap=op["swap"], T_proj_residual=tres, N2_residual=n2res,
               G2_row_norm=float(np.linalg.norm(T)), rates={})
    grey_any = False; Hi = True; Hii = True; gen_rank = None
    for lam in [k + 0.37 for k in rates_int] + list(rates_int):
        Mx = M(float(lam)); Yx = Y(float(lam))
        dimL = Mx.shape[0] - svals_rank(Mx)[0]; gM = svals_rank(Mx)[1]
        rY, gY = svals_rank(Yx)
        inside = float(np.linalg.norm(Yx @ Mx) / max(np.linalg.norm(Yx) * np.linalg.norm(Mx), 1e-300))
        LN = leftnull(Mx); rJ, gJ = svals_rank(np.vstack([LN, Yx]))
        rec = dict(dimL=dimL, rankY=rY, rank_joint=rJ, Y_in_leftnull=inside, kernel=Mx.shape[1] - svals_rank(Mx)[0], grey=bool(gM or gY or gJ))
        grey_any |= rec["grey"]
        if float(lam) != int(lam):
            gen_rank = rY if gen_rank is None else gen_rank
            if not (dimL == rY == rJ) or rY != gen_rank: Hi = False
        else:
            k = int(lam); rec["excess"] = dimL - rY
            if rY != gen_rank: Hii = False
            # N4: m(k) on degree-0 compatible sources
            Vc = np.linalg.svd(Yx)[2][rY:].conj().T if rY < Yx.shape[1] else np.zeros((Yx.shape[1], 0))
            Mp = np.vstack([S2.d_cone_dlam(op["d"], 3, len(op["b"][2]), len(op["b"][3])), S2.d_cone_dlam(op["d"], 4, len(op["b"][3]), len(op["b"][4])) @ Tp])
            P0 = Mx - k * Mp; mk = None; resJ = []
            for J in range(4):
                big, _ = stacked(P0, Mp, k, [np.zeros(Mx.shape[0])], J)
                R = np.zeros((big.shape[0], Vc.shape[1]), complex); R[:Mx.shape[0]] = Vc
                rr = range_residual_many(big, R); resJ.append(rr)
                if rr < 1e-8: mk = J; break
            rec["m"] = mk; rec["m_residuals"] = resJ
        out["rates"][str(lam)] = rec
    out.update(H_i=Hi, H_ii=Hii, grey=grey_any, generic_rankY=gen_rank)
    return out


def stage_sectors():
    fn = os.path.join("/tmp/g2fc-alllevels-work", "sectors.json")
    res = json.load(open(fn)) if os.path.exists(fn) else {}
    for q in range(0, 11):
        for p in range(0, 11 - q, 2):
            key = str((p, q))
            if key in res: continue
            op = load_ops(p, q)
            if op is None: res[key] = None; continue
            t = time.time(); r = sector_check(op); res[key] = r; json.dump(res, open(fn, "w"), default=str)
            exc = {k: v["excess"] for k, v in r["rates"].items() if "excess" in v and v["excess"]}
            ms = {k: v["m"] for k, v in r["rates"].items() if "m" in v and v["m"]}
            checkpoint(f"doc146 sector {key} cas={r['cas']:.0f}: N2={r['N2_residual']:.1e} Tproj={r['T_proj_residual']:.1e} H_i={r['H_i']} H_ii={r['H_ii']} grey={r['grey']} excess={exc} m={ms} ({time.time() - t:.0f}s)")
    checkpoint("doc146 stage sectors complete")


if __name__ == "__main__":
    cmd = sys.argv[1]
    if cmd == "n1":
        r = n1_identity(); json.dump(r, open("/tmp/g2fc-alllevels-work/n1.json", "w"), default=str); checkpoint(f"doc146 N1: {r}")
    elif cmd == "sectors": stage_sectors()


# ---------------- extra diagnostic (not pre-registered): all finite eigenvalues of each tested sector's pencil ----------------
def finite_eigs(op, n_try=3, seed=5, tol=1e-6):
    from scipy.linalg import eigvals
    D3, D4, Tp, M = pencil(op)
    M0 = M(0.0); M1 = M(1.0) - M0
    rgen = svals_rank(M(0.4321))[0]; rng = np.random.default_rng(seed); sets = []
    for _ in range(n_try):
        W = rng.normal(size=(M0.shape[0], rgen)); V = rng.normal(size=(M0.shape[1], rgen))
        ev = eigvals(-(W.T @ M0 @ V), W.T @ M1 @ V); sets.append(ev[np.isfinite(ev)])
    common = [z for z in sets[0] if all(np.min(np.abs(s - z)) < tol * max(1, abs(z)) for s in sets[1:])]
    # confirm by rank drop
    conf = []
    for z in common:
        if svals_rank(M(z))[0] < rgen: conf.append(complex(z))
    return sorted(set((round(z.real, 8), round(z.imag, 8)) for z in conf))


def stage_eigs():
    fn = os.path.join("/tmp/g2fc-alllevels-work", "eigs.json"); res = {}
    sec = json.load(open(os.path.join("/tmp/g2fc-alllevels-work", "sectors.json")))
    for key, r in sec.items():
        if r is None: continue
        p, q = eval(key); op = load_ops(p, q); ev = finite_eigs(op)
        ints = [int(round(x)) for x, y in ev if abs(y) < 1e-8 and abs(x - round(x)) < 1e-7 and round(x) >= 1]
        extra = {}
        for k in ints:
            if str(k) not in r["rates"]:
                rr = sector_check(op, rates_int=[k]); extra[str(k)] = rr["rates"][str(k)]
        res[key] = dict(eigs=ev, positive_integer_eigs=ints, extra_checks=extra)
        checkpoint(f"doc146 eigs {key}: finite eigenvalues {ev}; positive integers {ints}")
    json.dump(res, open(fn, "w"), default=str); checkpoint("doc146 stage eigs complete")


if __name__ == "__main__" and sys.argv[1] == "eigs":
    stage_eigs()


# ---------------- controls C1, C2 and assembly ----------------
def control_c1(seed=3):
    """Lemma A on a synthetic Kronecker pencil: minimal J = d + m for compatible sources, no J for incompatible ones"""
    rng = np.random.default_rng(seed); k = 3.0
    blocks = [("J", 3.0, 2), ("J", 5.0, 1), ("Leps", 1), ("LetaT", 1), ("N", 2), ("J", 3.0, 1)]
    P0, P1, U = kronecker_pencil(blocks, rng)
    Ui = np.linalg.inv(U)
    # left-null polynomial vector of the LetaT(1) block [lam; 1]: (1, -lam) on its two rows (rows 3,4 of the block-diagonal form)
    r0 = 2 + 1 + 1                         # rows before LetaT: J(2) + J(1) + Leps(1 row)
    y0 = np.zeros(P0.shape[0]); y1 = np.zeros(P0.shape[0]); y0[r0 + 1] = -0.0; y0[r0] = 1.0; y1[r0 + 1] = -1.0
    # y(lam) = e_r0 - lam e_{r0+1} in block coordinates; in original coordinates y(lam) U^{-1}
    Y0 = y0 @ Ui; Y1 = y1 @ Ui              # y(lam) = Y0 + lam Y1
    def compatible(d):
        # f = r^k sum_j L^j v_j with y(delta) f = 0: L^j: (Y0 + k Y1) v_j + (j+1) Y1 v_{j+1} = 0
        Yk = Y0 + k * Y1; vs = [None] * (d + 1)
        Nk = np.linalg.svd(Yk[None, :])[2][1:].T
        vs[d] = Nk @ rng.normal(size=Nk.shape[1])
        for j in range(d - 1, -1, -1):
            target = -(j + 1) * (Y1 @ vs[j + 1]); base = Yk / (Yk @ Yk) * target
            vs[j] = base + Nk @ rng.normal(size=Nk.shape[1])
        return vs
    out = {}
    for d in (0, 1, 2):
        out[f"compatible_d{d}"] = min_J(P0, P1, k, compatible(d))
    bad = [rng.normal(size=P0.shape[0])]
    out["incompatible"] = min_J(P0, P1, k, bad)
    out["nonresonant_k4_d1"] = min_J(P0, P1, 4.0, [v for v in compatible(1)]) if False else None
    out["expected"] = dict(m=2, compatible_d0=2, compatible_d1=3, compatible_d2=4, incompatible=None)
    out["pass_"] = bool(out["compatible_d0"] == 2 and out["compatible_d1"] == 3 and out["compatible_d2"] == 4 and out["incompatible"] is None)
    return out


def control_c2(seed=4):
    """H-check teeth: a pencil with two LetaT blocks, only one of whose left-null vectors is supplied, must be flagged"""
    rng = np.random.default_rng(seed)
    P0, P1, U = kronecker_pencil([("LetaT", 1), ("LetaT", 1), ("J", 2.0, 1), ("Leps", 2)], rng)
    Ui = np.linalg.inv(U); lam = 0.731
    y = np.zeros(P0.shape[0]); y[0] = 1.0; y[1] = -lam; Ysup = (y @ Ui)[None, :]
    Mx = P0 + lam * P1; dimL = Mx.shape[0] - svals_rank(Mx)[0]; rY = svals_rank(Ysup)[0]
    inside = float(np.linalg.norm(Ysup @ Mx))
    return dict(dimL=dimL, rankY=rY, Y_in_leftnull=inside, flagged=bool(dimL > rY), pass_=bool(dimL > rY and inside < 1e-10))


def casimir(p, q): return p * p + 4 * p + 2 * q * q + 6 * q + 2 * p * q


def assemble():
    W = "/tmp/g2fc-alllevels-work"
    n1 = json.load(open(os.path.join(W, "n1.json"))); sec = {k: v for k, v in json.load(open(os.path.join(W, "sectors.json"))).items() if v}
    eig = json.load(open(os.path.join(W, "eigs.json")))
    c1, c2 = control_c1(), control_c2()
    n2max = max(v["N2_residual"] for v in sec.values()); tmax = max(v["T_proj_residual"] for v in sec.values())
    Hi = all(v["H_i"] for v in sec.values()); Hii = all(v["H_ii"] for v in sec.values()); grey = any(v["grey"] for v in sec.values())
    res_list = {k: {r: dict(excess=x["excess"], m=x["m"]) for r, x in v["rates"].items() if "excess" in x and x["excess"]} for k, v in sec.items()}
    res_list = {k: v for k, v in res_list.items() if v}
    ms = [x["m"] for v in sec.values() for r, x in v["rates"].items() if "m" in x]
    # root structure: one pair lam+ + lam- = -7, lam+ lam- = 12 - Cas
    roots = {}
    for k, v in eig.items():
        p, q = eval(k); ev = [complex(a, b) for a, b in v["eigs"]]; cas = casimir(p, q)
        pred = [(-7 + math.sqrt(49 + 4 * (cas - 12))) / 2, (-7 - math.sqrt(49 + 4 * (cas - 12))) / 2] if 49 + 4 * (cas - 12) >= 0 else []
        roots[k] = dict(cas_formula=cas, cas_recorded=sec[k]["cas"], eigs=[[z.real, z.imag] for z in ev], predicted=pred,
                        match=bool(all(min(abs(z - w) for w in pred) < 1e-6 for z in ev) if pred and ev else (not ev)))
    cas_ok = all(abs(r["cas_formula"] - r["cas_recorded"]) < 1e-6 for r in roots.values())
    # 137b (6,0) rate-5 'genuine' mode: closed and coclosed but not in ker of the exact linearisation (see check137b)
    # log-degree recursion with the resonance data of the tested sectors (rates where all reached sectors are tested: k <= 5)
    D = {1: 0}
    for k in range(2, 6):
        dS = max(sum(D[x] for x in part) for part in partitions(k) if len(part) >= 2)
        mk = max([sec[s]["rates"][str(k)]["m"] or 0 for s in sec if sec[s]["swap"][1] if sec[s]["swap"] and str(k) in sec[s]["rates"]] + [0])
        D[k] = dS + mk
    observed = {2: 0, 3: 0, 4: 1, 5: 1}
    # reached-type sectors (p = 0 mod 4, q even): integer resonances from the (observed) root formula (lam+3)(lam+4) = Cas, k <= 60
    pred_res = sorted({(k, (p, q)) for k in range(2, 61) for q in range(0, 2 * k + 1, 2) for p in range(0, 2 * k + 1 - q, 4) if casimir(p, q) == (k + 3) * (k + 4)})
    out = dict(originator="Shawn Dykes", criteria_commit=CRIT, N1=n1, N2=dict(max_residual=n2max, T_projection_max=tmax, pass_=bool(n2max < 1e-9 and tmax < 1e-10)),
               H=dict(H_i=Hi, H_ii=Hii, grey=grey, sectors_tested=sorted(sec), rates="1..12 and k+0.37", resonances=res_list, m_values=sorted(set(m for m in ms if m is not None)),
                      m_none=any(m is None for m in ms)),
               C1=c1, C2=c2, root_structure=dict(per_sector=roots, all_match=all(r["match"] for r in roots.values()), casimir_formula_ok=cas_ok),
               log_degree=dict(bound_D=D, observed=observed, floor_k_over_4={k: k // 4 for k in D}, bound_ok=all(D[k] >= observed[k] for k in observed),
                               floor_ok_k_le_5=all(D[k] <= k // 4 for k in D)),
               predicted_integer_resonances_reached_type=[dict(k=k, pq=str(pq)) for k, pq in pred_res])
    checks = dict(N1=bool(n1["residual"] < 1e-10 and n1["teeth_min_rel_v"] > 1e-3), N2=out["N2"]["pass_"], H=bool(Hi and Hii and not grey and not out["H"]["m_none"]), C1=c1["pass_"], C2=c2["pass_"])
    out["checks"] = checks
    out["outcome"] = "PROVEN_CONDITIONAL_ON_H" if all(checks.values()) else "NOT_PROVEN_WITHIN_APPROACH"
    json.dump(out, open(os.path.join(HERE, "results146.json"), "w"), indent=1, default=str)
    checkpoint(f"doc146 assemble: outcome {out['outcome']} checks {checks}")
    return out


def partitions(n, m=None):
    m = n if m is None else m
    if n == 0: yield []; return
    for i in range(min(n, m), 0, -1):
        for rest in partitions(n - i, i): yield [i] + rest


CRIT = "2dbd1c7"
if __name__ == "__main__" and sys.argv[1] == "assemble":
    r = assemble(); print(json.dumps({k: r[k] for k in ("checks", "outcome", "log_degree", "C1", "C2")}, indent=1, default=str)); print(r["predicted_integer_resonances_reached_type"]); print(r["root_structure"]["all_match"], r["root_structure"]["casimir_formula_ok"])
