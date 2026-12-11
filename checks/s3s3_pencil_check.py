"""SAM-3 S3S3-04 (originator: Shawn Dykes): numerical pencil checks on C(S^3xS^3), using the numerical S^3xS^3 geometry of checks/s3s3_165.py
and the vendored pencil machinery (vendor/, byte-identical to the flag release code/). For each SU(2)^3 sector W = (a,b,c): build H-equivariant link operators, the rate pencil
M(lam) = [D3(lam); D4(lam) Theta'] and the identity rows Y(lam); report kernel jumps (genuine excess), H_i, H_ii, and compare with
the exact predictions of checks/s3s3_reptheory.py: excess = g = n2 - 2 n1 exactly at gamma-roots (lam+3)(lam+4) = c, else 0.
Usage: python s3s3_pencil_check.py int  -> integer rates k = 1..6, all sectors with a+b+c even and a+b+c <= 12 (sorted a>=b>=c),
                                              plus all orderings for a+b+c <= 6
       python s3s3_pencil_check.py gamma -> each sector's own positive gamma-root and T-singular rate (a+b+c even, <= 12, sorted)
       python s3s3_pencil_check.py seed -> rates j*lam1 (lam1 = (-7+sqrt97)/2, the (2,2,0) gamma-root), j = 1..6, in the sectors
                                              reached at level j from the (2,2,0) Z3-orbit (labels even, each <= 2j, sum <= 4j), dim <= DIMMAX"""
import sys, os, json, math, time
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"): os.environ.setdefault(_v, "2")
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.dirname(HERE); V = os.path.join(ROOT, "vendor")
for sub in ("lib", "cp3_order4", "cp3_order3", "cp3_order2", "cp3_mode_scan", "all_orders", "flag_tip_mode"): sys.path.insert(0, os.path.join(V, sub))
sys.path.insert(0, HERE)
import s3s3_165 as S
FL = S.FL
G = S.Geo(1.0 / 3.0); FL.G = G; FL.E = G.ext
J, OM, REO, IMO = S.nk_structure_for(G, G.ext, -1)
import core137e as C
import alllevels146 as L
A = C.A; S2 = C.S2
PHI0 = A.emb(3, False) @ REO - A.emb(2, True) @ OM
S2.PHI0 = PHI0; C.PHI0 = PHI0; S2._cache.clear()
f0, D1, Hh, errs = S2.theta_derivs(); L._D1 = D1
import importlib.util
spec = importlib.util.spec_from_file_location("RT", os.path.join(HERE, "s3s3_reptheory_core.py")); RT = importlib.util.module_from_spec(spec); spec.loader.exec_module(RT)
DIMMAX = int(os.environ.get("DIMMAX", "400"))
def prog(m): print(time.strftime("%H:%M:%S"), m, flush=True)
def build(lab):
    Vr, cas = S.irrep(*lab, G)
    b = {k: FL.homH_kron(Vr, k) for k in range(6)}; d = {k: FL.dmat(Vr, k, b[k], b[k + 1]) for k in range(5)}
    return dict(pq=lab, b=b, d=d, cas=cas, dim=Vr["dim"], swap=None)
def rate_check(op, lams, lam_fit=(1.0, 2.37, 5.0, 7.61)):
    D3, D4, Tp, M = L.pencil(op); T, tres = L.T_matrix(op)
    Lhs = np.hstack([D3(l) for l in lam_fit]); Rhs = -np.hstack([T @ D4(l) @ Tp for l in lam_fit])
    aT, *_ = np.linalg.lstsq(Lhs.T, Rhs.T, rcond=None); a = aT.T
    n2res = float(np.linalg.norm(a @ Lhs - Rhs) / max(np.linalg.norm(Rhs), 1e-300))
    nt = D3(1.0).shape[0]; nb = D4(1.0).shape[0]
    def Yr(lam):
        Zt = L.leftnull(D3(lam)); Zb = L.leftnull(D4(lam))
        return np.vstack([np.hstack([Zt, np.zeros((Zt.shape[0], nb))]), np.hstack([np.zeros((Zb.shape[0], nt)), Zb]), np.hstack([a, T])])
    gen = M(3.1416); rG = L.svals_rank(gen)[0]; kgen = gen.shape[1] - rG; rYg = L.svals_rank(Yr(3.1416))[0]
    out = dict(N2_residual=n2res, generic_kernel=kgen, generic_rankY=rYg, rates={})
    for lam in lams:
        Mx = M(lam); rM, gM = L.svals_rank(Mx); rY, gY = L.svals_rank(Yr(lam))
        out["rates"][f"{lam:.6f}"] = dict(lam=float(lam), kernel=Mx.shape[1] - rM, jump=Mx.shape[1] - rM - kgen, dimL=Mx.shape[0] - rM, rankY=rY,
                                          excess=Mx.shape[0] - rM - rY, H_ii=bool(rY == rYg), grey=bool(gM or gY))
    return out
def predicted(lab, lam, n):
    c = 1.5 * sum(x * (x + 2) for x in lab)
    if abs((lam + 3) * (lam + 4) - c) > 1e-9: return 0
    if c == 12 or c == 0: return None
    return n[2] - 2 * n[1]
mode = sys.argv[1] if len(sys.argv) > 1 else "int"
res = dict(label="SAM-3 S3S3-04", originator="Shawn Dykes", mode=mode, DIMMAX=DIMMAX, C1_theta_step_differences=[float(x) for x in errs], sectors={})
if mode == "int":
    labs = [(a, b, c) for a in range(13) for b in range(a + 1) for c in range(b + 1) if (a + b + c) % 2 == 0 and a + b + c <= 12]
    import itertools
    labs += sorted({p for t in labs if sum(t) <= 6 for p in itertools.permutations(t) if p != t})
    lams_of = lambda lab: [float(k) for k in range(1, 7)]
elif mode == "gamma":
    labs = [(a, b, c) for a in range(13) for b in range(a + 1) for c in range(b + 1) if (a + b + c) % 2 == 0 and a + b + c <= 12]
    def lams_of(lab):
        c = 1.5 * sum(x * (x + 2) for x in lab); out_ = []
        lg = (-7 + math.sqrt(1 + 4 * c)) / 2           # gamma-root
        lt = -2 + math.sqrt(1 + c / 4)                  # T-singular rate c = 4(lam+1)(lam+3)
        for l_ in (lg, lt):
            if l_ > 1e-9: out_.append(l_)
        return out_
else:
    lam1 = (-7 + math.sqrt(97)) / 2
    labs = []
    for j in range(1, 7):
        for a in range(0, 2 * j + 1, 2):
            for b in range(0, a + 1, 2):
                for c in range(0, b + 1, 2):
                    if a + b + c <= 4 * j and (a, b, c) not in labs: labs.append((a, b, c))
    lams_of = lambda lab: [j * lam1 for j in range(1, 7)]
labs.sort(key=lambda t: (sum(t), t))
outname = os.path.join(ROOT, "results", f"s3s3_pencil_{mode}.json")
if len(sys.argv) > 2:   # optional subset "a,b,c;a,b,c" (used by the tests), written to a separate *_rerun.json
    want = [tuple(int(x) for x in w.split(",")) for w in sys.argv[2].split(";")]
    labs = [l for l in labs if l in want]; outname = outname.replace(".json", "_rerun.json")
skipped = []
for lab in labs:
    dim = (lab[0] + 1) * (lab[1] + 1) * (lab[2] + 1)
    if dim > DIMMAX: skipped.append([list(lab), dim]); continue
    n_exact = RT.homs(*lab)
    if all(x == 0 for x in n_exact[:6]): res["sectors"][str(lab)] = dict(homs=n_exact, note="no equivariant forms"); continue
    t = time.time(); op = build(lab); n_num = [len(op["b"][k]) for k in range(6)]
    r = rate_check(op, lams_of(lab))
    r["homs_numeric"] = n_num; r["homs_exact"] = n_exact[:6]; r["homs_match"] = bool(n_num == n_exact[:6])
    ok = True
    for key, v in r["rates"].items():
        p = predicted(lab, v["lam"], n_exact); v["predicted_excess"] = p
        if p is not None and (v["excess"] != p or v["jump"] != p): ok = False
        if not v["H_ii"] or v["grey"]: ok = False
    r["all_as_predicted"] = ok and r["homs_match"]
    res["sectors"][str(lab)] = r
    nz = {k: (v["excess"], v["jump"]) for k, v in r["rates"].items() if v["excess"] or v["jump"]}
    prog(f"{lab} dim {dim} c {1.5*sum(x*(x+2) for x in lab):.1f} homs {n_num} match {r['homs_match']}: genKer {r['generic_kernel']} rankY {r['generic_rankY']} N2 {r['N2_residual']:.1e} nonzero (excess,jump) {nz} ok {r['all_as_predicted']} ({time.time()-t:.1f}s)")
    res["skipped_for_size"] = skipped; res["all_as_predicted"] = all(v.get("all_as_predicted", True) for v in res["sectors"].values())
    json.dump(res, open(outname, "w"), indent=1)
res["skipped_for_size"] = skipped; res["all_as_predicted"] = all(v.get("all_as_predicted", True) for v in res["sectors"].values())
json.dump(res, open(outname, "w"), indent=1)
prog(f"done: sectors {len(res['sectors'])}, skipped {len(skipped)}, all_as_predicted {res['all_as_predicted']}")
