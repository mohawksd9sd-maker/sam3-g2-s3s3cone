
import json, os, sys, math
R = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "results")
def L(f): return json.load(open(os.path.join(R, f)))
def summary(mode):
    d = L(f"s3s3_pencil_{mode}.json"); s = d["sectors"]
    comp = {k: v for k, v in s.items() if "rates" in v}; nof = [k for k, v in s.items() if "rates" not in v]
    nz = sorted({(k, r, v2["excess"], v2["jump"]) for k, v in comp.items() for r, v2 in v["rates"].items() if v2["excess"] or v2["jump"]})
    pairs = sum(len(v["rates"]) for v in comp.values())
    n2 = max(v["N2_residual"] for v in comp.values())
    return dict(entries=len(s), computed=len(comp), no_forms=len(nof), skipped=[tuple(x[0]) for x in d.get("skipped_for_size", [])],
                pairs=pairs, nonzero=nz, all_as_predicted=d["all_as_predicted"], homs_match=all(v["homs_match"] for v in comp.values()),
                H_ii_all=all(r["H_ii"] for v in comp.values() for r in v["rates"].values()), grey_any=any(r["grey"] for v in comp.values() for r in v["rates"].values()),
                max_N2=n2, maxdim=max((math.prod(int(x)+1 for x in k.strip("()").split(",")), k) for k in comp))
def gamma_detail():
    d = L("s3s3_pencil_gamma.json")["sectors"]; gam = []; ts = []
    for k, v in d.items():
        if "rates" not in v: continue
        lab = tuple(int(x) for x in k.strip("()").split(",")); c = 1.5 * sum(x * (x + 2) for x in lab)
        for r in v["rates"].values():
            if abs((r["lam"] + 3) * (r["lam"] + 4) - c) < 1e-9: gam.append((k, r["lam"], r["excess"], r["jump"], r["predicted_excess"]))
            else: ts.append((k, r["lam"], r["excess"], r["jump"]))
    return gam, ts
if __name__ == "__main__":
    for m in ("int", "gamma", "seed"): print(m, summary(m))
    g, t = gamma_detail(); print("gamma pairs", len(g), "g>0", sum(1 for x in g if x[4]), "g=0", sum(1 for x in g if x[4] == 0), "T pairs", len(t), "T excess all 0", all(x[2] == 0 and x[3] == 0 for x in t))
    from collections import Counter; print(Counter(x[4] for x in g))
    rt = L("s3s3_reptheory.json"); tab = rt["sectors_sorted_a_ge_b_ge_c"]
    print("reptheory sectors", len(tab), "g>0", sum(1 for v in tab.values() if v["g"]), "res k<=60 g>0", len(rt["integer_resonances_with_g_pos_k_le_60"]))
