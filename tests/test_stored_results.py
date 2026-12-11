"""Stored numerical results: predictions met, sector sets exactly as documented (doc 06)."""
import itertools, json, math, os, sys
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(ROOT, "checks"))
import s3s3_counts as C, s3s3_reptheory_core as RT
def J(f): return json.load(open(os.path.join(ROOT, "results", f)))
def lab(k): return tuple(int(x) for x in k.strip("()").split(","))
def dim(t): return math.prod(x + 1 for x in t)

def int_set():
    s = [(a, b, c) for a in range(13) for b in range(a + 1) for c in range(b + 1) if (a + b + c) % 2 == 0 and a + b + c <= 12]
    return set(s) | {p for t in s if sum(t) <= 6 for p in itertools.permutations(t)}
def gamma_set(): return {(a, b, c) for a in range(13) for b in range(a + 1) for c in range(b + 1) if (a + b + c) % 2 == 0 and a + b + c <= 12}
def seed_set(): return {(a, b, c) for a in range(0, 13, 2) for b in range(0, a + 1, 2) for c in range(0, b + 1, 2) if a + b + c <= 24}

def test_sector_sets_exact():
    assert {lab(k) for k in J("s3s3_pencil_int.json")["sectors"]} == int_set()
    assert {lab(k) for k in J("s3s3_pencil_gamma.json")["sectors"]} == gamma_set()
    d = J("s3s3_pencil_seed.json"); rec = {lab(k) for k in d["sectors"]}
    assert rec <= {t for t in seed_set() if dim(t) <= 400}
    assert {tuple(x[0]) for x in d["skipped_for_size"]} <= {t for t in seed_set() if dim(t) > 400}

def test_no_forms_entries_are_exactly_the_empty_sectors():
    for f in ("s3s3_pencil_int.json", "s3s3_pencil_gamma.json", "s3s3_pencil_seed.json"):
        for k, v in J(f)["sectors"].items():
            assert ("rates" not in v) == all(x == 0 for x in RT.homs(*lab(k))[:6]), (f, k)

def test_predictions_met():
    for m, nz in (("int", [("(4, 4, 0)", "5.000000", 1, 1)]), ("seed", [("(2, 2, 0)", "1.424429", 1, 1)])):
        s = C.summary(m)
        assert s["all_as_predicted"] and s["homs_match"] and s["H_ii_all"] and not s["grey_any"] and s["nonzero"] == nz
    s = C.summary("gamma"); assert s["all_as_predicted"] and s["H_ii_all"] and not s["grey_any"]
    g, t = C.gamma_detail()
    assert all(x[2] == x[3] == x[4] for x in g) and all(x[2] == 0 and x[3] == 0 for x in t)

def test_independent_recheck_of_flags():   # all_as_predicted recomputed here from the raw fields
    for f in ("s3s3_pencil_int.json", "s3s3_pencil_gamma.json", "s3s3_pencil_seed.json"):
        for k, v in J(f)["sectors"].items():
            if "rates" not in v: continue
            c = 1.5 * sum(x * (x + 2) for x in lab(k)); n = RT.homs(*lab(k))
            for key, r in v["rates"].items():
                lam = r.get("lam", float(key))
                root = abs((lam + 3) * (lam + 4) - c) < 1e-9
                if c in (0, 12): assert r["excess"] == r["jump"] == 0
                else: assert r["excess"] == r["jump"] == ((n[2] - 2 * n[1]) if root else 0), (f, k, key)
