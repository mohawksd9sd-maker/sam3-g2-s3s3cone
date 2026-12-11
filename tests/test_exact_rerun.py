"""Re-run the exact checks in a scratch copy; their outputs must equal the stored results (timing fields excepted)."""
import json, os, pytest
from conftest import ROOT, run_check
def J(root, f): return json.load(open(os.path.join(root, "results", f)))
def strip(d): return {k: v for k, v in d.items() if k != "seconds"}

@pytest.mark.parametrize("script,out", [("s3s3_identity_Y.py", "s3s3_identity_Y.json"), ("s3s3_exact_lemmaR.py", "s3s3_exact_lemmaR.json"),
                                        ("s3s3_reptheory.py", "s3s3_reptheory.json"), ("s3s3_symmetry.py", "s3s3_symmetry.json")])
def test_rerun_equals_stored(scratch, script, out):
    os.remove(os.path.join(scratch, "results", out))
    run_check(scratch, script)
    assert strip(J(scratch, out)) == strip(J(ROOT, out))

def test_identities_I0_I3_and_controls():
    d = J(ROOT, "s3s3_identity_Y.json")["identities"]
    assert [d[k] for k in ("I0_dd0", "I1_hodge_eq_cas_minus_S", "I2_S_minus_JSJ_eq_-4", "I3_Sminus_sq")] == [True] * 4
    assert d["control_wrong_constant_fails"] is True and d["control_without_JddJ_fails"] is True

def test_cone_identities_all_hold_all_controls_fail():
    d = J(ROOT, "s3s3_exact_lemmaR.json")
    assert len(d["identities"]) == 18 and d["all_ok"] is True
    assert all(v["identity"] is True and v["control_fails"] is True for v in d["identities"].values())

def test_symmetry():
    d = J(ROOT, "s3s3_symmetry.json")
    assert d["claim_holds"] is True and len(d["perms"]) == 6
    for p, v in d["perms"].items():
        cyc = p in ("(0, 1, 2)", "(1, 2, 0)", "(2, 0, 1)")
        assert v["orthogonal_on_m"] and v["J_sign"] == v["omega_sign"] == v["Psi_sign"] == v["det_on_m"] == (1 if cyc else -1)
