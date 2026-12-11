"""Re-run small sectors of the numerical pencil checks from this package's layout; they must reproduce the stored data."""
import json, os
from conftest import ROOT, run_check
KEYS = ("kernel", "jump", "excess", "rankY", "dimL", "H_ii", "grey", "predicted_excess")
def J(root, f): return json.load(open(os.path.join(root, "results", f)))

def compare(scratch, mode, sectors):
    run_check(scratch, "s3s3_pencil_check.py", mode, sectors)
    new = J(scratch, f"s3s3_pencil_{mode}_rerun.json")["sectors"]; old = J(ROOT, f"s3s3_pencil_{mode}.json")["sectors"]
    assert len(new) == len(sectors.split(";"))
    for k, v in new.items():
        o = old[k]
        assert v["homs_numeric"] == o["homs_numeric"] and v["generic_kernel"] == o["generic_kernel"] and v["generic_rankY"] == o["generic_rankY"]
        assert v["rates"].keys() == o["rates"].keys()
        for r in v["rates"]:
            assert {x: v["rates"][r][x] for x in KEYS} == {x: o["rates"][r][x] for x in KEYS}, (k, r)

def test_seed_small_sectors(scratch): compare(scratch, "seed", "2,2,0;2,2,2;4,2,0;4,4,0")
def test_int_440(scratch): compare(scratch, "int", "4,4,0")
