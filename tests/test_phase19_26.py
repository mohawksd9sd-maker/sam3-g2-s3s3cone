"""Verification tests for the v1.4.0 Phases 19-26 Open Problem C proof package."""
import hashlib
import os
import shutil
import subprocess
import sys
import tempfile

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
P19 = os.path.join(ROOT, "phase19_26")


def test_phase19_26_sha256sums():
    sums_path = os.path.join(P19, "SHA256SUMS.txt")
    assert os.path.exists(sums_path)
    lines = [l.strip() for l in open(sums_path, encoding="utf-8") if l.strip()]
    assert len(lines) >= 20
    for line in lines:
        expected_hash, rel = line.split("  ", 1)
        full = os.path.join(P19, rel)
        assert os.path.exists(full), rel
        actual_hash = hashlib.sha256(open(full, "rb").read()).hexdigest()
        assert actual_hash == expected_hash, (rel, actual_hash, expected_hash)


def test_phase26_standalone_verification():
    tmp = tempfile.mkdtemp(prefix="sam3_p26_")
    try:
        shutil.copy(os.path.join(P19, "verify_phase26_standalone.py"), tmp)
        shutil.copy(os.path.join(P19, "geom_80d.txt"), tmp)
        env = dict(os.environ, OPENBLAS_NUM_THREADS="1")
        r = subprocess.run(
            [sys.executable, "verify_phase26_standalone.py"],
            cwd=tmp,
            env=env,
            capture_output=True,
            text=True,
            timeout=120,
        )
        assert r.returncode == 0, r.stderr or r.stdout
        assert "ALL PHASE 26 STANDALONE CHECKS PASSED: True" in r.stdout
    finally:
        shutil.rmtree(tmp, ignore_errors=True)


def test_no_raw_control_bytes_v140():
    targets = [os.path.join(ROOT, "docs", "14_open_problem_c_phases19_to_26.md")]
    for dp, dn, fn in os.walk(P19):
        dn[:] = [x for x in dn if x != "__pycache__"]
        for f in fn:
            targets.append(os.path.join(dp, f))
    for path in targets:
        raw = open(path, "rb").read()
        bad = [b for b in raw if b < 0x20 and b not in (0x09, 0x0A, 0x0D)]
        assert not bad, (path, len(bad))
