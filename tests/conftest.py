"""Shared fixture: a scratch copy of the package, so that re-running checks never rewrites the shipped results/."""
import os, shutil, subprocess, sys, tempfile, pytest
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))

@pytest.fixture(scope="session")
def scratch():
    d = tempfile.mkdtemp(prefix="sam3-s3s3-test-")
    dst = os.path.join(d, "pkg")
    shutil.copytree(ROOT, dst, ignore=shutil.ignore_patterns(".git", "work", "__pycache__", ".pytest_cache", ".venv"))
    yield dst
    shutil.rmtree(d, ignore_errors=True)

def run_check(scratch, script, *args, timeout=1200):
    env = dict(os.environ, OMP_NUM_THREADS="2", OPENBLAS_NUM_THREADS="2")
    r = subprocess.run([sys.executable, os.path.join(scratch, "checks", script), *args], cwd=scratch, env=env,
                       capture_output=True, text=True, timeout=timeout)
    assert r.returncode == 0, r.stdout[-2000:] + r.stderr[-2000:]
    return r.stdout
