"""vendor/ holds byte-identical copies of flag-release code/ files (SHA-256 sums recorded when the package was assembled)."""
import hashlib, os
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
def test_vendor_sums():
    lines = [l.split() for l in open(os.path.join(ROOT, "vendor", "SHA256SUMS")) if l.strip()]
    files = sorted(os.path.relpath(os.path.join(d, f), os.path.join(ROOT, "vendor")) for d, _, fs in os.walk(os.path.join(ROOT, "vendor"))
                   for f in fs if f.endswith(".py") and "__pycache__" not in d)
    assert sorted(p for _, p in lines) == files and len(files) == 8
    for h, p in lines: assert hashlib.sha256(open(os.path.join(ROOT, "vendor", p), "rb").read()).hexdigest() == h, p
