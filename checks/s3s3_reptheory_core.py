"""SAM-3 S3S3 (originator: Shawn Dykes): light copy of the branching / Hom_H counting of s3s3_reptheory.py (no sympy)."""
import itertools
M_W = [-2, -2, 0, 0, 2, 2]   # doubled weights of the Cartan of Delta su(2) on m (checked exactly in s3s3_reptheory.py)
def spins_from_weights(wts):   # weights in doubled units -> dict doubled spin -> multiplicity
    from collections import Counter
    C = Counter(wts); res = {}
    top = max(wts) if wts else 0
    for s in range(top, -1, -1):
        m = C.get(s, 0) - C.get(s + 2, 0)
        if m: res[s] = m
    return res
LAMK = {}
for k in range(7):
    wts = [sum(t) for t in itertools.combinations(M_W, k)]
    LAMK[k] = spins_from_weights(wts)
def branch(a, b, c):   # doubled spins of W restricted to the diagonal
    res = {}
    for s1 in range(abs(a - b), a + b + 1, 2):
        for s in range(abs(s1 - c), s1 + c + 1, 2): res[s] = res.get(s, 0) + 1
    return res
def homs(a, b, c):
    Bw = branch(a, b, c); return [sum(m * LAMK[k].get(s, 0) for s, m in Bw.items()) for k in range(7)]
