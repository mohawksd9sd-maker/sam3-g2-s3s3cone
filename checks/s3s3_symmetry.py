"""SAM-3 S3S3-05 (originator: Shawn Dykes): exact action of the factor permutations S_3 on the nearly Kahler structure of
S^3xS^3 = SU(2)^3/Delta SU(2). Each permutation P of the factors is an automorphism of g fixing h, so it acts on m and on forms.
Claim: the cyclic shifts preserve (J, omega, Psi); the transpositions send J -> -J, omega -> -omega, Psi -> -Psi, hence
phi = e0^omega + Psi -> -phi (an orientation-reversing isometry of the cone that maps torsion-free G2 structures to torsion-free
ones). So the deformation problem has the symmetry SU(2)^3 x| S_3, and sectors related by any permutation behave identically."""
import os, sys, json, itertools
import sympy as sp
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.dirname(HERE)
sys.path.insert(0, HERE)
import s3s3_identity_Y as Y
n = 6
def permute(X, p):   # block i of the result = block p[i] of X
    B = [X[2 * k:2 * k + 2, 2 * k:2 * k + 2] for k in range(3)]
    return Y.blk(B[p[0]], B[p[1]], B[p[2]])
def act_m(p):   # matrix of P on m in the orthonormal basis
    A = sp.Matrix(n, n, lambda a, b: Y.g(Y.M[a], permute(Y.M[b], p))).applyfunc(sp.simplify)
    for b in range(n):   # P maps m into m
        assert (permute(Y.M[b], p) - sum((A[a, b] * Y.M[a] for a in range(n)), sp.zeros(6))).applyfunc(sp.simplify) == sp.zeros(6)
    return A
def pull2(A, sig):   # (P^* sigma)(x,y) = sigma(Ax, Ay)
    S = sp.Matrix(n, n, lambda i, j: Y.comp2(sig, i, j)); T = (A.T * S * A).applyfunc(sp.simplify)
    return sp.Matrix(15, 1, lambda k, _: T[Y.idx2[k][0], Y.idx2[k][1]])
def pull3(A, ps):
    return sp.Matrix(20, 1, lambda t, _: sp.simplify(sum(A[a, Y.idx3[t][0]] * A[b, Y.idx3[t][1]] * A[c, Y.idx3[t][2]] * Y.comp3(ps, a, b, c)
                                                          for a in range(n) for b in range(n) for c in range(n))))
out = dict(label="SAM-3 S3S3-05", originator="Shawn Dykes", perms={})
for p in itertools.permutations(range(3)):
    A = act_m(p)
    for Hh in Y.H: assert (permute(Hh, p) - Hh) == sp.zeros(6)
    orth = A.T * A == sp.eye(n)
    sJ = 1 if (A * Y.J - Y.J * A).applyfunc(sp.simplify) == sp.zeros(n) else (-1 if (A * Y.J + Y.J * A).applyfunc(sp.simplify) == sp.zeros(n) else 0)
    so = 1 if (pull2(A, Y.om) - Y.om).applyfunc(sp.simplify) == sp.zeros(15, 1) else (-1 if (pull2(A, Y.om) + Y.om).applyfunc(sp.simplify) == sp.zeros(15, 1) else 0)
    sP = 1 if (pull3(A, Y.Psi) - Y.Psi).applyfunc(sp.simplify) == sp.zeros(20, 1) else (-1 if (pull3(A, Y.Psi) + Y.Psi).applyfunc(sp.simplify) == sp.zeros(20, 1) else 0)
    out["perms"][str(p)] = dict(orthogonal_on_m=bool(orth), J_sign=sJ, omega_sign=so, Psi_sign=sP, det_on_m=int(sp.simplify(A.det())))
    print(p, out["perms"][str(p)])
out["claim_holds"] = all((v["J_sign"], v["omega_sign"], v["Psi_sign"]) == ((1, 1, 1) if sp.combinatorics.Permutation(list(eval(k))).is_even else (-1, -1, -1))
                         for k, v in out["perms"].items())
print("claim holds:", out["claim_holds"])
json.dump(out, open(os.path.join(ROOT, "results", "s3s3_symmetry.json"), "w"), indent=1)
