"""SAM-3 S3S3 (originator: Shawn Dykes): the CP3-07/09/10 exact operator identities, re-checked on the G2 cone over nearly Kahler S^3xS^3 that prove
Theorem R, H_ii at every rate, and semisimplicity (docs 03, 04). Every identity is between SU(2)^3-invariant
differential operators acting on ALL sections (hence in every SU(2)^3 sector), checked by exact sympy normal ordering
(checks/s3s3_engine.py, built on checks/s3s3_identity_Y.py); lam is a free symbol (every rate at once).
Notation: Omega_0 = primitive (1,1)-forms (pointwise projector P0), S = J alpha d on 1-forms (as on CP3), Cas = Casimir,
cone 3-form on the slice: eta(gamma) = ((lam+3) gamma, d gamma) [closed by construction], N(lam) = D4(lam) Theta' on it.
Each identity is followed by a control in which one coefficient is perturbed; the control must FAIL."""
import os, sys, json, time
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import sympy as sp
import s3s3_engine as E
Y = E.Y; L = E.LAM; R = sp.Rational
t0 = time.time()
I_PS = sp.Matrix.hstack(*[E.iota(3, i) * E.Psi for i in range(6)])          # u -> iota_u Psi  (Lambda^2_6)
I_OM = sp.Matrix.hstack(*[E.iota(2, i) * E.om for i in range(6)])
B16 = sp.Matrix.hstack(E.om, I_PS)
P16 = (B16 * (B16.T * B16).inv() * B16.T).applyfunc(sp.simplify); P0 = sp.eye(15) - P16
assert P0.rank() == 8
J_ = E.const(Y.J); Jinv = E.const(-Y.J); I6 = E.const(sp.eye(6))
S1 = E.comp(E.const(Y.J * Y.ALPHA), E.D[1])
dds = E.comp(E.D[0], E.DS[1])
R1, R2 = E.RHO[1], E.RHO[2]
RHO_X = [sp.diag(sp.zeros(1, 1), Y.adh[a]) for a in range(Y.nh)]
S6_42 = sp.zeros(15, 15)
for j, t in enumerate(E.IDX[4]):
    c_ = tuple(x for x in range(6) if x not in t); S6_42[E.POS[2][c_], j] = E.perm_sign(t + c_)
S6_51 = sp.zeros(6, 6)
for j, t in enumerate(E.IDX[5]):
    c_ = tuple(x for x in range(6) if x not in t); S6_51[c_[0], j] = E.perm_sign(t + c_)
sel_a = sp.Matrix.hstack(sp.eye(15), sp.zeros(15, 6)); sel_b = sp.Matrix.hstack(sp.zeros(6, 15), sp.eye(6))
def zero(O, rho): return E.normal(O, rho) == {}
def ident(lhs, rhs, rho): return zero(E.lin((1, lhs), (-1, rhs)), rho)
res = {}
def record(name, ok, ctrl_ok):
    res[name] = dict(identity=bool(ok), control_fails=(None if ctrl_ok is None else bool(ctrl_ok))); print(f"{name}: identity {ok}, control fails {ctrl_ok} [{time.time()-t0:.1f}s]", flush=True)

# ---- E0: gauge forms lie in ker M(lam) (validates phi, Theta', cone d) ----
iphi = sp.Matrix.vstack(sp.Matrix.hstack(sp.zeros(6, 1), -I_OM), sp.Matrix.hstack(E.om, I_PS))
Lg = E.comp(E.dcone(2, L + 1), E.const(iphi))
TH = E.const(E.THETA)
ok = zero(E.comp(E.dcone(3, L), Lg), RHO_X) and zero(E.comp(E.comp(E.dcone(4, L), TH), Lg), RHO_X)
P1 = (E.PHI * E.PHI.T / 7); THbad = E.const((E.star7(3) * (1 * P1 + E.P7_3 - (sp.eye(35) - P1 - E.P7_3))))
record("E0_gauge_in_kerM", ok, not zero(E.comp(E.comp(E.dcone(4, L), THbad), Lg), RHO_X))

# ---- slice operator on Omega_0 ----
def N_on(src):   # src: operator producing a 2-form a; eta = ((lam+3) a, d a)
    ETA = E.block_rows((15, E.const((L + 3) * sp.eye(15))), (20, E.D[2]))
    return E.comp(E.comp(E.comp(E.dcone(4, L), TH), ETA), src)
def parts(NS):
    A = lambda M: E.comp(E.const(M), NS)
    return dict(p7=A(E.COEF5_7), om=A(E.om.T * S6_42 * sel_a), six=A(Y.ALPHA * P16 * S6_42 * sel_a / 2), zero=A(P0 * S6_42 * sel_a), b=A(S6_51 * sel_b))
G0 = E.const(P0); delta = E.comp(E.DS[2], G0)
Pg = parts(N_on(G0))
record("E1_slice_7part_and_omega_part_vanish", zero(Pg["p7"], R2) and zero(Pg["om"], R2), not zero(Pg["six"], R2))
Splus = lambda c: E.lin((1, S1), (c, I6))          # S + c
rhs_six = E.lin((-R(1, 4), E.comp(J_, E.comp(Splus(2 * L + 6), delta))))
record("E2a_slice_six_part = -1/4 J (S+2lam+6) d*", ident(Pg["six"], rhs_six, R2), not ident(Pg["six"], E.lin((-R(1, 4), E.comp(J_, E.comp(Splus(2 * L + 5), delta)))), R2))
rhs_b = E.lin((-R(1, 2), E.comp(Splus(2 * L + 6), delta)))
record("E2b_slice_b_part = -1/2 (S+2lam+6) d*", ident(Pg["b"], rhs_b, R2), not ident(Pg["b"], E.lin((-R(1, 2), E.comp(Splus(2 * L + 7), delta))), R2))
rhs_0 = E.lin(((L + 3) * (L + 4), G0), (-1, E.comp(E.cas(2), G0)), (R(3, 2), E.comp(G0, E.comp(E.D[1], delta))))
record("E2c_slice_Omega0_part = ((lam+3)(lam+4) - Cas) + 3/2 P0 d d*", ident(Pg["zero"], rhs_0, R2),
       not ident(Pg["zero"], E.lin((1, rhs_0), (R(1, 2), E.comp(G0, E.comp(E.D[1], delta)))), R2))
Lap2 = E.lin((1, E.comp(E.DS[3], E.D[2])), (1, E.comp(E.D[1], E.DS[2])))
record("E2d_P0_Laplacian_P0 = Cas on Omega_0", ident(E.comp(G0, E.comp(Lap2, G0)), E.comp(E.cas(2), G0), R2),
       not ident(E.comp(G0, E.comp(Lap2, G0)), E.lin((1, E.comp(E.cas(2), G0)), (1, G0)), R2))

# ---- E3: slice map T(lam) for the gauge, X = (F e0 + theta) ----
sig_theta = E.lin((1, E.comp(E.D[1], E.const(I_OM))), (1, E.const((L + 3) * I_PS)))
six_T = E.comp(E.const(Y.ALPHA * P16 / 2), sig_theta); om_T = E.comp(E.const(E.om.T / 3), sig_theta)
record("E3a_T_six_block = (lam+1) - S/2", ident(six_T, E.lin((L + 1, I6), (-R(1, 2), S1)), R1), not ident(six_T, E.lin((L + 2, I6), (-R(1, 2), S1)), R1))
record("E3b_T_omega_block(theta) = -1/3 d*", ident(om_T, E.lin((-R(1, 3), E.DS[1])), R1), not ident(om_T, E.lin((-R(1, 2), E.DS[1])), R1))
om_F = E.comp(E.const(E.om.T / 3), E.const((L + 3) * E.om))
record("E3c_T_omega_block(F) = lam+3", ident(om_F, E.const(sp.Matrix([[L + 3]])), E.RHO[0]), not ident(om_F, E.const(sp.Matrix([[L + 4]])), E.RHO[0]))
six_F = E.comp(E.const(Y.ALPHA * P16 / 2), E.const((L + 3) * E.om))
record("E3d_T_six_block(F) = 0", zero(six_F, E.RHO[0]), not zero(E.comp(E.const(Y.ALPHA * P16 / 2), E.const((L + 3) * I_PS)), R1))   # control: the same block on iota_u Psi is (lam+3) u, not 0

# ---- E4: d* P0 d on 1-forms ----
Lop = E.comp(E.DS[2], E.comp(G0, E.D[1]))
JddJ = E.comp(J_, E.comp(dds, Jinv))
rhsL = E.lin((R(1, 2), E.cas(1)), (1, S1), (-R(1, 2), dds), (R(1, 6), JddJ))
record("E4_dstar_P0_d = Cas/2 + S - dd*/2 + J dd* J^-1 / 6", ident(Lop, rhsL, R1), not ident(Lop, E.lin((1, rhsL), (R(1, 6), dds)), R1))

# ---- E5: N(lam) on Lambda^2_6 directions u -> iota_u Psi ----
Pu = parts(N_on(E.const(I_PS)))
JddsJ = E.comp(J_, E.comp(dds, J_))
rhs6 = E.lin((2, I6), (R(1, 2), S1), (-R(1, 12), dds), (-R(1, 4), JddsJ), (-R(1, 4), E.cas(1)))
rhsb = E.lin((-4, J_), (-1, E.comp(J_, S1)), (R(1, 6), E.comp(J_, dds)), (-R(1, 2), E.comp(dds, J_)), (R(1, 2), E.comp(J_, E.cas(1))))
rhs0 = E.lin((-(L + 6), E.comp(G0, E.comp(E.D[1], J_))), (-R(1, 2), E.comp(G0, E.comp(E.D[1], E.comp(J_, S1)))))
record("E5a_six_part_on_Lambda26", ident(Pu["six"], rhs6, R1), not ident(Pu["six"], E.lin((1, rhs6), (1, I6)), R1))
record("E5b_b_part_on_Lambda26", ident(Pu["b"], rhsb, R1), not ident(Pu["b"], E.lin((1, rhsb), (1, J_)), R1))
record("E5c_Omega0_part_on_Lambda26", ident(Pu["zero"], rhs0, R1), not ident(Pu["zero"], E.lin((1, rhs0), (1, E.comp(G0, E.comp(E.D[1], J_)))), R1))
record("E5d_7part_and_omega_part_on_Lambda26_vanish", zero(Pu["p7"], R1) and zero(Pu["om"], R1), not zero(Pu["six"], R1))   # control: the 6-part is not 0

# ---- E6: family (c) dependence operator D4(lam)^T (v ^ psi), Lambda^4 part ----
V5 = E.const(E.V5); nx, ny = E.DIM[4], E.DIM[5]
X = E.comp(E.const(sp.Matrix.hstack(sp.eye(nx), sp.zeros(nx, ny))), V5); Yy = E.comp(E.const(sp.Matrix.hstack(sp.zeros(ny, nx), sp.eye(ny))), V5)
bot = E.lin((1, E.comp(E.const((L + 4) * sp.eye(nx)), X)), (1, E.comp(E.DS[5], Yy)))
F_ = E.const(sp.Matrix([[1, 0, 0, 0, 0, 0, 0]])); TH6 = E.const(sp.Matrix.hstack(sp.zeros(6, 1), sp.eye(6)))
c_om = E.comp(E.const(E.om.T * S6_42 / 3), bot); c_6 = E.comp(E.const(Y.ALPHA * P16 * S6_42 / 2), bot); c_0 = E.comp(E.const(P0 * S6_42), bot)
record("E6a_famc_omega = -(lam+4) f - 1/3 d* theta", ident(c_om, E.lin((-(L + 4), F_), (-R(1, 3), E.comp(E.DS[1], TH6))), RHO_X),
       not ident(c_om, E.lin((-(L + 3), F_), (-R(1, 3), E.comp(E.DS[1], TH6))), RHO_X))
record("E6b_famc_six = -(lam+6) theta - S theta / 2", ident(c_6, E.lin((-(L + 6), TH6), (-R(1, 2), E.comp(S1, TH6))), RHO_X),
       not ident(c_6, E.lin((-(L + 5), TH6), (-R(1, 2), E.comp(S1, TH6))), RHO_X))
record("E6c_famc_Omega0 = P0 d J theta", ident(c_0, E.comp(G0, E.comp(E.D[1], E.comp(J_, TH6))), RHO_X),
       not ident(c_0, E.comp(G0, E.comp(E.D[1], TH6)), RHO_X))
# the 6-dim star identifications used (sanity: they are isometries)
assert (S6_42.T * S6_42) == sp.eye(15) and (S6_51.T * S6_51) == sp.eye(6)
allok = all(v["identity"] and v["control_fails"] is True for v in res.values())
print("ALL IDENTITIES HOLD, ALL CONTROLS FAIL:", allok)
out = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "results", "s3s3_exact_lemmaR.json")
json.dump(dict(label="SAM-3 S3S3 (port of CP3-07/09/10 identities)", originator="Shawn Dykes", method="exact sympy normal ordering of SU(2)^3-invariant operators, lam symbolic",
               identities=res, all_ok=allok, seconds=round(time.time() - t0, 1)), open(out, "w"), indent=1)
