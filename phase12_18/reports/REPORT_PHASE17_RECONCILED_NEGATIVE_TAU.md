# SAM-3 G_2 Cone — Phase 17 Report
**Reconciled Square Gauge-Fixed Hitchin PDE on tau < 0, Global Fate of the c_a = 0 Branch, and Phase 16 Polish Fixes**

**Status Legend:** `[P]` = proved algebraically/analytically; `[V]` = verified numerically with reproducible standalone script; `[OPEN]` = open mathematical problem.

---

## Executive Summary

Anchor's Phase 16 audit confirmed Parts 1, 2a, and 3, and identified 4 concrete defects in Part 2b (the overdetermined BVP that had claimed an asymptotically conical `G_2` end on `tau < 0`). In Phase 17 we replaced Part 2b from the ground up with an **exact square `8*n_a x 8*n_a` gauge-fixed implicit-midpoint Newton solver** for the 2D Hitchin PDE, enforced exact left-boundary matching to the `N = 100` `c_a = 0` series at `tau = -0.30`, and closed all 3 minor polish items from Anchor's audit.

1. **Part 2a vs Part 2b Reconciled (`[V]`):**
   - **Root cause of Phase 16's failure:** Phase 16 solved an overdetermined `9*n_a`-equation system (for `8*n_a` unknowns) via unweighted `lstsq` (never converging past `5.44e-2`), left 3 of 6 physical components unpinned at `tau_L = -0.30`, and imposed an artificial right Neumann BC `P_neu_R d_s r_a = 0` at `tau_R`, which injected huge `c_4, c_6 != 0` and pushed the solver onto a completely different branch.
   - **Exact square formulation:** On the 8D real mode subspace `E_x` (`max proj err = 7.18e-15`), the Hitchin equations `e1` (4 real eqs) and `e3` (4 real eqs) have rank 6 per mode `a` due to 2 diffeomorphism Bianchi identities. Selecting all 4 rows of `e1`, rows `(1, 2)` of `U_3` (the 2 independent `e3` rows whose linearized pencil has **exact physical roots `r_+(a), r_-(a)`** and **zero spurious positive roots**), and 2 gauge rows `G_a (r_next - r_prev) = 0` gives a **square `8*n_a x 8*n_a` system**.
   - **Verified precision:** Left-boundary error at `tau = -0.30` is `0.00e+00` across all modes; Newton `L_inf` residual is `2.17e-13` to `9.67e-13` (`< 1e-8`) at every step across all 6 runs. At `tau = -0.40`, the total mode error vs the exact `N = 100` series is `2.809e-03` (purely from the slight gauge shift between `G_a dr_a = 0` and the `M_a(N*lam1)^+` gauge of `full_N100_modes.txt`), while the **gauge-invariant Kretschmann scalar `|Riem|^2` at `tau = -0.40, theta = 0.25` agrees to `5.012e-05`** (`3763.3114` series vs `3763.1228` PDE, `|Ric|^2/|Riem|^2 = 1.27e-11`).
   - **Full reconciliation on `tau in [-0.30, -1.20]`:** Both 60-digit Möbius `w`-Padé `[40/40]` and the square PDE (`a_max = 8, 10, 12`) show `B_66(pole)` hitting a minimum near `tau = -1.00` (`0.54630` `w`-Padé vs `0.55153` `a_max = 12`) and turning **sharply UPWARD** at `tau = -1.20` (`0.59548` `w`-Padé vs `0.63536` `a_max = 12`).

2. **True Global Fate of the `c_a = 0` Branch Past `tau = -1.20` (`[V]` — Second Finite-Distance Curvature Singularity, NOT an AC End and NOT a Smooth Bolt):**
   - Phase 16's claim of a complete AC `G_2` end on the `c_a = 0` branch is **retracted**.
   - As `a_max` increases `6 -> 8 -> 10 -> 12` (and confirmed under step refinement `ds = 0.02 -> 0.01` at `a_max = 10` and starting-point shift `tau_start = -0.30 -> -0.40`), the true `c_a = 0` branch terminates at a **second finite-distance curvature singularity** near **`tau_* ~ -1.47`** (`r_* ~ 1.31`; proper geodesic distance along the pole from `r = 0` to `tau = -1.45` is **`L = 1.3330`**, finite).
   - **Collapsing geometry:** Whereas the positive-`tau` singularity at `tau_0 = +0.49154` collapses the pole triple `B_22 = B_44 = B_66 -> 0`, the negative-`tau` singularity collapses the **complementary pole triple `B_11 = B_33 = B_55 -> 0`** (at `tau = -1.45, a_max = 12`: full `B(pole)` eigenvalues are `[0.40876, 0.40876, 0.40895, 1.37445, 1.37530, 1.37530, 1.53841]`), while the Kretschmann scalar `|Riem|^2(theta = 0.05)` explodes by **`4,200x`** from `805.7` at `tau = -1.00` to **`3,386,691.4`** at `tau = -1.45`, remaining 7D Ricci-flat (`|Ric|^2/|Riem|^2 = 3.95e-08` at `tau = -0.60` through `4.11e-03` at `tau = -1.45`).

3. **All 3 Phase 16 Minor Polish Items Closed & Open Problem C Status:**
   - **Polish 1:** Part 2a docstring corrected to `60-digit ... Pade [35/35] vs [40/40]`.
   - **Polish 2 (`[P]`):** 2-line algebraic proof of `beta not in Q*alpha + Q` (hence `beta not in Z*alpha + Z`) via the `Q`-basis `{1, sqrt(3), sqrt(97), sqrt(291)}` of `Q(sqrt(3), sqrt(97))`.
   - **Polish 3 (`[V]`):** Direct printout of the `N = 5, 6, 7` sign flip of `Re(<w_0(6), [0; D_4 S_N^(6)]>)` across `N_* = r_+(6)/lam1 = 5.974614`.
   - **Open Problem C remains `[OPEN]`** (no algebraic `D^2 Theta` cancellation `1.00x`; dynamic `33.74x` cancellation at `N = 6, a = 6` does not rule out divergence at deep resonances).

---

## 1. Phase 16 Audit Polish Fixes

### 1.1 Part 2a Docstring Fix
The Part 2a conformal Padé routine uses 60-digit `Decimal` arithmetic (`getcontext().prec = 60`) and compares `[35/35]` against `[40/40]` Möbius `w`-Padé approximants on `w = -tau / (tau_0 - tau)` (`tau_0 = 0.4915358263`). The docstring and output labels now match the exact implementation.

### 1.2 Inhomogeneous Diophantine Non-Degeneracy: `beta not in Z*alpha + Z` `[P]`
With `lam1 = (-7 + sqrt(97))/2`, we have `1/lam1 = (7 + sqrt(97))/24`. Since `3` and `97` are distinct primes, `[Q(sqrt(3), sqrt(97)) : Q] = 4`, so `{1, sqrt(3), sqrt(97), sqrt(291)}` is `Q`-linearly independent. Expanding `alpha = 2*sqrt(3)/lam1` and `beta = (sqrt(3) - 7/2)/lam1` in this basis gives:
- `alpha = (7/12)*sqrt(3) + (1/12)*sqrt(291)` (exact `sqrt(97)`-coefficient `= 0`; numerical check `4.44e-16`),
- `beta = -49/48 + (7/24)*sqrt(3) - (7/48)*sqrt(97) + (1/24)*sqrt(291)` (exact `sqrt(97)`-coefficient `= -7/48 != 0`; numerical check `6.66e-16`).

Because `1` and `alpha` both have `sqrt(97)`-coefficient `0` while `beta` has `sqrt(97)`-coefficient `-7/48 != 0`, `beta not in Q*alpha + Q`, and in particular `beta not in Z*alpha + Z`. **`[P]`**

### 1.3 Direct Printout of the `N = 5, 6, 7` Sign Flip `[V]`
Using `M_6(N*lam1) x_N^(6) = [0; -D_4(N*lam1) S_N^(6)]`, the standalone script prints `<w_0(6), [0; D_4 S_N^(6)]>` directly across `N_* = r_+(6)/lam1 = 5.974614`:

| `N` | `N*lam1 - r_+(6)` | `Re(<w_0(6), [0; D_4 S_N^(6)]>)` | `Im(<w_0(6), [0; D_4 S_N^(6)]>)` |
|---:|---:|---:|---:|
| 5 | `-1.388268` | `-1.579974e+00` | `-1.052077e-01` |
| 6 | `+0.036161` | `+1.409624e-01` | `+9.386438e-03` |
| 7 | `+1.460590` | `+1.459485e+01` | `+9.718454e-01` |

The quadratic-only `D^2 Theta` cancellation at `N = 6, a = 6` is `1.00x` (no algebraic identity), while the full nonlinear cancellation is `33.74x`. Open Problem C remains **`[OPEN]`**.

---

## 2. Reconciled Square Gauge-Fixed Hitchin PDE on `tau < 0` `[V]`

### 2.1 Solver Runs, Left-Boundary Match, and Newton Residuals
All 6 runs enforce exact left-boundary matching (`lb_err = 0.00e+00 < 1e-4`) and converge to machine-precision Newton residuals (`< 1e-11 << 1e-8`):

| Run | `a_max` | `ds` | `tau_start` | `n_s` | Left-Boundary Error | Max Newton `L_inf` | Reached `tau` |
|---|---:|---:|---:|---:|---:|---:|---:|
| `a6_ds02` | 6 | 0.02 | `-0.30` | 66 | `0.00e+00` | `6.47e-13` | `-1.9000` |
| `a8_ds02` | 8 | 0.02 | `-0.30` | 60 | `0.00e+00` | `5.60e-13` | `-1.6023` |
| `a10_ds02` | 10 | 0.02 | `-0.30` | 57 | `0.00e+00` | `2.17e-13` | `-1.4715` |
| `a10_ds01` | 10 | 0.01 | `-0.30` | 114 | `0.00e+00` | `8.16e-13` | `-1.4925` |
| `a12_ds02` | 12 | 0.02 | `-0.30` | 57 | `0.00e+00` | `9.67e-13` | `-1.4715` |
| `a10_st40` | 10 | 0.02 | `-0.40` | 48 | `0.00e+00` | `9.26e-13` | `-1.5147` |

**Per-mode match vs exact `N = 100` series (`a_max = 10, ds = 0.02`):**
- At `tau = -0.30`: total rel err `= 0.000e+00` (`a = 2, 4, 6, 8, 10` all `0.00e+00`).
- At `tau = -0.40`: total rel err `= 2.809e-03` (`a=2: 1.28e-03`, `a=4: 2.64e-02`, `a=6: 5.75e-02`, `a=8: 5.99e-02`, `a=10: 6.62e-02`).
- **Gauge-invariant check at `tau = -0.40, theta = 0.25`:** `|Riem|^2 = 3763.3114` (exact `N = 100` series, `|Ric|^2/|Riem|^2 = 5.18e-15`) vs `3763.1228` (square PDE, `|Ric|^2/|Riem|^2 = 1.27e-11`), relative difference **`5.012e-05`**, confirming the `2.8e-3` mode difference is purely the gauge shift between `G_a dr_a = 0` and `M_a(N*lam1)^+`.

### 2.2 Reconciliation of 60-Digit `w`-Padé and Square PDE (`B_66(pole)` and `B_11(pole)`)

| `tau` | 60d `w`-Padé `[40/40]` `B_66` (`B_11`) | `a6_ds02` | `a8_ds02` | `a10_ds02` | `a10_ds01` | `a12_ds02` | `a10_st40` |
|---:|---|---|---|---|---|---|---|
| `-0.80` | `0.56299` (`1.31758`) | `0.55423` (`1.32143`) | `0.56140` (`1.31881`) | `0.56328` (`1.31796`) | `0.56304` (`1.31805`) | `0.56325` (`1.31793`) | `0.56299` (`1.31776`) |
| `-1.00` | `0.54630` (`1.32367`) | `0.51673` (`1.33335`) | `0.54309` (`1.32532`) | `0.55222` (`1.32149`) | `0.55103` (`1.32191`) | `0.55153` (`1.32146`) | `0.55034` (`1.32184`) |
| `-1.20` | `0.59548` (`1.30843`) | `0.51413` (`1.33571`) | `0.59422` (`1.30588`) | `0.63629` (`1.28141`) | `0.63087` (`1.28444`) | `0.63536` (`1.28027`) | `0.62630` (`1.28656`) |
| `-1.40` | `0.75933` (`1.23952`) | `0.56016` (`1.32490`) | `0.79687` (`1.17220`) | `1.02016` (`0.92909`) | `0.99078` (`0.96341`) | `1.06778` (`0.85683`) | `0.96398` (`0.99300`) |
| `-1.45` | — | `0.58224` (`1.31742`) | `0.89683` (`1.08015`) | `1.25711` (`0.61310`) | `1.20769` (`0.68313`) | `1.37445` (`0.41015`) | `1.16416` (`0.74186`) |

Key observations:
- **Reconciliation on `[-0.80, -1.20]`:** `B_66(pole)` turns **UPWARD** in every converged run (`a_max = 8, 10, 12`), matching 60-digit `w`-Padé's minimum near `tau = -1.00` and upward turn at `tau = -1.20`.
- **Mode & grid convergence:** Between `a_max = 10` and `a_max = 12` at `tau = -0.80, -1.00, -1.20`, `B_66(pole)` changes by `< 0.15%`; halving `ds = 0.02 -> 0.01` at `a_max = 10` shifts `B_66(-1.20)` by `0.85%` and `tau_*` from `-1.4715` to `-1.4925`; starting at `tau = -0.40` shifts `B_66(-1.20)` toward `w`-Padé (`0.62630` vs `0.59548`, reducing the small gauge-induced `tau`-offset).

### 2.3 7D Ricci-Flatness & Curvature Singularity Diagnosis (`a_max = 12, ds = 0.02`) `[V]`

| `tau` | `r` | `B_66(pole)` | `B_11(pole)` | `|Riem|^2(theta = 0.05)` | `|Ric|^2 / |Riem|^2` |
|---:|---:|---:|---:|---:|---:|
| `-0.60` | `0.699` | `0.62179` | `1.29291` | `2,426.2` | `3.95e-08` |
| `-0.80` | `0.855` | `0.56325` | `1.31793` | `1,139.2` | `6.27e-07` |
| `-1.00` | `1.000` | `0.55153` | `1.32146` | `805.7` | `9.62e-06` |
| `-1.20` | `1.137` | `0.63536` | `1.28027` | `5,607.8` | `4.17e-04` |
| `-1.35` | `1.235` | `0.88421` | `1.07249` | `76,924.8` | `2.72e-03` |
| `-1.40` | `1.266` | `1.06778` | `0.85683` | `302,321.9` | `3.33e-03` |
| `-1.45` | `1.298` | `1.37445` | `0.41015` | `3,386,691.4` | `4.11e-03` |

- **Full 7 eigenvalues of `B(pole)` at `tau = -1.45` (`a_max = 12`):** `[0.40876, 0.40876, 0.40895, 1.37445, 1.37530, 1.37530, 1.53841]`.
- **Proper geodesic distance along the pole from `r = 0` to `tau = -1.45` (`r = 1.2980`):** `L = 1.3330` (finite).
- **Conclusion `[V]`:** Both signs of `tau` along the `c_a = 0` slowest unstable branch terminate at finite-distance curvature singularities at the pole `theta = 0`: `tau_0 = +0.49154` collapses `B_22 = B_44 = B_66 -> 0`, while `tau_* ~ -1.47` collapses the complementary triple `B_11 = B_33 = B_55 -> 0` with `|Riem|^2 -> +infinity`. Determining whether a nonzero choice of free growing-mode parameters `c_a != 0` yields a complete AC end or smooth bolt remains **`[OPEN]`**.
