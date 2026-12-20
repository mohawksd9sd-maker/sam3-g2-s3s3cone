# SAM-3 G₂ S³×S³-Cone — Phases 19–26 Verification Package (Open Problem C Proved at Fixed κ = 1)

This directory contains the reproducible standalone verification suite, high-precision data files, C sources, and phase reports for Phases 19–26 of the SAM-3 investigation and proof of **Open Problem C** (all-orders convergence of the $c_a \equiv 0$ pure-power-law formal series $\sum_{N\ge 1} \tau^N u_N(\theta)$ for the full 35-component cohomogeneity-one torsion-free $G_2$ system at fixed $\kappa = 1$), compiled for release **v1.4.0**.

## Contents

- `verify_phase26_standalone.py` — Master standalone verification script for Phase 26 (18/18 checks covering Proposition 3A/3B polynomial operator identities, uniform Bianchi stability $c_B = \sqrt{2}$, Courant–Fischer bound on $\|(L_{0,\mathrm{blk}})^+\|_2$, tightened closedness threshold $C_{\mathrm{PW}}\|I - M_{4,k}\|_{\mathcal{B}_{R,s}} < 1/2$, Proposition 2A discrete $\mathbb{Z}_2$ involution $\sigma$ isolating the exact 11-component subspace, 2D $(U,\Theta)$ isothermal pullback through $D_3$ and $D_4$, Lemma 2 $S^1$-to-$\mathcal{B}_{R,s}$ cubic composition bound $\frac{1}{6}(a+1)^3$ across all even $a = 2..500$, and split-strip Cauchy bound fixing both singular orbits $\theta = 0, \pi/2$). Requires Python 3 standard library + `numpy` only.
- `verify_phase26_standalone.log` — Reference output log from an isolated clean-room run of `verify_phase26_standalone.py` (`ALL PHASE 26 STANDALONE CHECKS PASSED: True`).
- `geom_80d.txt` — 80-digit `mpmath` geometry export for the $K$-invariant $S^3 \times S^3$ cone operators (byte-identical to `phase12_18/geom_80d.txt`).
- `pole_bracket_N86.txt` — Phase 19 high-precision pole-bracket data file ($N = 86$).
- `reports/` — Complete archived phase reports (`REPORT_PHASE19_OPEN_PROBLEM_C.md` through `REPORT_PHASE26_OPEN_PROBLEM_C.md`).
- `scripts/` — Archived standalone verification scripts from Phases 19–25 and C sources (`g2_qd_kappa.c`, `attack_a_diophantine.c`). Archived scripts that read `full_N100_modes.txt` or `sing_N145_metric.txt` use the byte-identical copies in `../phase12_18/`.
- `SHA256SUMS.txt` — SHA-256 checksums for every file in `phase19_26/`.

## How to Run the Master Verification

```bash
OPENBLAS_NUM_THREADS=1 python3 verify_phase26_standalone.py
sha256sum -c SHA256SUMS.txt
```

Expected final line:
```
ALL PHASE 26 STANDALONE CHECKS PASSED: True
```

## Honest Status

- **Open Problem C (full 35-component cohomogeneity-one torsion-free $G_2$ system at fixed $\kappa = 1$):** **Proved `[P]`** (Phases 22–26, Theorem 5: existence of a real-analytic torsion-free $G_2$ 3-form $\varphi_\infty \in \Omega^3_{\mathrm{sym}}$ with strictly positive radius of convergence $R_* > 0, s_* > 0$ matching the $c_a \equiv 0$ formal pure-power-law series to all orders).
- **Proof boundaries:** The proof establishes local real-analytic convergence on a nontrivial disk $|\tau| < R_*$ near the cone tip $r = 0$ in the $K$-invariant cohomogeneity-one $\mathbb{Z}_2$-symmetric sector at fixed $\kappa = 1$. It does not claim a complete $G_2$ metric, a conically singular compact $G_2$ manifold, or a gluing construction; on the $c_a \equiv 0$ branch, finite-distance singularities remain at $\tau_0 = +0.49154$ and near $\tau_* \approx -1.75$ (Phases 14–18).
- Phase 11 Theorem A (truncated-cone existence with boundary modes, v1.2.0) and all v1.0.0–v1.3.0 results remain untouched.
