# SAM-3 G₂ S³×S³-Cone — Phases 12–18 Verification Package (Open Problem C)

This directory contains the reproducible standalone verification suite, high-precision data files, and phase reports for Phases 12–18 of the SAM-3 investigation of **Open Problem C** (all-orders convergence of the $c_a \equiv 0$ pure-power-law formal series $\sum_{N\ge 1} \tau^N u_N(\theta)$), compiled for release **v1.3.0**.

## Contents

- `verify_phase18_standalone.py` — Master standalone verification script for Phase 18 (Part 1: Phase 17 IVP instability diagnosis, retraction of unconverged $\tau_* \approx -1.47$, 110-digit $w$-Padé, and well-posed 2-point elliptic BVP; Part 2: Track A local Cartan–Kähler & weighted Lockhart–McOwen codimension; Part 3a: Track B.1 $c_4, c_6 \neq 0$ Zero-APS asymptotically conical $G_2$ end to $\tau = -100$; Part 3b: Track B.2 Gevrey-$s$ regression and deeper-resonance audit). Requires Python 3 standard library + `numpy` only.
- `verify_phase18_standalone.log` — Reference output log from an isolated clean-room run of `verify_phase18_standalone.py`.
- `geom_80d.txt` — 80-digit `mpmath` geometry export for the $K$-invariant $S^3 \times S^3$ cone operators.
- `sing_N145_metric.txt` — 64-digit quad-double metric series ($N = 0..145$).
- `full_N100_modes.txt` — 60-digit full mode expansion ($N = 1..100$).
- `reports/` — Complete archived phase reports (`REPORT_PHASE12_OPEN_PROBLEM_C.md` through `REPORT_PHASE18_QUANTITATIVE_FIX_AND_FORK.md`).
- `scripts/` — Archived standalone verification scripts from Phases 12–17.
- `SHA256SUMS.txt` — SHA-256 checksums for every file in `phase12_18/`.

## How to Run the Master Verification

```bash
OPENBLAS_NUM_THREADS=1 python3 verify_phase18_standalone.py
```

Expected final line:
```
ALL PHASE 18 STANDALONE CHECKS PASSED: True
```

## Honest Status

- **Open Problem C remains `[OPEN]`.**
- Phase 11 Theorem A (truncated-cone existence with boundary modes, v1.2.0) is untouched.
- All Phase 16 AC-end claims on the $c_a = 0$ branch and Phase 17's unconverged IVP values ($\tau_* \approx -1.47$, $L = 1.3330$, $|\mathrm{Riem}|^2 = 3.39\times 10^6$) are explicitly retracted in favor of 110–120-digit $w$-Padé ($\tau_* \approx -1.75$, $L \approx 1.52\text{–}1.55$, exact location `[OPEN]`).
