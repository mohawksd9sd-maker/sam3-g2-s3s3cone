# 10 — Limitations and open problems

*Shawn Dykes (originator, SAM-3). License: CC-BY-4.0.*

**What is not claimed.** No complete G₂ metric, no conically singular G₂ manifold and no gluing construction is constructed or claimed. The result concerns the **formal** expansion of one deformation mode at the tip of the cone, within the log-polynomial framework of [FlagRelease, doc 06].

**Open [O].**
1. **Convergence** of the formal series φ_C + tη₁ + Σ t^j η_j, and whether a torsion-free G₂ structure near the tip has this expansion. Doc 11 (Phase 4, numerical) computes the nonlinear recursion to order 23 and reduces the Route B existence argument to three open lemmas (A, NB, K); it does not settle convergence.
2. **Rates λ ≤ 0** are not treated (not needed for the expansion).
3. **Other seeds.** Seeds mixing modes of different rates, and integer seeds such as the k = 5 mode in (4,4,0), whose expansion can meet resonances (doc 05 §4).
4. **Numerical coverage.** Seed-level numerics cover all 56 sectors of the seed set within the size bound (doc 07 §3); the other 12 sectors (dim > 400) are covered by the proof only.
5. **Literature inputs.** The framework (Lemmas A, B) is that of the published flag-cone release; Karigiannis–Lotay [KarigiannisLotay2020] is cited for the cone conventions, and input (K) is not used (doc 04 §3). The classification and structure of homogeneous nearly Kähler S³×S³ are from [Butruille2005]. Expert review of the framework and of the computer-assisted identities is welcome.
6. **Computer assistance.** The exact identities are verified by symbolic normal ordering in sympy; their correctness depends on that code (`checks/s3s3_engine.py`, `checks/s3s3_identity_Y.py`), which is included with controls that must fail.
