# 11 — Phase 4: the nonlinear recursion to order 23 and the Route B reduction

*Shawn Dykes (originator, SAM-3). License: CC-BY-4.0.* Convergence follow-up to v1.0.0 (docs 01–10), computed 12 Dec 2026. A typeset copy of this document is `docs/11_phase4_convergence_route_b.pdf`.

**Summary.** v1.0.0 constructs the formal expansion seeded by the λ₁-mode to all orders and leaves its convergence open (doc 10, item 1). This document reports a numerical study of that question. The actual nonlinear recursion for the K-invariant expansion was computed to order N = 23: the worst-case small-divisor amplification never materializes, and at every near-resonant order the actual gain is hundreds to thousands of times smaller than the model worst case. Route B (the existence argument via the weighted Mellin resolvent and a fixed point) is reduced to three explicit open lemmas: Lemma A (a uniform large-Casimir resolvent bound), Lemma NB (nonlinear admissibility with a cutoff) and Lemma K (the explicit product constant in the weighted b-Sobolev space). **Convergence of the formal series remains open**: the data neither establish nor refute it, and no G₂ structure is constructed or claimed.

Notation: plain-text formulas (lam1 = λ₁, mu = μ, tau = τ, S3xS3 = S³×S³). Lemma names (A, NB, K, G, R-completeness, formal Lemma B) follow the working record of this computation; Lemma A here is a resolvent bound and is not Lemma A (Kronecker log lemma) of [FlagRelease].

Labels: [P] proved here or by a cited earlier lemma; [C] verified numerically, with the stated range and accuracy; [O] open, with the exact lemma needed.

## 0. Bottom line

- **Route B did not fully close.** It is now reduced to three explicit lemmas, listed in section 6. Everything else in the chain is either proved or numerically verified with real numbers.
  - Lemma A: a uniform large-Casimir bound for the model resolvent.
  - Lemma NB: nonlinear admissibility with a cutoff.
  - Lemma K: the explicit product (algebra) constant in the weighted b-Sobolev space.
  - So the convergence/existence statement stays **[O]**, but it is conditional only on those three lemmas.
- **Exact-cone resolvent on the Mellin line Re lam = mu [C]:**
  - K-invariant problem at mu = 2 lam1: sup over tau and over sectors a = 2..60 of ||T(mu + i tau)|| = 4.0008.
  - Over the general even sectors with labels sum <= 18 at mu = 1.9726: 10.4708, at (4,0,0).
  - At mu = 2.2 the general-sector value is 18.219, again at (4,0,0), which is closer to the non-K root 2.5208.
  - The global supremum is attained at tau = 0, and so is every per-sector sup in all 30 K-sectors and in 96 of 97 general sectors. K per-sector sups decrease to 1.0072 at a = 60.
  - Small divisors do not appear on a fixed line Re lam = mu.
- **Actual nonlinear recursion, computed to N = 23 [C]:**
  - The worst-case small-divisor amplification never materializes. At the six near-resonant levels with dist < 0.45 (N = 6, 11, 13, 16, 18, 23), the actual gain is only 0.011% to 0.34% of the model worst case ||T_N||.
  - For N = 6: ||T|| = 332.35, but actual gain = 0.493.
  - For N = 23 (dist 0.0734): ||T|| = 494.62, but actual gain = 0.053, a 9300x suppression.
  - For N >= 4, the actual gain in every sector is <= 1.31.
  - Admissibility (Lemma B on actual sources) holds at every order, with mass-weighted residual <= 2.6e-6 (<= 6e-8 through N = 19).
  - The trivial sector a = 0 is automatically closed: |d S_N| / (|D4| |S_N|) <= 5e-14 through N = 19, growing by accumulated round-off to 4e-9 at N = 23. This is consistent with the tau2 / Lambda^5_7 identity.
- **Growth of the formal series:** ||eta_N|| grows geometrically, with ratio ||eta_N|| / ||eta_{N-1}|| = 1.6188 (N=10), 1.6746 (N=15), 1.7581 (N=23).
  - The ratio is still creeping up, by +0.0135, +0.0126, +0.0113, +0.0103, +0.0096, +0.0092, +0.0087, +0.0082 over the last eight steps, so the increments are shrinking.
  - The data cannot yet distinguish a finite limit (radius > 0; fit R ~ 1.92) from slowly unbounded growth (the best fit over N = 16..23 is ratio = 1.157 + 0.192 ln N, rss 1.4e-6; next is R + c/N with R = 1.916, rss 5.1e-6; then a + bN, rss 2.0e-5).
  - So convergence of the formal series is **not** established numerically. It is not refuted either.

## 1. Setup (recap)

- Cone C(S3xS3), with S3xS3 = SU(2)^3/Delta SU(2) nearly Kahler. Sectors are (a,b,c), with Casimir c = 1.5 * sum a(a+2). Genuine (gamma) roots satisfy (lam+3)(lam+4) = c. T-singular rates satisfy c = 4(lam+1)(lam+3).
- Seed: the (2,2,0) mode with lam1 = (-7+sqrt 97)/2 = 1.424428901. The solution is K-invariant, K = diag SU(2)_12 x SU(2)_3, so only sectors (a,a,0) with even a enter, with one K-invariant vector each. Roots: r(a) = (-7+sqrt(1+12a(a+2)))/2, so r(2) = lam1, r(4) = 5, r(6) = 8.5104, r(8) = 12, ...
- Series: phi = phi_C + sum_N t^N r^(N lam1) eta_N. At order N the source is S_N = coefficient of t^N in Theta(phi_C + sum_{j<N} t^j eta_j), from the exact Hitchin power series. eta_N solves M(N lam1) eta_N = [0; -D4 S_N] sector by sector, in the minimum-norm gauge (T_N = M^+ [0; -D4] on Z = ker T_G2 D4).

## 2. Engine validation [C]

- Exact first derivative D1 against finite differences: max deviation 1.77e-12.
- First-order checks: closed 1.1e-14, d Theta-prime 1.5e-14, pi1 6.3e-15, pi7 4.5e-15, equivariance 7.3e-16 (all relative). Result: pass.
- Fast series engine against an independent reference series implementation: max relative deviation 3.5e-15. t^2 coefficient against (1/2) Theta-double-prime(eta1, eta1): 6.7e-16.
- Sector (2,2,0) lean basis: invariance error 4.4e-16; K-invariance error 1.1e-16.
- At every level, the least-squares fit of S_N onto the sectors a <= 2N has residual at most 1.1e-13.

## 3. The actual nonlinear recursion, N = 2..23 [C]

The section norm is the L2 norm over the sampled SU(2)^3 points, divided by sqrt(dim). eta_1 is normalized to norm 1. "Gain" is |eta_N in sector| / |S_N coefficient in sector|. "Share" is the fraction of eta_N in the near-resonant sector that lies along the worst singular direction y* of T_N. The model worst case is gain = |T_N|.

| N | rate N lam1 | norm eta_N | norm^(1/N) | ratio to N-1 | nearest K-root sector a | dist | worst-case \|T_N\| | actual gain | gain/\|T\| | share on y* | admissibility | max sector residual |
|----|------------|----------------|------------|------------|------------|----------|------------|----------|----------|----------|--------------|--------------|
| 2 | 2.8489 | 1.1141e+00 | 1.0555 | - | 2 | 1.4244 | 4.00 | 3.466 | 0.8662 | 0.666 | 6.5e-15 | 1.4e-14 |
| 3 | 4.2733 | 1.3346e+00 | 1.1010 | 1.1979 | 4 | 0.7267 | 11.20 | 0.344 | 0.0307 | 0.269 | 1.6e-14 | 5.1e-14 |
| 4 | 5.6977 | 1.6645e+00 | 1.1359 | 1.2472 | 4 | 0.6977 | 12.68 | 0.312 | 0.0246 | 0.307 | 8.0e-14 | 2.1e-12 |
| 5 | 7.1221 | 2.1410e+00 | 1.1645 | 1.2862 | 6 | 1.3883 | 8.18 | 0.301 | 0.0368 | 0.397 | 9.3e-13 | 3.0e-11 |
| 6 | 8.5466 | 2.8840e+00 | 1.1931 | 1.3471 | 6 | 0.0362 | 332.35 | 0.493 | 0.0015 | 0.023 | 4.9e-13 | 1.9e-10 |
| 7 | 9.9710 | 4.1302e+00 | 1.2246 | 1.4321 | 6 | 1.4606 | 8.74 | 0.661 | 0.0756 | 0.594 | 1.5e-13 | 1.2e-09 |
| 8 | 11.3954 | 6.2851e+00 | 1.2583 | 1.5217 | 8 | 0.6046 | 25.13 | 0.305 | 0.0121 | 0.303 | 2.1e-12 | 7.5e-09 |
| 9 | 12.8199 | 9.9686e+00 | 1.2911 | 1.5861 | 8 | 0.8199 | 19.41 | 0.310 | 0.0160 | 0.340 | 1.8e-12 | 2.6e-07 |
| 10 | 14.2443 | 1.6138e+01 | 1.3206 | 1.6188 | 10 | 1.2360 | 14.87 | 0.236 | 0.0159 | 0.459 | 4.4e-11 | 7.9e-06 |
| 11 | 15.6687 | 2.6349e+01 | 1.3464 | 1.6328 | 10 | 0.1885 | 101.18 | 0.245 | 0.0024 | 0.075 | 1.3e-11 | 7.2e-06 |
| 12 | 17.0931 | 4.3236e+01 | 1.3687 | 1.6409 | 10 | 1.6129 | 12.28 | 0.257 | 0.0209 | 0.444 | 8.9e-12 | 1.2e-04 |
| 13 | 18.5176 | 7.1329e+01 | 1.3885 | 1.6498 | 12 | 0.4379 | 50.77 | 0.175 | 0.0034 | 0.252 | 3.6e-10 | 2.8e-03 |
| 14 | 19.9420 | 1.1850e+02 | 1.4064 | 1.6613 | 12 | 0.9865 | 23.27 | 0.188 | 0.0081 | 0.369 | 1.9e-10 | 8.5e-02 |
| 15 | 21.3664 | 1.9843e+02 | 1.4229 | 1.6746 | 14 | 1.0614 | 23.94 | 0.124 | 0.0052 | 0.613 | 4.3e-10 | 2.6e-01 |
| 16 | 22.7909 | 3.3497e+02 | 1.4382 | 1.6881 | 14 | 0.3631 | 71.90 | 0.139 | 0.0019 | 0.363 | 1.6e-09 | 1.9e-01 |
| 17 | 24.2153 | 5.6968e+02 | 1.4524 | 1.7007 | 16 | 1.6828 | 16.98 | 0.085 | 0.0050 | 0.299 | 6.3e-09 | 3.5e-01 |
| 18 | 25.6397 | 9.7530e+02 | 1.4658 | 1.7120 | 16 | 0.2584 | 113.25 | 0.100 | 0.0009 | 0.147 | 5.8e-08 | 3.9e-01 |
| 19 | 27.0641 | 1.6798e+03 | 1.4783 | 1.7223 | 16 | 1.1660 | 25.72 | 0.112 | 0.0043 | 0.684 | 1.2e-08 | 4.2e-01 |
| 20 | 28.4886 | 2.9093e+03 | 1.4900 | 1.7320 | 18 | 0.8786 | 36.91 | 0.068 | 0.0018 | 0.130 | 1.6e-05 | 4.5e-01 |
| 21 | 29.9130 | 5.0655e+03 | 1.5011 | 1.7411 | 18 | 0.5459 | 60.71 | 0.079 | 0.0013 | 0.184 | 2.4e-05 | 6.5e-01 |
| 22 | 31.3374 | 8.8639e+03 | 1.5116 | 1.7499 | 20 | 1.4978 | 23.77 | 0.043 | 0.0018 | 0.090 | 2.7e-04 | 6.5e-01 |
| 23 | 32.7619 | 1.5584e+04 | 1.5216 | 1.7581 | 20 | 0.0734 | 494.62 | 0.053 | 0.0001 | 0.008 | 1.0e-03 | 6.5e-01 |

Column notes:
- "admissibility" and the gain columns refer to the nearest-root sector only.
- "max sector residual" is the unweighted relative least-squares residual over all sectors. Its large values come from top sectors with negligible mass; see item 3 below.
- For N = 20..23 the nearest-sector admissibility (1.6e-5 to 1.0e-3) is relative to a sector carrying a small mass fraction. The mass-weighted admissibility residual over all sectors is <= 2.6e-6.

**What the recursion shows.**

1. **Suppression of near-resonant spikes [C].** The model operator T_N = M(N lam1)^+ [0; -D4] has norm about 1.5 N lam1 / dist (earlier working estimate), which spikes at near-resonant N. On the actual sources, the projection onto the worst singular direction is small, so the spikes are suppressed. Near-resonant levels:

| N | sector | dist | worst-case \|\|T_N\|\| | actual gain | suppression factor \|\|T_N\|\|/gain | share on y* |
|---|---|---|---|---|---|---|
| 6 | a=6 | 0.0362 | 332.35 | 0.493 | 674 | 0.023 |
| 11 | a=10 | 0.1885 | 101.18 | 0.245 | 413 | 0.075 |
| 13 | a=12 | 0.4379 | 50.77 | 0.175 | 290 | 0.252 |
| 16 | a=14 | 0.3631 | 71.90 | 0.139 | 517 | 0.363 |
| 18 | a=16 | 0.2584 | 113.25 | 0.100 | 1133 | 0.147 |
| 23 | a=20 | 0.0734 | 494.62 | 0.053 | 9332 | 0.008 |

   Over all sectors and all N >= 4, max actual gain = 1.31 (N = 22, a = 32, a sector carrying negligible mass). The suppression factor does not decay with N: it is 674 at N = 6 and 9332 at N = 23. At N = 2 and N = 3 the a = 2 gains are 3.466 and 1.646. **Cancellation does suppress the worst-case ~j^2-type spikes on every level computed.** This is a numerical statement for N <= 23 only. There is no proof that it persists.

2. **Admissibility / Lemma B on actual sources [C].** In every sector a >= 2, the source D4 S_N lies in the admissible subspace Z up to residual <= 5.8e-8 for N <= 19 (<= 2e-12 for N <= 8). For N = 20..23 the source-mass-weighted admissibility residual is 7.2e-8, 1.6e-7, 1.2e-6 and 2.6e-6. Unweighted values near 1 occur only in top sectors with relative mass < 5e-9. The trivial sector a = 0 is closed to round-off: |D4 S_N| relative <= 4.9e-14 for N <= 19, then 9.9e-12, 5.7e-11, 2.7e-11 and 4.1e-9 for N = 20..23 (accumulated round-off). So eta_N = 0 there. For N >= 21 the value exceeded the 1e-11 cutoff, and the solver reports a meaningless relative residual (~0.65) for this pure-noise right-hand side. This is the same artifact diagnosed in N = 3 before the patch.

3. **Accuracy [C].**
   - Fit residual <= 1.1e-13 at every level.
   - The per-sector least-squares residual is large only in the highest sectors (a ~ 2N). Those sectors carry less than 1e-6 of the source mass, and their error comes from the lean basis truncation at |weight| <= 8.
   - Weighted by source mass, the worst residual (excluding the a = 0 noise case) is <= 3.0e-10 through N = 19 and 3.0e-8 at N = 20. Accuracy degrades slowly with N, so levels beyond about 25 would need a larger lean basis. The log line "maxres" (up to 0.42) is that unweighted relative number in negligible sectors.

4. **Growth [C, inconclusive].**
   - ||eta_N||^(1/N) rises from 1.0555 (N=2) to 1.5216 (N=23).
   - The consecutive ratios rise and are still increasing, but by shrinking steps after N = 16.
   - Ratios N = 18..23: 1.7120, 1.7223, 1.7320, 1.7411, 1.7499, 1.7581.
   - Fits over N = 16..23:
     - R + c/N gives R = 1.916 (rss 5.1e-6).
     - a + bN gives b = 0.0099 (rss 2.0e-5).
     - a + b ln N gives 1.157 + 0.192 ln N (rss 1.4e-6).
   - Under the convergent model, the radius in t would be about 1/1.92 = 0.52 (with ||eta1|| = 1). The log model would mean radius 0.
   - Honest reading: undecided.
   - Scaling note [P]: on the exact cone the series is a power series in t r^(lam1). A radius R > 0 in t gives a torsion-free G2 structure on r < (R/t)^(1/lam1), which is a neighbourhood of the tip for every t.

## 4. Route B: weighted Banach / Lockhart-McOwen / fixed point

### (a) Ellipticity / indicial roots / window

- **Casimir bound [P].** Window W = (lam1, 2 lam1] = (1.424429, 2.848858].
  - A gamma-root (lam+3)(lam+4) = c lies in W only if c < (2lam1+3)(2lam1+4) = 40.058.
  - A T-singular rate c = 4(lam+1)(lam+3) lies in W only if c < 4(2lam1+1)(2lam1+3) = 90.046.
  - Since sum a(a+2) = sum a^2 + 2s >= s^2/3 + 2s (Cauchy-Schwarz, s = a+b+c), we get c >= 1.5(s^2/3 + 2s). This exceeds 90.046 as soon as s >= 11 (exact minima: s=11 gives 94.5, s=18 gives 216, s=20 gives 261).
  - Any label >= 7 also gives c >= 94.5.
  - Hence **no sector with a+b+c >= 11 (in particular none with a+b+c > 18) can have a gamma-root or a T-singular rate in W.**
  - Both root equations have only real roots for c >= 0, so there are no complex indicial roots of these types.
- **Exact list [C] (earlier working pencil scan, all sectors with sum <= 18; not among the stored results of v1.0.0).** The only genuine roots in W are 2.520797 in (4,0,0) and 2.764982 in (3,2,1). Casimir candidates in W of even sum are (2,2,2) [2.5208], (3,2,1) and (4,0,0). The pencil shows no kernel in (2,2,2). T-singular candidates produce no rank drop of M.
- **K-family [P].** r(a) = (-7 + sqrt(1+12a(a+2)))/2 gives r(2) = lam1 and r(4) = 5 > 2 lam1. So the K-reduced problem has **no** root in W, and the gap at mu = 2 lam1 is min(mu - lam1, 5 - mu) = 1.4244.
- **Needed for full [P]:** Lemma R-completeness. Theorem R (doc 03) proves that genuine roots are gamma-roots. That M(lam) degenerates **only** at gamma-roots or T-singular rates is [C] (sum <= 18, K-family a <= 120), not proved for all sectors.

### Mellin / Plancherel resolvent on the exact cone [C]

- d and Theta' are scale covariant: L(r^lam u) = r^(lam-1) M(lam) u.
- So on the exact cone the min-norm solution operator acts as the Mellin multiplier T(lam) = M(lam)^+ [0; -D4(lam)] on Z = ker T_G2 D4(lam), sector by sector.
- Its norm on r^mu-weighted L2 is N(mu) = sup over tau and sectors of ||T(mu + i tau)|| [P, Plancherel].
- T is order 0 and block-diagonal in (sector, tau). So the same bound holds on b-Sobolev H^k_mu defined by the multiplier (1+tau^2+c)^(k/2) [P]. This norm is equivalent to the usual one up to constants, which are not computed.

Grid: tau in [0,40] (103 points) plus 5 negative tau.

K-family, a = 2..60:

| mu | N(mu) | attained | (mu - lam1) N(mu) | per-a sup at a = 4, 6, 10, 20, 40, 60 |
|---|---|---|---|---|
| 1.6000 | 28.4094 | a=2, tau=0.0 | 4.99 | 2.122, 1.439, 1.156, 1.040, 1.010, 1.005 |
| 1.9726 | 9.4611 | a=2, tau=0.0 | 5.19 | 2.413, 1.523, 1.181, 1.046, 1.012, 1.005 |
| 2.1366 | 7.4106 | a=2, tau=0.0 | 5.28 | 2.566, 1.564, 1.193, 1.049, 1.013, 1.006 |
| 2.4000 | 5.5648 | a=2, tau=0.0 | 5.43 | 2.855, 1.635, 1.214, 1.054, 1.014, 1.006 |
| 2.7000 | 4.3962 | a=2, tau=0.0 | 5.61 | 3.269, 1.726, 1.239, 1.060, 1.015, 1.007 |
| 2.8489 | 4.0008 | a=2, tau=0.0 | 5.70 | 3.518, 1.775, 1.252, 1.063, 1.016, 1.007 |

Observations:
- The supremum is always at a = 2, tau = 0.
- (mu - lam1) N(mu) stays between 4.99 and 5.70, which is consistent with a simple pole at lam1.
- Per-sector sups decrease monotonically toward 1 as a grows.

General even sectors (labels sum <= 18, 97 non-empty sectors):
- mu = 1.9726: N(mu) = 10.4708 at (4, 0, 0), tau = 0. Next largest: (2, 2, 0) 9.461; (3, 2, 1) 7.417; (3, 3, 0) 4.902. The per-sector sup is attained at tau = 0 in 96 of 97 sectors (the exception, (2, 0, 0), has its sup at tau = 7.25 but is not the maximum).
- mu = 2.2: N(mu) = 18.2190 at (4, 0, 0), tau = 0. Next largest: (3, 2, 1) 10.579; (2, 2, 0) 6.851; (3, 3, 0) 6.076. The per-sector sup is attained at tau = 0 in 96 of 97 sectors (the exception, (2, 0, 0), has its sup at tau = 1.65 but is not the maximum).
- These are for the full (non-K) problem between lam1 and the first non-K window root 2.520797. Raising mu from 1.9726 to 2.2 roughly doubles the (4,0,0) contribution (10.47 to 18.22) as mu approaches 2.5208. This is why the full problem has a narrower usable window than the K-reduced one.

### (b) Fredholm property and index

- [P, conditional on the gauge lemma G below] On the exact cone with mu not an indicial root, a Mellin multiplier with uniformly bounded inverse on the line gives an isomorphism in H^k_mu. Lockhart-McOwen then gives Fredholmness on the truncated cone, with the index jumping across a root by the dimension of its kernel.
- K-reduced: the index changes by exactly 1 across lam1 (one K-invariant vector in (2,2,0)) and by 0 across all of (lam1, 5).
- [O] Lemma G (elliptic gauge): the min-norm gauge used sector-wise equals, up to bounded operators, an elliptic gauge-fixed system (e.g. d*-type slice for the diffeomorphism action). Sector-wise it is implemented and bounded (table above). Equivalence with a differential slice is not proved.

### (c) Nonlinear remainder, weights, contraction

- **Pointwise constants [C].** These are at phi_C, in the orthonormal 35-dim basis:
  - |phi_C| = sqrt 7 = 2.645751, and ||Theta'(phi_C)|| = 4/3.
  - sup over |u|=1 of |Theta''(u,u)| = 1.5582 (power iteration from 1500 starts).
  - So |Q(u)| <= 0.779 |u|^2 + O(|u|^3). Sampled max |Q(u)|/|u|^2 = 0.523, 0.529, 0.520, 0.640 at |u| = 0.05, 0.1, 0.2, 0.3.
- **Weights [P].** On r <= 1, Q(t eta1 + psi) = O(r^(2 lam1)), and 2 lam1 >= mu for every mu in W. Also Q(psi) = O(r^(2mu)), which is contained in r^mu. So the remainder lands in the weight space.
- **No derivative loss [P].** Q is pointwise algebraic (Theta is algebraic in phi), and T is order 0 from Theta-sources to eta.
- **Cutoff construction.** Take chi = 1 on r <= 1/2, supported in r <= 1, and chi~ = 1 on supp chi. Define F(psi) = -T( chi Q(t chi~ eta1 + psi) ) on the whole exact cone.
  - If the source is admissible, then on {chi = 1} we get d(eta) = 0 and d Theta(phi_C + t eta1 + psi) = 0. That is torsion-free near the tip.
- **Contraction (conditional).** Let K_k be the algebra constant of H^k_mu (k >= 4 > 7/2) and C_H the bilinear norm of Theta'' near phi_C (>= 1.558).
  - F maps the ball of radius rho = t||eta1|| into itself and contracts there if t ||eta1||_{H^k} < 1 / (4 N(mu) K_k C_H).
  - At mu = 2 lam1, with N = 4.0008 and C_H ~ 1.56, this gives **eps0 ~ 0.040 / K_k**.
  - K_k and C_H (bilinear) are not computed, so eps0 is not explicit [O].
- **Formal Lemma B [P, sketch].** If phi_{<N} is closed and d Theta(phi_{<N}) = O(t^N), then the pi7 identity for closed forms, at leading order, gives pi7_{phi_C}(d S_N) = 0. The numerics confirm this to <= 6e-8 through N = 19 and <= 2.6e-6 (mass-weighted) through N = 23. This is why the formal recursion never hits an obstruction.

## 5. Status of every step

| Step | Status | Evidence |
|---|---|---|
| Engine: exact Hitchin series, derivatives, sector bases | [C] | deviations 1e-12 to 1e-16 (section 2) |
| Recursion eta_N solvable at every order N <= 23 | [C] | weighted admissibility <= 2.6e-6; a = 0 automatically closed |
| Formal solvability at all orders (formal Lemma B) | [P] sketch + [C] | leading-order pi7 identity |
| Near-resonant spikes suppressed in actual coefficients | [C] for N <= 23 | suppression 290x to 9332x |
| Convergence of the formal series (radius > 0) | [O] | ratios 1.62 to 1.76 still rising, with shrinking increments; fit inconclusive |
| No window root for a+b+c >= 11 | [P] | Casimir bound, given Lemma R-completeness |
| Lemma R-completeness (M degenerates only at gamma / T-singular rates) | [C] sum <= 18, K a <= 120; [O] in general | earlier working scans |
| Window roots (full problem) = {2.520797 (4,0,0), 2.764982 (3,2,1)} | [C] | earlier working pencil scan |
| K-family has no root in (lam1, 2 lam1]; gap 1.4244 at mu = 2 lam1 | [P] | explicit r(a) |
| No complex roots on the line; worst case at tau = 0 | [P] for root equations; [C] for norms | tau scan |
| Exact-cone weighted resolvent bound N(2 lam1) = 4.0008 (K) | [C] for a <= 60 | Mellin scan |
| Uniform bound over all sectors (large c) | [O] Lemma A | per-sector sup 1.0072 at a = 60, decreasing |
| Plancherel: L2_mu / H^k_mu norm = Mellin sup | [P] | exact cone, block-diagonal multiplier |
| Fredholm and index on truncated cone | [P] given Lemma G | Lockhart-McOwen |
| Elliptic gauge equivalence | [O] Lemma G | |
| Remainder lands in weight space; no derivative loss | [P] | 2 lam1 >= mu; Q pointwise; T order 0 |
| Pointwise Taylor constants of Theta | [C] | 1.5582; sampled 0.52 to 0.64 |
| Algebra constant K_k and explicit eps0 | [O] Lemma K | eps0 ~ 0.040/K_k |
| Admissibility with cutoff (nonlinear, non-formal) | [O] Lemma NB | |
| Existence of the K-invariant torsion-free G2 deformation of the cone tip at rate lam1 (Route B) | [O], conditional on A, NB, K (and G for Fredholm language) | |

## 6. What is still open (exact lemmas)

1. **Lemma A (uniform resolvent).** sup over tau in R and over all sectors of ||T(mu + i tau)|| < infinity for mu = 2 lam1 (K-family), and for mu in (lam1, 2.520797) (full problem). Numerically, the per-sector sup tends to 1 (1.0072 at a = 60). Needed: an asymptotic expansion of M(lam) for c -> infinity, uniform in tau, showing ||M^+ D4|| -> 1.
2. **Lemma NB (nonlinear admissibility with cutoff).** For closed u small in H^k_mu, the source chi Q(t chi~ eta1 + u) must be admissible, or the inadmissible part must be absorbed. The pi7 identity holds with respect to phi_C + u, not phi_C, so the linear projection leaves an O(|u|^2) defect plus a d chi term. Needed: either a modified operator that includes the nonlinear pi7 projection, or a proof that the defect vanishes on {chi = 1}. The formal version is proved and verified.
3. **Lemma K (product constant).** The explicit constant K_k in ||fg||_{H^k_{mu1+mu2}} <= K_k ||f||_{H^k_{mu1}} ||g||_{H^k_{mu2}} on (0,1] x S3xS3 for k >= 4. Together with the bilinear norm of Theta'', this makes eps0 = 1/(4 N(mu) K_k C_H) explicit.
4. **Lemma G (gauge).** The sector-wise min-norm gauge must be equivalent to an elliptic slice, so that Lockhart-McOwen Fredholm theory applies literally.
5. **Lemma R-completeness.** M(lam) degenerates only at gamma-roots and T-singular rates, for all sectors.
6. **Formal series convergence**, as an independent check. More levels are needed (N >= 30 with an enlarged lean basis), or an analytic majorant using the observed suppression.

## 7. Computation notes

- nl_s3s3.py: the nonlinear recursion engine (computes eta_N order by order).
- mellin_routeB.py: the Mellin-line resolvent scan for Route B.
- hess_const.py: the product / Hessian constant computation.
- Per-order diagnostics were recorded for each level N = 2..23 (per-sector gains, residuals and admissibility), together with the computed coefficients eta_N.
- The Mellin resolvent scan and the Hessian constant computation each produced a separate result file, and each run kept a log.
- These scripts and the per-level outputs are not included in this repository version; the numbers above are quoted from their logs and are not re-run by `tests/`.
- Results for orders beyond N = 23 are not part of this document.
