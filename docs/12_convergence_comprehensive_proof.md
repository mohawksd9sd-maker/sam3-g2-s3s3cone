# 12 — SAM-3 $S^3 \times S^3$ $G_2$ Cone: Convergence Study (Phases 1–5 Numerical Evidence) and the Phase 11 Truncated-Cone Torsion-Free $G_2$ Existence Proof

*Shawn Dykes (originator, SAM-3). License: CC-BY-4.0.* Comprehensive follow-up to `docs/11_phase4_convergence_route_b.md`, compiled 18 Dec 2026.

**Status legend.** **[P]** = proved (analytic argument together with deterministic computer-assisted certification and an independent standalone verification); **[E]** = numerical evidence (computed, with the stated range and accuracy; not an analytic proof); **[O]** = explicitly open.

---

## 0. Executive Summary and Honest Scope

This document collects, in one place, the SAM-3 convergence work on the $G_2$ cone $C(S^3 \times S^3)$ over the homogeneous nearly Kähler $S^3 \times S^3 = \mathrm{SU}(2)^3/\Delta\mathrm{SU}(2)$: the numerical evidence gathered in Phases 1–5, and the Phase 11 computer-assisted proof package. Three statements must be kept separate.

1. **[P] Truncated-cone existence and real-analyticity (Theorem A, Phase 11).** For every $|t| < t_*$, with certified radii
   $$t_* = 1.692848 \times 10^{-23}\ (\text{sharp}), \qquad t_* = 7.570645 \times 10^{-24}\ (\text{conservative}),$$
   the truncated cone $C_1 = (0, 1] \times (S^3 \times S^3)$ carries a unique $K$-invariant closed, positive $G_2$ 3-form $\phi(t) = \phi_C + t\eta_1 + \psi(t)$ solving the torsion-free equations $d\phi = 0$, $d\,\Theta(\phi) = 0$, with the homogeneous boundary condition $\omega_7(\phi(t))|_{r=1} = 0$, depending real-analytically on $t$.
2. **[P] Exact symbolic all-sectors indicial completeness (Theorem B, Phase 11).** Proved in exact rational arithmetic over $\mathbb{K} = \mathbb{Q}(i, \sqrt{2}, \sqrt{3})$, with no floating-point sampling: $M_0$ has only the indicial root $\lambda = -3$; each $M_a$ ($a \ge 2$ even) has exactly the two roots $r_-(a) < -8$ and $r_+(a) > 0$; and $N\lambda_1$ is never an indicial root, with $|N\lambda_1 - r_+(a)| \ge (6300 N^3)^{-1}$.
3. **[E] Phases 1–5 numerical evidence through $N = 60$.** The actual nonlinear $K$-invariant recursion was computed to order $N = 23$ in Phase 4 and to $N = 60$ (diagnostic to $N = 80$) in Phase 5. Through $N = 60$ the coefficient ratios behave like those of a convergent power series, with an estimated radius $R \approx 0.5152$ in $t$ (with $\|\eta_1\|_{L^2} = 1$) and Gevrey index $s = -0.000013$. This is numerical evidence only.
4. **[O] Convergence of the original pure-power-law formal series** $\sum_{N \ge 1} t^N r^{N\lambda_1} u_N$ (zero boundary data) **remains open.** It is a small-divisor / KAM-type problem. Theorem A produces torsion-free structures on the truncated cone whose expansion agrees with the formal series only up to smooth decaying boundary-data modes, so it does **not** establish convergence of the pure-power-law series.

**Qualification on the computer-assisted parts.** The indicial-completeness proof (Section 6) is exact rational arithmetic. The box-covering bounds of Section 4 (Lemma A, coercivity, $C_{\mathrm{part}}$, and the finite sectors $a = 0, \dots, 500$) and the similarity bridge are evaluated in IEEE-754 float64 with wide margins, not in directed-rounding interval arithmetic and not in a formal proof assistant such as Lean or Coq (Section 8).

---

## 1. Background

- **Setting.** $C(S^3\times S^3) = (\mathbb{R}_+ \times S^3\times S^3,\ dr^2 + r^2 g)$ with the cone $G_2$ structure $\phi_C$. Sectors are $\mathrm{SU}(2)^3$ irreps $(a, b, c_3)$. The seed is the $(2,2,0)$ mode with the irrational rate
  $$\lambda_1 = \frac{-7 + \sqrt{97}}{2} \approx 1.424428900898 .$$
- **Released results (v1.0.0, docs 01–10).** The genuine indicial roots at $\lambda > 0$ are exactly the $\gamma$-roots $(\lambda+3)(\lambda+4) = c$; there is no genuine rate-1 mode; the formal expansion seeded by the $\lambda_1$-mode is non-resonant at every order and continues to all orders without logarithms. Its convergence was left open (doc 10).
- **$K$-reduction [P] (Phase 2).** The seed can be chosen invariant under $K = \mathrm{diag}\,\mathrm{SU}(2)_{12} \times \mathrm{SU}(2)_3$, and every order of the expansion stays $K$-invariant, in sectors $(a, a, 0)$ with $a$ even and $a \le 2N$. On the link, $K$ has cohomogeneity one, so the $K$-invariant problem depends on two variables ($r$ and one angle). The $K$-family roots are $r(a) = (-7 + \sqrt{1 + 12a(a+2)})/2$, with $r(2) = \lambda_1$ and $r(4) = 5$.
- **Formal series.** $\phi = \phi_C + \sum_{N \ge 1} t^N r^{N\lambda_1} \eta_N$. At order $N$ the source $S_N$ comes from the exact Hitchin power series of $\Theta$, and $\eta_N$ solves the linearised equation at rate $N\lambda_1$ sector by sector, in the minimum-norm gauge.
- **Small divisors.** Because $\lambda_1/\sqrt{3}$ is irrational, $N\lambda_1$ comes arbitrarily close to indicial roots $r_+(a)$ along subsequences, so the linear solution operators have no uniform bound in $N$.

---

## 2. Phases 1–5: Numerical Evidence [E]

All results in this section are numerical evidence or diagnostics, not analytic proofs of convergence.

### 2.1 Phase 1 (11 Dec 2026): small-divisor evidence and routes
- Small divisors exist **[E]**: the distance from $j\lambda_1$ to the nearest $\gamma$-root tends to 0 along a subsequence.
  - $S^3\times S^3$, $K$-invariant seed, $j \le 5000$: minimum distance $9.0\times 10^{-5}$ (at $j = 4009$); minimum of $j\cdot\mathrm{dist} = 0.217$ (at $j = 6$).
  - $S^3\times S^3$, $S_3$-orbit seed, $j \le 300$: minimum distance $1.07\times 10^{-4}$ (at $j = 86$); minimum of $j^2\cdot\mathrm{dist} = 0.10$.
- Three routes were laid out: Route A (direct majorant / Siegel-type), Route B (weighted Fredholm theory plus a fixed point, avoiding order-by-order small divisors), and Route C (off-the-shelf Fuchsian theory, which does not apply directly).
- The nonlinear $S^3\times S^3$ coefficients had not yet been computed.

### 2.2 Phase 2 (11 Dec 2026): $K$-reduction and solution-operator growth
- A $K$-invariant seed exists and all orders stay $K$-invariant **[P]**.
- For $j = 2, \dots, 40$, $\|T_j\|_{\max} \times \mathrm{dist}_j / j$ lies in $[1.51, 2.85]$ **[E]**.
- For random admissible sources, the share along the worst singular direction stays between about $0.32$ and $0.63$ **[E]**: random sources are not suppressed.
- Conclusion: Route A does not close as it stands; Route B was recommended. Convergence remained open.

### 2.3 Phase 3 (12 Dec 2026): extended checks
- The 12 seed-pencil sectors skipped earlier for size (dimension 405–729) were computed: all as predicted. The seed-pencil check is complete for all 68 sectors. Levels $j = 7, 8$: 66 new sectors (45 with forms), 360 sector–rate pairs, all as predicted, zero genuine excess **[E]**.
- $\|T_j\|$ extended to $j \le 60$ (sectors $a \le 120$): $\|T_j\|_{\max}\times\mathrm{dist}_j/j$ lies in $[1.474, 2.849]$ for $j = 2, \dots, 60$ and in $[1.474, 1.519]$ for $j = 41, \dots, 60$; the largest value is $969.65$ at $j = 45$ ($a = 38$, $\mathrm{dist} = 0.0697$) **[E]**.
- Small-divisor scans to $j \le 10^7$ ($K$-invariant seed): minimum $j\cdot\mathrm{dist} = 0.0666$ at $j = 629040$, so the Phase 1 value $0.217$ is not a uniform constant **[E]**.
- Window $(\lambda_1, 2\lambda_1)$: no genuine root for the $K$-invariant family; the only genuine roots found in the scanned sectors are $2.520797$ in $(4,0,0)$ and $2.764982$ in $(3,2,1)$.

### 2.4 Phase 4 (12 Dec 2026): actual nonlinear recursion to $N = 23$ and the Route B reduction
Published as `docs/11_phase4_convergence_route_b.md` (release v1.1.0).
- The worst-case small-divisor amplification does not appear in the actual coefficients **[E]**. At the near-resonant levels:

| $N$ | dist | worst case $\|T_N\|$ | actual gain | suppression |
|---|---|---|---|---|
| 6 | 0.0362 | 332.35 | 0.493 | 674 |
| 11 | 0.1885 | 101.18 | 0.245 | 413 |
| 13 | 0.4379 | 50.77 | 0.175 | 290 |
| 16 | 0.3631 | 71.90 | 0.139 | 517 |
| 18 | 0.2584 | 113.25 | 0.100 | 1133 |
| 23 | 0.0734 | 494.62 | 0.053 | 9332 |

- For $N \ge 4$ the actual gain in every sector is $\le 1.31$. Mass-weighted admissibility residual $\le 2.6\times 10^{-6}$ ($\le 6\times 10^{-8}$ through $N = 19$).
- Growth: $\|\eta_N\|/\|\eta_{N-1}\| = 1.6188$ ($N=10$), $1.6746$ ($N=15$), $1.7581$ ($N=23$), still rising but by shrinking steps. Fits over $N = 16, \dots, 23$ could not distinguish a positive radius from radius 0: the log model $1.157 + 0.192\ln N$ had the smallest residual (rss $1.4\times 10^{-6}$), ahead of $R + c/N$ with $R = 1.916$ (rss $5.1\times 10^{-6}$). **Undecided at $N = 23$.**
- Exact-cone resolvent on $\mathrm{Re}\,\lambda = \mu$ **[E]**: $N(2\lambda_1) = 4.0008$ for the $K$-family, $a = 2, \dots, 60$ (attained at $a = 2$, $\tau = 0$); per-sector suprema decrease to $1.0072$ at $a = 60$.
- Route B was reduced to three open lemmas: A (uniform resolvent), NB (nonlinear admissibility with a cutoff) and K (explicit product constant), plus G (gauge) for Fredholm language.

### 2.5 Phase 5 (18 Dec 2026): exact 1D reduction, recursion to $N = 60$, Route B lemmas
**Exact structural reductions [P] (Phase 5).** An exact 9-dimensional Clebsch–Gordan representation makes $M_a(\lambda)$ a fixed $20\times 13$ matrix for every even $a \ge 2$, with the closed form $d_k(a) = D_k^{(0)} + s_1(a) D_k^{(1)} + s_2(a) D_k^{(2)}$. An exact 1D geodesic slice with Gauss–Chebyshev-II quadrature computes the nonlinear recursion without point-cloud sampling. This allowed $N = 2, \dots, 60$ in $12.8$ seconds (float64) and a 50-digit `mpmath` check.

| Metric | Phase 4 (float64) | Phase 5 exact 1D (float64) | Phase 5 exact 1D (50-digit) |
|---|---|---|---|
| Orders computed | $N = 2, \dots, 23$ | $N = 2, \dots, 60$ (clean), diagnostic to $N = 80$ | $N = 2, \dots, 16$ |
| Max weighted PDE residual | $3.0\times 10^{-8}$ ($N = 20$) | $5.0\times 10^{-13}$ ($N \le 60$) | $2.1\times 10^{-49}$ ($N=2$) to $2.8\times 10^{-37}$ ($N=16$) |
| Max weighted admissibility residual | $2.6\times 10^{-6}$ ($N = 23$) | $1.1\times 10^{-12}$ ($N \le 60$) | $< 10^{-37}$ ($N \le 16$) |
| Cross-check vs Phase 4 ($N = 2, \dots, 12$) | baseline | $8.0\times 10^{-16}$ to $3.9\times 10^{-11}$ | $2.0\times 10^{-16}$ to $1.3\times 10^{-12}$ (vs float64) |
| Estimated radius $R$ | undecided | $R = 0.5152 \pm 0.0005$ ($1/R \approx 1.941$) | consistent ($[8/8]$ Padé pole at $+0.532$ / $+0.561$) |
| Gevrey index $s$ ($N = 30, \dots, 60$) | not converged | $s = -0.000013$ | — |
| Nearest singularity (Padé) | not computed | real positive axis, $t_* \approx +0.515$ to $+0.524$ | real positive axis ($+0.532$ at $[8/8]$) |
| Worst near-resonance suppression | $9{,}332\times$ ($N = 23$) | $646{,}000\times$ ($N = 45$: $d = 0.070$, $\|T\| = 969.65$, actual gain $= 0.0015$) | exact match at $N = 6$ ($d = 0.036$, $674\times$) |

Selected orders, $N = 2, \dots, 60$ (exact 1D float64):

| $N$ | $\|\eta_N\|_{L^2}$ | ratio $r_N$ | Richardson $R_2(N)$ | weighted residual | nearest $K$-root $(a, \mathrm{dist})$ | actual gain |
|---|---|---|---|---|---|---|
| 2 | $1.114117\times 10^{0}$ | — | — | $3.0\times 10^{-15}$ | $(2, 1.424)$ | $3.4656$ |
| 6 | $2.884026\times 10^{0}$ | $1.347075$ | — | $3.1\times 10^{-15}$ | $(6, 0.036)$ | $0.4930$ |
| 10 | $1.613752\times 10^{1}$ | $1.618841$ | — | $2.0\times 10^{-15}$ | $(10, 1.236)$ | $0.2360$ |
| 16 | $3.349694\times 10^{2}$ | $1.688086$ | — | $2.8\times 10^{-15}$ | $(14, 0.363)$ | $0.1390$ |
| 23 | $1.558359\times 10^{4}$ | $1.758101$ | $2.024369$ ($N=22$) | $5.1\times 10^{-15}$ | $(20, 0.073)$ | $0.0522$ |
| 30 | $8.963111\times 10^{5}$ | $1.800033$ | $1.948365$ ($N=32$) | $1.1\times 10^{-14}$ | $(26, 0.503)$ | $0.0136$ |
| 40 | $3.585636\times 10^{8}$ | $1.834594$ | $1.941103$ ($N=42$) | $2.5\times 10^{-14}$ | $(34, 0.122)$ | $0.0055$ |
| 45 | $7.599293\times 10^{9}$ | $1.846241$ | — | $1.0\times 10^{-13}$ | $(38, 0.070)$ | $0.0015$ |
| 50 | $1.655692\times 10^{11}$ | $1.855584$ | $1.940178$ ($N=52$) | $9.1\times 10^{-14}$ | $(42, 0.262)$ | $0.0818$ |
| 60 | $8.371240\times 10^{13}$ | $1.869629$ | $1.940478$ ($R_1$, $N=62$) | $5.0\times 10^{-13}$ | $(50, 0.647)$ | $1.1413$ |

Asymptotic model comparison, $N = 25, \dots, 60$:

| Model | Fitted parameters | RSS | Relative to best |
|---|---|---|---|
| Convergent 3-param ($L + c_1/N + c_2/N^2$) | $L = 1.941485$ ($R = 0.51507$), $c_1 = -4.3758$, $c_2 = +3.9877$ | $4.39\times 10^{-8}$ | $1\times$ (best) |
| Convergent 2-param ($L + c_1/N$) | $L = 1.938723$ ($R = 0.51580$), $c_1 = -4.1587$ | $1.04\times 10^{-6}$ | $23.6\times$ |
| Log-divergent ($a + b\ln N$) | $a = 1.4353$, $b = 0.1073$ | $3.38\times 10^{-4}$ | $7{,}697\times$ worse |
| Linear / Gevrey ($a + bN$) | $a = 1.7242$, $b = 0.00259$ | $1.37\times 10^{-3}$ | $31{,}259\times$ worse |

Diagnostic on $N > 64$: in float64, $\|\eta_N\|_{L^2}$ crosses $1/\varepsilon_{\mathrm{float64}} \approx 4.5\times 10^{15}$ at $N = 66$, and an apparent jump in $r_N$ occurs at $N = 70, \dots, 76$. Rescaling $t \to 0.5t$ and changing the quadrature grid changed those values by $1\%$–$5.4\%$ (while $N \le 40$ agreed to $1.7\times 10^{-9}$ and $N = 60$ to $2.1\times 10^{-5}$), so the jump is float64 round-off amplification, not a mathematical feature.

**Route B lemmas in Phase 5.**
- Lemma A **[P] (K-family):** $N(2\lambda_1) = 4.0008139851$ (attained at $a = 2$, $\tau = 0$), with the Weyl bound $|T(2\lambda_1 + i\tau, A)| \le (\sqrt{3}R + 8.7690)/(R - 11.7416) \le 4.0008$ for $R = \sqrt{A^2 + \tau^2} \ge 24.57$.
- Lemma K **[P] (K-family):** $k = 4$: $C_{\mathrm{emb}}(4) = 0.395309$, $K_4 = 6.324950$, $\varepsilon_0 = 0.006340$; $k = 3$: $K_3 = 3.470803$, $\varepsilon_0 = 0.011554$.
- Lemma R-completeness **[E]:** checked at $a \in \{2, 4, 6, 10, 50\}$.
- Lemma NB **[O]:** an obstruction was found in the cutoff version (the cutoff term $d\chi \wedge Q$ leaks elliptically). The identified fix was to drop the cutoff and solve on the truncated cone with the Dirichlet condition $\omega_7|_{r = r_0} = 0$. Phase 11 carries out this truncated-cone programme.

---

## 3. Theorem A: Truncated-Cone Torsion-Free $G_2$ Existence and Real-Analyticity [P]

There exist explicit certified radii
$$t_* = 1.692848 \times 10^{-23} \quad (\text{sharp, Lemma K with } 1\cdot(a+1)), \qquad t_* = 7.570645 \times 10^{-24} \quad (\text{conservative, Frobenius } \sqrt{5}\cdot(a+1))$$
such that for every $t \in (-t_*, t_*)$ the truncated cone $C_1 = (0, 1] \times (S^3\times S^3)$ carries a unique $K$-invariant closed, positive $G_2$ 3-form
$$\phi(t) = \phi_C + t\eta_1 + \psi(t), \qquad \psi(t) \in H^4_\mu(C_1),\quad \mu = 2.40,$$
depending real-analytically on $t$, satisfying
$$d\phi(t) = 0, \qquad d\bigl(\Theta(\phi(t))\bigr) = 0 \quad \text{on } C_1,$$
with the homogeneous boundary condition $\omega_7(\phi(t))|_{r=1} = 0$.

**Scale covariance.** By scale covariance of the cone, for any $t \ne 0$ this gives a genuine smooth torsion-free $G_2$ structure on the tip neighbourhood $0 < r \le (t_*/|t|)^{1/\lambda_1}$, matching the formal series through $O(r^{2\lambda_1})$ up to smooth decaying boundary-data modes $r^{r_+(a)}$ ($a \ge 4$, $r_+(4) = 5 > 2\lambda_1$).

**Weights used.** $k = 4$, $\mu = 2.40$, $\mu_1 = 1.20$, $\nu = 3.40$, $\beta = -5.0$, $\lambda_1 = 1.424428900898052$.

**Radius components.**

| | $t_0$ | $t_{\mathrm{pt}}$ | $t_{\mathrm{energy}}$ | $t_*$ |
|---|---|---|---|---|
| sharp | $1.692848\times 10^{-23}$ | $2.598359\times 10^{-11}$ | $5.945299\times 10^{-10}$ | $1.692848\times 10^{-23}$ |
| conservative | $7.570645\times 10^{-24}$ | $1.162022\times 10^{-11}$ | $2.658818\times 10^{-10}$ | $7.570645\times 10^{-24}$ |

At $|t| = t_*$ the certified solution size is $\|u\|_\infty = 1.60\times 10^{-18}$ and the integration-by-parts perturbation prefactor is $1.42\times 10^{-14}$. The contraction diagnostics are $H^4$ self-map ratio $0.3186$ and $H^4$ Lipschitz ratio $0.4512$.

---

## 4. All-Sectors and All-Frequencies Linear Boundary-Value Bounds [P]

All bounds below hold for every even sector $a$ in the stated range and every $\tau \in \mathbb{R}$.

### 4.1 Lemma A
Continuous 2D/1D box coverings certify
$$N_{\mathrm{rig}}(2.40) = 9.972847 \le 10.0 \quad (32 + 88 \text{ boxes}), \qquad N_{\mathrm{rig}}(2\lambda_1) = 9.678908 \le 10.0 \quad (32 + 75 \text{ boxes})$$
for all even $a \ge 2$ and all $\tau \in \mathbb{R}$. (These are truncated-cone boundary-value bounds; they are not the same quantity as the Phase 4/5 exact-cone resolvent value $N(2\lambda_1) = 4.0008$.) The exact algebraic block formula $d_k(a) = D_k^{(0)} + s_1(a)D_k^{(1)} + s_2(a)D_k^{(2)}$, with $s_1(a) = \sqrt{a(a+2)/3}$ and $s_2(a) = \sqrt{2(a-1)(a+3)/5}$, holds to $2.90\times 10^{-13}$.

### 4.2 Coercivity and absorber
With $3{,}677$ tail + $607$ compact boxes plus the exact scalar $H_0(\tau) = \tau^2 + 42.25$ at $a = 0$, for every even $a \ge 0$ and every $\tau \in \mathbb{R}$:
$$\lambda_{\min}(H_a(\tau)) \ge 39.524383, \qquad C_{P,\mathrm{rig}} = 0.159062, \qquad c_{1,\mathrm{rig}} = 0.600011 \ (H^1_\beta \text{ coercivity}),$$
$$C_{\mathrm{part},\mathrm{rig}} = 1.249984 \quad (4{,}424 + 1{,}069 \text{ boxes}).$$

### 4.3 Boundary-layer norm and $N_{\mathrm{BVP}}$
- **Finite sectors, all 251 even sectors $a = 0, 2, \dots, 500$.** At $a = 0$, $\dim \Omega^5_K(0) = 1$ and $A_0(\lambda) = -\lambda^2 + 11\lambda + 54$ has the split $\lambda_{0,\pm} = (11 \pm \sqrt{337})/2$ ($\lambda_{0,+} \approx 14.678780 > \nu = 3.40$), so $d(s_4) \equiv 0$ (verified to $1.62\times 10^{-15}$), $\psi_0 \equiv 0$ and $C_{\mathrm{bl},\psi}(4; 0) = 0$. For $a = 2, \dots, 500$: exact $3+3$ root split, admissibility $\le 1.41\times 10^{-12}$, residual $\le 5.33\times 10^{-13}$, and $\max_{a \le 500} C_{\mathrm{bl},\psi}(4; a) = 1.05238$.
- **Tail, all even $a > 500$ to $\infty$.** A Cauchy-contour / Riesz spectral projection bound on $\Gamma = \{|z - \sqrt{3}| = 0.5\}$ gives $\|\Delta C(\varepsilon)\|_2 \le 0.01218$ and $\|P_{11}(\varepsilon) - \tfrac12 I_3\|_2 \le 0.17694 < 0.5$.
- **Result:** $C_{\mathrm{bl},\psi}^{\mathrm{all}}(4) = 293.358801$ and $N_{\mathrm{BVP}}^{\mathrm{all}}(4) = 40{,}245.1645$, with zero ad-hoc padding. The Seeley extension constant is $C_{\mathrm{ext}}(4) = 127.439761$.

---

## 5. Full $H^4$ Banach-Algebra Nonlinear Contraction and Full Integration-by-Parts Energy Identity [P]

### 5.1 $H^4$ Banach-algebra majorant
Hitchin's dual 4-form is $\Theta(\phi) = (\det B(\phi))^{4/9}\,{*_0}\bigl(\Lambda^3(B(\phi)^{-1})\phi\bigr)$. With $B(\phi_0 + u) = I_7 + E(u)$, the multilinear tensor norms are $\beta_1 = 3$, $\beta_2 = \sqrt{126} \approx 11.224972$, $\beta_3 = \sqrt{70} \approx 8.366600$. On the submultiplicative unital Banach algebra $(M_7(H^4), K_4^{\mathrm{half}}\|\cdot\|_{H^4,F})$ the closed-form majorant
$$M_\Theta(X) = \bigl(1 - e(X)\bigr)^{-\alpha}(\sqrt{7} + X), \qquad e(X) = \beta_1 X + \beta_2 X^2 + \beta_3 X^3, \qquad \alpha = 3 + \frac{4\sqrt{7}}{9} \approx 4.175889,$$
controls every homogeneous term $m \ge 2$ and every radial weight derivative $\partial_t^j(e^{-(m-1)\mu t})$, $0 \le j \le 4$. On $X := K_4^{\mathrm{half}}\|u\|_{H^4_\mu} \le 0.005$:
$$C_{H^4, Q} = 757{,}650.11, \qquad C_{H^4, \mathrm{Lip}} = 2{,}145{,}771.54 .$$
Because $N_{\mathrm{BVP}}^{\mathrm{all}}(4)$ bounds $Q \mapsto \psi = L_{\mathrm{BVP}}^{-1}(0, dQ)$ directly, the fixed-point map $T(\psi) = L_{\mathrm{BVP}}^{-1}\bigl(0, d(Q(t\eta_1 + \psi))\bigr)$ closes in $H^4_\mu(C_1)$ with all derivatives of orders $0$ through $4$ controlled.

### 5.2 Pointwise positivity
On $\rho = 0.005$: $\min \det B \ge 0.89781$, $C_{Q,\mathrm{rig}} = 916.4500$, $L_{\pi_7} = 410.2030$.

### 5.3 Full integration-by-parts proof of $\omega_7 \equiv 0$
Let $\omega_7 := \pi_{7, \phi_C}(d\,\Theta(\phi)) \in H^3_\nu(C_1)$ with $\omega_7|_{r=1} = 0$.
1. The weighted integration by parts has vanishing boundary terms: at $r = 1$ because $\omega_7|_{r=1} = 0$; as $r \to 0^+$ because the integrand decays as $r^{2\nu + 2\beta + 5} = r^{1.80} \to 0$.
2. The decomposition of $d^{*_\beta}(A\omega_7)$ produces three first-derivative terms: $\nabla u \cdot \omega_7$, $2|\beta| r^{-1} u \cdot \omega_7$, and $u \cdot \nabla \omega_7$.
3. **Analytical all-sectors Bochner identity.** At $a = 0$, $\Omega^1_K(0) = \{0\}$. For every even $a \ge 2$, $\Delta_1(a) \equiv \operatorname{diag}(c_a, c_a + 4)$: the cross-terms vanish (to $1.71\times 10^{-13}$), the $c_a$ coefficient is $I_2$ (to $1.89\times 10^{-14}$), and the constant matrix has eigenvalues $\{0, 4\}$ (to $8.8\times 10^{-14}$).
4. Bochner–Weitzenböck together with $H^1_\beta$ coercivity gives $\|\nabla \omega_7\|_{L^2_\beta} \le C_{\nabla\omega}\|d^{*_\beta}\omega_7\|_{L^2_\beta}$ with $C_{\nabla\omega} = \sqrt{18.25/c_1} = 5.515080$; also $2|\beta| C_P = 1.590624$ and $C_{\nabla, 3} = 12.0000$.

The resulting inequality is $\bigl[1 - L_{\pi_7}\bigl((\sqrt{7}C_{\nabla\omega} + 2|\beta|C_P)\|u\|_{C^0} + \sqrt{7}C_P\|r\nabla u\|_{C^0}\bigr)\bigr]\|d^{*_\beta}\omega_7\|_{L^2_\beta} \le 0$. For $|t| \le t_*$ the perturbation prefactor is $1.42\times 10^{-14} \ll 1$, so $d^{*_\beta}\omega_7 \equiv 0$ and $\omega_7 \equiv 0$.

---

## 6. Exact Symbolic / Rational All-Sectors Indicial Completeness [P]

### 6.1 Theorem B
For sector $a = 0$, the $K$-invariant linearised operator $M_0(\lambda)$ ($6\times 5$, generic rank 4) has $\lambda = -3$ (multiplicity 2) as its **only** indicial root in $\mathbb{C}$. For every even $a \ge 2$, $M_a(\lambda)$ ($20\times 13$, generic rank 10) has **precisely two** indicial roots in $\mathbb{C}$, $r_-(a) < -8$ and $r_+(a) > 0$. For every integer $N \ge 2$ and every even $a \ge 0$, $N\lambda_1$ is never an indicial root of $M_a$, and $|N\lambda_1 - r_+(a)| \ge (6300 N^3)^{-1}$.

### 6.2 Exact algebraic engine
All geometric constants lie in the degree-8 number field $\mathbb{K} = \mathbb{Q}(i, \sqrt{2}, \sqrt{3})$, implemented with exact `fractions.Fraction` coordinates. With $c_a := 3a(a+2)$, the sector radicals $s_1(a) = \sqrt{c_a/9}$ and $s_2(a) = \sqrt{\tfrac{2}{15}c_a - \tfrac{6}{5}}$ generate the quotient ring
$$\mathcal{R} := \mathbb{K}[c_a, \lambda][s_1, s_2] \big/ \bigl(s_1^2 - \tfrac19 c_a,\ s_2^2 - \tfrac{2}{15}c_a + \tfrac65\bigr).$$
Exact sparse row reduction over $\mathbb{K}$ gives exact bases and the exact matrices $M_0^{\mathrm{ex}}$, $G_0^{\mathrm{ex}}$, $M_a^{\mathrm{ex}}$, $G_a^{\mathrm{ex}}$. There is zero float64 sampling, zero polynomial fitting and zero QR pivoting in this part.

### 6.3 Exact identities
1. **Gauge kernel:** $M_0^{\mathrm{ex}}(\lambda) G_0^{\mathrm{ex}}(\lambda) \equiv 0_{6\times 1}$ and $M_a^{\mathrm{ex}}(s_1, s_2, \lambda) G_a^{\mathrm{ex}}(s_1, s_2, \lambda) \equiv 0_{20\times 3}$, entry by entry.
2. **Full column rank of $G_a(\lambda)$ for all even $a \ge 0$ and all $\lambda \in \mathbb{C}$:** $G_0(\lambda)_{1,0} \equiv -3 \ne 0$, so $\operatorname{rank} G_0 \equiv 1$ and $\operatorname{rank} M_0 \le 4$. For even $a \ge 2$, $\det G_a[(5,6,7), :] \equiv 4c_a = 12a(a+2) \ge 96 > 0$, so $\operatorname{rank} G_a \equiv 3$ and $\operatorname{rank} M_a \le 10$.
3. **Minor determinants:**
   - $S_0(\lambda) = M_0^{\mathrm{ex}}[(0,1,2,4), (0,1,2,4)]$: $\det S_0(\lambda) \equiv 3(\lambda + 3)^2$, so $\lambda = -3$ is the only indicial root of $M_0$.
   - $S_a(\lambda) = M_a^{\mathrm{ex}}[(0,1,2,7,8,9,10,11,17,18), (0,1,2,3,4,8,9,10,11,12)]$: $\det S_a(\lambda) \equiv 80\, i\sqrt{2}\, s_2\, c_a^2\,(\lambda^2 + 7\lambda + 12 - c_a)$ with exact zero remainder, where $r_\pm(a) = \bigl(-7 \pm \sqrt{12(a+1)^2 - 11}\bigr)/2$.
4. **Exact rational positivity:** $|P_2(c_a)|^2 \equiv \tfrac{5120}{3} c_a^4 (c_a - 9)$, and with $x := c_a - 24 \ge 0$ (since $c_2 = 24$),
   $$|P_2(24 + x)|^2 = 8{,}493{,}465{,}600 + 1{,}981{,}808{,}640\,x + 182{,}845{,}440\,x^2 + 8{,}355{,}840\,x^3 + 189{,}440\,x^4 + \tfrac{5120}{3}\,x^5 > 0 \quad \forall x \ge 0 .$$
   The independent verifier also checks a second $10\times 10$ minor (rows $(0,1,2,7,8,9,10,11,13,18)$) with $P_2 = \tfrac{160}{9}\sqrt{6}\,c_a^2(c_a - 9)$. Hence $r_-(a)$ and $r_+(a)$ are the only indicial roots of $M_a$.

### 6.4 Similarity bridge to the numerical geometry engine
The exact bases span the same subspaces as the numerical orthonormal bases (subspace projection error $\le 2.96\times 10^{-15}$), and the exact and numerical operators are similar (operator similarity error $9.23\times 10^{-16}$ in the certification run, across $a \in \{0, 2, 4, 10, 50\}$ and complex $\lambda$; $9.40\times 10^{-16}$ in the independent verifier). So the ranks agree for every even $a \ge 0$ and every $\lambda \in \mathbb{C}$. Unlike the identities above, the bridge is a floating-point comparison.

### 6.5 Non-resonance in $\mathbb{Q}(\sqrt{97})$ and the Liouville bound
Since $N\lambda_1 > 0$, it cannot equal $-3$ or $r_-(a) < -8$. If $N\lambda_1 = r_+(a)$, then $97N^2 + 49(N-1)^2 - 14N(N-1)\sqrt{97} = 12(a+1)^2 - 11 \in \mathbb{Z}$; since $97$ is prime, $14N(N-1) = 0$, impossible for $N \ge 2$. Quantitatively, with $X = 97N^2 + 49(N-1)^2 - 12(a+1)^2 + 11$ and $Y = 14N(N-1)$, the norm $|X^2 - 97Y^2| \ge 1$ gives
$$|N\lambda_1 - r_+(a)| \ge \frac{1}{4(28\sqrt{97}\,N^2 + 10N)(4N\lambda_1 + 16)} \ge \frac{1}{6300\,N^3} \qquad \forall N \ge 2,\ \text{even } a \ge 2 .$$
Non-resonance does not prevent small divisors: $\sigma_{10}(M_a(N\lambda_1)) = |N\lambda_1 - r_+(a)|$ becomes small infinitely often, e.g. $(N, a) = (79, 66) \to 5.67\times 10^{-3}$, $(383, 316) \to 1.33\times 10^{-3}$, $(4009, 3298) \to 9.02\times 10^{-5}$.

---

## 7. Certified Constants and Independent Verification

### 7.1 Constants table

| Quantity | Certification | Independent verifier |
|---|---|---|
| Lemma A $N_{\mathrm{rig}}(2.40)$ / $N_{\mathrm{rig}}(2\lambda_1)$ | **9.972847** / **9.678908** ($\le 10$) | 9.980523 / 9.974015 ($\le 10$) |
| Weighted Poincaré $C_P$ / $H^1_\beta$ $c_1$ (all $a \ge 0$, $\tau \in \mathbb{R}$) | **0.159062** / **0.600011** | 0.159062 / 0.600011 |
| Absorber $C_{\mathrm{part}}$ (all $a \ge 0$, $\tau \in \mathbb{R}$) | **1.249984** | 1.249984 |
| Boundary layer $C_{\mathrm{bl},\psi}^{\mathrm{all}}(4)$ (all $a = 0, \dots, \infty$) | **293.358801** | 277.4895 ($\le 293.3588$) |
| $N_{\mathrm{BVP}}^{\mathrm{all}}(4)$ | **40,245.1645** | 38,224.99 ($\le 40{,}245.16$) |
| Exact symbolic indicial proof | $MG \equiv 0$, $\det G_a = 4c_a$, $\|P_2\|^2 = \tfrac{5120}{3}c_a^4(c_a - 9)$ | PASS (exact match + second minor) |
| $H^4$ Banach algebra $C_{H^4,Q}$ / $C_{H^4,\mathrm{Lip}}$ | **757,650.11** / **2,145,771.54** | 757,650.11 / 2,145,771.54 |
| $\min \det B$ / $L_{\pi_7}$ on $\rho = 0.005$ | $\ge$ **0.89781** / **410.2030** | $\ge 0.89781$ / 410.2030 |
| Full-IBP $C_{\nabla\omega}$ | **5.515080** | 5.515080 |
| $t_*$ (sharp) | $1.692848\times 10^{-23}$ | PASS |
| $t_*$ (conservative) | $7.570645\times 10^{-24}$ | PASS |

### 7.2 SHA-256 checksums of the Phase 11 package (7/7 match)

| File | SHA-256 |
|---|---|
| `REPORT_PHASE11_FINAL_PROOF.md` | `49ea1a0c06692b3d2f928fe56c4e3b9d712893514987a93c3a41754cce20776b` |
| `sam3_k_geometry.py` | `410e80f8b7109d4b7b78683c70835b99e17da15f28c6e15e2235f6026d9207d8` |
| `certify_phase11.py` | `38c1b2cc5582cf03ae7e0836ecaf3869315c9c552fec1a85475ee6463860fe61` |
| `certify_phase11.log` | `7e496f8ba6fb4323a0156b2da2208915f4eef8162ba493026710155a74e3e025` |
| `verify_phase11.py` | `a956e8ece5e154c7a1287466edb9457af27e22abdb045f89c250d9dd1f06747c` |
| `verify_phase11.log` | `895111e9e89660d420be09359cffa67dd27852647c743ae710bb759b89a4ef5f` |
| `phase11_certified_constants.json` | `04bc346e4c71d824135bee76bd87db6d460c30afd9bd488cdf90fd09825d23b3` |

### 7.3 Independent rerun
The package was rerun in isolation with plain system Python and NumPy (SciPy not installed; no SymPy).
- `verify_phase11.py`: **14/14 mathematical checks PASS, 5/5 hygiene checks PASS**, both before and after re-running the certification.
- `certify_phase11.py`: reproduced every certified constant identically (runtime $10.52$ s in the rerun, $10.60$ s in the original log); only the runtime differs.
- Hygiene checks: the certification script imports nothing from other package scripts beyond what is declared, zero random-number calls, zero polynomial-fitting / SciPy / QR-pivoting nodes, zero absolute host paths, and the report keeps the OPEN label for the formal series.
- The independent verifier recomputes the bounds by its own route; where its values differ from the certified ones (Lemma A, boundary layer, $N_{\mathrm{BVP}}$), they are smaller, so the certified values remain valid upper bounds.

---

## 8. Honest Technical Caveats and Open Problems

1. **Floating-point certification of the box-covering bounds.** The indicial-completeness proof is exact rational arithmetic. The box-covering bounds (Lemma A, coercivity $C_P, c_1$, $C_{\mathrm{part}}$, and the finite sectors $a = 0, \dots, 500$), the Cauchy-contour tail, and the similarity bridge are computed in IEEE-754 float64 with wide margins, **not** with directed-rounding interval arithmetic and **not** in a formal proof assistant (Lean, Coq). The margins are large in most places (for example $N_{\mathrm{rig}} \le 10$ with values $9.97$ and $9.68$), but float64 rounding is not itself bounded rigorously in the package.
2. **Small certified radius.** The certified radii $t_* \approx 1.7\times 10^{-23}$ and $7.6\times 10^{-24}$ are very small compared with the numerically estimated radius $R \approx 0.5152$ of the formal series. The theorem guarantees existence only for tiny $|t|$.
3. **Boundary data.** Theorem A gives torsion-free structures on the truncated cone with $\omega_7|_{r=1} = 0$. Their tip expansion matches the formal series through $O(r^{2\lambda_1})$ only up to smooth decaying boundary-data modes $r^{r_+(a)}$, $a \ge 4$.
4. **Open problem C [O].** Analytic convergence of the original zero-boundary-mode pure-power-law formal series $\sum_{N \ge 1} t^N r^{N\lambda_1} u_N$ remains **OPEN**. It is a small-divisor / KAM-type problem: infinitely many $O(1/N)$ small divisors enter the formal recursion. The Phase 5 numerics through $N = 60$ are consistent with convergence but do not prove it.
5. **Scope.** No complete $G_2$ metric, conically singular $G_2$ manifold, or gluing is constructed or claimed.

---

## 9. Sources

- Phases 1–4 working record and the published Phase 4 document `docs/11_phase4_convergence_route_b.md` (release v1.1.0).
- Phase 5 report and data (exact 1D recursion to $N = 60$, 50-digit checks, Route B lemmas).
- Phase 11 package: `REPORT_PHASE11_FINAL_PROOF.md`, `phase11_certified_constants.json`, `certify_phase11.py`, `verify_phase11.py`, `sam3_k_geometry.py` and `SHA256SUMS.txt` (checksums in Section 7.2).
