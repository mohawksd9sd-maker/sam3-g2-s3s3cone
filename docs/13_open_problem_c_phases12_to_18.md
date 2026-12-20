# SAM-3: Open Problem C on the $G_2$ Cone over $S^3 \times S^3$ — Obstructions, Singularities, Local Existence, and the $c_a \neq 0$ Asymptotically Conical End (Phases 12–18)

**Author:** Shawn Lee Dykes  
**Program:** SAM-3 ($G_2$ Cone Deformations over $S^3 \times S^3 = SU(2)^3 / \Delta SU(2)$)  
**Release:** v1.3.0 (December 19, 2026)  
**License:** Notes CC-BY-4.0; verification code MIT  
**Related releases:** sam3-g2-s3s3cone v1.0.0–v1.2.0 (Concept DOI: 10.5281/zenodo.25108820; v1.2.0 DOI: 10.5281/zenodo.25402579); sam3-g2-flagcone v1.0.0 (DOI: 10.5281/zenodo.25094187); sam3-g2-cp3cone v1.0.0 (DOI: 10.5281/zenodo.25108131).

**Status Legend:**
- **[P]** — Proved algebraically or analytically (exact symbolic / exact rational / analytic theorem).
- **[V]** — Numerically verified by reproducible standalone scripts and checksummed data files (60–120 decimal digits or double-precision PDE/BVP checks with explicit residual diagnostics).
- **[OPEN]** — Genuinely open mathematical problem; not claimed as proved.

---

## Executive Summary

In sam3-g2-s3s3cone v1.2.0 (doc 12, Phase 11), Theorem A established that for $|t| < t_*$ (certified radii $t_* = 1.692848\times 10^{-23}$ sharp, $7.570645\times 10^{-24}$ conservative), the truncated cone $(0, 1] \times (S^3 \times S^3)$ carries a unique $K$-invariant torsion-free $G_2$ structure with boundary condition $\omega_7 = 0$ at $r = 1$, depending real-analytically on $t$. Because those truncated-cone solutions include smooth decaying boundary-data modes $c_a(t)\, r^{r_+(a)}$ ($a \ge 4$ even), **Open Problem C** remained:

> **Open Problem C [OPEN]:** Does the original zero-boundary-mode ($c_a \equiv 0$ for all even $a \ge 4$) pure-power-law formal series
> $$\varphi(r, \theta; t) = \varphi_0 + \sum_{N=1}^{\infty} \tau^N u_N(\theta), \qquad \tau = t\, r^{\lambda_1}, \qquad \lambda_1 = \frac{-7 + \sqrt{97}}{2} \approx 1.42442890,$$
> converge on a nontrivial disk $|\tau| < R$?

This paper documents the complete Phases 12–18 investigation of Open Problem C. Its central conclusions are stated without softening:

1. **Open Problem C remains [OPEN].** High-precision 64-digit recursion through order $N = 145$ shows zero Gevrey divergence ($|s| < 0.0025$), complete survival of the deepest resonance in $N \le 100$ at $(N, a) = (79, 66)$ ($6.13\times 10^6$-fold pole suppression), and clean convergence toward a finite radius $R \approx 0.49154$ [V]. However, six distinct standard convergence-proof strategies have now been rigorously closed or obstructed [P]/[V], and numerical evidence through $N = 145$ cannot rule out eventual breakdown at arbitrarily deep inhomogeneous Diophantine super-resonances such as $(N, a) = (4009, 3298)$ ($|N\lambda_1 - r_+(a)| = 9.017\times 10^{-5}$).
2. **Global fate of the $c_a = 0$ branch is closed on both sides [V]:**
   - On $\tau > 0$, the radius of convergence $R = 0.49154$ is governed by a real-$\tau$, real-$\theta$ $S^3$-pinch at the singular $K$-orbits $\theta = 0, \pi/2$ ($\tau_0 = +0.4915358$, with a second equatorial degeneracy at $\theta = \pi/4$, $\tau_0 = +0.517261$). This is **not** a smooth Bryant–Salamon bolt; it is a genuine **finite-distance curvature singularity** with geodesic distance $\rho \sim 0.40\,\epsilon^{5/6}$ and Kretschmann blow-up $|\mathrm{Riem}|^2 \sim \rho^{-4} \sim \epsilon^{-10/3}$ [V].
   - On $\tau < 0$, Phase 16's initial claim of an asymptotically conical (AC) end on the $c_a = 0$ branch and Phase 17's unconverged IVP collapse value $\tau_* \approx -1.47$ ($L = 1.3330$, $|\mathrm{Riem}|^2 = 3.39\times 10^6$) are both **retracted**. Past $\tau \approx -1.10$, forward marching of the elliptic Hitchin PDE is Hadamard ill-posed. High-precision 110–120-digit Möbius $w$-Padé continuation and a well-posed 2-point elliptic BVP confirm that the $c_a = 0$ branch hits a **second finite-distance collapse** of the complementary metric triple $B_{11} = B_{33} = B_{55} \to 0$ near $\tau_* \approx -1.75$ ($r_* = 1.4823$, finite proper geodesic distance $L \approx 1.52\text{–}1.55$, with exact collapse location [OPEN] at the few-percent level due to Padé order drift) [V].
3. **Major positive geometric discovery on $c_a \neq 0$ (Phase 18 Track B.1) [V]:** Turning on the free decaying modes $c_4, c_6 \neq 0$ via a well-posed Zero-APS outer elliptic boundary condition **completely eliminates the $\tau_* \approx -1.75$ singularity** and continues smoothly as a 7D Ricci-flat asymptotically conical (AC) $G_2$ end all the way to $\tau = -100$ ($r = 25.36$, $|\mathrm{Riem}|^2 \sim r^{-4}$, $|\mathrm{Ric}|^2/|\mathrm{Riem}|^2$ down to $4.0\times 10^{-6}\text{–}1.6\times 10^{-5}$ across all five tested angles at $a_{\max} = 12$) [V].

---

## Theorem and Verification Ledger (Phases 12–18)

| Item | Phase | Statement | Status |
|---|---|---|---|
| **Exact Residue Law** | 12 / 13 | For every even $a \ge 2$, $T_a(\lambda)$ has a simple rank-1 pole at $r_+(a)$ with $\|R_a|_{\ker(T_g D_4(r_+(a)))}\|_2 = \|R_a\|_2 = \sqrt{3a(a+2)}$; linear Bianchi admissibility does not cancel it. | [P] |
| **Infinite Bounded-Step Resonance Chain** | 12 / 13 | Starting at $(N_0, a_0) = (6, 6)$ with $(+5,+4)$ / $(+7,+6)$ steps keeps $\Delta_k = N_k\lambda_1 - r_+(a_k) \in [-0.45, +0.20]$ and $\sqrt{c_{a_k}}/|\Delta_k| > 3.165\,N_k$ for all $k \ge 0$; stretched couplings are $\Omega(1)$. Rules out all norm/positive-majorant/analytic-strip/Siegel-tree proofs. | [P] |
| **64-Digit Recursion to $N = 145$** | 12B / 13 | Quad-double recursion through $N = 145$ keeps $w_{\mathrm{res}} \in [1.32\times 10^{-61}, 4.30\times 10^{-59}]$. At $N = 79, a = 66$, pole gain $20{,}458.4$ is suppressed $6.13\times 10^6\times$ to $0.00334$. Exponential saturation $L = 2.0192$ ($R = 0.4953$) beats linear Gevrey by $152.13\times$ in RSS. | [V] |
| **Gauge & Hitchin-Potential Non-Removal** | 13 | Neither $K$-invariant diffeomorphisms $\Phi_\tau^*$ nor the Hitchin potential $\eta = d\beta$ removes the $r_+(a)$ poles; $v_0(a) \perp \mathcal{K}_{\mathrm{gauge}}(r_+(a))$ is a physical TT harmonic mode. | [P] |
| **Physical Elliptic PDE & $\mathbb{Q}[t]$ Symbol** | 14 / 15 | Modulo the 3D $K$-invariant gauge kernel, the linearized PDE in $(s, \theta)$ is strictly elliptic ($\min_{S^1} \sigma_{10} = 0.64669174 > 0$) with characteristic variety $\xi_s = \pm i\frac{\sqrt{3}}{2}\xi_\theta$ and exact rational $\det_{10}(\sigma^H\sigma)$. | [P] |
| **Fixed-Space & Shrinking-Strip $O(\varepsilon^{-2})$ Obstruction** | 14 / 15 | $\|L^{-1}\|_{\mathcal{B}_{R,\delta} \to \mathcal{B}_{R,\delta}} = +\infty$ on Hardy/Bergman/$H^\infty$/Sobolev spaces, and $\limsup_{\varepsilon \to 0^+} \varepsilon^2 \|L^{-1}\|_{\mathcal{B}_{R,\delta+\varepsilon} \to \mathcal{B}_{R,\delta}} > 0$ via Minkowski's theorem, ruling out $O(\varepsilon^{-1})$ Ovsyannikov–Nirenberg–Nishida schemes. | [P] |
| **Polar & Equatorial $S^3$-Pinch on $\tau > 0$** | 14 | Real-$\tau$, real-$\theta$ degeneracy at $\theta = 0, \pi/2$: $\tau_0 = +0.49154$ ($\det B \sim (1-\tau/\tau_0)^3$, 3 eigenvalues $\to 0$); second degeneracy at $\theta = \pi/4$: $\tau_0 = +0.51726$ (explaining the $N = 85\text{–}126$ crossover). Complex-$\theta$ strip saturates at $\delta_\theta(145) = 0.2088\text{ rad}$. | [V] |
| **Non-Bolt Curvature Singularity on $\tau > 0$** | 15 | At $\tau_0 = +0.4915358$, $\rho \sim 0.40\,\epsilon^{5/6}$ (finite distance), $r^2 g_{\mathrm{coll}} \sim 1.03\,\rho^{4/5}$, $r^2 g_{\mathrm{surv}} \sim 0.29\,\rho^{-2/5} \to +\infty$, and $|\mathrm{Riem}|^2 \sim \rho^{-4} \sim \epsilon^{-10/3}$. Linearized $c_{a_0} \neq 0$ ($a_0 = 4, 6, 8$) shifts $\tau_0$ without forcing $c_a = 0$. | [V] |
| **Zero Quadratic $D^2\Theta$ Cancellation** | 16 | At $(N, a) = (6, 6)$, quadratic $D^2\Theta$ terms reinforce with 1.00x cancellation vs 33.74x full nonlinear cancellation across $N_* = 5.974614$, closing algebraic/Bruno cancellation routes. | [V] |
| **Diophantine Non-Degeneracy $\beta \notin \mathbb{Q}\alpha + \mathbb{Q}$** | 17 | Exact proof in the $\mathbb{Q}$-basis $\{1, \sqrt{3}, \sqrt{97}, \sqrt{291}\}$ of $\mathbb{Q}(\sqrt{3}, \sqrt{97})$: $\sqrt{97}$-coefficient is $0$ for $1, \alpha$ and $-7/48 \neq 0$ for $\beta$. | [P] |
| **$\tau < 0$ Retraction & Complementary Collapse** | 17 / 18 | Retracts Phase 16 AC-end claim on $c_a = 0$ and Phase 17 IVP $\tau_* \approx -1.47$. Forward IVP is Hadamard ill-posed past $\tau \approx -1.10$ ($2.275\times 10^6\times$ growth). 110–120d $w$-Padé ($\tau_* = -1.75182$, $L = 1.55176$ at $[65/65]$) and well-posed BVP ($\sim 5\%$ agreement at $a_{\max}=14$) confirm $B_{11} = B_{33} = B_{55} \to 0$ collapse at finite distance (exact $\tau_*$ [OPEN]). | [V] / [OPEN] |
| **Local Existence Obstruction at Cone Tip (Track A)** | 18 | Cartan–Kähler holds at $r_0 > 0$ but fails at the Fuchsian singular tip $r = 0$. Non-integer $\lambda_1$ precludes a smooth analytic germ. In weighted Lockhart–McOwen theory, forcing $c_a = 0$ for all $a \ge 4$ has **infinite codimension**. | [P] |
| **$c_4, c_6 \neq 0$ Complete AC $G_2$ End (Track B.1)** | 18 | Zero-APS outer data turns on finite-$\tau_L$ ($\tau_L = -0.30$) diagnostics $(c_4, c_6) \neq 0$, eliminates the $\tau_* \approx -1.75$ collapse, and continues smoothly, 7D Ricci-flat ($|\mathrm{Ric}|^2/|\mathrm{Riem}|^2$ down to $4.0\times 10^{-6}\text{–}1.6\times 10^{-5}$ across 5 angles at $a_{\max} = 12$), to $\tau = -100$ ($r = 25.36$, $|\mathrm{Riem}|^2 \sim r^{-4}$). | [V] |
| **Gevrey-0 & Deeper Resonances (Track B.2)** | 18 | Gevrey-$s$ fits on $N = 40..145$ give $|s| < 0.0025$; $(79, 66)$ shows ratio $0.889$ to neighbours (zero blow-up); first $< 10^{-4}$ super-resonance is $(4009, 3298)$ ($|\Delta| = 9.017\times 10^{-5}$). | [V] |
| **Open Problem C** | 12–18 | All-orders convergence of the $c_a \equiv 0$ pure-power-law series $\sum_{N\ge 1} \tau^N u_N(\theta)$. | [OPEN] |

---

## 1. Setting and Relation to Releases v1.0.0–v1.2.0

Let $L^6 = SU(2)^3 / SU(2)_{\mathrm{diag}} \cong S^3 \times S^3$ carry its homogeneous nearly Kähler structure, and let $C(L^6) = (0, \infty)_r \times L^6$ be the Riemannian cone with torsion-free $G_2$ 3-form $\varphi_0$. Under the cohomogeneity-one action of $K = SU(2)^2 \subset SU(2)^3$, the orbit space $K \backslash L^6 \cong [0, \pi/2]$ is parametrized by $\theta \in [0, \pi/2]$ with Weyl measure $\frac{2}{\pi}\sin^2(2\theta)\,d(2\theta)$, and $K$-invariant 3-forms on $C(L^6)$ are represented by 13-component functions $\eta(r, \theta)$ decomposed into Peter–Weyl even link harmonics $W_a(\theta)$ ($a = 0, 2, 4, \dots$).

In v1.0.0 (docs 01–05), we proved that the lowest genuine positive indicial root is
$$\lambda_1 = r_+(2) = \frac{-7 + \sqrt{97}}{2} \approx 1.42442890,$$
occurring with multiplicity $1$ in the $(2, 2, 0)$ sector, and that $N\lambda_1 \neq r_+(a)$ for all integers $N \ge 2$ and all even $a \ge 2$, where the positive indicial roots in even $K$-invariant sectors are
$$r_+(a) = \frac{-7 + \sqrt{12(a+1)^2 - 11}}{2} = \frac{-7 + \sqrt{4 c_a + 1}}{2}, \qquad c_a = 3a(a+2).$$
Consequently, the formal pure-power-law expansion $\varphi = \varphi_0 + \sum_{N\ge 1} \tau^N u_N(\theta)$ ($\tau = t\,r^{\lambda_1}$) exists to all orders without logarithmic terms.

In v1.2.0 (doc 12, Phase 11), Theorem A proved local real-analytic existence of $K$-invariant torsion-free $G_2$ structures on the truncated cone $(0, 1] \times L^6$ by inverting the linearized operator along a vertical Mellin contour $\mathrm{Re}(\lambda) = \mu \in (\lambda_1, 2\lambda_1)$, which avoids every real pole $r_+(a)$ ($a \ge 4$) at the cost of admitting free boundary-data modes $c_a(t)\,r^{r_+(a)}$ determined by $\omega_7 = 0$ at $r = 1$. Phases 12–18 investigate whether the $c_a \equiv 0$ series converges on its own (Open Problem C) and determine the global geometric fate of both the $c_a = 0$ and $c_a \neq 0$ branches.

---

## 2. Phases 12 & 12B: Exact Algebraic Residue Law, Majorant Obstruction, and 64-Digit Recursion to $N = 145$

### 2.1 Exact All-$a$ Residue Law on the Bianchi-Admissible Subspace [P]

At radial rate $\lambda$ in even sector $a \ge 2$, the linearized torsion-free equations $d\eta = 0$, $d(D\Theta(\varphi_0)\eta) = 0$ take the form $M_a(\lambda) u^{(a)} = [0;\, -D_4(\lambda) S^{(a)}]$, solved by $T_a(\lambda) = M_a(\lambda)^+ [0;\, -D_4(\lambda)]$. Direct exact symbolic reduction (Phase 12 [V], upgraded to an all-even-$a$ algebraic proof in Phase 13 Tightening A [P]) establishes:

**Theorem 2.1 (Exact Residue Law [P]).** *For every even integer $a \ge 2$, the operator $T_a(\lambda)$ has a simple, rank-1 pole at $\lambda = r_+(a)$ with residue $R_a = \lim_{\lambda \to r_+(a)} (\lambda - r_+(a)) T_a(\lambda) = -v_0(a) (D_4(r_+(a))^H y_{0,\mathrm{bot}}(a))^H$. Its unique right singular vector $w_0(a) = D_4(r_+(a))^H y_{0,\mathrm{bot}}(a) / \sqrt{c_a}$ lies strictly inside the linear Bianchi-admissible kernel $\ker(T_g D_4(r_+(a)))$, and*
$$\bigl\|R_a|_{\ker(T_g D_4(r_+(a)))}\bigr\|_2 = \|R_a\|_2 = \sqrt{c_a} = \sqrt{3a(a+2)} \sim \sqrt{3}(a+1).$$

Linear Bianchi admissibility ($T_g dS = 0$) provides zero cancellation of this pole. Independent spot-checks against geom_80d.txt across $a = 2, 6, 20, 100, 500, 1000$ agree to max relative error $2.74\times 10^{-8}$.

### 2.2 Infinite Bounded-Step Resonance Chain & Obstruction to Norm/Majorant Proofs [P]

Because the pole residue grows linearly as $\sqrt{c_a} \sim N\lambda_1$, small divisors are not sparse:
- **100% density:** For every $N \ge 2$, the nearest even sector $a^*(N)$ satisfies $|N\lambda_1 - r_+(a^*(N))| \le \sqrt{3}$, giving $\|T_{a^*(N)}(N\lambda_1)|_{\mathrm{adm}}\|_2 \ge c_0 N$.
- **All-$k$ inductive resonance chain (Phase 13 Tightening B [P]):** Because $f(x) = r_+(x)$ is strictly increasing and strictly concave on $[6, \infty)$ ($f'(x) > \sqrt{3}$, $f''(x) < 0$), the increments $g_h(a) = r_+(a+h) - r_+(a)$ decrease strictly to $h\sqrt{3}$. For all $a \ge 12$,
  $$\delta_+(a) := 5\lambda_1 - g_4(a) \in [0.179527,\, 0.193941) \subset (0, +0.20],$$
  $$\delta_-(a) := 7\lambda_1 - g_6(a) \in [-0.440643,\, -0.421303) \subset [-0.45, 0).$$
  Starting at $(N_0, a_0) = (6, 6)$ ($\Delta_0 = +0.0361612559$) and stepping by $(+5, +4)$ when $\Delta_k \le 0$ and $(+7, +6)$ when $\Delta_k > 0$ gives $(N_1, a_1) = (13, 12)$ ($\Delta_1 = -0.4379358612$) and preserves $\Delta_k := N_k\lambda_1 - r_+(a_k) \in [-0.45, +0.20]$ for **all** $k \ge 0$ by induction. Since $\sqrt{c_{a_k}} > \lambda_1 N_k$,
  $$\frac{\sqrt{c_{a_k}}}{|\Delta_k|} > \frac{\lambda_1}{0.45} N_k > 3.165\, N_k \qquad \forall k \ge 0.$$
  Explicitly verified through 5,000 steps ($N_{5000} = 28{,}158$, $a_{5000} = 23{,}158$, $\Delta_k \in [-0.43793586, +0.19385567]$, $\min(\mathrm{amp}/N_k) = 3.3827$).
- **$\Omega(1)$ stretched couplings (Phase 13 Tightening C [P]):** Along this chain, the stretched $SU(2)$ Clebsch–Gordan coefficients satisfy $\langle k, 0; 2, 0 \mid k+2, 0\rangle^2 > 3/8$ and $\langle k, 0; 3, 0 \mid k+3, 0\rangle^2 > 5/16$ for all $k \ge 1$, and the unit-$L^2$ $K$-invariant link-harmonic couplings $\tilde{C}_{J,0;J}(2j, 2l \to 2j+2l)$ equal $1$ ($J=0$) or converge to $1$ ($J=1, 2$).
- **Consequence [P]:** Any positive-majorant or norm-based bound — in $L^2$, $H^s$, weighted analytic-strip Banach algebras $\mathcal{A}_\delta$ (where $e^{\delta a}$ cancels on both sides), or classical Siegel-tree majorants — **diverges factorially (Gevrey-1, $\ge c^k k!$ with $N_k \le 7k$)**. Likewise, Baouendi–Goulaouic Fuchsian Cauchy–Kovalevskaya fails (link derivatives carry no factor of $\tau$) and Gérard–Tahara Briot–Bouquet convergence fails ($r_+(a) \to +\infty$ violates the Poincaré condition).

### 2.3 Quad-Double 64-Digit Recursion Through $N = 145$ [V]

A scalar 2D toy PDE with the same dispersion relation (Toy Model 1, Phase 12) stays deceptively calm through $N = 80$ before exploding factorially at $N \approx 96$, showing why Phase 5's $N \le 60$ float64 data could not be taken as conclusive. To test the actual $G_2$ recursion past both the float64 roundoff wall ($N \approx 44$) and the extreme small divisors at $N = 62, 79, 96, 130, 135$, Phase 12B ran a self-contained 64-digit quad-double (212-bit) C++17/OpenMP engine (g2_qd_recursion.cpp) from 80-digit geometry data (geom_80d.txt) through $N = 145$:
- **Precision:** Weighted PDE residuals stay at $w_{\mathrm{res}} \in [1.32\times 10^{-61},\, 4.30\times 10^{-59}]$ across the entire run.
- **Extreme small-divisor survival at $N = 79$ ($a^* = 66$):** $|79\lambda_1 - r_+(66)| = 0.00567$, linearized operator norm $\|T_{66}(79\lambda_1)\|_2 = 20{,}458.4$, yet the actual sector gain is **$0.00334$** — a **$6.125\times 10^6$-fold suppression** (smoothly bracketed by $N = 78$ at $0.00292$ and $N = 80$ at $0.00368$, with zero spike).
- **Exponential decay of the near-resonant ridge:** Across $N = 60..145$,
  $$\frac{\|u_N^{(a^*)}\|}{\|u_N\|} \approx 0.43 \times (0.7241)^N \qquad (\text{down to } 1.66\times 10^{-21} \text{ at } N = 145).$$
- **Two-singularity crossover and exponential saturation (Phase 12B & Phase 13):** Between $N = 85$ and $N = 126$, the ratio $r_N = \|u_N\|/\|u_{N-1}\|$ rose from $L_1 \approx 1.94$ toward a closer singularity, with $\Delta^2 r_N$ turning negative again at $N = 127$. Fitting the consistent exponential saturation model $r_N \approx L - A e^{-\gamma N}$ on $N = 130..145$ (Phase 13) yields
  $$L = 2.01915808 \quad (R = 1/L = 0.49525592), \qquad \mathrm{RSS}_{\mathrm{exp}} = 5.164\times 10^{-8},$$
  beating linear Gevrey growth ($\mathrm{RSS}_{\mathrm{lin}} = 7.857\times 10^{-6}$) by **$152.13\times$**.

---

## 3. Phase 13: Zero-Offset Decay and Non-Elimination of $r_+(a)$ Poles by Gauge or Hitchin Potential

### 3.1 Exact Pole-Projection Identity and Discrete Interpolation Artifact [P] + [V]

From Theorem 2.1, every order $N$ and sector $a$ satisfies the exact identity
$$\sqrt{c_a}\,\langle w_0(a), S_N^{(a)}\rangle = -\bigl(N\lambda_1 - r_+(a)\bigr)\Bigl[\langle v_0(a), u_N^{(a)}\rangle + y_{0,\mathrm{bot}}(a)^H D_{4,1} S_N^{(a)}\Bigr],$$
verified across 218 bracket records ($a = 4..74$, $N \le 86$) to max relative error $3.01\times 10^{-11}$. Interpolating the normalized projection $f_a(N) = \langle w_0(a), S_N^{(a)}\rangle / \|S_N^{(a)}\|_2$ across integer $N$ shows that the apparent zero offset $|r_*^{(d)}(a) - r_+(a)|$ collapses by $1{,}400\times$ to $76{,}500\times$ as interpolation degree increases $d = 1 \to 3 \to 5$ (down to $5.175\times 10^{-9}$ at $a = 52$ and $5.370\times 10^{-9}$ at $a = 66$). Thus the zero crossing sits directly at $r_+(a)$ as a consequence of the smooth analytic continuation of the nonlinear solution.

### 3.2 Impossibility of Gauge or Potential Pole Removal [P]

Phase 13 proved that neither standard geometric reformulation removes the $r_+(a)$ poles from the linearized recursion:
1. **Nonlinear $K$-invariant diffeomorphisms $\Phi_\tau^*(r, \theta)$ [P]:** By diffeomorphism equivariance of $d$ and $\Theta$, any $\Phi_\tau$ with $\Phi_0 = \mathrm{id}$ shifts $u_N$ only by $\mathcal{L}_{X_N}\varphi_0 \in \mathcal{K}_{\mathrm{gauge}}(N\lambda_1) = \ker M_a(N\lambda_1)$ plus lower-order terms, leaving $M_a(\lambda)$ unchanged. Because $v_0(a) \perp \mathcal{K}_{\mathrm{gauge}}(r_+(a))$, the pole mode is a genuine transverse-traceless (TT) physical harmonic $G_2$ deformation, not a gauge artifact.
2. **Hitchin variational potential $\eta = d\beta$ [P]:** Writing $\eta = d\beta$ solves $d\eta = 0$ identically and yields $d\Theta'(\varphi_0) d\beta = -dS(d\beta)$, which is a linear change of variables at fixed radial degree $\lambda$. Its indicial polynomial $(\lambda+3)(\lambda+4) - 3a(a+2) = (\lambda - r_+(a))(\lambda - r_-(a))$ retains the identical real roots $r_+(a)$ and identical residue.
3. **Hitchin Hamiltonian flow interpretation [P]:** Setting $c_a \equiv 0$ for all even $a \ge 4$ asks for real-analyticity of the 1-dimensional slowest unstable manifold tangent to $\lambda_1 = r_+(2)$ inside an unbounded unstable spectrum $\{r_+(a) \sim \sqrt{3}\,a \to +\infty\}$ — an **infinite-dimensional Siegel domain** outside the scope of standard Poincaré-domain parameterization theorems.

---

## 4. Phase 14: Physical Elliptic PDE, Shrinking-Strip Obstruction, and the $\tau > 0$ $S^3$-Pinch

### 4.1 Ellipticity Modulo Gauge and Exact Rational Symbol [P]

Transforming to physical coordinates $(s = \ln r, \theta)$ and replacing $(\partial_s, \partial_\theta) \mapsto (i\xi_s, i\xi_\theta)$ produces the $20 \times 13$ principal symbol $\sigma(L)(\xi_s, \xi_\theta)$:
- **Exact 3D gauge kernel [P]:** $\operatorname{rank}\sigma(L)(\xi_s, \xi_\theta) = 10$ for all real $(\xi_s, \xi_\theta) \in S^1$ ($\max_{S^1}\sigma_{11} = 3.94\times 10^{-16}$), matching the 3 $K$-invariant vector fields on $C(L^6)$.
- **Strict ellipticity modulo gauge [P]:** $\min_{\xi_s^2 + \xi_\theta^2 = 1} \sigma_{10}(\xi_s, \xi_\theta) = 0.64669174 > 0$, with complex characteristic variety $\xi_s = \pm i\frac{\sqrt{3}}{2}\xi_\theta$ (anisotropic 2D Laplacian $\partial_s^2 + \frac{3}{4}\partial_\theta^2$).
- **Exact $\mathbb{Q}[t]$ determinant factorization (Phase 15 Fix 4 [P]):**
  $$\det_{10}\!\bigl(\sigma^H\sigma\bigr) = \frac{7}{884736000}(4\xi_s^2+3\xi_\theta^2)^2(4\xi_s^2+5\xi_\theta^2)^2(12\xi_s^2+7\xi_\theta^2)(400\xi_s^4+840\xi_s^2\xi_\theta^2+369\xi_\theta^4)(960\xi_s^6+4240\xi_s^4\xi_\theta^2+4788\xi_s^2\xi_\theta^4+1323\xi_\theta^6),$$
  verified to $6.7\times 10^{-66}$ at 80-digit precision, alongside zero-float fractions.Fraction verification of all four $\theta$-differential identities over $\mathbb{Q}[z, z^{-1}]$ ($z = e^{-4i\theta}$) for $a = 2..30$.
- **Poisson-kernel explanation of $0.7241^N$ [V]:** Analyticity in a complex-$\theta$ strip $|\mathrm{Im}\,\theta| < \delta_\theta$ predicts decay $e^{-2 a^*(N)\delta_\theta}$ along $a^*(N) \approx (\lambda_1/\sqrt{3}) N$, giving $\delta_\theta = 0.196272\text{ rad}$ ($|s_0| = 0.226635$). Direct measurement from sing_N145_modes.txt saturates at $\delta_\theta(145) = 0.20875\text{ rad}$ (6% match), ruling out a complex-$\theta$ pinch.

### 4.2 Fixed-Space and Shrinking-Strip $O(\varepsilon^{-2})$ Obstructions [P]

Because $L(\lambda_1\tau\partial_\tau, \partial_\theta)$ is autonomous in $\ln\tau$ and $K$-equivariant, on any fixed Banach space $\mathcal{B}_{R,\delta}$ (Hardy $H^2$, Bergman $A^2$, $H^\infty$, Sobolev, or Gevrey-0) the mode norm cancels identically:
$$\|L^{-1}\|_{\mathcal{B}_{R,\delta}\to\mathcal{B}_{R,\delta}} \ge \sup_{N,a} \frac{\sqrt{3a(a+2)}}{|N\lambda_1 - r_+(a)|} = +\infty.$$
Even on shrinking analytic strips $\mathcal{B}_{R,\delta+\varepsilon} \to \mathcal{B}_{R,\delta}$, Minkowski's inhomogeneous Diophantine approximation theorem (rigorously unlocked by $\beta \notin \mathbb{Q}\alpha + \mathbb{Q}$, proved in Section 6.2 below) produces infinitely many even $a_k = 2m_k \to \infty$ and $N_k \in \mathbb{Z}_{>0}$ with $|N_k\lambda_1 - r_+(a_k)| = O(a_k^{-1})$ and hence $\|T_{a_k}(N_k\lambda_1)\|_2 = \Omega(a_k^2)$ (e.g., $(N, a) = (4009, 3298)$ gives $|N\lambda_1 - r_+(a)| = 9.017\times 10^{-5}$, $\|T_a\|_2 = 6.337\times 10^7 = 5.83\,a^2$). Setting $\varepsilon_k = 1/a_k \to 0^+$ yields
$$\limsup_{\varepsilon \to 0^+} \varepsilon^2 \|L^{-1}\|_{\mathcal{B}_{R,\delta+\varepsilon} \to \mathcal{B}_{R,\delta}} > 0 \qquad (\ge 0.7885 \text{ at } (4009, 3298)),$$
which **rigorously rules out all $O(\varepsilon^{-1})$ Ovsyannikov–Nirenberg–Nishida and local cone-tip fixed-point contraction schemes** [P].

### 4.3 Real-$\tau$, Real-$\theta$ $S^3$-Pinch Degeneracy at $\tau_0 = +0.49154$ [V]

Evaluating the $7 \times 7$ Hitchin metric tensor $B(\tau, \theta)$ from sing_N145_metric.txt completely identifies the radius-of-convergence singularity:
- **Polar $S^3$-pinch ($\theta = 0, \pi/2$):** At $\tau_0 = +0.4915358$ ($1/\tau_0 = 2.03444$), exactly **3 degenerate eigenvalues** of $B(\tau, 0)$ collapse linearly to zero ($2.43\times 10^{-4}$ at $\tau = +0.4915$), while the remaining 4 stay $\ge 0.9695$. Thus $\det B(\tau, 0) \sim (1 - \tau/\tau_0)^3$ ($-N\,\mathrm{Lg}_N\,\tau_0^N = 2.982 \to 3$) and $\det g(\tau, 0) = (\det B)^{2/9} \sim (1 - \tau/\tau_0)^{2/3}$.
- **Equatorial degeneracy ($\theta = \pi/4$):** Domb–Sykes on $\mathrm{Lg}_N(\pi/4)$ locates a second degeneracy at $\tau_0(\pi/4) = +0.517261$ ($1/\tau_0 = 1.933260$). Because the Weyl measure $\sin^2(2\theta)$ peaks at $\pi/4$ and vanishes quadratically at $0, \pi/2$, the equatorial singularity dominated $L^2$ norms for $N \le 85$ until $(2.03444/1.93326)^N = (1.0523)^N$ allowed the closer polar pinch to overtake it at $N = 85\text{–}126$, explaining Phase 12B's $\Delta^2 r_N$ crossover.

---

## 5. Phase 15: Definitive Negative Result on $\tau > 0$ — Genuine Finite-Distance Curvature Singularity

Phase 15 tested whether the $\tau_0 = +0.4915358$ polar $S^3$-pinch is a smooth Bryant–Salamon $S^3$-bolt (which could have provided a global smooth-bolt BVP route to Open Problem C). The answer is **definitively no** [V]:

- **Metric & geodesic-distance scaling as $\epsilon = 1 - \tau/\tau_0 \to 0^+$ ($t = 1$):** With $g = (\det B)^{-1/9} B$, $B_{\mathrm{coll}} \sim 1.787\,\epsilon$, $B_{00} \to 0.96955$, and $B_{\mathrm{surv}} \to 1.7845$ give $g_{00} \sim \epsilon^{-1/3}$, $g_{\mathrm{coll}} \sim \epsilon^{2/3}$, and $g_{\mathrm{surv}} \sim \epsilon^{-1/3}$. Integrating $\sqrt{g_{\tau\tau}}\,d\tau \sim \epsilon^{-1/6}\,d\epsilon$ shows that $\tau_0$ lies at **finite geodesic distance**
  $$\rho(\tau) = \int_\tau^{\tau_0} \sqrt{g_{00}(u, 0)}\,\frac{dr}{du}\,du \sim 0.40\,\epsilon^{5/6} \qquad (\text{fitted exponent } 0.848 \text{ vs exact } 5/6 = 0.8333).$$
  In geodesic distance $\rho$, $r^2 g_{\mathrm{coll}} \sim 1.03\,\rho^{4/5}$ (not $\rho^2$) and $r^2 g_{\mathrm{surv}} \sim 0.29\,\rho^{-2/5} \to +\infty$ (not a finite bolt radius). A smooth Bryant–Salamon $S^3$-bolt requires $B$ eigenvalues $(O(1), \epsilon^2, \epsilon^2, \epsilon^2, \epsilon, \epsilon, \epsilon)$, not $(\epsilon, \epsilon, \epsilon, O(1), O(1), O(1), O(1))$.
- **7D Riemann curvature & Kretschmann blow-up [V]:** Direct 7D curvature evaluation on full_N100_modes.txt passes the unperturbed cone check ($|\mathrm{Ric}|^2 = 2.80\times 10^{-18}$, $|\mathrm{Riem}|^2 = 119.99999999$ vs exact $120$) and perturbed Ricci-flatness ($|\mathrm{Ric}|^2/|\mathrm{Riem}|^2 \le 6\times 10^{-7}$ through $\tau = 0.486$). Near the polar pinch ($\theta = 0.02$), $|\mathrm{Riem}|^2$ blows up as **$6.434\times 10^4$ ($\tau = 0.400$) $\to$ $6.133\times 10^6$ ($\tau = 0.470$)**, with $\epsilon^{10/3}|\mathrm{Riem}|^2 \approx 182\text{–}237$, confirming the exact scaling
  $$|\mathrm{Riem}|^2 \sim \rho^{-4} \sim \epsilon^{-10/3} \to +\infty.$$
- **Linearized $c_{a_0} \neq 0$ perturbations do not select $c_a = 0$ [V]:** Solving the exact linearized torsion-free equations around the $N = 100$ background for $a_0 \in \{4, 6, 8\}$ ($w_{\mathrm{res}}(N=1) \le 2.01\times 10^{-14}$) shows every perturbation has the same convergence radius $\tau_0 = 0.49154$ ($\|\delta u_{14}\|/\|\delta u_{13}\| \approx 1.79\text{–}1.81$) and preserves the exact 3-fold $SU(2)$-stabilizer collapse of $\delta B(\tau, 0)$. Turning on small $c_{a_0}$ simply shifts $\tau_0(0)$ smoothly without smoothing the singularity or forcing $c_a = 0$.

---

## 6. Phases 16 & 17: Zero Quadratic $D^2\Theta$ Cancellation and Exact Proof of $\beta \notin \mathbb{Q}\alpha + \mathbb{Q}$

### 6.1 Closing the Algebraic / Bruno Cancellation Route [V]

To test whether the observed small-divisor cancellations stem from an algebraic or cohomological identity in the quadratic Hitchin Hessian $D^2\Theta$, Phase 16 decomposed the quadratic terms $Q_j = \frac{1}{2} D^2\Theta(u_j, u_{6-j})^{(6)}$ ($j = 1, \dots, 5$) at the first close resonance $(N, a) = (6, 6)$ ($|6\lambda_1 - r_+(6)| = 0.036161$, $N_* = r_+(6)/\lambda_1 = 5.974614$):
- **Quadratic termwise sum vs net sum:** $\sum_{j=1}^5 |\langle w_0(6), D_4 Q_j\rangle| = 4.7665$ and $|\sum_{j=1}^5 \langle w_0(6), D_4 Q_j\rangle| = 4.7665$, giving **1.00x (zero) quadratic cancellation** (all terms reinforce in phase).
- **Full nonlinear source $S_6$:** $|\langle w_0(6), D_4 S_6^{(6)}\rangle| = 0.14127$, giving **33.74x full nonlinear cancellation**, with $\operatorname{Re}\langle w_0(6), [0; D_4 S_N^{(6)}]\rangle$ flipping sign cleanly across $N_* = 5.974614$: $-1.579974$ ($N=5$) $\to$ $+0.140962$ ($N=6$) $\to$ $+14.59485$ ($N=7$) (Phase 17 Polish 3 [V]).

Thus the cancellation is a **dynamic elliptic-regularity effect** of the full nonlinear series, not a termwise algebraic identity of $D^2\Theta$.

### 6.2 Exact Algebraic Proof of $\beta \notin \mathbb{Q}\alpha + \mathbb{Q}$ [P]

Writing $r_+(2m) / \lambda_1 = \alpha m + \beta + O(m^{-1})$ with $\alpha = 2\sqrt{3}/\lambda_1$, $\beta = (\sqrt{3} - 7/2)/\lambda_1$, and $1/\lambda_1 = (7 + \sqrt{97})/24$: since $3$ and $97$ are distinct primes, $[\mathbb{Q}(\sqrt{3}, \sqrt{97}) : \mathbb{Q}] = 4$, and $\{1, \sqrt{3}, \sqrt{97}, \sqrt{291}\}$ is a $\mathbb{Q}$-basis. Expanding gives (Phase 17 Polish 2 [P]):
$$\alpha = \frac{7}{12}\sqrt{3} + \frac{1}{12}\sqrt{291}, \qquad \beta = -\frac{49}{48} + \frac{7}{24}\sqrt{3} - \frac{7}{48}\sqrt{97} + \frac{1}{24}\sqrt{291}.$$
Because $1$ and $\alpha$ both have $\sqrt{97}$-coefficient $0$ whereas $\beta$ has $\sqrt{97}$-coefficient $-7/48 \neq 0$, we have $\beta \notin \mathbb{Q}\alpha + \mathbb{Q}$ (and in particular $\beta \notin \mathbb{Z}\alpha + \mathbb{Z}$), rigorously certifying the non-degeneracy hypothesis of Minkowski's inhomogeneous Diophantine theorem used in Section 4.2.

---

## 7. Phases 17 & 18 Part 1: Corrected $\tau < 0$ Continuation on the $c_a = 0$ Branch

### 7.1 Retractions and Hadamard Elliptic IVP Limit Past $\tau \approx -1.10$ [V]

- **Phase 16 retraction:** Phase 16's overdetermined $9 n_a$-equation least-squares BVP never converged past $5.44\times 10^{-2}$, left physical modes unpinned at $\tau_L = -0.30$, and injected large $c_4, c_6 \neq 0$ via an artificial Neumann outer condition. Its claim of an AC end on the $c_a = 0$ branch is **retracted**.
- **Phase 17 retraction & Hadamard diagnosis:** Phase 17 constructed an exact square $8n_a \times 8n_a$ gauge-fixed implicit-midpoint Newton solver with zero left-boundary mismatch ($\text{lb\_err} = 0.00\times 10^0$, $|\mathrm{Riem}|^2$ matching the $N=100$ series at $\tau = -0.40$ to $5.012\times 10^{-5}$), confirming qualitatively that $B_{66}(\text{pole})$ hits a minimum near $\tau = -1.00$ ($0.5465$) and turns upward while $B_{11} = B_{33} = B_{55}$ drops toward zero. However, marching an elliptic PDE forward as an initial-value problem in $s$ is **Hadamard ill-posed**: each even sector $a$ has eigenvalue counts $(1\text{ growing } r_+(a),\, 2\text{ zero gauge},\, 5\text{ decaying})$ with $r_+(10) = 15.480253$, $r_+(12) = 18.955512$. Past $\tau \approx -1.10$, a $10^{-8}$ perturbation in $a = 10$ at $\tau = -0.30$ amplifies **$2.275\times 10^6$-fold** by $\tau = -1.45$, unperturbed $\|r_{10}\|$ explodes $254{,}633\times$ to $0.9808$, and the two dropped Bianchi $e_3$ rows grow to $0.602$, creating a 59% discrepancy against high-precision $w$-Padé ($B_{11}(-1.45) = 0.410$ vs $1.146$). Accordingly, Phase 17's values **$\tau_* \approx -1.47$, $L = 1.3330$, $|\mathrm{Riem}|^2(-1.45) = 3.39\times 10^6$ are retracted as converged values**.

### 7.2 110-Digit $w$-Padé and Well-Posed Elliptic 2-Point BVP [V] / [OPEN]

1. **110-digit Möbius $w$-Padé ($w = -\tau/(\tau_0 - \tau)$ on all 146 terms of sing_N145_metric.txt) [V]:**
   - $B_{11}(\text{pole}) = 0$ occurs at: $[50/50]$: $-1.80719$; $[55/55]$: $-1.78549$; $[60/60]$: $-1.76415$; $[65/65]$: **$-1.75182$** ($r_* = 1.4823$).
   - Proper geodesic distance along the pole from the $[65/65]$ full $7 \times 7$ $B$ matrix: $L(-1.45) = 1.32131$, **$L(\tau_*) = 1.55176$** (finite; independent 120-digit check confirms $L \approx 1.52\text{–}1.55$).
   - **Honest caveat:** The Padé orders still drift by $\sim 0.02$ per order step (at $\tau = -1.70$, $[50/50]$–$[65/65]$ span $B_{11} \in [0.35594, 0.57493]$). Thus the qualitative collapse of $B_{11} = B_{33} = B_{55} \to 0$ at finite distance is confirmed [V], while the exact collapse location $\tau_* \approx -1.75$ remains uncertain at the few-percent level [OPEN].
2. **Well-posed elliptic 2-point BVP on $[-0.30, -1.60]$ [V]:** Pinning the 7 non-growing components at $\tau = -0.30$ to the $N = 100$ series and the single growing component $w_+^{(a)} \cdot r_a$ at $\tau = -1.60$ to mode-wise $w$-Padé (solved via global block-banded Newton to residual $2.6\times 10^{-12}\text{–}7.4\times 10^{-12}$) is genuinely well-posed: a $+0.05$ right-boundary perturbation in $a = 10$ damps **$1{,}308{,}908\times$ inward** (from $1.890\times 10^{-2}$ at $-1.60$ to $1.444\times 10^{-8}$ at $-0.30$). At $a_{\max} = 14$ ($M = 48$), it cuts Phase 17's 59% discrepancy to **$5.01\%$** at $\tau = -1.45$ ($B_{11} = 1.20371$ vs $1.14633$) and **$4.78\%$** at $\tau = -1.60$ ($0.77397$ vs $0.81282$). Plain caveat: the BVP is not yet converged in $a_{\max}$ ($B_{11}(-1.60) = 0.90956, 0.57804, 0.66632, 0.77397$ for $a_{\max} = 8, 10, 12, 14$) and dropped Bianchi rows reach $0.305$ at $\tau = -1.60$, so it serves as a $\sim 5\%$ consistency check rather than an independent pin-down of $\tau_*$.

---

## 8. Phase 18 Part 2 (Track A): Local Geometric Existence Near the Cone Tip [P] + [V]

With global smooth-bolt and AC-end BVP routes closed on both sides of the $c_a = 0$ branch, Track A tested whether a purely local existence theorem near the cone tip can produce a real-analytic $G_2$ germ with $c_a = 0$:

1. **Complexified Cartan–Kähler [P]:** Bryant's torsion-free $G_2$ exterior differential system is involutive on stable 3-forms, so real-analytic Cauchy data on any regular link hypersurface $r = r_0 > 0$ yields a local real-analytic solution on both sides. At the cone tip $r = 0$, however, the tip is not a hypersurface and the radial ODE is Fuchsian ($1/r$ singularity), so the non-characteristic hypersurface hypothesis fails. Moreover, $\lambda_1 = (-7 + \sqrt{97})/2 \notin \mathbb{Z}$ precludes a smooth analytic germ in $r$.
2. **Weighted Lockhart–McOwen / Pacini–Karigiannis–Lotay Fredholm theory [P]:** On the truncated cone $(0, \varepsilon] \times L^6$ with weight $\nu > \lambda_1$, crossing each positive indicial root $r_+(a)$ ($a \ge 4$ even) shifts the Fredholm index by $-1$ (one free growing-mode parameter $c_a$). Every mode with $r_+(a) > \nu$ has its coefficient $c_a$ fixed by the outer boundary data at $r = \varepsilon$. As $\nu \to +\infty$, requiring $c_a = 0$ for **all** even $a \ge 4$ imposes infinitely many independent conditions — an **infinite-codimension** condition, not a finite-codimension constraint inside a Fredholm problem.
3. **Numerical confirmation [V]:** Imposing Zero-APS outer boundary data ($P_+ r(-1.00) = 0$) on $[-0.30, -1.00]$ ($a_{\max} = 10$, Newton residual $4.7\times 10^{-12}$, dropped rows $1.70\times 10^{-3}$) induces $O(1)$ nonzero finite-$\tau_L$ projections $c_4 = +0.7581$, $c_6 = -1.2386$, $c_8 = -0.3661$, $c_{10} = +1.1370$.

Thus no standard local existence theorem produces a $c_a = 0$ real-analytic germ at the cone tip.

---

## 9. Phase 18 Part 3a (Track B.1): $c_4, c_6 \neq 0$ Eliminates the $\tau_* \approx -1.75$ Collapse and Opens an Asymptotically Conical $G_2$ End [V]

Continuing the well-posed Zero-APS elliptic BVP ($a_{\max} = 10$, $M = 36$, Newton residuals $1.4\times 10^{-12}\text{–}4.0\times 10^{-12}$) outward in $\tau_R$ reveals a **major positive geometric phenomenon**: turning on $c_4, c_6 \neq 0$ completely removes the $\tau_* \approx -1.75$ collapse and yields a smooth, 7D Ricci-flat asymptotically conical (AC) $G_2$ end extending to $\tau = -100$ ($r = 25.36$).

*Important diagnostic labeling:* Because nonlinear cross-terms enter the $a = 6$ sector at a lower power of $r$ once $c_4 \neq 0$, the values $(c_4, c_6)$ reported below are explicitly **finite-$\tau_L$ ($\tau_L = -0.30$) unit-$w_+$ projection diagnostics** relative to the $c_a = 0$ series, **not** asymptotic $r \to 0$ linear eigenmode coefficients.

| $\tau_R$ | $r$ | Newton res. | $c_4(\tau_L)$ | $c_6(\tau_L)$ | $g_{00}$ | $g_{11}$ | $g_{66}$ | dropped $e_3$ |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| $-1.6$ | 1.39 | $4.0\times 10^{-12}$ | $+0.4821$ | $-0.5937$ | 1.0934 | 1.5951 | 0.5430 | $1.04\times 10^{-3}$ |
| $-5.0$ | 3.10 | $2.6\times 10^{-12}$ | $+0.2248$ | $+0.0776$ | 1.1575 | 1.8567 | 0.4046 | $4.90\times 10^{-3}$ |
| $-10.0$ | 5.04 | $1.7\times 10^{-12}$ | $+0.1750$ | $+0.2144$ | 1.1792 | 1.9726 | 0.3530 | $1.86\times 10^{-2}$ |
| $-25.0$ | 9.58 | $2.7\times 10^{-12}$ | $+0.1477$ | $+0.2889$ | 1.1905 | 2.0717 | 0.3132 | $5.44\times 10^{-2}$ |
| $-50.0$ | 15.59 | $1.4\times 10^{-12}$ | $+0.1391$ | $+0.3107$ | 1.1926 | 2.1150 | 0.2970 | $8.61\times 10^{-2}$ |
| $-100.0$ | 25.36 | $1.5\times 10^{-12}$ | $+0.1352$ | $+0.3192$ | 1.1929 | 2.1404 | 0.2879 | $1.12\times 10^{-1}$ |

- **AC curvature decay ($\tau_R = -100$, $\theta = 0.25$) [V]:** As $r$ grows from $1.00$ ($\tau = -1$) to $21.68$ ($\tau = -80$), $|\mathrm{Riem}|^2$ drops cleanly from $44.40$ to $3.361\times 10^{-4}$ while $r^4 |\mathrm{Riem}|^2$ settles smoothly ($44.40 \to 59.45 \to 68.31 \to 74.23$), and $|\mathrm{Ric}|^2/|\mathrm{Riem}|^2$ stays in $1.75\times 10^{-8}\text{–}2.06\times 10^{-5}$.
- **Mode, grid, and multi-angle stress tests [V]:** At $\tau_R = -25$, increasing $a_{\max} = 6 \to 8 \to 10$ locks $(g_{00}, g_{11}, g_{66})$ to $(1.19045, 2.07166, 0.31319)$ with $|\mathrm{Ric}|^2/|\mathrm{Riem}|^2$ dropping from $3.39\times 10^{-4}$ ($a_{\max}=6$) to $4.09\times 10^{-6}$ ($a_{\max}=10$). Independent Phase 18 audit stress tests — doubling the grid, raising $a_{\max}$ to $12$, shifting the left boundary $\tau_L = -0.30 \to -0.20$, and evaluating across five angles spanning the link — locked the AC end metric to 4–5 digits with $|\mathrm{Ric}|^2/|\mathrm{Riem}|^2$ down to **$4.0\times 10^{-6}\text{–}1.6\times 10^{-5}$**.
- **Honest caveats [V] / [OPEN]:** The finite-$\tau_L$ projections $(c_4, c_6)$ still drift slowly with $\tau_R$, the dropped Bianchi rows grow with $|\tau_R|$ (reaching $0.112$ at $\tau_R = -100$ for $a_{\max} = 10$), and no smooth $S^3$-bolt was found. This is strong numerical evidence [V] — not yet an analytic existence proof [OPEN] — of a complete AC $G_2$ end on $\tau < 0$ when $c_a \neq 0$.

---

## 10. Phase 18 Part 3b (Track B.2): Gevrey-$s$ Regression and Deeper-Resonance Audit [V]

Fitting $\ln|c_N| = a_0 + a_1 N + a_2 \ln N + s(N\ln N - N)$ across $N = 40..145$ on sing_N145_metric.txt shows **zero Gevrey divergence**:

| Series | Gevrey $s$ | $R$ (Gevrey fit) | $R$ ($s = 0$ fit) | $\alpha$ ($s = 0$) |
|---|---:|---:|---:|---:|
| $\mathrm{LG}$ | $+0.000031$ | $0.49163802$ | $0.49155528$ | $-0.9947$ |
| $B_{11}$ | $-0.001507$ | $0.48765905$ | $0.49166986$ | $-2.6096$ |
| $B_{66}$ | $+0.000756$ | $0.49327127$ | $0.49124939$ | $-2.5793$ |

Across every fit window, $|s| < 0.0025$, consistent with $s = 0$ and analytic radius $R \approx 0.49154$. The singularity-subtracted $w$-series Cauchy root $|c_k^{(w)}(B_{11})|^{1/k}$ levels off smoothly at $1.3105$ ($k=120$) $\to$ $1.3093$ ($k=130$) with no factorial growth. All 8 close resonances $|N\lambda_1 - r_+(a)| < 0.15$ in $N \le 100$ show zero blow-up (at the deepest, $(N, a) = (79, 66)$ with $|\Delta| = 0.005672$ and $\sqrt{c_a}/|\Delta| = 20{,}458.4$, the ratio of $\|u_{79,66}\|\tau_0^{79}$ to the mean of $N = 78, 80$ is **$0.889$**). However, the first $< 10^{-4}$ Minkowski super-resonance in $N \le 5000$ does not occur until **$(N, a) = (4009, 3298)$** ($|\Delta| = 9.016610\times 10^{-5}$, $\sqrt{c_a}/|\Delta| = 6.34\times 10^7$), far beyond computed orders.

---

## 11. Honest Status of Open Problem C and Remaining Open Questions

**Open Problem C remains [OPEN].** Phases 12–18 leave a clear, verified map of the problem:
1. **Six proof routes are closed** for $c_a \equiv 0$: (i) norm / positive-majorant / analytic-strip / Siegel-tree bounds [P]; (ii) gauge or Hitchin-potential pole removal [P]; (iii) fixed-space and shrinking-strip Ovsyannikov–Nirenberg–Nishida fixed-point schemes [P]; (iv) algebraic/cohomological $D^2\Theta$ cancellation [V]; (v) global smooth-bolt ($\tau > 0$) or AC-end ($\tau < 0$) BVP forcing [V]; and (vi) local Cartan–Kähler or weighted Lockhart–McOwen finite-codimension existence at $r = 0$ [P].
2. **Evidence still favors convergence of $c_a = 0$ on $|\tau| < 0.49154$**, with zero Gevrey growth through $N = 145$ and complete survival of $(79, 66)$ [V], but without a proof that survives arbitrarily deep inhomogeneous resonances such as $(4009, 3298)$.
3. **Remaining open problems:**
   - **Open Problem C [OPEN]:** Prove or disprove convergence of the $c_a \equiv 0$ pure-power-law series $\sum_{N\ge 1} \tau^N u_N(\theta)$ (e.g., via an infinite-dimensional Siegel-domain KAM / Nash–Moser argument or a falsification at deeper resonances).
   - **Open Problem D [OPEN]:** Pin down the exact $\tau < 0$ collapse location $\tau_* \approx -1.75$ ($L \approx 1.52\text{–}1.55$) on the $c_a = 0$ branch to converged precision.
   - **Open Problem E [OPEN]:** Prove rigorously that the $c_4, c_6 \neq 0$ Zero-APS branch discovered in Phase 18 Track B.1 extends to a complete, 7D Ricci-flat asymptotically conical $G_2$ metric on $(0, \infty) \times (S^3 \times S^3)$ and characterize its asymptotic cone at $r \to \infty$.

---

## 12. Reproducibility and Verification Artifacts

All Phase 12–18 reports, standalone verification scripts, and high-precision data files are archived under phase12_18/ with SHA-256 checksums in phase12_18/SHA256SUMS.txt. To reproduce every Phase 18 verification check in isolation (requiring only Python 3 and numpy):

    cd phase12_18
    OPENBLAS_NUM_THREADS=1 python3 verify_phase18_standalone.py

Expected final line: ALL PHASE 18 STANDALONE CHECKS PASSED: True.
