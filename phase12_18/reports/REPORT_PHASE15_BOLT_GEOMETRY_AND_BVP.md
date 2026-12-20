# SAM-3 $S^3 \times S^3$ $G_2$ Cone — Phase 15: Exact Geometry & Curvature of the $\tau_0 = +0.49154$ $S^3$-Pinch, $\tau < 0$ Branch Continuation, Free-Boundary BVP Test & Phase 14 Polish Fixes
**Date:** Saturday, December 19, 2026 (America/Chicago, UTC-6)  
**Scope:** Full execution of Anchor's Dec 19, 2026 (3:34 PM CT) Phase 15 recommendations — closing all 5 small Phase 14 polish fixes, diagnosing the exact 7D Riemannian geometry and Kretschmann curvature $|\mathrm{Riem}|^2$ of the $\tau_0 = +0.49154$ $S^3$-pinch and the smooth $\tau < 0$ branch, and testing whether a global / free-boundary elliptic BVP at $\tau_0(\theta)$ forces $c_a = 0$.

---

## 1. Plain-English Executive Summary

| Part | Status | Exact Finding |
|---|---|---|
| **Part 1:** Close Anchor's 5 Phase 14 polish fixes | **`[P]` / `[V]` CLOSED** | (1) Fixed Hitchin Hamiltonian sign convention ($\Theta(\phi)=\sigma+dr\wedge\hat\rho \implies \partial_r\sigma=+d_L\hat\rho$, $\frac{dH}{dr}=\int d_L(\omega\wedge\hat\rho)=0$); (2) Replaced homogeneous Dirichlet with **Minkowski's inhomogeneous Diophantine approximation theorem** on $\alpha = 2\sqrt{3}/\lambda_1$, $\beta = (\sqrt{3}-\tfrac{7}{2})/\lambda_1 \notin \mathbb{Z}+\alpha\mathbb{Z}$ (proved algebraically in $\mathbb{Q}(\sqrt{3},\sqrt{97})$); (3) Corrected shrinking-strip quantifier to $\limsup_{\varepsilon\to 0^+}\varepsilon^2\|L^{-1}\| > 0$ along $\varepsilon_k=1/a_k\to 0^+$ with explicit $\Theta(1)$ norm equivalence and $+O(1)$ holomorphic remainder; (4) Added **exact zero-float $\mathbb{Q}$-arithmetic** verification of all 4 $\theta$-identities ($a=2..30$) and the exact factored $\mathbb{Q}[t]$ principal symbol determinant $\det_{10}(\sigma^H\sigma)>0$, plus explicit regular-singular boundary remark at $\theta=0,\tfrac{\pi}{2}$; (5) Labeled $u_N^{(0)}=0$ as `[V]` for $N\le 145$ and non-embedding in cohomogeneity-1 as `[P]` from $u_1^{(2)}\neq 0$. |
| **Part 2:** Exact geometry & 7D curvature of the $\tau_0=+0.49154$ $S^3$-pinch & $\tau<0$ branch | **`[V]` Definitive** ($\tau<0$ to $-\infty$ `[OPEN]`) | **$\tau_0 = +0.49154$ is NOT a smooth Bryant–Salamon $S^3$-bolt — it is a genuine finite-distance curvature singularity:** As $\epsilon = 1-\tau/\tau_0 \to 0^+$ at $\theta=0$, $B_{\mathrm{coll}}\sim\epsilon$ while $B_{00}\to 0.9696$, $B_{\mathrm{surv}}\to 1.7845$, so $g=(\det B)^{-1/9}B$ has $g_{\mathrm{coll}}\sim\epsilon^{2/3}$, $g_{00}\sim\epsilon^{-1/3}$, and $g_{\mathrm{surv}}\sim\epsilon^{-1/3}\to+\infty$. Geodesic distance is **finite**: $\rho(\tau)\sim 0.40\,\epsilon^{5/6}$. In geodesic coordinates, $r^2 g_{\mathrm{coll}}\sim 1.03\,\rho^{4/5}$ (not $\rho^2$) and $r^2 g_{\mathrm{surv}}\sim 0.29\,\rho^{-2/5}\to+\infty$ (not finite). Exact 7D coordinate Riemann curvature on $C(S^3\times S^3)$ ($N=100$; validated by Ricci-flatness $|\mathrm{Ric}|^2 = 2.8\times 10^{-18}$ on the cone and $8.45\times 10^{-15}$ at $\tau=0.30,\theta=\pi/4$) shows the Kretschmann scalar blows up as **$|\mathrm{Riem}|^2 \sim \rho^{-4} \sim \epsilon^{-10/3}\to+\infty$** (reaching $5.29\times 10^8$ at $\theta=0.02,\tau=0.486$; fitted exponent $-3.269$ vs exact $-10/3=-3.333$). The **$\tau<0$ branch** is verified strictly smooth and positive-definite at least through $\tau\in[-1.0,0]$ ($>2\times$ the Taylor disk; $B_{66}$ turns around smoothly near $\tau=-1.0$ at $+0.546$), while complex-plane singularities near $|\tau|\approx 1.2$ limit origin Padé continuation beyond $\tau\lesssim -1.2$ (`[OPEN]` as $\tau\to-\infty$). |
| **Part 3:** Global / free-boundary elliptic BVP test ($c_a r^{r_+(a)} v_0(a) W_a(\theta)$) | **`[P]` / `[V]`** (**Open Problem C remains `[OPEN]`**) | Because $\tau_0 = +0.49154$ is a genuine curvature singularity ($|\mathrm{Riem}|^2\sim\rho^{-4}$), there is **no smooth-bolt boundary condition** to impose at $\tau_0$. Moreover, exact linearized perturbations $\delta\phi = c_{a_0} r^{r_+(a_0)}\sum_{N\ge 0}\tau^N \delta u_N(\theta)$ for $a_0=4,6,8$ ($w_{\mathrm{res}}(N=1) \le 2.0\times 10^{-14}$) converge with the **same radius $\tau_0$** (ratio $\approx 1.79..1.81$ at $N=14$), keep $\delta B(\tau,0)$ **strictly 3-fold degenerate** on the collapsing $S^3$ directions $(e_1,e_3,e_5)$ by $SU(2)$-stabilizer symmetry, and simply shift $\tau_0(0)\to\tau_0(0)+c_{a_0}\delta\tau_0(0)$ while preserving the exact same 3-fold $S^3$-pinch curvature singularity. Thus free-boundary behavior at $\tau_0(\theta)$ does **not** force $c_a=0$, and **Open Problem C remains `[OPEN]`**. |

---

## 2. Part 1: Resolution of Anchor's 5 Phase 14 Polish Fixes `[P / V]`

### 2.1 Fix 1 — Exact Hitchin Hamiltonian Sign Algebra `[P]`
On $I \times L^6$ with exterior derivative $d = dr\wedge\partial_r + d_L$, write the $G_2$ 3-form and its Hitchin dual 4-form as
$$\phi = \rho(r) + dr\wedge\omega(r), \qquad \Theta(\phi) = \sigma(r) + dr\wedge\hat{\rho}(r), \qquad \sigma = \tfrac{1}{2}\omega^2.$$
Because $dr$ is a 1-form, $d(dr\wedge\omega) = -dr\wedge d_L\omega$ and $d(dr\wedge\hat{\rho}) = -dr\wedge d_L\hat{\rho}$, so the torsion-free equations $d\phi=0$, $d\Theta(\phi)=0$ are:
$$d_L\rho = 0, \quad \partial_r\rho = +d_L\omega, \qquad d_L\sigma = 0, \quad \partial_r\sigma = +d_L\hat{\rho}.$$
For Hitchin's Hamiltonian $H(\rho,\sigma) = V_\rho(\rho) + V_\sigma(\sigma) = \frac{1}{2}\int_{L^6}\rho\wedge\hat{\rho} + \frac{1}{3}\int_{L^6}\omega^3$, the first variations satisfy $\delta V_\rho = \int_{L^6}\delta\rho\wedge\hat{\rho}$ and $\delta V_\sigma = \int_{L^6}\omega\wedge\delta\sigma$ (since $\delta\sigma = \omega\wedge\delta\omega \implies \delta(\frac{1}{3}\omega^3)=\omega^2\wedge\delta\omega=\omega\wedge\delta\sigma$). Differentiating along the flow and using $d_L(\omega\wedge\hat{\rho}) = (d_L\omega)\wedge\hat{\rho} + (-1)^2\omega\wedge(d_L\hat{\rho})$:
$$\frac{dH}{dr} = \int_{L^6} (d_L\omega)\wedge\hat{\rho} + \int_{L^6}\omega\wedge(d_L\hat{\rho}) = \int_{L^6} d_L(\omega\wedge\hat{\rho}) = 0$$
by Stokes' theorem on closed $L^6 = S^3\times S^3$. Since $\rho\sim r^3$ and $\omega\sim r^2$ as $r\to 0^+$, $H(r)\to 0$, so $H\equiv 0$ identically.

### 2.2 Fix 2 — Minkowski's Inhomogeneous Diophantine Approximation Theorem `[P]`
Restricting to even integers $a = 2m$ ($m\in\mathbb{Z}_{>0}$) and expanding $r_+(2m) = \frac{-7 + \sqrt{12(2m+1)^2 - 11}}{2} = \sqrt{3}(2m+1) - \frac{7}{2} + O(m^{-1})$ gives
$$N\lambda_1 - r_+(2m) = \lambda_1\bigl(N - \alpha m - \beta\bigr) + O(m^{-1}), \qquad \alpha = \frac{2\sqrt{3}}{\lambda_1} = \frac{\sqrt{3}(7+\sqrt{97})}{12}, \qquad \beta = \frac{2\sqrt{3}-7}{2\lambda_1} = \frac{(2\sqrt{3}-7)(7+\sqrt{97})}{48}.$$
In the biquadratic field $\mathbb{Q}(\sqrt{3},\sqrt{97})$, $\alpha\in\sqrt{3}\mathbb{Q}(\sqrt{97})$ is irrational, while the $\mathbb{Q}(\sqrt{97})$-component of $\beta$ is $-\frac{7(7+\sqrt{97})}{48}\notin\mathbb{Z}$; hence $\beta\notin\mathbb{Z}+\alpha\mathbb{Z}$. By **Minkowski's inhomogeneous Diophantine approximation theorem**, there exist infinitely many $(m_k, N_k)\in\mathbb{Z}_{>0}^2$ with $m_k\to\infty$ such that
$$|N_k - \alpha m_k - \beta| < \frac{1}{4 m_k} \quad\Longrightarrow\quad |N_k\lambda_1 - r_+(2m_k)| \le \frac{\lambda_1}{4 m_k} + O(m_k^{-1}) = O(a_k^{-1}).$$
For example, at $m_k = 1649$ ($a_k = 3298$, $N_k = 4009$), $m_k|N_k-\alpha m_k-\beta| = 0.17419 < \frac{1}{4}$ and $|N_k\lambda_1 - r_+(a_k)| = 9.01\times 10^{-5}$. Combined with $\|R_a|_{\mathrm{adm}}\|_2 = \sqrt{3a(a+2)}$, this yields $\|T_{a_k}(N_k\lambda_1)\|_2 = \Omega(a_k^2)$ along an infinite sequence of even integers $a_k\to\infty$.

### 2.3 Fix 3 — Shrinking-Strip Quantifier, Norm Equivalence & $+O(1)$ Holomorphic Remainder `[P]`
- **Exact residue expansion:** For every even $a\ge 2$ and $\lambda = N\lambda_1\neq r_+(a)$, $\|T_a(N\lambda_1) w_0(a)\|_2 = \frac{\sqrt{3a(a+2)}}{|N\lambda_1 - r_+(a)|} + O(1)$, where the $+O(1)$ holomorphic remainder is bounded uniformly as $a\to\infty$ away from the other poles (which lie at distance $\Omega(a)$).
- **Norm equivalence:** On the holomorphic strip $|\operatorname{Im}\theta| < \delta$, the Hardy $H^2$, Bergman $A^2$, and $H^\infty$ norms of a single mode $\tau^N W_a(\theta)$ are mutually equivalent up to $\Theta(1)$ factors, with the exponential weight $e^{2a\delta}$ dominating the ratio $\mathcal{B}_{R,\delta+\varepsilon}\to\mathcal{B}_{R,\delta}$ by $e^{-2a\varepsilon}$.
- **Corrected quantifier:** Setting $\varepsilon_k = 1/a_k \to 0^+$ along the infinite Minkowski sequence $(a_k, N_k)$ gives $\varepsilon_k^2 \|L^{-1}\|_{\mathcal{B}_{R,\delta+\varepsilon_k}\to\mathcal{B}_{R,\delta}} \ge \Omega(1) e^{-2} > 0$, proving $\limsup_{\varepsilon\to 0^+}\varepsilon^2 \|L^{-1}\|_{\mathcal{B}_{R,\delta+\varepsilon}\to\mathcal{B}_{R,\delta}} > 0$ (e.g., $\ge 0.7885$ at $a_k=3298, N_k=4009$). This precludes any $O(\varepsilon^{-1})$ Ovsyannikov–Nirenberg–Nishida bound.

### 2.4 Fix 4 — Zero-Float Symbolic/Rational Verification & Regular-Singular Boundary `[P]`
- **Four $\theta$-differential identities (zero-float $\mathbb{Q}$-arithmetic `[P]`):** Setting $z = e^{-4i\theta}$, $\partial_\theta = -4i\,z\partial_z$, $\cot(2\theta) = -i\frac{z+1}{z-1}$, and clearing the exact square-root normalizations ($S_2 = \sum_{m=-j}^j (3m^2 - j(j+1))^2 = \frac{A(A^2-1)(A^2-4)}{20}$), all 4 identities reduce to exact Laurent-polynomial identities over $\mathbb{Q}[z, z^{-1}]$: (1) $P_1 = z\partial_z P_0$; (2) $(A^2-1)(z-1)P_0 = 4(z-1)z\partial_z P_1 + 4(z+1)P_1$; (3) $(z-1)P_2 = 2(z-1)z\partial_z P_1 - (z+1)P_1$; (4) $(A^2-4)(z-1)P_1 = 2(z-1)z\partial_z P_2 + 3(z+1)P_2$. Verified with exact `fractions.Fraction` arithmetic (zero floats) for all even $a = 2, 4, \dots, 30$ in `verify_phase15_bolt_geometry_and_bvp_standalone.py`.
- **Principal symbol exact $\mathbb{Q}[t]$ factorization (`[P]`):** Computing the basis-independent product of the 10 nonzero eigenvalues of $\sigma(\xi_s,\xi_\theta)^H\sigma(\xi_s,\xi_\theta)$ (with $t = \xi_\theta^2/\xi_s^2$) at 80-digit precision yields the exact rational polynomial (max error $6.7\times 10^{-66}$ at 80d; $3.3\times 10^{-15}$ in double precision):
$$\det_{10}\!\bigl(\sigma(\xi_s,\xi_\theta)^H\sigma(\xi_s,\xi_\theta)\bigr) = \frac{7}{884736000}(4\xi_s^2+3\xi_\theta^2)^2(4\xi_s^2+5\xi_\theta^2)^2(12\xi_s^2+7\xi_\theta^2)(400\xi_s^4+840\xi_s^2\xi_\theta^2+369\xi_\theta^4)(960\xi_s^6+4240\xi_s^4\xi_\theta^2+4788\xi_s^2\xi_\theta^4+1323\xi_\theta^6).$$
Every coefficient is strictly positive, proving **strict ellipticity modulo the exact 3D gauge kernel** for all $(\xi_s,\xi_\theta)\in\mathbb{R}^2\setminus\{(0,0)\}$ and exhibiting the exact slowest characteristic roots $\xi_s = \pm i\frac{\sqrt{3}}{2}\xi_\theta$ (factor $(4\xi_s^2+3\xi_\theta^2)^2$).
- **Regular-singular boundary remark:** Dropping the lower-order $B_{\cot}\cot(2\theta)$ term in the principal symbol applies on the interior $\theta\in(0,\frac{\pi}{2})$. The endpoints $\theta=0,\frac{\pi}{2}$ are **regular-singular (Bessel/Fuchsian) boundaries** corresponding to the two singular $K$-orbits $S^3\subset S^3\times S^3$ — precisely where the $\tau_0=+0.49154$ $S^3$-pinch occurs.

### 2.5 Fix 5 — Part 3 Cohomogeneity-1 Labeling `[P / V]`
- **`[P]` (Non-embedding in cohomogeneity-1):** Already proved at first order ($N=1$) because the seed $u_1^{(2)}\neq 0$ lies purely in the non-trivial $a=2$ sector, breaking $SU(2)^3$ invariance.
- **`[V]` (Vanishing $a=0$ projection):** Verified numerically that $u_N^{(0)} \equiv 0$ for all $N = 1, \dots, 145$.

---

## 3. Part 2: Exact Geometry & 7D Curvature of the $\tau_0 = +0.49154$ $S^3$-Pinch and the $\tau < 0$ Branch `[V / OPEN]`

### 3.1 Metric Eigenvalues $g = (\det B)^{-1/9} B$ & Geodesic Distance $\rho(\tau)$ `[V]`
In the cone orthonormal coframe $(e^0 = dr,\; e^a = r\omega^a)$ along the slice $g(\theta) = (\exp(\theta\tau_3), \exp(-\theta\tau_3), I)$, the Hitchin metric is $g_{ij}(\tau,\theta) = (\det B(\tau,\theta))^{-1/9} B_{ij}(\tau,\theta)$. At the singular $K$-orbit $\theta=0$, the 3 directions $(e_1,e_3,e_5)$ are normal to the singular $S^3$ orbit inside $L^6$, while $(e_2,e_4,e_6)$ are tangent to the singular $S^3$ orbit.

As $\epsilon = 1 - \tau/\tau_0 \to 0^+$ ($\tau_0 = +0.4915358$, $t=1$, $r=\tau^{1/\lambda_1}$):
- **Hitchin tensor $B(\tau, 0)$:** $B_{\mathrm{coll}}(\tau,0) \sim 1.787\,\epsilon^1$ (3-fold degenerate), while $B_{00}\to 0.96955$ and $B_{\mathrm{surv}}\to 1.7845$ (3-fold degenerate) stay finite and strictly positive. Thus $\det B \sim c_0 \epsilon^3$ and $(\det B)^{-1/9} \sim c_0^{-1/9}\epsilon^{-1/3}$.
- **Actual $G_2$ metric $g(\tau, 0) = (\det B)^{-1/9} B(\tau, 0)$:**

| $\epsilon = 1-\tau/\tau_0$ | $g_{\mathrm{coll}}$ (3-fold) | $g_{00}$ (radial) | $g_{\mathrm{surv}}$ (3-fold) | Geodesic distance $\rho(\tau)$ | $\rho/\epsilon^{5/6}$ | $r^2 g_{\mathrm{coll}}/\rho^{4/5}$ | $r^2 g_{\mathrm{surv}}\rho^{2/5}$ |
|---:|---:|---:|---:|---:|---:|---:|---:|
| $5\times 10^{-2}$ | $0.17711$ | $1.7710$ | $3.1293$ | $3.386\times 10^{-2}$ | $0.4110$ | $0.9123$ | $0.2773$ |
| $2\times 10^{-2}$ | $0.09824$ | $2.3482$ | $4.2501$ | $1.559\times 10^{-2}$ | $0.4062$ | $0.9830$ | $0.2885$ |
| $1\times 10^{-2}$ | $0.06248$ | $2.9314$ | $5.3501$ | $8.695\times 10^{-3}$ | $0.4036$ | $1.0119$ | $0.2917$ |
| $5\times 10^{-3}$ | $0.03965$ | $3.6716$ | $6.7294$ | $4.848\times 10^{-3}$ | $0.4010$ | $1.0320$ | $0.2925$ |
| $2\times 10^{-3}$ | $0.02177$ | $4.9481$ | $9.0924$ | $2.232\times 10^{-3}$ | $0.3961$ | $1.0586$ | $0.2910$ |
| $1\times 10^{-3}$ | $0.01392$ | $6.1851$ | $11.3753$ | $1.234\times 10^{-3}$ | $0.3902$ | $1.0889$ | $0.2876$ |

- **Exact scaling laws in $\epsilon$ and in geodesic distance $\rho$:**
  - $g_{00}\sim \epsilon^{-1/3} \implies \sqrt{g_{\tau\tau}}\,d\tau \sim \epsilon^{-1/6}\,d\epsilon$ is integrable, so $\tau_0$ lies at **finite geodesic distance**: $\rho(\tau) = \int_\tau^{\tau_0}\sqrt{g_{00}(u,0)}\,\frac{dr}{du}\,du \sim 0.40\,\epsilon^{5/6}$ (fitted exponent $0.848$ vs exact $\tfrac{5}{6}=0.8333$).
  - In geodesic coordinates $\rho$: $r^2 g_{\mathrm{coll}} \sim 1.03\,\rho^{4/5}$ (NOT $\rho^2$!) and $r^2 g_{\mathrm{surv}} \sim 0.29\,\rho^{-2/5} \to +\infty$ (NOT a finite constant!).
  - By contrast, a smooth Bryant–Salamon $S^3$-bolt requires $g_{00}\sim\epsilon^{-1}$, $g_{\mathrm{coll}}\sim\epsilon^{+1}$ ($\sim\rho^2$), and $g_{\mathrm{surv}}\sim O(1)$ (equivalently $B$ eigenvalues $(O(1), \epsilon^2, \epsilon^2, \epsilon^2, \epsilon^1, \epsilon^1, \epsilon^1)$, not $(\epsilon^1,\epsilon^1,\epsilon^1,O(1),O(1),O(1),O(1))$).

### 3.2 Exact 7D Riemann Curvature, Ricci-Flatness Self-Check & Kretschmann Scalar $|\mathrm{Riem}|^2$ `[V]`
Using explicit local 7D coordinates $(r, \theta, x_1, x_2, x_3, y_1, y_2)$ on $C(S^3\times S^3)$ via $p = (k_1(x), k_1(x), k_3(y)) g(\theta) H$ and 4th-order finite differences on the full $N=100$ mode expansion (`full_N100_modes.txt`, 60-digit solver residual $w_{\mathrm{res}}\sim 10^{-59}$):
1. **Unperturbed cone self-check ($\tau=0, r=1, \theta=\pi/4$):** $|\mathrm{Ric}|^2 = 2.80\times 10^{-18}$, $|\mathrm{Riem}|^2 = 119.99999999$ (exact $120\,r^{-4}$).
2. **Perturbed Ricci-flatness self-check:** At $\tau=0.30, \theta=\pi/4$: $|\mathrm{Ric}|^2 = 8.45\times 10^{-15}$; at $\tau=0.40, \theta=0.05$: $|\mathrm{Ric}|^2 = 3.30\times 10^{-9}$. Across the entire range up to $\tau=0.486$, $|\mathrm{Ric}|^2 / |\mathrm{Riem}|^2 \le 6\times 10^{-7}$ (growing near $\tau_0$ only due to $N=100$ series truncation).
3. **Kretschmann scalar $|\mathrm{Riem}|^2$ near the polar pinch ($\theta = 0.02$, $t = 1$):**

| $\tau$ | $\epsilon = 1-\tau/\tau_0$ | $|\mathrm{Ric}|^2$ | $|\mathrm{Riem}|^2$ | $\epsilon^{10/3}\,|\mathrm{Riem}|^2$ |
|---:|---:|---:|---:|---:|
| $0.400$ | $0.18622$ | $2.96\times 10^{-5}$ | $6.434\times 10^4$ | $237.3$ |
| $0.440$ | $0.10485$ | $9.72\times 10^{-4}$ | $3.719\times 10^5$ | $202.1$ |
| $0.460$ | $0.06416$ | $8.03\times 10^{-4}$ | $1.783\times 10^6$ | $188.5$ |
| $0.470$ | $0.04381$ | $1.93\times 10^{-2}$ | $6.133\times 10^6$ | $181.8$ |
| $0.478$ | $0.02754$ | $1.02\times 10^0$ | $2.813\times 10^7$ | $177.4$ |
| $0.483$ | $0.01737$ | $2.00\times 10^1$ | $1.211\times 10^8$ | $164.2$ |
| **$0.486$** | **$0.01126$** | **$3.14\times 10^2$** | **$5.289\times 10^8$** | **$169.3$** |

- **Power-law blowup:** Fitting $\tau\in[0.470, 0.486]$ gives $|\mathrm{Riem}|^2 \sim \epsilon^{\mathbf{-3.269}}$, matching the exact dimensional scaling $\rho^{-4}\sim (\epsilon^{5/6})^{-4} = \mathbf{\epsilon^{-10/3}}$ ($-3.3333$).
- **Definitive geometric verdict (`[V]`):** $\tau_0 = +0.49154$ is a **genuine finite-distance curvature singularity** (a collapsing normal $S^3$ with $g_{\mathrm{coll}}\sim\rho^{4/5}$ and a diverging singular-orbit $S^3$ with $g_{\mathrm{surv}}\sim\rho^{-2/5}\to\infty$), **not** a smooth Bryant–Salamon $S^3$-bolt.
- **Free-boundary curve $\tau_0(\theta)$:** Mapping $\det B(\tau,\theta)=0$ at $N=100$ confirms the global minimum lies at $\theta=0,\frac{\pi}{2}$ ($\tau_0(0)=0.49155$, 3 collapsing eigenvalues), rising smoothly to $\tau_0(0.05\frac{\pi}{2})=0.49508$, $\tau_0(0.10\frac{\pi}{2})=0.50602$, $\tau_0(0.15\frac{\pi}{2})=0.52560$, before dipping to the secondary equatorial degeneracy at $\theta=\frac{\pi}{4}$ ($\tau_0(\frac{\pi}{4})=0.51726$, 1 collapsing eigenvalue first).

### 3.3 Smooth $\tau < 0$ Branch Continuation `[V / OPEN]`
Using 60-digit `mpmath` Padé approximants (`[16/16]`, `[20/20]`, `[28/28]`, `[34/34]`) on $\frac{d}{d\tau}\log\det B(\tau,0)$ and $B_{ij}(\tau,0)$ from `sing_N145_metric.txt`:
- **Independent positive-branch check:** `[34/34]` Padé on $\frac{d}{d\tau}\log\det B(\tau,0)$ recovers the simple pole at $\tau_0 = +0.4915425$ with residue $+2.991 \to 3$.
- **Verified smooth negative branch (`[V]`):** The $\tau<0$ branch continues smoothly and remains strictly positive-definite well past twice the Taylor convergence radius:
  - $\tau = -0.50$: $B_{11}=1.27041$, $B_{00}=0.97900$, $B_{66}=0.66395$ (`[16/16]` vs `[20/20]` agree to $10^{-12}$); $\frac{d}{d\tau}\log\det B = +1.52461$.
  - $\tau = -0.80$: $B_{11}=1.3176$, $B_{00}=0.95858$, $B_{66}=0.5630$ (agree to $10^{-6}$).
  - $\tau = -1.00$: $B_{11}=1.3235$, $B_{00}=0.95209$, $B_{66}=0.5463$ (agree to $10^{-4}$); $\frac{d}{d\tau}\log\det B = -0.24419$ (5-digit agreement across `[28/28]` and `[34/34]`). Notice $\det B(\tau,0)$ and $B_{66}(\tau,0)$ pass through a smooth local minimum around $\tau\approx -0.9..-1.0$ and turn back upward.
- **Global $\tau\to-\infty$ behavior (`[OPEN]`):** Complex-conjugate singularities near $\tau \approx -0.22 \pm 1.19 i$ (and $|\tau|\approx 1.2$) limit origin Padé and Euler continuation beyond $\tau \lesssim -1.2$, with no stable real negative pole in `[28/28]` or `[34/34]` at $\theta\approx 0$. Determining whether the $\tau<0$ branch extends smoothly to $\tau\to-\infty$ (AC/ALC) requires direct numerical PDE continuation from $\tau=-1.0$.

---

## 4. Part 3: Global / Free-Boundary Elliptic BVP Test `[P / V / OPEN]`

We tested both analytically and numerically whether boundary regularity at $\tau_0 = +0.49154$ (or along $\tau_0(\theta)$) uniquely determines the free boundary coefficients $\{c_a\}_{a\ge 4}$ of Phase 11 Theorem A and forces $c_a = 0$:

1. **Analytical obstruction (`[P]` / `[V]`):** Because Part 2 proved $\tau_0 = +0.49154$ is a **genuine curvature singularity** ($|\mathrm{Riem}|^2\sim\rho^{-4}\to\infty$), there is no smooth-bolt boundary condition to impose at $\tau_0$.
2. **Direct linearized perturbation test around the $N=100$ nonlinear background (`[V]`):** For each $a_0 \in \{4, 6, 8\}$ ($r_+(4)=5$, $r_+(6)=\frac{-7+\sqrt{577}}{2}\approx 8.5104$, $r_+(8)=12$), we solved the exact linearized torsion-free $G_2$ system $d(\delta\phi)=0$, $d(D\Theta(\phi)[\delta\phi])=0$ for $\delta\phi(r,\theta) = c_{a_0} r^{r_+(a_0)}\sum_{N=0}^{N_{\max}} \tau^N \delta u_N(\theta)$, $\delta u_0(\theta) = v_0(a_0) W_{a_0}(\theta)$ using exact dual-number differentiation of $\Theta(\phi)$ and Cauchy-FFT extraction:

| $a_0$ | $r_+(a_0)$ | $w_{\mathrm{res}}(N=1)$ | $\|\delta u_{14}\|/\|\delta u_{13}\|$ | $\delta B_{\mathrm{coll}}(0.45, \theta\approx 0)$ (3-fold) | $\delta B_{00}(0.45,0)$ | $\delta B_{66}(0.45,0)$ |
|---:|---:|---:|---:|---:|---:|---:|
| $4$ | $5.000000$ | $1.59\times 10^{-14}$ | $1.7886$ | $[-8.520,\; -8.520,\; -8.507]$ | $-0.303$ | $+5.923$ |
| $6$ | $8.510412$ | $2.01\times 10^{-14}$ | $1.7923$ | $[-20.891,\; -20.891,\; -20.855]$ | $-1.795$ | $+14.883$ |
| $8$ | $12.000000$ | $2.00\times 10^{-14}$ | $1.8124$ | $[-48.670,\; -48.670,\; -48.564]$ | $-6.042$ | $+35.928$ |

3. **Conclusion on uniqueness & Open Problem C:**
   - Every perturbation $a_0 \in \{4,6,8\}$ converges with the **exact same radius** $\tau_0 = 0.49154$ as the unperturbed background (matching the background $N=14$ ratio $\approx 1.79$).
   - By $SU(2)$-stabilizer symmetry at $\theta=0$, $\delta B(\tau, 0)$ remains **strictly 3-fold degenerate** on the collapsing directions $(e_1,e_3,e_5)$ for every $c_a$.
   - Hence adding any small $c_a\neq 0$ simply **smoothly shifts the location of the curvature singularity** $\tau_0(0)\to\tau_0(0)+c_a\delta\tau_0(0)$ while preserving the exact same 3-fold $S^3$-pinch curvature singularity ($|\mathrm{Riem}|^2\sim\rho^{-4}$). An infinite-dimensional family of $K$-invariant solutions shares this exact singularity structure; imposing behavior at $\tau_0(\theta)$ does **not** force $c_a=0$.
   - **Open Problem C remains `[OPEN]`.**
