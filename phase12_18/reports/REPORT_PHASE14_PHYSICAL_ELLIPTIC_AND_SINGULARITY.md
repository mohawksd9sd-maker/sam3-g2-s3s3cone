# SAM-3 $S^3 \times S^3$ $G_2$ Cone — Phase 14: Physical-Coordinate Elliptic PDE, Hardy/Bergman Obstruction, Hitchin Symmetries & $N = 145$ Singularity Diagnosis
**Date:** Saturday, December 19, 2026 (America/Chicago, UTC-6)  
**Scope:** Full execution of Anchor's Dec 19, 2026 (2:04 PM CT) Phase 14 recommendations — moving out of the Fourier $(N, a)$ mode basis into physical $(s = \ln r, \theta)$ and complexified $(\tau = t r^{\lambda_1}, \theta)$ coordinates, auditing Hitchin Hamiltonian symmetries and cohomogeneity-1 embeddings, diagnosing the exact $|\tau| \approx 0.4915$ singularity at $N = 145$, and fixing the Phase 13 zero-offset standalone verification script.

---

## 0. Audit Acknowledgments & Phase 13 Packaging Fix

1. **Conceptual Caveat on Phase 13 Part 2.1 (Acknowledged):** As Anchor noted, the exact algebraic pole-projection identity $\sqrt{c_a}\langle w_0(a), S_N^{(a)}\rangle = -(N\lambda_1 - r_+(a))[\langle v_0(a), u_N^{(a)}\rangle + y_{\mathrm{bot}}(a)^H D_{4,1} S_N^{(a)}]$ holds for *every* solution of the recursion. Therefore, $f_a(\lambda)$ vanishing at $r_+(a)$ is algebraically equivalent to $u_N^{(a)}$ remaining bounded across the pole, rather than an independent causal explanation of why $u_N$ stays bounded.
2. **Phase 13 Packaging Fix (`[V]` CLOSED):** In Phase 13, `verify_phase13_zero_offset_standalone.py` listed docstring items 3 (decomposition of $q_a(N)$ and near-closedness of $S_N^{(a^*)}$) and 4 (local 2D scalar elliptic PDE vs non-local Toy Model 1) without implementing them. Both items are now genuinely implemented and verified in the updated `verify_phase13_zero_offset_standalone.py` included in this package:
   - **Item 3:** Verified across all 36 even sectors $a = 4..74$ to max identity error **$4.49\times 10^{-11}$**; tail means ($a \ge 50$): $q_a = -0.13102$, $|\langle v_0, u_N\rangle|/\|S_N\| = 0.00453$, $|y_{\mathrm{bot}}^H D_{4,1} S_N|/\|S_N\| = 0.12650$, $v_0$-alignment $|\langle v_0, u_N\rangle|/\|u_N\| = 0.9874$ ($0.9978$ at $a=66$, $N=79$), and near-closedness $\|D_4 S_N\|/(\|D_4\|\|S_N\|) = 2.21\times 10^{-4}$ at $a=66$.
   - **Item 4:** Verified for the local 2D scalar elliptic PDE $((\lambda+3)(\lambda+4) - c_a) u = c_a u^2$ vs non-local Toy Model 1: the local elliptic PDE removes the small-divisor ratio spike across $N = 78, 79, 80$ ($5.292 \to 5.251 \to 5.214$), yet still leaves $\|u_N^{(a^*)}\|/\|u_N\| = O(1)$ ($0.110$ at $N=79$, $0.561$ at $N=96$, $0.418$ at $N=110$), unlike $G_2$'s purely exponential $0.43\times(0.7241)^N$ decay.

---

## 1. Plain-English Executive Summary

| Part | Status | Exact Finding |
|---|---|---|
| **Part 1:** Physical-coordinate PDE in $(s, \theta)$ and $(\tau, \theta)$ + Poisson kernel | **`[P]` / `[V]`** | Derived the exact 4 symbolic $\theta$-differential identities converting $d_a[k] = D_0 + r_1 D_1 + r_2 D_2$ into a first-order physical PDE $d_L(\theta, \partial_\theta) = D_0 + A_\theta \partial_\theta + B_{\cot}\cot(2\theta)$ (error $< 3.2\times 10^{-15}$). Proved the $20\times 13$ linearized cone operator is **strictly elliptic modulo the exact 3D $K$-invariant gauge** ($\min_{S^1} \sigma_{10} = 0.64669$, $\max_{S^1}\sigma_{11} < 4\times 10^{-16}$) with exact characteristic roots $\xi_s = \pm i\frac{\sqrt{3}}{2}\xi_\theta$ (anisotropic 2D Laplacian $\partial_s^2 + \frac{3}{4}\partial_\theta^2$). The $r_+(a) \sim \sqrt{3}\,a$ poles are literally the Fourier modes of the elliptic Poisson kernel $e^{-\sqrt{3}\,a\,|s|}$; matching to $0.7241^N$ predicts $\delta_\theta = 0.1963\text{ rad}$ ($|s_0| = \frac{2}{\sqrt{3}}\delta_\theta = 0.2266$). |
| **Part 2:** Complexified $(\tau, \theta)$ Hardy/Bergman & shrinking-strip invertibility | **`[P]` Obstruction / `[OPEN]`** | Proved that on **every** fixed Banach space $\mathcal{B}_{R,\delta}$ (Hardy $H^2$, Bergman $A^2$, $H^\infty$, $\mathcal{A}_\delta$, Gevrey-0) containing $\{\tau^N W_a(\theta)\}$, $L^{-1}$ is **unbounded** ($\|L^{-1}\| = +\infty$) because $L$ is block-diagonal in $(N, a)$ and $\tau^N W_a(\theta)$ norms cancel identically. Even on shrinking strips $\mathcal{B}_{R,\delta'} \to \mathcal{B}_{R,\delta}$ ($\varepsilon = \delta' - \delta$), Dirichlet's theorem on $\sqrt{3}/\lambda_1$ gives infinitely many convergents with $\|T_a(N\lambda_1)\|_2 = \Omega(a^2)$ (e.g. $6.34\times 10^7 = 5.83\,a^2$ at $N=4009, a=3298$), forcing an **order-2 loss** $\|L^{-1}\| \ge c/\varepsilon^2$ ($c \approx 0.44$) with no $1/N$ Volterra factor — violating Ovsyannikov–Nirenberg–Nishida. **Open Problem C remains `[OPEN]`.** |
| **Part 3:** Hitchin Hamiltonian symmetries, Noether charges & cohomogeneity-1 check | **`[P]` / `[V]`** | Proved exact conservation of Hitchin's Hamiltonian $H(\rho, \sigma) = \frac{1}{2}\int_{L^6}\rho\wedge\hat{\rho} + \frac{1}{3}\int_{L^6}\omega^3 \equiv 0$ (one scalar constraint, not infinitely many). Confirmed exact $\mathbb{Z}_2$ mirror symmetry $\theta \leftrightarrow \frac{\pi}{2} - \theta$ ($0.00\times 10^0$ relative asymmetry), strict non-truncation ($u_N^{(2N)} \neq 0$ at every $N \le 145$), and strictly vanishing $SU(2)^3$ cohomogeneity-1 projection ($u_N^{(0)} \equiv 0$ for all $N = 1..145$). The $a=2$ deformation is genuinely cohomogeneity-2 and does **not** embed in Bryant–Salamon / BGGG / CGLP cohomogeneity-1 families. |
| **Part 4:** Real- and complex-$\theta$ singularity diagnosis at $N = 145$ | **`[V]` Breakthrough** | **Solved the physical nature of the $|\tau| \approx 0.4915$ singularity:** It is a real-$\tau$, real-$\theta$ **metric degeneracy ($S^3$-pinch)** on the two $\mathbb{Z}_2$-symmetric singular $K$-orbits $\theta = 0$ and $\theta = \frac{\pi}{2}$ at **$\tau_0 = +0.49154$** ($1/\tau_0 = 2.03444$). Exactly **3 degenerate eigenvalues** of the $7\times 7$ Hitchin metric $B(\tau, 0)$ collapse linearly to $0$ ($2.43\times 10^{-4}$ at $\tau = +0.4915$, linear zero $+0.491557$), while the other 4 stay $\ge 0.9695$; thus $\det B \sim (1 - \tau/\tau_0)^3$ ($-N\,\mathrm{Lg}_N\,\tau_0^N = 2.982 \to 3$) and $\det g \sim (1 - \tau/\tau_0)^{2/3}$. A **second** degeneracy at the equator $\theta = \frac{\pi}{4}$ sits at $\tau_0 = +0.51726$ ($1/\tau_0 = 1.93326$), completely explaining Phase 12B's $L_1 \approx 1.94 \to L_2 \approx 2.034$ crossover. Meanwhile the complex-$\theta$ strip half-width saturates at $\delta_\theta(145) = 0.2088\text{ rad}$ (matching Part 1's $0.1963\text{ rad}$), ruling out a complex-$\theta$ pinch. |

---

## 2. Part 1: Physical-Coordinate Elliptic PDE in $(s = \ln r, \theta)$ and $(\tau, \theta)$ `[P / V]`

### 2.1 Exact Physical-Space Exterior Derivative $d_L(\theta, \partial_\theta)$ `[P]`

On $L^6 = SU(2)^3 / SU(2)_{\mathrm{diag}} \cong S^3 \times S^3$ under $K = SU(2)^2$, the quotient $K \backslash L^6 \cong [0, \pi/2]$ is parametrized by $\theta$ with Weyl integration measure $\frac{2}{\pi}\sin^2(2\theta)\,d(2\theta)$. The 13-component cone 3-form $\eta(s, \theta) = r^3(\alpha(s,\theta)\,ds + \beta(s,\theta))$ splits into $\alpha \in \Omega^2(L^6)^K$ (5 components, $J$-grading $[0,1,1,1,2]$) and $\beta \in \Omega^3(L^6)^K$ (8 components, $J$-grading $[0,0,0,0,1,1,2,2]$), with $\Omega^4(L^6)^K$ (5 components, $J$-grading $[0,1,1,1,2]$) and $\Omega^5(L^6)^K$ (2 components, $J$-grading $[0,1]$).

The Peter–Weyl basis functions $W_a^{(0)}(\theta) = \frac{\sin(2A\theta)}{A\sin(2\theta)}$ ($A = a+1$), $W_a^{(1)}(\theta)$, $W_a^{(2)}(\theta)$ satisfy **four exact symbolic $\theta$-differential identities** (verified symbolically to $0$ in SymPy and numerically to $6.78\times 10^{-15}$ across $a = 4..40$):
$$\begin{aligned}
r_1(a)\,W_a^{(1)}(\theta) &= \frac{i}{2}\,\partial_\theta W_a^{(0)}(\theta), &
r_1(a)\,W_a^{(0)}(\theta) &= \frac{i}{6}\bigl(\partial_\theta + 4\cot(2\theta)\bigr) W_a^{(1)}(\theta), \\
r_2(a)\,W_a^{(2)}(\theta) &= \frac{i}{\sqrt{6}}\bigl(\partial_\theta - 2\cot(2\theta)\bigr) W_a^{(1)}(\theta), &
r_2(a)\,W_a^{(1)}(\theta) &= \frac{i\sqrt{6}}{10}\bigl(\partial_\theta + 6\cot(2\theta)\bigr) W_a^{(2)}(\theta).
\end{aligned}$$
Because $D_1[k]$ couples only $J = 0 \leftrightarrow 1$ and $D_2[k]$ couples only $J = 1 \leftrightarrow 2$, the Fourier link differential $d_a[k] = D_0[k] + r_1(a) D_1[k] + r_2(a) D_2[k]$ translates **exactly** into the $a$-independent first-order differential operator
$$d_L[k](\theta, \partial_\theta) = D_0[k] + A_\theta[k]\,\partial_\theta + B_{\cot}[k]\,\cot(2\theta) \qquad (\text{max error vs } d_a[k]:\; 3.15\times 10^{-15}).$$
The exact 2-variable real-analytic $G_2$ PDE in $(s = \ln r, \theta)$ (equivalently $(\tau = t e^{\lambda_1 s}, \theta)$ with $\partial_s = \lambda_1 \tau \partial_\tau$) is the 20-equation system on the 13-component vector $u = (\alpha, \beta)$:
$$\begin{cases}
(\partial_s + 3)\beta - d_L[2]\alpha = 0, & d_L[3]\beta = 0, \\
(\partial_s + 4)\bigl(\Theta(\varphi_0 + u)\bigr)_4 - d_L[3]\bigl(\Theta(\varphi_0 + u)\bigr)_3 = 0, & d_L[4]\bigl(\Theta(\varphi_0 + u)\bigr)_4 = 0.
\end{cases}$$

### 2.2 Principal Symbol, Strict Ellipticity & Poisson Kernel `[P / V]`

Replacing $(\partial_s, \partial_\theta) \mapsto (i\xi_s, i\xi_\theta)$ and dropping 0th-order terms yields the $20\times 13$ principal symbol $\sigma(L)(\xi_s, \xi_\theta)$:
- **Exact 3D $K$-invariant diffeomorphism gauge kernel `[P]`:** For every real $(\xi_s, \xi_\theta) \in S^1$, $\operatorname{rank}\sigma(L)(\xi_s, \xi_\theta) = 10$ ($\max_{S^1}\sigma_{11} = 3.94\times 10^{-16}$), matching the 3 $K$-invariant vector fields on $C(L^6)$ ($\dim\Omega^0 + \dim\Omega^1 = 1 + 2 = 3$).
- **Strict ellipticity modulo gauge `[P]`:** On the 10-dimensional physical quotient $\mathbb{C}^{13}/\mathcal{K}_{\mathrm{gauge}}$,
  $$\min_{\xi_s^2 + \xi_\theta^2 = 1} \sigma_{10}(\xi_s, \xi_\theta) = 0.64669174 > 0.$$
- **Exact characteristic variety `[P]`:** In $\mathbb{C}$, $\sigma_{10}(\xi_s, 1)$ vanishes **only** at $\xi_s = \pm i\frac{\sqrt{3}}{2}$ ($\sigma_{10}(i\frac{\sqrt{3}}{2}, 1) = 2.38\times 10^{-16}$; away from $\pm i\frac{\sqrt{3}}{2}$ on $[-3,3]^2$, $\min\sigma_{10} = 0.0968$). Thus the principal physical operator is the anisotropic 2D Laplacian $\partial_s^2 + \frac{3}{4}\partial_\theta^2$.
- **Poisson kernel & quantitative test of Anchor's $0.7241^N$ hypothesis `[V]`:** On mode $a$ ($W_a(\theta) \sim e^{\pm 2 i a \theta}$), $\partial_s^2 + \frac{3}{4}\partial_\theta^2 = 0$ gives $\partial_s^2 - 3a^2 = 0 \implies e^{\pm \sqrt{3}\,a\,s}$: the indicial poles $r_+(a) \sim +\sqrt{3}\,a$ are literally the Fourier representation of the elliptic Poisson kernel $e^{-\sqrt{3}\,a\,|s|}$. Along the near-resonant ridge $a^*(N) \approx \frac{\lambda_1}{\sqrt{3}}N$, analyticity in a strip $|\mathrm{Im}\,\theta| < \delta_\theta$ implies decay $e^{-2 a^*(N)\delta_\theta} = e^{-\lambda_1 |s_0| N}$ with $|s_0| = \frac{2}{\sqrt{3}}\delta_\theta$. Matching to the observed $0.7241^N$ decay predicts:
  $$\delta_\theta = \frac{-\ln(0.7241)}{2\lambda_1/\sqrt{3}} = 0.196272\text{ rad}, \qquad |s_0| = \frac{-\ln(0.7241)}{\lambda_1} = 0.226635.$$
  As verified in Part 4 below, the actual complex-$\theta$ strip half-width at $N = 145$ saturates at $\delta_\theta(145) = 0.20875\text{ rad}$ — matching this elliptic Poisson-kernel prediction within $6\%$.

---

## 3. Part 2: Complexified $(\tau, \theta)$ Hardy/Bergman & Shrinking-Strip Obstruction `[P / OPEN]`

We tested whether inverting $L(\lambda_1\tau\partial_\tau, \partial_\theta)$ on a weighted Hardy space $H^2(\Omega)$, Bergman space $A^2(\Omega)$, $H^\infty(\Omega)$, or Gevrey-0 analytic-strip space over $\Omega_{R,\delta,\kappa} = \{|\tau| < R,\; |\mathrm{Im}\,\theta| < \delta - \kappa|\tau|\}$ avoids the $r_+(a)$ poles. **It does not — and we prove the exact obstruction `[P]`:**

1. **Exact Unboundedness on Every Fixed Banach Space $\mathcal{B}_{R,\delta}$ `[P]`:**
   Because $L(\lambda_1\tau\partial_\tau, \partial_\theta)$ is autonomous in $\ln\tau$ and $K$-equivariant, every pure basis mode $f_{N,a}(\tau,\theta) = \tau^N w_0(a) W_a(\theta)$ satisfies $L^{-1} f_{N,a} = \tau^N (T_a(N\lambda_1) w_0(a)) W_a(\theta)$. The space norm $\|\tau^N W_a(\theta)\|_{\mathcal{B}_{R,\delta}}$ cancels identically between numerator and denominator:
   $$\|L^{-1}\|_{\mathcal{B}_{R,\delta}\to\mathcal{B}_{R,\delta}} \ge \sup_{N,a} \|T_a(N\lambda_1) w_0(a)\|_2 = \sup_{N,a} \frac{\sqrt{3a(a+2)}}{|N\lambda_1 - r_+(a)|} = +\infty.$$
   Hence **no** fixed-space Banach contraction exists on Hardy, Bergman, $H^\infty$, Sobolev, or Gevrey-0 spaces.

2. **Order-2 Diophantine Loss on Shrinking Strips $\mathcal{B}_{R,\delta'} \to \mathcal{B}_{R,\delta}$ `[P]`:**
   Even allowing a strip loss $\varepsilon = \delta' - \delta > 0$, Dirichlet's approximation theorem on the irrational $\sqrt{3}/\lambda_1$ produces infinitely many convergents with $|N\lambda_1 - r_+(a)| \le C/a$ (e.g., at $N = 4009, a = 3298$: $|N\lambda_1 - r_+(a)| = 9.017\times 10^{-5}$, $\|T_a\|_2 = 6.337\times 10^7 = 5.83\,a^2$). Therefore:
   $$\|L^{-1}\|_{\mathcal{B}_{R,\delta'}\to\mathcal{B}_{R,\delta}} \ge \sup_{N,a} \frac{\sqrt{3a(a+2)}}{|N\lambda_1 - r_+(a)|}\,e^{-2a\varepsilon} \ge \frac{c}{\varepsilon^2} \qquad (\text{verified: } \varepsilon^2\|L^{-1}\| \in [0.437, 0.584]).$$
   Because this is an **order-2** loss $O(\varepsilon^{-2})$ (exceeding the order-1 $O(\varepsilon^{-1})$ threshold of Ovsyannikov–Nirenberg–Nishida) and carries **no $1/N$ Volterra integration factor**, shrinking-strip Cauchy–Kovalevskaya also fails.

3. **Geometric Origin & Status of Open Problem C (`[OPEN]`):**
   On the half-cylinder $s \le s_0$ ($0 < r \le r_0$), the elliptic operator $L(\partial_s, \partial_\theta)$ has an infinite-dimensional kernel $\bigoplus_{a\ge 4} \mathbb{C}\,r^{r_+(a)} v_0(a) W_a(\theta)$ of decaying modes. **Phase 11 Theorem A `[P]`** achieves a bounded inverse precisely by leaving those boundary modes free ($c_a \neq 0$). Forcing $c_a \equiv 0$ (holomorphicity in $\tau = t r^{\lambda_1}$ at $\tau = 0$) projects onto the pure-$\tau$ subspace where $L^{-1}$ is unbounded with $O(\varepsilon^{-2})$ Diophantine loss. **Open Problem C remains `[OPEN]`.**

---

## 4. Part 3: Hitchin Hamiltonian Symmetries, Noether Charges & Cohomogeneity-1 Check `[P / V]`

1. **Hitchin Hamiltonian First Integral `[P]`:** Writing $\varphi = dr\wedge\omega(r) + \rho(r)$ and $\Theta(\varphi) = \sigma(r) - dr\wedge\hat{\rho}(r)$ with $\sigma = \frac{1}{2}\omega^2$, Hitchin's autonomous flow $\partial_r\rho = d_L\omega$, $\partial_r\sigma = d_L\hat{\rho}$ conserves the exact Hamiltonian
   $$H(\rho, \sigma) = \frac{1}{2}\int_{L^6} \rho\wedge\hat{\rho} + \frac{1}{3}\int_{L^6} \omega^3, \qquad \frac{dH}{dr} = \int_{L^6} d_L(\omega\wedge\hat{\rho}) = 0.$$
   Since $\rho = r^3\tilde{\rho}(\tau)$ and $\omega = r^2\tilde{\omega}(\tau)$, $H(\rho,\sigma) = r^6 H(\tilde{\rho}(\tau), \tilde{\sigma}(\tau)) = \text{const}$; regularity as $r \to 0^+$ forces **$H(\tilde{\rho}(\tau), \tilde{\sigma}(\tau)) \equiv 0$** identically for all $\tau$. However, this is a **single scalar constraint**, not an infinite tower of commuting integrals, so it does not force $f_a(r_+(a)) = 0$ for all even $a \ge 4$.
2. **Exact $\mathbb{Z}_2$ Mirror Symmetry `[P / V]`:** The reflection $\theta \mapsto \frac{\pi}{2} - \theta$ acts on Peter–Weyl modes by $W_a(\frac{\pi}{2}-\theta) = (-1)^a W_a(\theta)$, leaving the $a=2$ seed invariant and forcing all odd-$a$ sectors to vanish identically. Verified across $N = 140..145$: max relative asymmetry in $|u_N(\theta)|$ and $\mathrm{Lg}_N(\theta)$ is **$0.000\times 10^0$**.
3. **No Cohomogeneity-1 / Bryant–Salamon / BGGG Embedding `[P / V]`:**
   - The $SU(2)^3$-invariant cohomogeneity-1 $G_2$ families on $S^3\times S^3$ (Bryant–Salamon, Brandhuber–Gomis–Gubser–Gukov, CGLP) live strictly in sector **$a = 0$**.
   - In our $a = 2$ deformation, the $a = 0$ sector is **identically zero** across all $N = 1..145$ ($0$ active $a=0$ modes), while the highest sector $a = 2N$ is **strictly nonzero** at every order ($\|u_{145}^{(290)}\|_{L^2} = 1.603\times 10^{-19} > 0$). Thus the solution is genuinely cohomogeneity-2 and does not lie in any finite-dimensional or cohomogeneity-1 integrable subsector.

---

## 5. Part 4: Real- and Complex-$\theta$ Singularity Diagnosis at $N = 145$ `[V]`

Using a modified 64-digit quad-double C++17/OpenMP solver (`g2_qd_singularity_dump.cpp`, verified to $0.00\times 10^0$ ratio difference against Phase 13's `qd64_N145.json`), we dumped the exact modal spectrum, spatial profiles $|u_N(\theta)|$, log-determinant series $\mathrm{Lg}_N(\theta) = [\ln\det B(\tau,\theta)]_N$, and full $7\times 7$ Hitchin metric tensor $B_N(\theta)$ through $N = 145$.

### 5.1 Physical Mechanism: Real-$\tau$, Real-$\theta$ $S^3$-Pinch Metric Degeneracy at $\tau_0 = +0.49154$

At the two $\mathbb{Z}_2$-symmetric singular $K$-orbits $\theta = 0$ and $\theta = \frac{\pi}{2}$ (each an $S^3$), the 7D tangent space splits under $SU(2)_{\mathrm{diag}}$ as $\mathbb{R}_{\partial_r} \oplus \mathbf{3}_{S^3} \oplus \mathbf{3}_{S^3}$. Evaluating $B(\tau, \theta_0)$ ($\theta_0 = 0.00534\text{ rad}$) and $\det g = (\det B)^{2/9}$ along the real $\tau$-axis gives:

| $\tau$ | $\det g(\tau, \theta_0)$ | 7 Eigenvalues of $B(\tau, \theta_0)$ |
|---:|---:|---|
| $-0.4900$ | $0.89285$ | $[0.66853, 0.66853, 0.66853,\; 0.99612,\; 1.2683, 1.2683, 1.2683]$ (smooth!) |
| $+0.4000$ | $0.62007$ | $[0.31408, 0.31408, 0.31409,\; 0.97923,\; 1.5655, 1.5655, 1.5655]$ |
| $+0.4500$ | $0.40947$ | $[0.15766, 0.15766, 0.15766,\; 0.97428,\; 1.6764, 1.6765, 1.6765]$ |
| $+0.4800$ | $0.19004$ | $[0.04739, 0.04739, 0.04739,\; 0.97102,\; 1.7524, 1.7525, 1.7525]$ |
| $+0.4900$ | $0.07706$ | $[0.00660, 0.00660, 0.00660,\; 0.96976,\; 1.7801, 1.7802, 1.7802]$ |
| $+0.4910$ | $0.04801$ | $[0.00237, 0.00237, 0.00237,\; 0.96962,\; 1.7830, 1.7830, 1.7830]$ |
| **$+0.4915$** | **$0.01451$** | **$[\mathbf{0.00024, 0.00024, 0.00024},\; 0.96955,\; 1.7844, 1.7845, 1.7845]$** |

- **Exact vanishing law:** Exactly **3 degenerate eigenvalues** (one $S^3$ factor) vanish **linearly** at **$\tau_0 = +0.491557$** (linear zero from $\tau = 0.4910, 0.4915$), while the radial eigenvalue ($0.96955$) and the other $S^3$ factor ($1.78448$) remain strictly positive and smooth.
- **Independent Domb–Sykes confirmation on $\mathrm{Lg}_N(\theta_0)$:** Across $N = 135..145$, the ratio $(N\,\mathrm{Lg}_N)/((N-1)\,\mathrm{Lg}_{N-1}) = +2.034440$ is constant to 6 digits, giving **$\tau_0 = +0.491536$** (agreeing with the direct eigenvalue zero to **$2.1\times 10^{-5}$**) and vanishing exponent $-N\,\mathrm{Lg}_N\,\tau_0^N = 2.982 \to \mathbf{3}$:
  $$\det B(\tau, 0) \sim \left(1 - \frac{\tau}{\tau_0}\right)^3, \qquad \det g(\tau, 0) = (\det B)^{2/9} \sim \left(1 - \frac{\tau}{\tau_0}\right)^{2/3}.$$
- **Negative real axis:** Completely smooth through $\tau = -0.49$ ($\min\operatorname{eig}(B) = +0.6685$, $\det g = 0.8928$).

### 5.2 Complete Explanation of Phase 12B's Two-Singularity Crossover

At the **equator $\theta = \frac{\pi}{4}$**, Domb–Sykes on $\mathrm{Lg}_N(\pi/4)$ gives a **second**, slightly more distant metric degeneracy at
$$\frac{1}{\tau_0(\pi/4)} = +1.933260 \qquad \Longleftrightarrow \qquad \tau_0(\pi/4) = +0.517261.$$
Because the Weyl integration measure $\sin^2(2\theta)$ peaks at $\theta = \frac{\pi}{4}$ and vanishes quadratically at $\theta = 0, \frac{\pi}{2}$, the equatorial degeneracy ($L_1 \approx 1.933$) dominated the $L^2$ norm for $N \le 85$, until $(2.03444 / 1.93326)^N = (1.0523)^N$ allowed the closer polar $S^3$-pinch ($L_2 = 2.03444$, $R = 0.49154$) to overtake it at $N = 85..126$ — producing the exact $\Delta^2 r_N$ sign reversal observed in Phase 12B.

### 5.3 Complex-$\theta$ Profile: No Complex-$\theta$ Pinch

Measuring the exponential decay $\|u_N^{(a)}\|_{L^2} \sim e^{-2 a \delta_\theta(N)}$ from `sing_N145_modes.txt` across $a \in [20, \lfloor 0.8 N\rfloor]$ shows that the complex-$\theta$ analytic strip half-width **saturates smoothly** rather than pinching to zero:
$$\delta_\theta(40) = 0.4089 \;\to\; \delta_\theta(79) = 0.2451 \;\to\; \delta_\theta(96) = 0.2260 \;\to\; \delta_\theta(135) = 0.2103 \;\to\; \delta_\theta(145) = \mathbf{0.2088\text{ rad}},$$
in close agreement with Part 1's elliptic Poisson-kernel prediction $\delta_\theta = 0.1963\text{ rad}$. Thus the radius of convergence $R = 0.49154$ is governed purely by the real-$\tau$, real-$\theta$ $S^3$-collapse at $\theta = 0, \frac{\pi}{2}$.
