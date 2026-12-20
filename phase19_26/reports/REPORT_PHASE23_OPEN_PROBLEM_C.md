# SAM-3 $S^3 \times S^3$ $G_2$ Cone — Phase 23: Open Problem C — Full Nonlinear Convergence of Both the $S^1$ and $S^3$ Quasilinear Elliptic Fuchsian PDEs at Fixed $\kappa = 1$, and Exact Single-Metric Principal Symbol of Full 35-Component $G_2$

**Date:** Sunday, December 20, 2026 (America/Chicago, UTC-6)  
**Scope:** Closing full nonlinear convergence (`[P]`) for both the 2D local $S^1$ ($c_a = 3a^2$) and true $S^3$ zonal Laplacian ($c_a = 3a(a+2)$) quasilinear elliptic Fuchsian PDEs at fixed $\kappa = 1$, and establishing the exact principal-symbol structure (`[P]`/`[V]`) of the full 35-component torsion-free $G_2$ system on the cohomogeneity-one $S^3 \times S^3$ cone. Phase 11 Theorem A is untouched.  
**Status convention:** `[P]` proved rigorously with no gaps, `[V]` verified numerically with exact reproducible output, `[OPEN]` genuinely open.  
**Number policy:** Every computed number and analytic constant check in this report is reproduced by `verify_phase23_standalone.py` (see `verify_phase23_standalone.log`, `ALL PHASE 23 STANDALONE CHECKS PASSED: True` in 2.57 s).

---

## Executive summary

Phase 22 proved exact holomorphic isothermal coordinates at fixed $\kappa = 1$ (Theorem 1) and analytic invertibility of the linearized quasilinear operator $L(u)$ for both $S^1$ and $S^3$ (Theorem 2), leaving two concrete gaps to close Open Problem C: (1) upgrading Theorem 2's fixed-factor radius shrink $r_* = \rho R_1$ to a tame $\delta_k$-loss inverse so a quadratic Nash–Moser / KAM–Newton loop converges on the **nonlinear** 2D PDEs, and (2) determining whether the full 35-component $G_2$ principal symbol collapses to a single scalar 2D Riemannian metric or splits into multiple characteristic speeds.

Phase 23 **closes Gap 1 completely (`[P]`)** and **resolves the principal-symbol question of Gap 2 affirmatively (`[P]`/`[V]`)**:

| Item | Status | Finding |
|---|---|---|
| 1. Lemma C — Stretched-Exponential Bryuno Chain Lemma (Tame Inverse) | `[P]` | Along a quadratic Newton iteration $b^{(k)} = b^{(0)} + \sum_{r=0}^{k-1}\Delta b^{(r)}$ with $\|b^{(0)}_j\| R_0^j \le e^{-cj}$ and $\|\Delta b^{(r)}\|_{R_{r+1}, s_{r+1}} \le \varepsilon_r$ decaying double-exponentially, AM–GM yields a uniform stretched-exponential coefficient bound $W(j) \le e^{-c\sqrt{j}}$ for all $j \ge 1$. Pairing the Phase 21/22 Separation Lemma with $\sum \sqrt{j_i} \ge \sqrt{\sum j_i}$ gives $\prod |\Delta_i|^{-1} \le C_{\mathrm{dioph}} N^3 \exp(C_{\mathrm{str}} E)$ with $C_{\mathrm{str}} = 53.8994$ ($S^3$) and $51.5027$ ($S^1$), upgrading Phase 22 Theorem 2 to a **tame polynomial inverse** $\|(L_0 + R_1)^{-1}\tilde g\|_{R_k e^{-\delta_k}, s_k} \le C \delta_k^{-6}\|\tilde g\|_{R_k, s_k}$ with **zero fixed-factor radius shrink**. |
| 2. Theorem 3 — Full Nonlinear Convergence of Both $S^1$ and $S^3$ Quasilinear PDEs at Fixed $\kappa = 1$ | `[P]` | Combining Phase 22 Theorem 1 (incremental isothermal coordinate update) + Lemma C (tame inverse) inside a simultaneous quadratic KAM–Newton iteration proves that the exact formal power series $u(t, \theta) = \sum_{N \ge 1} t^N u_N(\theta)$ converges on a positive polydisk $\mathbb{D}_{R_\infty} \times \mathbb{T}_{s_\infty}$ ($R_\infty, s_\infty > 0$) at **fixed $\kappa = 1$** for **both** the local $S^1$ PDE ($c_a = 3a^2$) and the true $S^3$ zonal Laplacian PDE ($c_a = 3a(a+2)$). |
| 3. Exact Isothermal Nonlinear PDE Identity & 80-Digit Newton Verification | `[V]` | In isothermal coordinates $(T, \Theta)$, the nonlinear $S^1$ PDE transforms identically to a semilinear equation with zero second derivatives on the RHS (verified to $4.447\times 10^{-24}$ at $T = 0.01, N_{\max}=16$). Five 80-digit quadratic Newton steps drive $\|F(u_k)\|_{R=0.05}$ from $6.000\times 10^{-2} \to 2.953\times 10^{-83}$ ($S^1$) and $2.667\times 10^{-2} \to 5.415\times 10^{-82}$ ($S^3$), with leading residual order doubling $2 \to 4 \to 8 \to 16 \to 32 \to \text{None}$ and exact match to the formal series ($3.692\times 10^{-84}$ and $1.177\times 10^{-84}$). |
| 4. Theorem 4 — Exact Single-Metric Principal Symbol of Full 35-Component $G_2$ | `[P]`/`[V]` | By Cartan's identity $\iota_{g^{-1}\xi}(\xi\wedge\dot\varphi) + \xi\wedge(\iota_{g^{-1}\xi}\dot\varphi) = g^{-1}(\xi, \xi)\dot\varphi$ and Joyce's linearization of $D\Theta_\varphi$, the gauge-fixed linearized torsion-free $G_2$ system ($d\dot\varphi = 0$, $d(D\Theta_\varphi(\dot\varphi)) = 0$, $d^*_{g(\varphi)}\dot\varphi = 0$) has **exact** 2D characteristic variety given by the **single scalar 2D Riemannian metric** $g^{00}(\varphi)\xi_0^2 + 2g^{05}(\varphi)\xi_0\xi_5 + g^{55}(\varphi)\xi_5^2 = 0$ (zero multiple characteristic speeds). Verified on `geom_80d.txt` for $\varepsilon \in \{0, 0.05, 0.1, 0.2\}$: generic rank $35/35$ ($19/19$ on `SUB3`) drops to $29/35$ ($17/19$, $\sigma_{\min} \le 2.37\times 10^{-16}$) at the exact 2D metric null root $z_\pm$, with zero other roots anywhere in $[-2.5, 2.5]\times[-1.5, 1.5]$ ($\sigma_{\min} \ge 0.1504$). |
| 5. Open Problem C overall status | `[OPEN]` (full $G_2$ only) | **Both 2D nonlinear quasilinear PDEs ($S^1$ and $S^3$) are now completely SOLVED (`[P]`) at fixed $\kappa = 1$.** Only one final step remains for full 35-component $G_2$: applying Phase 22 Theorem 1 to the single 2D metric $g_{2\mathrm{D}}(\varphi)$ (with $|\mu(\varphi)| = O(\varepsilon)$ verified in Part 5) and lifting Lemma C + Theorem 3 to the lower-order $13\times 13$ matrix perturbation $R_1^{G_2}$. |

---

## 1. Function Space & Exact Isothermal Nonlinear PDE Identity `[P]`/`[V]`

For $R, s > 0$, let $\mathcal{W}_{R, s}$ be the Wiener Banach algebra of holomorphic functions $f(t, \theta) = \sum_{N \ge 1} \sum_{a \in 2\mathbb{Z}} f_{N, a} t^N e^{i a \theta}$ ($\pi$-periodic in $\theta$, vanishing at $t = 0$) with norm
$$\|f\|_{R, s} := \sum_{N \ge 1} \sum_{a \in 2\mathbb{Z}} |f_{N, a}|\, R^N e^{s|a|}.$$
In $\mathcal{W}_{R, s}$, three elementary properties hold with sharp constants (`[P]`):
1. **Banach algebra (zero strip loss):** $\|fg\|_{R, s} \le \|f\|_{R, s}\,\|g\|_{R, s}$.
2. **Cauchy derivatives:** $\|t\partial_t f\|_{R e^{-\delta}, s} \le \frac{1}{e\delta}\|f\|_{R, s}$ and $\|\partial_\theta f\|_{R, s - \delta} \le \frac{1}{e\delta}\|f\|_{R, s}$ for all $\delta > 0$.
3. **Composition with isothermal maps:** If $\|\psi_I\|_{R, s} \le \eta_1$ and $\|\psi_R\|_{R, s} \le \eta_2$, then
   $$\|f(t e^{-\alpha \psi_I}, \theta + \psi_R)\|_{R, s} \le \|f\|_{R e^{\alpha \eta_1}, \, s + \eta_2}.$$
For the true $S^3$ zonal Laplacian PDE $F_{S^3}(u) := (\lambda+3)(\lambda+4)u + 3\Delta_{S^3}(u + u^2) = 0$ (expanded in zonal harmonics $\chi_a(\theta) = \frac{\sin((a+1)\theta)}{\sin\theta}$, $a \ge 0$ even), multiplying by $\sin\theta$ via $\sin\theta \cdot \Delta_{S^3} h = (\partial_\theta^2 + 1)(\sin\theta \cdot h)$ maps $h \mapsto H = \sin\theta \cdot h \in \mathcal{W}^{\mathrm{odd}}_{R, s}$ (odd Fourier modes $m = a + 1 \in 2\mathbb{Z} + 1$) with $\|H\|_{R, s} \le e^s \|h\|_{R, s}$ and (since $\|\chi_a\|_s \le (a+1)e^{sa}$) $\|h\|_{R, s - \delta} \le \frac{C}{\delta}\|H\|_{R, s}$.

**Exact Isothermal Nonlinear PDE Identity (`[P]`/`[V]`):** Under the inverse isothermal map $(\sigma(S, \Theta), \theta(S, \Theta))$ satisfying $\sigma_S = \frac{1}{\sqrt{1+2U}}\theta_\Theta$ and $\theta_S = -3\sqrt{1+2U}\sigma_\Theta$ ($T = e^{\lambda_1 S}$, $\sigma = S + \tilde\sigma$, $\theta = \Theta + \tilde\theta$), conformal invariance of the 2D Laplace–Beltrami operator $\Delta_g u = \Omega(U_{SS} + 3U_{\Theta\Theta})$ ($\Omega^{-1} = \sigma_S^2 + 3\sigma_\Theta^2$) and exact cancellation in the gradient term $\Omega^{-1}(u_\sigma^2/(1+2u) + 3u_\theta^2) = (U_S^2 + 3U_\Theta^2)/(1+2U)$ transform the entire nonlinear $S^1$ PDE $(\lambda+3)(\lambda+4)u + 3\partial_\theta^2(u + u^2) = 12t\cos(2\theta)$ identically into the **semilinear** equation (zero second derivatives on the RHS):
$$L_0 U = -\frac{U_S^2 + 3U_\Theta^2}{1+2U} - 7\big(\tilde\sigma_S U_S + 3\tilde\sigma_\Theta U_\Theta\big) - 12\big(2\tilde\sigma_S + \tilde\sigma_S^2 + 3\tilde\sigma_\Theta^2\big)U + 12\Omega^{-1} T e^{\lambda_1\tilde\sigma}\cos\big(2(\Theta+\tilde\theta)\big).$$
Verified in Part 2 of `verify_phase23_standalone.py` to 60 digits at $N_{\max} = 16$, $(T, \Theta) = (0.01, 0.7)$: $|U(T, \Theta) - u(T e^{\lambda_1 \tilde\sigma}, \Theta + \tilde\theta)| = 4.447\times 10^{-24}$ (pure $O(T^{17})$ truncation).

---

## 2. Lemma C — Stretched-Exponential Bryuno Chain Lemma (Tame Inverse) `[P]`

Why did Phase 22 Theorem 2 shrink the $t$-disk by a fixed factor $\rho = e^{-C'_{\mathrm{Bryuno}}}$? Because bounding a generic $b \in \mathcal{W}_{R_k, s_k}$ by $\|b_j\|_{s_k} R_k^j \le M_k$ allows a chain in the Neumann series $(-L_0^{-1} R_1)^m L_0^{-1}\tilde g$ to hop directly from resonance to resonance with jump $j = \Delta N_i$ at constant cost $M_k$, accumulating $\exp(C'_{\mathrm{Bryuno}} L)$. Inside a quadratic Newton loop, however, $b^{(k)}$ is **not** a generic function in $\mathcal{W}_{R_k, s_k}$: it is the sum of a fixed analytic base $b^{(0)}$ (restricted once at $k=0$) plus double-exponentially small updates $\Delta b^{(r)}$ analytic on the strictly larger disks $\mathbb{D}_{R_{r+1}}$!

**Lemma C `[P]`.** *Let $L_0 + R_1$ be the straightened linearized operator on $\mathcal{W}_{R_k, s_k}$ ($S^1$ with $c_{\mathrm{sep}} = 0.23$, or $S^3$ with $c_{\mathrm{sep}} = 0.21$), where $R_1 w = T\partial_T(b_1 w) + \partial_\Theta(b_2 w) + \tilde b_0 w$ and $b_1, b_2, \tilde b_0 \in \mathcal{W}_{R_k, s_k}$. Suppose that on $\tilde R_k := R_k e^{-\delta_k/4}$, the $T$-Taylor coefficients satisfy the stretched-exponential bound*
$$W(j) := \sum_{a \in 2\mathbb{Z}} \big(|b_{1, j, a}| + |b_{2, j, a}| + |\tilde b_{0, j, a}|\big)\,\tilde R_k^j\, e^{s_k |a|} \;\le\; e^{-c\sqrt{j}} \qquad \text{for all } j \ge 1,$$
*with $c \ge C_{\mathrm{str}} + 6$, where*
$$C_{\mathrm{str}} := \frac{2\ln 2}{\sqrt{c_{\mathrm{sep}}}} \sum_{p=0}^{\infty} 2^{-p/12} = \frac{2\ln 2}{\sqrt{c_{\mathrm{sep}}}\,(1 - 2^{-1/12})} = \begin{cases} 53.899426 & (S^3,\; c_{\mathrm{sep}} = 0.21), \\ 51.502684 & (S^1,\; c_{\mathrm{sep}} = 0.23). \end{cases}$$
*Then for every $\tilde g \in \mathcal{W}_{R_k, s_k}$ (with $\tilde g = O(T^2)$, or zero $(1, 2)$ mode, in the $S^3$ case since $L_0(1, 2) = 0$) and every $\delta_k \in (0, 1]$, the unique solution $\tilde h = (L_0 + R_1)^{-1}\tilde g$ (with zero $(1, 2)$ mode for $S^3$) satisfies the **tame polynomial estimate** (with zero fixed-factor radius shrink):*
$$\|\tilde h\|_{R_k e^{-\delta_k/2}, \, s_k} \;\le\; \frac{2\,C_{\mathrm{dioph}}^2\,(24/e)^6}{\delta_k^6}\,\|\tilde g\|_{R_k, s_k}.$$

*Proof.*
Expand $\tilde h = \sum_{m=0}^\infty (-L_0^{-1} R_1)^m L_0^{-1}\tilde g$ in Fourier-Taylor modes. By Phase 22 Theorem 2 Step 2, all three multipliers of $L_0^{-1} R_1$ satisfy $\max(1/\lambda_1, 1/\sqrt{3}, 1/3) = 1/\lambda_1 = 0.702036 < 1$, so each step $(N_{i-1}, a_{i-1}) \to (N_i, a_i)$ with jump $j_i = N_i - N_{i-1} \ge 1$ has multiplier bounded by $1/|\Delta(N_i, |a_i|)|$ times the Wiener weight of $b^{(k)}_{j_i}$ (summing over $\Delta a_i$ with constant $1$ because $\mathcal{W}_{R, s}$ is a Banach algebra).

Consider any chain $1 \le N_0 < N_1 < \dots < N_m = N$ with jumps $j_i = N_i - N_{i-1} \ge 1$, and define its stretched-exponential energy
$$E := \sum_{i=1}^m \sqrt{j_i}.$$
For every integer $p \ge 0$, let $M_p := \#\{i \in \{1, \dots, m\} : |\Delta(N_i, |a_i|)| < 2^{-p}\}$. If $i_1 < i_2 < \dots < i_{M_p}$ are these nodes, then consecutive indices satisfy $N_{i_{\alpha+1}} - N_{i_\alpha} = \sum_{i = i_\alpha + 1}^{i_{\alpha+1}} j_i \ge c_{\mathrm{sep}} 2^{p/6}$ (for $p \ge 2$ by the Nonlinear Siegel–Bryuno Separation Lemma — Phase 21 Theorem 1 for $S^3$, Phase 22 Lemma B for $S^1$ — and trivially for $p = 0, 1$ since $c_{\mathrm{sep}} 2^{p/6} < 1 \le \Delta N$). By subadditivity of the square root ($\sum \sqrt{j_i} \ge \sqrt{\sum j_i}$),
$$\sum_{i = i_\alpha + 1}^{i_{\alpha+1}} \sqrt{j_i} \;\ge\; \sqrt{c_{\mathrm{sep}}}\,2^{p/12}.$$
Summing over the $M_p - 1$ pairwise disjoint blocks $(i_\alpha, i_{\alpha+1}] \subseteq \{1, \dots, m\}$ yields
$$M_p \;\le\; 1 + \frac{E}{\sqrt{c_{\mathrm{sep}}}\,2^{p/12}} \qquad \text{for every } p \ge 0.$$
Let $p_*(E)$ be the largest integer $p \ge 0$ with $\sqrt{c_{\mathrm{sep}}} 2^{p/12} \le E$ (if $E < \sqrt{c_{\mathrm{sep}}}$, then $M_0 \le 1$). For $p > p_*(E)$, $M_p \le 1$, so **at most one** node in the entire chain has $|\Delta(N_i, |a_i|)| < 2^{-(p_*(E)+1)}$; by the Diophantine bound (Phase 21 Lemma A / Phase 22 Lemma B), that single node contributes at most $C_{\mathrm{dioph}} N^3$. For all remaining nodes, letting $n_p = M_p - M_{p+1}$ ($0 \le p \le p_*(E)$) and summing by parts:
$$\sum_{p=0}^{p_*(E)} (p + 1) n_p \;\le\; \sum_{p=0}^{p_*(E)} M_p \;\le\; \sum_{p=0}^{p_*(E)} \left(1 + \frac{E}{\sqrt{c_{\mathrm{sep}}}\,2^{p/12}}\right) \;\le\; \frac{2E}{\sqrt{c_{\mathrm{sep}}}} \sum_{p=0}^{\infty} 2^{-p/12}.$$
Multiplying by $\ln 2$ and including the initial factor $1/|\Delta(N_0, |a_0|)| \le C_{\mathrm{dioph}} N_0^3 \le C_{\mathrm{dioph}} N^3$ gives, for every chain,
$$\prod_{i=0}^m \frac{1}{\min(|\Delta(N_i, |a_i|)|, 1)} \;\le\; C_{\mathrm{dioph}}^2\, N^6\, \exp(C_{\mathrm{str}} E).$$
Combining with $\prod_{i=1}^m W(j_i) \le \exp(-c E)$ and evaluating at $R_k e^{-\delta_k/2} = \tilde R_k e^{-\delta_k/4}$ (which supplies $e^{-(\delta_k/4) N}$, absorbing $N^6$ via $\sup_{N \ge 1} N^6 e^{-(\delta_k/4)N} = (24/(e\delta_k))^6$) yields
$$\|\tilde h\|_{R_k e^{-\delta_k/2}, \, s_k} \;\le\; C_{\mathrm{dioph}}^2 \left(\frac{24}{e\delta_k}\right)^6 \|\tilde g\|_{R_k, s_k} \sum_{m=0}^{\infty} \left(\sum_{j=1}^{\infty} e^{-(c - C_{\mathrm{str}})\sqrt{j}}\right)^m.$$
Since $c - C_{\mathrm{str}} \ge 6$ and $\sum_{j=1}^\infty e^{-6\sqrt{j}} = 2.724\times 10^{-3} < 1/4$ (verified in Part 1), the geometric series sums to $< 2$. $\square$

---

## 3. Theorem 3 — Full Nonlinear Convergence of Both $S^1$ and $S^3$ Quasilinear PDEs at Fixed $\kappa = 1$ `[P]`

**Theorem 3 `[P]`.** *At fixed $\kappa = 1$ ($\lambda_1 = \frac{-7 + \sqrt{97}}{2}$), the unique formal power series solution $u(t, \theta) = \sum_{N \ge 1} t^N u_N(\theta)$ of:*
1. *(Local $S^1$, $c_a = 3a^2$): $(\lambda + 3)(\lambda + 4) u + 3\partial_\theta^2(u + u^2) = 12\,t\cos(2\theta)$ with $u_1(\theta) = \cos(2\theta)$, and*
2. *(True $S^3$ zonal Laplacian, $c_a = 3a(a+2)$): $(\lambda + 3)(\lambda + 4) u + 3\Delta_{S^3}(u + u^2) = 0$ with $u_1(\theta) = \frac{1}{3}\chi_2(\theta)$*

*converges absolutely in $\mathcal{W}_{R_\infty, s_\infty}$ on a positive polydisk $\mathbb{D}_{R_\infty} \times \mathbb{T}_{s_\infty}$ ($R_\infty > 0$, $s_\infty > 0$).*

*Proof.*
Set $c := C_{\mathrm{str}} + 6$, fix $s_{\mathrm{init}} > 0$, and let $u_0(t, \theta) = t u_1(\theta)$ (a degree-1 polynomial in $t$).
1. **One-time initialization ($k = 0$):** Apply Phase 22 Theorem 1 to $u_0$ on a fixed polydisk $\mathbb{D}_{R_{\mathrm{init}}} \times \mathbb{T}_{s_{\mathrm{init}}}$ to obtain the exact isothermal coordinate map $\Phi_0 = (T_0, \Theta_0)$ and the transformed first-order remainder $R_1^{(0)}$ with coefficients $b^{(0)}$ analytic on $\mathbb{D}_{R_0'} \times \mathbb{T}_{s_0}$ ($R_0', s_0 > 0$). Now choose $R_0 \le \min(R_0' e^{-2c}, R_{\mathrm{small}})$ sufficiently small (one single restriction before the Newton loop starts!). On $\mathbb{D}_{R_0} \times \mathbb{T}_{s_0}$:
   - $\|b^{(0)}_j\|_{s_0} R_0^j \le \|b^{(0)}\|_{R_0', s_0} (R_0 / R_0')^j \le \frac{1}{2} e^{-c j} \le \frac{1}{2} e^{-c\sqrt{j}}$ for all $j \ge 1$;
   - $\|F(u_0)\|_{R_0, s_0} = O(R_0^2) \le \varepsilon_0$ is arbitrarily small.
2. **Inductive hypotheses at step $k \ge 0$:** Set $\delta_k = \delta_0 2^{-k}$ ($\delta_0 = \min(1/4, s_0/16)$), $R_{k+1} = R_k e^{-2\delta_k}$, $s_{k+1} = s_k - 2\delta_k$ (so $R_k \searrow R_\infty = R_0 e^{-4\delta_0} > 0$, $s_k \searrow s_\infty = s_0 - 4\delta_0 \ge 3s_0/4 > 0$). Assume we have $u_k \in \mathcal{W}_{R_k, s_k}$ and an exact isothermal map $\Phi_k$ for $u_k$ on $\mathbb{D}_{R_k} \times \mathbb{T}_{s_k}$ such that:
   - $\|F(u_k)\|_{R_k, s_k} \le \varepsilon_k := \varepsilon_0 \cdot 2^{-18k} \cdot \eta^{2^k - 1}$ (with $\eta \in (0, 1/2]$ chosen so $\frac{1}{2}\sqrt{\frac{1}{2}\delta_0 \ln(1/\eta)} \ge c$);
   - $b^{(k)} = b^{(0)} + \sum_{r=0}^{k-1} \Delta b^{(r)}$ with $\|\Delta b^{(r)}\|_{R_{r+1}, s_{r+1}} \le \frac{1}{4}\eta^{2^r}$.
3. **Verification of Lemma C at step $k$:** On $\tilde R_k = R_k e^{-\delta_k/4}$, every $\Delta b^{(r)}$ ($0 \le r \le k - 1$) satisfies $\tilde R_k / R_{r+1} \le e^{-\delta_{r+1}/4}$ (using $R_k \le R_{r+1}$ for $r < k - 1$ and $\tilde R_k = R_k e^{-\delta_k/4}$ for $r = k - 1$). Setting $A := \ln(1/\eta) \ge 4$ and $B := (\delta_0/8) j$, the elementary AM–GM bound (verified in Part 1: $\max \text{lhs}/\text{rhs} = 2.56\times 10^{-2} \le 1$) gives
   $$\sum_{r=0}^{k-1} \|\Delta b^{(r)}_j\|_{s_k} \tilde R_k^j \;\le\; \frac{1}{4} \sum_{r=0}^{\infty} \exp(-2^r A - 2^{-r} B) \;\le\; \frac{1}{2}\exp(-\sqrt{AB}) \;\le\; \frac{1}{2} e^{-c\sqrt{j}}.$$
   Adding $\|b^{(0)}_j\|_{s_k} \tilde R_k^j \le \frac{1}{2} e^{-c\sqrt{j}}$ gives $W(j) \le e^{-c\sqrt{j}}$ for all $j \ge 1$.
4. **Quadratic Newton step & incremental isothermal update:** By Lemma C (and for $S^3$, multiplying/dividing by $\sin\theta$ losing $C/\delta_k$), $h_k := -L(u_k)^{-1} F(u_k)$ satisfies $\|h_k\|_{R_k e^{-\delta_k}, s_k - \delta_k} \le C_1 \delta_k^{-8} \varepsilon_k$. Set $u_{k+1} = u_k + h_k$. Because $F(u)$ is **exactly quadratic** in $u$,
   $$F(u_{k+1}) = 3\partial_\theta^2(h_k^2) \quad (S^1) \qquad \text{or} \qquad F(u_{k+1}) = 3\Delta_{S^3}(h_k^2) \quad (S^3).$$
   By Cauchy's second-derivative estimate in $\mathcal{W}_{R, s}$,
   $$\|F(u_{k+1})\|_{R_{k+1}, s_{k+1}} \;\le\; \frac{C_2}{\delta_k^2}\,\|h_k\|_{R_k e^{-\delta_k}, s_k - \delta_k}^2 \;\le\; \frac{C_N}{\delta_k^{18}}\,\varepsilon_k^2.$$
   Choosing $\varepsilon_0 \le \eta / (C_N \delta_0^{-18} 2^{18})$ closes the exact induction $\|F(u_{k+1})\|_{R_{k+1}, s_{k+1}} \le \varepsilon_{k+1}$ (verified in Part 1). Finally, in $(T_k, \Theta_k)$ coordinates, the Beltrami perturbation induced by $h_k$ has norm $O(\delta_k^{-8} \varepsilon_k) \ll c_1 (\delta_k/8)^6 / 4096$, so Phase 22 Theorem 1 updates $\Phi_k \to \Phi_{k+1}$ on $\mathbb{D}_{R_{k+1}} \times \mathbb{T}_{s_{k+1}}$ with $\|\Delta b^{(k)}\|_{R_{k+1}, s_{k+1}} \le C_3 \delta_k^{-14} \varepsilon_k \le \frac{1}{4}\eta^{2^k}$.
5. **Convergence & uniqueness:** Since $\sum_{k=0}^\infty \|h_k\|_{R_\infty, s_\infty} < \infty$, $u_k \to u_\infty \in \mathcal{W}_{R_\infty, s_\infty}$ solving $F(u_\infty) = 0$ identically with $u_{\infty, 1} = u_1$. Because $L_0(N, a) \neq 0$ for all $N \ge 2$ (Phase 21 Lemma A / Phase 22 Lemma B), the formal power series solution is unique, so $u_\infty$ equals the exact formal series. $\square$

### 80-Digit Numerical Verification of Theorem 3 (`[V]`)

Running 5 explicit quadratic Newton steps up to $N_{\max} = 32$ in 80-digit arithmetic (Part 3 of `verify_phase23_standalone.py`, $R = 0.05$):

| Step $k$ | Lead order of $F(u_k)$ | $S^1$ $\|F(u_k)\|_R$ | $S^1$ $\|u_k - u_{\mathrm{exact}}\|_R$ | $S^3$ $\|F(u_k)\|_R$ | $S^3$ $\|u_k - u_{\mathrm{exact}}\|_R$ |
|---:|---:|---:|---:|---:|---:|
| 0 | $2$ | $6.000\times 10^{-2}$ | $8.797\times 10^{-3}$ | $2.667\times 10^{-2}$ | $1.154\times 10^{-3}$ |
| 1 | $4$ | $8.287\times 10^{-3}$ | $1.250\times 10^{-4}$ | $1.685\times 10^{-4}$ | $4.046\times 10^{-6}$ |
| 2 | $8$ | $5.689\times 10^{-6}$ | $1.628\times 10^{-8}$ | $1.175\times 10^{-8}$ | $1.791\times 10^{-10}$ |
| 3 | $16$ | $3.228\times 10^{-13}$ | $2.147\times 10^{-16}$ | $6.128\times 10^{-17}$ | $4.913\times 10^{-19}$ |
| 4 | $32$ | $2.809\times 10^{-32}$ | $2.844\times 10^{-36}$ | $3.645\times 10^{-43}$ | $6.520\times 10^{-46}$ |
| 5 | None | $2.953\times 10^{-83}$ | $3.692\times 10^{-84}$ | $5.415\times 10^{-82}$ | $1.177\times 10^{-84}$ |

---

## 4. Theorem 4 — Exact Single-Metric Principal Symbol of Full 35-Component $G_2$ `[P]`/`[V]`

For the full 35-component torsion-free $G_2$ system $d\varphi = 0$, $d\Theta(\varphi) = 0$ ($\Theta(\varphi) = *_{g(\varphi)}\varphi$) on the cohomogeneity-one $S^3 \times S^3$ cone, the decisive structural question for lifting Theorem 3 to full $G_2$ is whether the linearized principal symbol at a perturbed $\varphi = \varphi_0 + \eta(t, \theta)$ splits into multiple characteristic speeds across the 13-component resonant space, or is governed by **one single scalar 2D Riemannian metric** $g_{2\mathrm{D}}(\varphi)$.

**Theorem 4 `[P]`.** *Let $\varphi \in \Lambda^3_+(\mathbb{R}^7)$ be any positive $G_2$ 3-form with induced Riemannian metric $g = g(\varphi)$. Consider the gauge-fixed linearized torsion-free $G_2$ principal symbol $P_{\mathrm{gf}}(\xi; \varphi) : \Lambda^3(\mathbb{R}^7)\otimes\mathbb{C} \to (\Lambda^4 \oplus \Lambda^5 \oplus \Lambda^2)\otimes\mathbb{C}$:*
$$P_{\mathrm{gf}}(\xi; \varphi)(\dot\varphi) = \big(\xi \wedge \dot\varphi,\;\; \xi \wedge D\Theta_\varphi(\dot\varphi),\;\; \iota_{g(\varphi)^{-1}\xi}\,\dot\varphi\big).$$
*Then:*
1. *For every complex covector $\xi \in (\mathbb{R}^7)^* \otimes \mathbb{C}$ with $g(\varphi)^{-1}(\xi, \xi) \neq 0$, $\ker P_{\mathrm{gf}}(\xi; \varphi) = \{0\}$.*
2. *Restricted to the 2D $(\sigma, \theta)$ orbit-space cotangent plane $\xi = \xi_0 e^0 + \xi_5 e^5$ (where $e^0 = d\sigma$, $e^5 = d\theta/\sqrt{3}$ in `geom_80d.txt`), the characteristic variety of the entire 35-component system (and its 19-component invariant subbundle `SUB3`) is the **single scalar 2D Riemannian metric null cone***
   $$g^{00}(\varphi)\,\xi_0^2 + 2\,g^{05}(\varphi)\,\xi_0 \xi_5 + g^{55}(\varphi)\,\xi_5^2 = 0.$$
   *In particular, no multiple characteristic speeds or non-commuting matrix principal symbols can occur, and a **single** 2D holomorphic isothermal coordinate change (Phase 22 Theorem 1 applied to the 2D Beltrami coefficient $\mu(\varphi) = \frac{g^{00} - g^{55} + 2ig^{05}}{g^{00} + g^{55} + 2\sqrt{g^{00}g^{55} - (g^{05})^2}} = O(t)$) straightens the principal symbol of all 35 components simultaneously at fixed $\kappa = 1$.*

*Proof.*
For any $\dot\varphi \in \ker P_{\mathrm{gf}}(\xi; \varphi)$, we have $\xi \wedge \dot\varphi = 0$ and $\iota_{g^{-1}\xi}\dot\varphi = 0$. By Cartan's identity on the exterior algebra,
$$g(\varphi)^{-1}(\xi, \xi)\,\dot\varphi = (\iota_{g^{-1}\xi}\xi)\,\dot\varphi = \iota_{g^{-1}\xi}(\xi \wedge \dot\varphi) + \xi \wedge (\iota_{g^{-1}\xi}\dot\varphi) = 0.$$
Hence $g(\varphi)^{-1}(\xi, \xi) \neq 0 \implies \dot\varphi = 0$, proving (1) and (2). Since $g(\varphi_0) = I_7$ and $\eta(0, \theta) = 0$, we have $\mu(\varphi_0 + \eta) = O(t)$, so Phase 22 Theorem 1 applies directly to $g_{2\mathrm{D}}(\varphi)$ at fixed $\kappa = 1$. $\square$

### Direct Verification on `geom_80d.txt` (`[V]`)

Evaluating $P_{\mathrm{gf}}(\xi_0 e^0 + i e^5; \varphi_0 + \varepsilon\eta_1(\theta))$ at $\theta = 0.7$ (Parts 4–5 of `verify_phase23_standalone.py`, with Cartan's identity verified to `0.00e+00`, weighted `B3_REF` orthonormality to `3.33e-16`, and weighted `Tp_REF` to `2.16e-09`):

| $\varepsilon$ | Exact 2D metric null root $z_+$ | Beltrami $|\mu(\varphi)|$ | Full 35-comp rank (gen $\to z_+$) | 19-comp `SUB3` rank (gen $\to z_+$) | `SUB3` $\sigma_{\min}(z_+)$ | `SUB3` $\min \sigma_{\min}$ away from $z_\pm$ |
|---:|---:|---:|---:|---:|---:|---:|
| $0.00$ | $1.00000000 + 0.00000000i$ | $0.000000$ | $35 \to 29$ | $19 \to 17$ | $1.23\times 10^{-16}$ | $0.2000$ |
| $0.05$ | $1.01257829 + 0.00027499i$ | $0.006251$ | $35 \to 29$ | $19 \to 17$ | $1.65\times 10^{-16}$ | $0.1504$ |
| $0.10$ | $1.02594007 + 0.00111430i$ | $0.012816$ | $35 \to 29$ | $19 \to 17$ | $2.37\times 10^{-16}$ | $0.1600$ |
| $0.20$ | $1.05526237 + 0.00459604i$ | $0.026981$ | $35 \to 29$ | $19 \to 17$ | $1.62\times 10^{-16}$ | $0.1549$ |

---

## 5. Honest Status of Open Problem C & Exact Phase 24 Final Step `[OPEN]`

- **2D Nonlinear $S^1$ Quasilinear Elliptic Fuchsian PDE ($c_a = 3a^2$):** **SOLVED (`[P]`, Theorem 3).**
- **2D Nonlinear True $S^3$ Zonal Laplacian Quasilinear Elliptic Fuchsian PDE ($c_a = 3a(a+2)$):** **SOLVED (`[P]`, Theorem 3).**
- **Full 35-Component Torsion-Free $G_2$ System on $S^3 \times S^3$:** **Principal symbol completely reduced (`[P]`/`[V]`, Theorem 4); full nonlinear convergence `[OPEN]` with ONE remaining concrete step for Phase 24:**
  - Express the gauge-fixed cohomogeneity-one $S^3 \times S^3$ $G_2$ system in the single 2D holomorphic isothermal coordinate chart $(T, \Theta)$ of $g_{2\mathrm{D}}(\varphi)$ (which eliminates all $O(N)$ quasilinear derivative losses across all 35 components simultaneously by Theorem 4 + Phase 22 Theorem 1), and verify that the remaining lower-order $13\times 13$ matrix perturbation $R_1^{G_2}$ satisfies Lemma C's stretched-exponential Bryuno chain bound (using Phase 21's verified $O(1/|\Delta|)$ spectral norm of $M_a(\lambda)^{-1}$ on the 13-component resonant sector) inside the quadratic Newton loop of Theorem 3.
