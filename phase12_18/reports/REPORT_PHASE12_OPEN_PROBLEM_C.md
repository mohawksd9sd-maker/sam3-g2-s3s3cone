# SAM-3 $S^3 \times S^3$ $G_2$ Cone — Phase 12 Investigation of Open Problem C
**Date:** Saturday, December 19, 2026 (America/Chicago, UTC-6)  
**Scope:** Rigorous investigation of **Open Problem C** from Phase 11: analytic convergence of the zero-boundary-mode pure-power-law formal series $\sum_{N \ge 1} t^N r^{N\lambda_1} u_N(\theta)$.

---

## 1. Plain-English Bottom Line

Can we prove convergence of the original pure-power-law formal series $\sum_{N \ge 1} t^N r^{N\lambda_1} u_N(\theta)$ right now?

**No — and we now have a rigorous proof explaining *exactly why* no standard convergence proof can close it, plus a sharp caution on why the Phase 5 numerical evidence ($N \le 60$) is not yet conclusive.**

Specifically, Phase 12 establishes three clean, verified results:

1. **Exact Residue Law [V, machine precision $6.5\times 10^{-9}$ across $a=2..100$]:** In every even sector $a \ge 2$, the linearized solution operator $T_a(\lambda) = M_a(\lambda)^+[0; -D_4(\lambda)]$ has a simple, rank-1 pole at $\lambda = r_+(a)$ with **exact residue norm**
   $$\|R_a\|_2 = \bigl\|R_a|_{\ker(T_g D_4(r_+(a)))}\bigr\|_2 = \sqrt{c_a} = \sqrt{3a(a+2)} \sim \sqrt{3}(a+1).$$
   Linear Bianchi admissibility ($T_g dS = 0$) does **not** cancel or reduce this pole.

2. **Rigorous Obstruction to ALL Norm-Based / Positive-Majorant / Analytic-Strip / Classical Siegel-Tree Proofs [P]:**
   Because the pole residue grows linearly as $\sqrt{c_a} \sim N\lambda_1$ (coming from the first-order derivative $D_4(\lambda)$ on the RHS, i.e., order-0 operator with a characteristic pole on the real $\lambda$-axis):
   - **100% density of large-norm orders (failure of Siegel sparsity):** For *every* $N \ge 2$, the nearest even sector $a^*(N)$ satisfies $|N\lambda_1 - r_+(a^*(N))| \le \sqrt{3}$ and hence $\|T_{a^*(N)}(N\lambda_1)|_{\mathrm{adm}}\|_2 \ge c_0 N$. Unlike classical Siegel problems (where bad divisors are sparse), *every* order $N$ is large.
   - **Explicit infinite bounded-step resonance chain:** Starting at $(N_0, a_0) = (6, 6)$ and stepping by $(+5, +4)$ when $N\lambda_1 - r_+(a) \le 0$ ($5\lambda_1 - 4\sqrt{3} \approx +0.19394$) and $(+7, +6)$ when $N\lambda_1 - r_+(a) > 0$ ($7\lambda_1 - 6\sqrt{3} \approx -0.42130$) keeps $|N_k\lambda_1 - r_+(a_k)| < 0.45$ for **all** $k \ge 0$ (verified through 500 steps, $N_{500} = 2822$, $\max |\text{diff}| = 0.4379$, giving $\sqrt{c_{a_k}}/|\text{diff}| > 3.42\,N_k$ at every step).
   - **Consequence:** Any positive majorant — in $L^2$, $H^s$, weighted analytic-strip Banach algebras $\mathcal{A}_\delta$ (since $e^{\delta a}$ cancels on both sides of $u_N^{(a)} = T_a(N\lambda_1) S_N^{(a)}$), or Siegel-tree majorants — **diverges factorially (Gevrey-1, $\ge c^k k!$ with $N_k \le 7k$)**. Likewise, Baouendi–Goulaouic Fuchsian Cauchy–Kowalevski fails (link derivatives carry no factor of $\tau = t r^{\lambda_1}$), and Gérard–Tahara Briot–Bouquet convergence fails (the positive indicial spectrum $r_+(a) \to +\infty$ violates the Poincaré condition).

3. **Crucial Numerical Caution + Genuine Nonlinear Cancellation [V]:**
   - **Why $N \le 60$ is NOT conclusive:** In a scalar 2D analytic toy PDE with the *exact same* dispersion relation and $O(N/\text{dist})$ pole (Toy Model 1: $u_N^{(a)} = \frac{N\lambda_1}{N\lambda_1 - r_+(a)} [u^2]_N^{(a)}$), the signed series looks completely convergent up to $N = 80$ (ratios hovering cleanly around $3.0$, even past the $N=79$ small divisor $\text{dist} = 0.00567$), because the exponentially decaying near-resonant sector is still hidden below the low-$a$ modes — and then at $N \approx 96$ the factorial resonance growth overtakes the low-$a$ modes and the ratios explode ($3.0 \to 4.7 \to 7.7 \to 11.2 \to 16.5$ by $N=152$).
   - **How the actual $G_2$ PDE differs:** Unlike Toy Model 1, in the actual $G_2$ recursion the pole projection $\langle w_0(a), S_N^{(a)}\rangle$ flips sign right across $N\lambda_1 = r_+(a)$ for every tested sector $a = 4, 6, 8, 10, 12, 14, 16, 20$, suppressing the actual sector gain by $670\times$ to $87{,}000\times$ ($0.493$ at $N=6$, $0.052$ at $N=23$, $0.0057$ at $N=40$). (We also confirmed via $t \to 0.5t$ rescaling + quadrature shift that the jump in near-resonant gain at $N \ge 44$ in float64 is float64 roundoff once $|u_N^{(a^*)}|/|u_N|$ drops below $10^{-7}$.)
   - **Exact algebraic identity:** $-y_5(a)^H D_4(N\lambda_1) S_N^{(a)} = (N\lambda_1 - r_+(a))\, y_0(a)^H M_{a,1} u_N^{(a)}$. This shows that smoothness of $u_N^{(a)}$ across $N\lambda_1 = r_+(a)$ is *equivalent* to the nonlinear source $S_N^{(a)}$ cancelling the pole projection to $O(N\lambda_1 - r_+(a))$.

---

## 2. What Remains Open (and What It Would Take to Settle Open Problem C)

- **Theorem A (Phase 11, Anchor `AGREE — PASS`)** already unconditionally proves that a genuine smooth, real-analytic family of $K$-invariant torsion-free $G_2$ structures exists near the cone tip with leading rate $\lambda_1$. The pure-power-law question (Open Problem C) asks the much stronger question of whether all infinitely many decaying boundary modes $r^{r_+(a)}$ ($a \ge 4$) can be set identically to zero while keeping the series in $\tau = t r^{\lambda_1}$ convergent.
- Settling Open Problem C rigorously either way requires a fundamentally different tool than Phases 1–11:
  - **To prove convergence:** a genuine nonlinear KAM / Nash–Moser or complexified Cartan–Kähler / Hamiltonian-structure argument that proves the observed sign-change cancellation in $\langle w_0(a), S_N^{(a)}\rangle$ persists to all orders $N \to \infty$ (including extreme Diophantine hits like $N=79, \text{dist}=0.00567$ and $N=4009, \text{dist}=9\times 10^{-5}$).
  - **To test for late-onset divergence numerically:** pushing the exact 1D $G_2$ recursion to $N = 100\text{–}150$ in arbitrary precision (~80–100 digits in `mpmath`/FLINT) to see whether the near-resonant sector stays suppressed past $N = 79$ ($\text{dist} = 0.00567$) and $N = 96$ or eventually overtakes the low-$a$ modes like Toy Model 1.

---

## 3. Phase 12 Verification Scripts

Scripts used for the Phase 12 checks (the standalone checks reproducible from this package are listed in `README.md`):
- `verify_phase12_obstruction.py` — verifies $\|R_a\|_2 = \|R_a|_{\mathrm{adm}}\|_2 = \sqrt{c_a}$ ($a=2..100$, max rel err $6.45\times 10^{-9}$) and the 500-step bounded-step resonance chain ($\max|\text{diff}| = 0.4379$, $\min(\text{amp}/N_k) = 3.4248$).
- `diag_small_divisors.py`, `diag_pole_projection.py`, `test_residue_orthog.py`, `test_fixed_sector.py`, `check_zero_crossings.py`, `check_cubic_zero.py` — measure the exact pole/regular decomposition and sign-change cancellation in the actual $G_2$ recursion.
- `check_N50_roundoff.py` — separates genuine signal ($N \le 42$) from float64 roundoff ($N \ge 44$) in the near-resonant sector.
- `toy_models.py`, `toy_abs_vs_signed.py`, `toy_super_small.py` — demonstrate factorial Gevrey-1 divergence of positive majorants and late-onset ($N \approx 96$) divergence of the signed scalar toy model.
