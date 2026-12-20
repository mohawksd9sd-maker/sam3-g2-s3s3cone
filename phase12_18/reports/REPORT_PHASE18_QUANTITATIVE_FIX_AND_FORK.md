# SAM-3 $G_2$ Cone — Phase 18: Phase 17 Quantitative Fix Past $\tau = -1.10$, Track A (Local Existence Near the Cone Tip) and Track B (Falsification & $c_a \neq 0$)

**Date:** Saturday, December 19, 2026 (America/Chicago, UTC-6)
**Scope:** Response to Anchor's Phase 17 audit (verdict: AGREE IN SUBSTANCE WITH FIXES) and Phase 18 instructions. Phase 11 Theorem A is untouched.
**Status convention:** `[P]` proved mathematically, `[V]` verified numerically by `verify_phase18_standalone.py`, `[OPEN]` genuinely open.
**Number policy:** Every computed number below is printed by `verify_phase18_standalone.py` (standard Python + numpy only), except the three retracted Phase 17 values, which are quoted from the Phase 17 report as the values being retracted.

---

## Executive summary

| Part | Status | Finding |
|---|---|---|
| 1a. Phase 17 IVP instability | `[V]` | Reproduced: a $10^{-8}$ perturbation in $a=10$ at $\tau=-0.30$ grows $2.275\times 10^{6}$-fold by $\tau=-1.45$. Phase 17's $\tau_* \sim -1.47$ is **retracted**. |
| 1b. 110-digit $w$-Padé | `[V]` | $B_{11}=0$ at $\tau_* = -1.75182$ for $[65/65]$, but the Padé orders have **not converged** ($-1.80719 \to -1.75182$), and the spread across orders grows toward the collapse. |
| 1c. Well-posed elliptic BVP | `[V]`, partial | Well-posed (right-boundary perturbation damps $1{,}308{,}908\times$ inward). At $a_{\max}=14$ it is within $5.01\%$ / $4.78\%$ of $[65/65]$ $w$-Padé at $\tau=-1.45$ / $-1.60$ (Phase 17: $59\%$). But it is **not converged in $a_{\max}$**, and the dropped Bianchi rows are large near $\tau=-1.60$. |
| 2. Track A | `[P]` counting + `[V]` | Cartan–Kähler does not apply at the singular tip. Weighted Fredholm theory gives germs whose $c_a$ ($a\ge 4$) are fixed by outer boundary data; $c_a=0$ for all $a\ge 4$ has infinite codimension. Zero-APS outer data induces $c_4=+0.7581$, $c_6=-1.2386$. No local theorem produces a $c_a=0$ germ. |
| 3a. Track B, $c_a\neq 0$ | `[V]` | With zero-APS outer data (which turns on $c_4, c_6\neq 0$), the solution passes $\tau=-1.75$ and stays smooth and 7D Ricci-flat to $\tau=-100$ ($r=25.36$), with $\|\mathrm{Riem}\|^2 \sim r^{-4}$: numerical evidence of a complete AC end. |
| 3b. Track B, Gevrey / resonances | `[V]`, Open Problem C `[OPEN]` | No Gevrey-$s>0$ growth for $N\le 145$; no blow-up at the deepest $N\le 100$ resonance $(79, 66)$. |

---

## Part 1 — Phase 17 quantitative fix past $\tau=-1.10$

### 1a. Retraction and Hadamard instability `[V]`

**Retraction.** Phase 17's values $\tau_* \sim -1.47$, proper distance $L = 1.3330$ and $|\mathrm{Riem}|^2(-1.45) = 3.39\times 10^6$ are **retracted as converged values**. They came from marching an elliptic PDE forward as an initial-value problem in $s$, which is Hadamard ill-posed. The forward IVP is used only up to its validity limit $\tau \sim -1.10$, as Anchor stated; past that point its numbers are not reliable.

**Why it is ill-posed.** For each even sector the linearized $8\times 8$ square system has exactly one growing eigenvalue, equal to $r_+(a)$, two zero (gauge) eigenvalues and five decaying ones `[V]`:

| $a$ | 2 | 4 | 6 | 8 | 10 | 12 | 14 |
|---|---|---|---|---|---|---|---|
| $r_+(a)$ | 1.424429 | 5.000000 | 8.510412 | 12.000000 | 15.480253 | 18.955512 | 22.427784 |

(positive, zero, negative counts $= (1, 2, 5)$ for every $a$ listed; each $r_+(a)$ matches the exact formula to $<10^{-9}$.)

**Measured instability of the Phase 17 IVP (`a10_ds02`) at $\tau=-1.45$** `[V]`:
- A $10^{-8}$ perturbation along the $a=10$ growing direction at $\tau=-0.30$ is amplified $2.275\times 10^{6}$-fold. (Anchor measured $2.2\times 10^{5}$; the order of magnitude and the conclusion are the same, the factor differs.)
- The unperturbed $\|r_{10}\|$ grows $254{,}633\times$, from $3.852\times 10^{-6}$ to $0.9808$ (Anchor: $255{,}000\times$ to $0.983$).
- The 2 dropped Bianchi $e_3$ rows grow to $0.5203$; $d_4 y$ grows to $0.1635$ (Anchor: $0.602$ and $0.136$).
- The IVP gives $B_{11}(-1.45) = 0.61546$, against $1.14633$ from $[65/65]$ $w$-Padé.

### 1b. 110-digit Möbius $w$-Padé `[V]`

Computed in 110-digit `decimal` arithmetic on all 146 terms of `sing_N145_metric.txt`.

| $\tau$ | $B_{11}$ [50/50] | [55/55] | [60/60] | [65/65] | $B_{66}$ [65/65] | $g_{11}$ [65/65] |
|---|---|---|---|---|---|---|
| $-0.80$ | 1.31757 | 1.31757 | 1.31757 | 1.31757 | 0.56300 | 1.46236 |
| $-1.00$ | 1.32345 | 1.32343 | 1.32342 | 1.32341 | 0.54648 | 1.48242 |
| $-1.20$ | 1.30526 | 1.30480 | 1.30445 | 1.30430 | 0.59570 | 1.42432 |
| $-1.40$ | 1.21541 | 1.21029 | 1.20562 | 1.20307 | 0.72942 | 1.25379 |
| $-1.45$ | 1.16766 | 1.15911 | 1.15096 | 1.14633 | 0.76586 | 1.19164 |
| $-1.50$ | 1.10327 | 1.08942 | 1.07563 | 1.06752 | 0.79151 | 1.12108 |
| $-1.60$ | 0.90554 | 0.87188 | 0.83564 | 0.81282 | 0.75042 | 0.94765 |
| $-1.70$ | 0.57493 | 0.50013 | 0.41376 | 0.35594 | 0.40144 | 0.70113 |

- $B_{66}$ has its minimum near $\tau=-1.00$ ($0.54648$) and turns upward, confirming Anchor `[V]`.
- Root $B_{11}(\text{pole}) = 0$: $[50/50]$ $-1.80719$, $[55/55]$ $-1.78549$, $[60/60]$ $-1.76415$, $[65/65]$ $-1.75182$ ($r_* = 1.4823$) `[V]`.
- Proper geodesic distance along the pole, from the full $7\times 7$ $B$ matrix at $[65/65]$: $L(-1.45) = 1.32131$, $L(\tau_*) = 1.55176$, which is finite `[V]`.

**Honest caveat.** The Padé orders do not settle. The roots move by about $0.02$ per step in order, and at $\tau=-1.70$ the $[50/50]$–$[65/65]$ values of $B_{11}$ span $0.35594$ to $0.57493$. So $\tau_* \approx -1.75$ and $L \approx 1.55$ are the $[65/65]$ values, **not converged values** `[V]`. The collapse location $\tau_*$ and its distance remain uncertain at the few-percent level `[OPEN]`.

**Re-centered Taylor continuation.** This was tried during development but is **not included** in the standalone script, so no re-centered-continuation numbers are claimed.

### 1c. Well-posed elliptic 2-point BVP on $[-0.30, -1.60]$ `[V]`

Setup: for $a\ge 4$, the 7 non-growing components are pinned at the left end $\tau=-0.30$ to the $N=100$ series, and the single growing component ($w_+^{(a)}\cdot r_a$) is pinned at the right end $\tau=-1.60$ to the mode-wise Möbius $w$-Padé of `full_N100_modes.txt`. The $a=2$ sector is pinned fully on the left. The system is solved by global Newton with a pivoted block-banded linear solver.

| $a_{\max}$ | grid $M$ | Newton residual | $B_{11}(-1.45)$ | dropped $e_3$ ($-1.45$) | $B_{11}(-1.60)$ | dropped $e_3$ ($-1.60$) |
|---|---|---|---|---|---|---|
| 8 | 32 | 2.6e-12 | 1.22121 | 7.15e-02 | 0.90956 | 2.07e-01 |
| 10 | 32 | 2.6e-12 | 1.16930 | 3.09e-01 | 0.57804 | 5.45e-01 |
| 12 | 32 | 4.0e-12 | 1.18761 | 3.18e-01 | 0.66632 | 5.18e-01 |
| 14 | 48 | 7.4e-12 | 1.20371 | 5.67e-02 | 0.77397 | 3.05e-01 |
| $[65/65]$ $w$-Padé | | | 1.14633 | | 0.81282 | |

- **Well-posedness** `[V]`: adding $+0.05$ to the $a=10$ right-boundary data at $\tau=-1.60$ changes $\|r_{10}\|$ by $1.890\times 10^{-2}$ at the right end but only $1.444\times 10^{-8}$ at the left end, a $1{,}308{,}908\times$ inward damping. The forward IVP instead amplifies errors.
- **Cross-check** `[V]`: at $a_{\max}=14$, $B_{11}$ differs from $[65/65]$ $w$-Padé by $5.01\%$ at $\tau=-1.45$ and $4.78\%$ at $\tau=-1.60$, compared with Phase 17's $59\%$.
- **Negative result, stated plainly** `[V]`: the BVP is **not converged in $a_{\max}$**. $B_{11}(-1.60)$ goes $0.90956 \to 0.57804 \to 0.66632 \to 0.77397$ for $a_{\max}=8,10,12,14$. The dropped Bianchi rows reach $0.545$ ($a_{\max}=10$) at $\tau=-1.60$, so the truncated solutions do not satisfy the full torsion-free system well near the right end. The BVP therefore supports the $w$-Padé picture only at the $\sim 5\%$ level and does not independently pin down $\tau_*$.
- **Right-boundary dependence** `[V]`: the right data come from the mode $w$-Padé, so the BVP inherits that continuation's accuracy. It is a well-posed consistency check, not an independent determination.

**Part 1 status:** retraction `[V]`; converged quantitative $\tau_*$ `[OPEN]` (best estimate $[65/65]$ $w$-Padé $\tau_* = -1.75182$, $L = 1.55176$, with visible order drift).

---

## Part 2 — Track A: local geometric existence near the cone tip

### 2a. Complexified Cartan–Kähler

1. **Regular radius $r_0>0$.** Bryant's EDS ($d\varphi=0$, $d\Theta(\varphi)=0$) for torsion-free $G_2$ structures is involutive on the open set of stable 3-forms. Real-analytic Cauchy data on a non-characteristic real-analytic hypersurface (here the link $S^3\times S^3$ at $r=r_0$) gives a local real-analytic solution on both sides `[P]` (Bryant 1987; Hitchin 2001 flow form).
2. **Cone tip $r=0$.** The tip is not a hypersurface, and the radial equation is singular (Fuchsian) there: the coefficients of $\partial_r$ blow up like $1/r$. The non-characteristic Cauchy hypersurface hypothesis fails, so Cartan–Kähler does not give a solution starting at $r=0$ `[P]` (hypothesis check).
3. **Non-integer exponent.** The leading deformation behaves like $r^{\lambda_1}$ with $\lambda_1 = (\sqrt{97}-7)/2 = 1.4244\ldots$, which is not an integer. A germ that is real-analytic in local coordinates at the tip cannot contain such a term. The $c_a=0$ branch is therefore a conically singular solution, not a smooth analytic germ at the tip `[P]`.
4. **Indicial roots.** The infinitely many $r_+(a) \sim \sqrt{3}\,a$ `[V]` (table in 1a) are the characteristic rates of the Fuchsian problem. A formal series solution exists term by term, but convergence of a singular (Fuchsian) Cauchy problem is not given by Cartan–Kähler. It is exactly Open Problem C `[OPEN]`.

### 2b. Singular elliptic / Lockhart–McOwen / Pacini–Karigiannis–Lotay theory

1. **Fredholm property.** On conically singular spaces the gauged linearized torsion-free operator is Fredholm between weighted spaces $W^{k,p}_\nu$ (or $C^{k,\alpha}_\nu$) exactly when $\nu$ is not an indicial root `[P]` (Lockhart–McOwen).
2. **Index jumps.** Each time $\nu$ crosses an indicial root, the Fredholm index changes by the dimension of that root's solution space. Because $r_+(a)\to\infty$, there are infinitely many positive indicial roots `[V]`.
3. **Weight above $\lambda_1$.** Choosing $\nu>\lambda_1$ controls the leading deformation, but it constrains only the finitely many modes with $r_+(a)<\nu$. For every $a$ with $r_+(a)>\nu$, the coefficient $c_a$ is a free parameter fixed by the boundary data at the outer end $r=\varepsilon$ of the truncated cone `[P]` (standard boundary-value counting for elliptic cone operators).
4. **Infinite codimension.** As $\nu\to+\infty$, the condition "$c_a=0$ for all $a\ge 4$" imposes infinitely many independent conditions. It is an infinite-codimension condition, not a finite-codimension one inside a Fredholm problem `[P]` (counting).
5. **Analyticity.** Weighted theory yields solutions with polyhomogeneous expansions, and elliptic regularity gives smoothness. Real-analyticity in the conically singular sense would still need the $c_a=0$ series to converge, which is Open Problem C `[OPEN]`.

**Numerical check** `[V]`: the zero-APS outer condition (growing component set to $0$ at $\tau=-1.00$ for $a\ge 4$) on $[-0.30,-1.00]$, $a_{\max}=10$, Newton residual $4.7\times 10^{-12}$, dropped rows $1.70\times 10^{-3}$, induces
$c_4 = +0.7581$, $c_6 = -1.2386$, $c_8 = -0.3661$, $c_{10} = +1.1370$.
Generic outer data therefore produces $O(1)$ nonzero $c_a$, as the counting predicts.

**Track A conclusion:** Neither route produces a real-analytic $G_2$ germ with $c_a=0$. Both leave the convergence of the $c_a=0$ series `[OPEN]`.

---

## Part 3 — Track B: $c_a\neq 0$ and the Gevrey / resonance test

### 3a. $c_4, c_6\neq 0$ on $\tau<0$ `[V]`

The well-posed BVP with zero-APS outer data ($a_{\max}=10$, $M=36$) was continued in the outer radius $\tau_R$. The induced $c_4, c_6$ are measured at $\tau=-0.30$ relative to the $c_a=0$ series, in the unit-norm $w_+$ normalization.

| $\tau_R$ | $r$ | Newton | $c_4$ | $c_6$ | $g_{00}$ | $g_{11}$ | $g_{66}$ | dropped $e_3$ |
|---|---|---|---|---|---|---|---|---|
| $-1.6$ | 1.39 | 4.0e-12 | +0.4821 | $-0.5937$ | 1.0934 | 1.5951 | 0.5430 | 1.04e-03 |
| $-2.5$ | 1.90 | 2.4e-12 | +0.3375 | $-0.2248$ | 1.1215 | 1.7055 | 0.4808 | 7.07e-04 |
| $-5.0$ | 3.10 | 2.6e-12 | +0.2248 | +0.0776 | 1.1575 | 1.8567 | 0.4046 | 4.90e-03 |
| $-10.0$ | 5.04 | 1.7e-12 | +0.1750 | +0.2144 | 1.1792 | 1.9726 | 0.3530 | 1.86e-02 |
| $-25.0$ | 9.58 | 2.7e-12 | +0.1477 | +0.2889 | 1.1905 | 2.0717 | 0.3132 | 5.44e-02 |
| $-50.0$ | 15.59 | 1.4e-12 | +0.1391 | +0.3107 | 1.1926 | 2.1150 | 0.2970 | 8.61e-02 |
| $-100.0$ | 25.36 | 1.5e-12 | +0.1352 | +0.3192 | 1.1929 | 2.1404 | 0.2879 | 1.12e-01 |

Curvature along the $\tau_R=-100$ solution ($\theta=0.25$):

| $\tau$ | $r$ | $\|\mathrm{Riem}\|^2$ | $r^4\|\mathrm{Riem}\|^2$ | $\|\mathrm{Ric}\|^2/\|\mathrm{Riem}\|^2$ |
|---|---|---|---|---|
| $-1.0$ | 1.00 | 4.440e+01 | 44.402 | 1.87e-08 |
| $-2.0$ | 1.63 | 7.534e+00 | 52.764 | 1.75e-08 |
| $-5.0$ | 3.10 | 6.477e-01 | 59.452 | 7.24e-07 |
| $-10.0$ | 5.04 | 9.883e-02 | 63.537 | 4.97e-06 |
| $-25.0$ | 9.58 | 8.107e-03 | 68.313 | 1.69e-05 |
| $-50.0$ | 15.59 | 1.202e-03 | 70.910 | 2.06e-05 |
| $-80.0$ | 21.68 | 3.361e-04 | 74.231 | 1.42e-05 |

Mode-truncation check at $\tau_R=-25$:

| $a_{\max}$ | $c_4$ | $c_6$ | $g_{00}$ | $g_{11}$ | $g_{66}$ | $r^4\|\mathrm{Riem}\|^2(-10)$ | $\|\mathrm{Ric}\|^2/\|\mathrm{Riem}\|^2$ | dropped $e_3$ |
|---|---|---|---|---|---|---|---|---|
| 6 | +0.14599 | +0.26264 | 1.15822 | 2.08061 | 0.31396 | 65.095 | 3.39e-04 | 1.84e-01 |
| 8 | +0.14754 | +0.28976 | 1.18732 | 2.07374 | 0.31286 | 64.416 | 5.22e-06 | 8.99e-02 |
| 10 | +0.14769 | +0.28888 | 1.19045 | 2.07166 | 0.31319 | 64.484 | 4.09e-06 | 5.44e-02 |

**Reading** `[V]`:
- With $c_4, c_6\neq 0$ turned on by the outer condition, $g_{11}$ stays above $1.5$ through $\tau=-100$. The $c_a=0$ collapse at $\tau_*\approx -1.75$ does not occur.
- The metric tends to constant $g_{00}, g_{11}, g_{66}$, and $\|\mathrm{Riem}\|^2$ falls like $r^{-4}$. Both are the signatures of an asymptotically conical end. This is numerical evidence `[V]`, not a proof `[OPEN]`.
- No smooth $S^3$-bolt was found `[V]` (none of the runs shows a collapsing $S^3$ closing off smoothly).

**Caveats, stated plainly** `[V]`:
- The induced $(c_4, c_6)$ depend on where the outer boundary sits: $(+0.4821, -0.5937)$ at $\tau_R=-1.6$ versus $(+0.1352, +0.3192)$ at $\tau_R=-100$. They are still drifting slowly.
- The dropped Bianchi rows grow with $|\tau_R|$, reaching $1.12\times 10^{-1}$ at $\tau_R=-100$, and the Ricci ratio rises from $\sim 10^{-8}$ to $\sim 10^{-5}$.
- Only $a_{\max}\le 10$ was checked.

So this is strong numerical evidence for a $c_a\neq 0$ AC end, not a converged or rigorous result.

### 3b. Gevrey growth and deeper resonances `[V]`

Gevrey fit $\ln|c_N| = a_0 + a_1 N + a_2\ln N + s\,(N\ln N - N)$ on $N=40..145$:

| series | $s$ | $R$ (Gevrey fit) | $R$ ($s=0$ fit) | $\alpha$ ($s=0$) |
|---|---|---|---|---|
| LG | +0.000031 | 0.49163802 | 0.49155528 | $-0.9947$ |
| $B_{11}$ | $-0.001507$ | 0.48765905 | 0.49166986 | $-2.6096$ |
| $B_{66}$ | +0.000756 | 0.49327127 | 0.49124939 | $-2.5793$ |

$|s|<0.002$ in all three, consistent with $s=0$ (analytic, radius $\approx 0.49154$) `[V]`. For LG, $\alpha\approx -1$ is the signature of a logarithmic singularity.

Singularity-subtracted $w$-series Cauchy root $|c_k^{(w)}(B_{11})|^{1/k}$: $k=20$: 1.059923; $40$: 1.189578; $60$: 1.204677; $80$: 1.264172; $100$: 1.297782; $120$: 1.310545; $130$: 1.309313. It rises and then levels off near $1.31$, with no factorial-type growth `[V]`.

Close resonances $|N\lambda_1 - r_+(a)|<0.15$ for $N\le 100$:

| $N$ | $a$ | $\Delta$ | $\sqrt{c_a}/|\Delta|$ | $\|u_{N,a}\|\tau_0^N$ | ratio to mean of $N\pm 1$ |
|---|---|---|---|---|---|
| 6 | 6 | +0.03616 | 331.8 | 5.534e-02 | 1.074 |
| 23 | 20 | $-0.07338$ | 495.1 | 1.939e-05 | 0.909 |
| 28 | 24 | +0.11450 | 377.9 | 1.510e-06 | 0.876 |
| 40 | 34 | $-0.12194$ | 497.0 | 3.472e-09 | 0.956 |
| 45 | 38 | +0.06968 | 969.1 | 2.416e-10 | 0.656 |
| 62 | 52 | +0.03088 | 2972.4 | 1.186e-12 | 0.990 |
| 79 | 66 | $-0.00567$ | 20458.4 | 1.198e-15 | 0.889 |
| 96 | 80 | $-0.04114$ | 3410.0 | 1.838e-18 | 0.891 |

The deepest resonance for $N\le 100$ is $(N,a)=(79,66)$, $|\Delta|=0.005672$. Its linear pole factor is $20458.4$, yet the actual mode ratio to its neighbours is $0.889$, so there is no blow-up `[V]`.

The first Minkowski super-resonance for $N\le 5000$ is $(N,a)=(4009, 3298)$, $|\Delta| = 9.016610\times 10^{-5}$, $\sqrt{c_a}/|\Delta| = 6.34\times 10^{7}$. It lies far beyond the computed orders.

**Open Problem C remains `[OPEN]`.** There is no Gevrey divergence for $N\le 145$, but this cannot rule out a breakdown at the $N\sim 4009$ super-resonance.

---

## Fork for the comprehensive write-up

- The $c_a=0$ branch on $\tau<0$ ends at a finite-distance collapse near $\tau_*\approx -1.75$ `[V]`, with the location uncertain at the few-percent level because the Padé orders drift `[OPEN]`.
- Local existence theory near the tip does not enforce $c_a=0$ `[P]` counting; generic outer data gives $c_a\neq 0$ `[V]`.
- Nonzero $c_a$ appears to open a complete AC end on $\tau<0$ `[V]`, with the caveats above.
- Convergence of the $c_a=0$ series (Open Problem C) is `[OPEN]`.
