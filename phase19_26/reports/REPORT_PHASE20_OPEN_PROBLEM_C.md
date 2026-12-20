# SAM-3 $S^3 \times S^3$ $G_2$ Cone — Phase 20: Full 64-Digit $G_2$ Residue Floor, Derivative-Cancellation Mechanism, and Liouville-$\kappa$ Obstruction

**Date:** Saturday, December 19, 2026 (America/Chicago, UTC-6)  
**Scope:** Continuation of Open Problem C (convergence or divergence of the formal $c_a = 0$ pure-power-law $G_2$ torsion-free series around the Bryant–Salamon / Brandhuber et al. cone tip). Phase 11 Theorem A is untouched.  
**Status convention:** `[P]` proved rigorously, `[V]` verified numerically to high precision, `[OPEN]` genuinely open.  
**Number policy:** Every computed number in this report is reproduced verbatim by `verify_phase20_standalone.py` (see `verify_phase20_standalone.log`), which compiles and invokes the 64-digit quad-double C solver `g2_qd_kappa.c`.

---

## Executive summary

| Item | Status | Finding |
|---|---|---|
| 1. Full 64-digit $G_2$ residue floor under $d_a \mapsto \sqrt{\kappa}\, d_a$ | `[V]` | **Nonzero floor confirmed in full 35-component $G_2$.** At $(28,24)$ ($\kappa_* = 0.9975443$), sweeping $\delta\kappa = 10^{-4} \to 10^{-32}$ drives $|\langle w_0, S\rangle|$ to a constant nonzero floor $2.025891126158\mathrm{e}{+}10$ and produces clean $1/\Delta$ blowup of $|u|$ over 20 orders of magnitude (to $1.876\mathrm{e}{+}42$, $|\Delta||u| = 8.75457591\mathrm{e}{+}11$, $\mathrm{\max_wres} \le 4.25\mathrm{e}{-38}$). Across $(7,6)$ through $(79,66)$ ($\kappa_* = 1.0000422$), $|\langle w_0, S_{\mathrm{res}}\rangle|/|S_{\mathrm{res}}|$ decays exponentially from $1.263\mathrm{e}{-04}$ down to $2.287\mathrm{e}{-10}$. |
| 2. Root-cause mechanism of the exponentially small floor (scalar PDE) | `[V]` | **Driven by top-order derivative coupling $c_a$ on the nonlinearity.** Removing $c_a$ from the RHS ($[(\lambda+3)(\lambda+4)-\kappa c_a]u = u^2$) destroys the exponential suppression completely ($|\mathrm{src}_{\mathrm{res}}|/|u_{\mathrm{sm}}| = 1.38$ to $7.36$). Keeping $c_a$ in either the nonlocal $3a(a+2)$ or strictly local $3a^2$ elliptic PDE restores it: the dominant complex-$\tau$ singularity ($\tau = \pm 0.2425i$ at $\theta = \pi/4$, $1/|\tau| = 4.124$, driving $|u_{\mathrm{sm}}|^{1/N} \to 3.93+$) cancels out of $\mathrm{src}_N^{(a)}$ at $N\lambda_1 = r_+(a)$ (at $(28,24)$, $|\mathrm{src}_{\mathrm{res}}|/\sum|\text{terms}| = 9.56\mathrm{e}{-07}$), leaving a strictly smaller residual growth rate $|\mathrm{src}_{\mathrm{res}}|^{1/N} \to 2.79+$ ($|\mathrm{src}_{\mathrm{res}}|/|u_{\mathrm{sm}}| = 2.42\mathrm{e}{-17}$ at $(96,80)$). |
| 3. Falsification of naive real-axis BVP bound | `[V]` | Direct 2D elliptic BVP on $s \in [-5, 0]$ yields strictly elliptic solutions ($\min u = -0.4876 > -0.5$) up to $\tau_{\mathrm{eff}} = 0.5495$ ($1/\tau_{\mathrm{eff}} = 1.820$), which is **smaller** than the observed $|\mathrm{src}_{\mathrm{res}}|^{1/N} = 2.44$ (incremental $2.79$). Real-interval boundedness cannot bound Taylor coefficients when complex-$\tau$ singularities lie closer ($|\tau| = 0.2425$); a rigorous bound requires complex-disk analyticity. |
| 4. Liouville-$\kappa$ zero-radius divergence | `[P]` conditional / `[V]` | Setting $\kappa_L = \kappa_*(15,14) + 10^{-45}$ ($\Delta = +2.31\mathrm{e}{-44}$) in the scalar PDE jumps $(\max_a |u_N^{(a)}|)^{1/N}$ from $2.93$ ($N=14$) to $1.953\mathrm{e}{+}03$ ($N=15$) and persists at $2.086\mathrm{e}{+}03$ ($N=30$). By Baire category (`[P]`), if resonant $\kappa_*(N,a)$ with nonzero residue floor are dense in an interval $J$, then a dense $G_\delta$ set of Liouville $\kappa \in J$ has **radius of convergence zero**. |
| 5. Open Problem C at $\kappa = 1$ | `[OPEN]` | Remains `[OPEN]`. Any convergence proof at $\kappa = 1$ must combine a Diophantine small-divisor lower bound (Phase 19 `[P]`: $|\Delta| \ge 384/(7931 N^3)$) with a multiscale/KAM/renormalization control of accumulated small-divisor chains. |
| 6. Phase 19 patches (independent audit) | [P] / [V] | Step 3 period clarification added (period 16 for $(u,v)\bmod 8$, period 8 for $u^2-v^2\bmod 8$). Decimal (140-digit) Borel Padé table agrees with the independent audit for LG [15/15]–[45/45] and the [35/35] doublet location; LG [55/55] gives 35.1974 vs the independent audit's 35.138, and the doublet residue is 7.359e-08 vs 4.77e-9 — both discrepancies are stated openly in Section 4.2. |

---

## 1. Full 64-digit $G_2$ residue-floor test (`[V]`)

### 1.1 Deformation and honest geometric classification
In the exact 35-component $G_2$ recursion (`g2_qd_kappa.c`, ported from Phase 15 `g2_qd_mode_dump.cpp` in 64-digit quad-double precision), we introduce a 1-parameter deformation $\kappa > 0$ by rescaling the angular exterior-derivative blocks on every sector $a \ge 0$:
$$d_a[k] \;\longmapsto\; \sqrt{\kappa}\, d_a[k], \qquad k = 0,1,2,3,4,$$
while keeping the full 35-component nonlinear Hitchin operator $S(\eta) = *_\phi\phi - *_{\phi_0}\phi_0 - T_\phi\eta$ and the linearized operator $T_\phi$ unchanged.

- **Exact algebraic properties:** $d_{\mathrm{link}}(\kappa)^2 = 0$ and $D_{\mathrm{cone}}(\kappa)^2 = 0$ hold identically for all $\kappa > 0$ (all cochain/Bianchi identities are preserved). The physical resonance shifts smoothly to the exact formula
  $$r_+(a; \kappa) = \frac{-7 + \sqrt{1 + 12\kappa\, a(a+2)}}{2}, \qquad \lambda_1(\kappa) = r_+(2; \kappa).$$
  The initial mode $x_1(\kappa)$ is the unique unit kernel vector of $M_2(\lambda_1(\kappa); \kappa)$ aligned smoothly with $x_1(1)$.
- **Honest geometric caveat:** This deformation is **non-geometric** for $\kappa \neq 1$, because the background cone $(\phi_0, *\phi_0)$ is torsion-free $G_2$ only at $\kappa = 1$. At $\kappa = 1$, $M_a(\lambda)$ has a 3-dimensional diffeomorphism gauge kernel (fixed to zero by minimum-norm SVD). For $\kappa \neq 1$, those 3 gauge singular values lift to $O(|\kappa - 1|)$, pinning the gauge modes to a finite $O(1)$ diffeomorphism shift (producing $|S_N|^{1/N} \approx 4.47$ vs $\approx 2.03$ in minimum-norm gauge at $\kappa = 1$) while keeping the full nonlinear system exactly consistent ($\mathrm{\max_wres} \sim 10^{-58}$).
- **$\kappa = 1$ sanity check:** At $\kappa = 1.0$, `(N=6, a=6)` gives $|u|/7 = 5.605616111047625\mathrm{e}{-01}$, matching `full_N100_modes.txt` with relative error `0.00e+00` and $\mathrm{\max_wres} = 2.26\mathrm{e}{-58}$.

### 1.2 $\delta\kappa$ sweep at $(28, 24)$ ($\kappa_* = 0.997544267278721125874984586104$)
| $\delta\kappa$ | $\Delta$ | $|\langle w_0, S\rangle|$ | $|S|$ | $|u|$ | $|\Delta|\,|u|$ | $\mathrm{\max_wres}$ |
|---|---|---|---|---|---|---|
| $10^{-4}$ | $+4.6655\mathrm{e}{-03}$ | $1.042132148310\mathrm{e}{+12}$ | $2.59548086\mathrm{e}{+17}$ | $4.47638485\mathrm{e}{+17}$ | $2.08844426\mathrm{e}{+15}$ | $1.16\mathrm{e}{-58}$ |
| $10^{-8}$ | $+4.6656\mathrm{e}{-07}$ | $2.036119757903\mathrm{e}{+10}$ | $2.59759920\mathrm{e}{+17}$ | $1.82595731\mathrm{e}{+18}$ | $8.51916071\mathrm{e}{+11}$ | $9.38\mathrm{e}{-59}$ |
| $10^{-12}$ | $+4.6656\mathrm{e}{-11}$ | $2.025892149021\mathrm{e}{+10}$ | $2.59759942\mathrm{e}{+17}$ | $1.87640478\mathrm{e}{+22}$ | $8.75452773\mathrm{e}{+11}$ | $2.11\mathrm{e}{-58}$ |
| $10^{-16}$ | $+4.6656\mathrm{e}{-15}$ | $2.025891126260\mathrm{e}{+10}$ | $2.59759942\mathrm{e}{+17}$ | $1.87641511\mathrm{e}{+26}$ | $8.75457591\mathrm{e}{+11}$ | $3.56\mathrm{e}{-54}$ |
| $10^{-20}$ | $+4.6656\mathrm{e}{-19}$ | $2.025891126158\mathrm{e}{+10}$ | $2.59759942\mathrm{e}{+17}$ | $1.87641511\mathrm{e}{+30}$ | $8.75457591\mathrm{e}{+11}$ | $2.08\mathrm{e}{-50}$ |
| $10^{-24}$ | $+4.6656\mathrm{e}{-23}$ | $2.025891126158\mathrm{e}{+10}$ | $2.59759942\mathrm{e}{+17}$ | $1.87641511\mathrm{e}{+34}$ | $8.75457591\mathrm{e}{+11}$ | $2.86\mathrm{e}{-46}$ |
| $10^{-28}$ | $+4.6656\mathrm{e}{-27}$ | $2.025891126158\mathrm{e}{+10}$ | $2.59759942\mathrm{e}{+17}$ | $1.87641511\mathrm{e}{+38}$ | $8.75457591\mathrm{e}{+11}$ | $2.54\mathrm{e}{-42}$ |
| $10^{-32}$ | $+4.6656\mathrm{e}{-31}$ | $2.025891126158\mathrm{e}{+10}$ | $2.59759942\mathrm{e}{+17}$ | $1.87641511\mathrm{e}{+42}$ | $8.75457591\mathrm{e}{+11}$ | $4.25\mathrm{e}{-38}$ |

### 1.3 Exponential decay of the $G_2$ residue floor across resonances $(7,6)$ to $(79,66)$
| $N$ | $a$ | $\kappa_*$ | $|\langle w_0, S_{\mathrm{res}}\rangle|$ | $|S_{\mathrm{res}}|$ | $|\langle w_0, S_{\mathrm{res}}\rangle|/|S_{\mathrm{res}}|$ | $|\mathrm{src}|^{1/N}$ | $|S|^{1/N}$ | $\mathrm{\max_wres}$ |
|---|---|---|---|---|---|---|---|---|
| 7 | 6 | $0.8722679$ | $5.786282\mathrm{e}{-01}$ | $4.580638\mathrm{e}{+03}$ | $1.263204\mathrm{e}{-04}$ | $0.9248$ | $3.3342$ | $8.10\mathrm{e}{-59}$ |
| 10 | 8 | $0.8695048$ | $3.019232\mathrm{e}{+01}$ | $6.235519\mathrm{e}{+05}$ | $4.841990\mathrm{e}{-05}$ | $1.4060$ | $3.7974$ | $8.28\mathrm{e}{-59}$ |
| 15 | 14 | $1.0454830$ | $2.328716\mathrm{e}{+03}$ | $3.496946\mathrm{e}{+08}$ | $6.659284\mathrm{e}{-06}$ | $1.6768$ | $3.7118$ | $8.21\mathrm{e}{-59}$ |
| 20 | 16 | $0.9253304$ | $3.482867\mathrm{e}{+07}$ | $3.731430\mathrm{e}{+12}$ | $9.333868\mathrm{e}{-06}$ | $2.3829$ | $4.2520$ | $8.48\mathrm{e}{-59}$ |
| 28 | 24 | $0.9975443$ | $2.025891\mathrm{e}{+10}$ | $2.597599\mathrm{e}{+17}$ | $7.799090\mathrm{e}{-08}$ | $2.3340$ | $4.1874$ | $9.38\mathrm{e}{-59}$ |
| 35 | 30 | $1.0053605$ | $1.369044\mathrm{e}{+15}$ | $9.634776\mathrm{e}{+21}$ | $1.420940\mathrm{e}{-07}$ | $2.7069$ | $4.2473$ | $9.94\mathrm{e}{-59}$ |
| 45 | 38 | $0.9990821$ | $1.102623\mathrm{e}{+21}$ | $5.322187\mathrm{e}{+28}$ | $2.071749\mathrm{e}{-08}$ | $2.9350$ | $4.3487$ | $1.02\mathrm{e}{-58}$ |
| 62 | 52 | $0.9997065$ | $3.687879\mathrm{e}{+31}$ | $1.104571\mathrm{e}{+40}$ | $3.338743\mathrm{e}{-09}$ | $3.2295$ | $4.4244$ | $1.24\mathrm{e}{-58}$ |
| **79** | **66** | **$1.0000422$** | **$5.265236\mathrm{e}{+41}$** | **$2.302554\mathrm{e}{+51}$** | **$2.286694\mathrm{e}{-10}$** | **$3.3738$** | **$4.4684$** | **$1.62\mathrm{e}{-57}$** |

Between $(62,52)$ and $(79,66)$ ($\Delta N = 17, \Delta a = 14$), $|S_{\mathrm{res}}|$ grows at incremental rate $4.626$ per order $N$ while $|\langle w_0, S_{\mathrm{res}}\rangle|$ grows at $3.956$ per order $N$, giving exponential relative decay $(3.956/4.626)^N \approx e^{-0.156 N} \approx e^{-0.190 a}$. This resolves Phase 19's open question for $G_2$: **the resonant pole in the full $G_2$ recursion is genuine (nonzero residue floor), not an algebraic cancellation identity.**

---

## 2. Root-cause mechanism of the exponentially small residue floor (`[V]`)

In the scalar PDE $(\partial_s+3)(\partial_s+4)u + \kappa\mathcal{L}_\theta(u+u^2) = 0$, three control experiments isolate the exact mechanism:

1. **Removing $c_a$ from the nonlinearity kills the cancellation (`[V]`):** For $[(\lambda+3)(\lambda+4)-\kappa c_a]u = u^2$ (semilinear without top-order angular derivatives on the RHS), $|\mathrm{src}_{\mathrm{res}}|/|u_{\mathrm{sm}}| = 1.3826$ at $(7,6)$, $4.2854$ at $(28,24)$, and $7.3554$ at $(45,38)$ — **zero exponential suppression**.
2. **Strictly local 2D elliptic PDE preserves the suppression (`[V]`):** Replacing $3a(a+2)$ by $3a^2$ (the local PDE $(\partial_s+3)(\partial_s+4)u - 3\kappa\partial_\theta^2(u+u^2) = 0$) reproduces the small floor ($|\mathrm{src}_{\mathrm{res}}|/|u_{\mathrm{sm}}| = 1.08\mathrm{e}{-03}$ at $(7,6)$ down to $2.14\mathrm{e}{-04}$ at $(45,26)$).
3. **Dominant-singularity cancellation vs. subdominant residual (`[V]`):** Because the PDE gives the exact mode relation
   $$\mathrm{src}_N^{(a)} = \left(\frac{(N\lambda_1+3)(N\lambda_1+4)}{\kappa c_a} - 1\right) u_N^{(a)},$$
   the dominant complex-$\tau$ singularity — identified by $[15/15]$ Padé at $\theta = \pi/4$ as $\tau = \pm 0.242477\,i$ ($1/|\tau| = 4.1241$) — cancels out of $\mathrm{src}_N^{(a)}$ at $N\lambda_1 = r_+(a)$. At $(28,24)$, individual convolution terms in $\mathrm{src}_{28}^{(24)}(\kappa_*)$ have $\sum|\text{terms}| = 6.9862\mathrm{e}{+13}$, yet they cancel to $+6.680183\mathrm{e}{+07}$ (cancellation ratio $9.5619\mathrm{e}{-07}$). Tracking $(28,24) \to (96,80)$ shows two distinct exponential growth rates:

| $(N, a)$ | $|\mathrm{src}_{\mathrm{res}}|$ | $|\mathrm{src}_{\mathrm{res}}|^{1/N}$ | inc. rate | $|u_{\mathrm{sm}}|$ | $|u_{\mathrm{sm}}|^{1/N}$ | inc. rate | $|\mathrm{src}_{\mathrm{res}}|/|u_{\mathrm{sm}}|$ |
|---|---|---|---|---|---|---|---|
| $(28,24)$ | $6.6802\mathrm{e}{+07}$ | $1.9031$ | — | $6.2031\mathrm{e}{+13}$ | $3.1088$ | — | $1.0769\mathrm{e}{-06}$ |
| $(45,38)$ | $6.5909\mathrm{e}{+14}$ | $2.1346$ | $2.5788$ | $4.3107\mathrm{e}{+23}$ | $3.3513$ | $3.7926$ | $1.5290\mathrm{e}{-09}$ |
| $(62,52)$ | $1.3041\mathrm{e}{+22}$ | $2.2735$ | $2.6866$ | $4.2209\mathrm{e}{+33}$ | $3.4861$ | $3.8699$ | $3.0896\mathrm{e}{-12}$ |
| $(79,66)$ | $3.8324\mathrm{e}{+29}$ | $2.3685$ | $2.7498$ | $4.8453\mathrm{e}{+43}$ | $3.5726$ | $3.9062$ | $7.9096\mathrm{e}{-15}$ |
| $(96,80)$ | $1.4769\mathrm{e}{+37}$ | $2.4388$ | $2.7940$ | $6.1144\mathrm{e}{+53}$ | $3.6331$ | $3.9281$ | $2.4155\mathrm{e}{-17}$ |

4. **Honest falsification of a naive real-axis elliptic BVP bound (`[V]`):** Direct Newton solution of the 2D elliptic BVP on $s \in [-5, 0]$ with $u^{(2)}(0) = A$ and $u^{(a)}(0) = 0$ ($a \ge 4$) converges to residual $1.3\mathrm{e}{-14}$ up to $A = 0.48$, where $\tau_{\mathrm{eff}} = 0.549495$ ($1/\tau_{\mathrm{eff}} = 1.8199$) and $\min u = -0.487588 > -0.5$ (strictly elliptic). Since $|\mathrm{src}_{\mathrm{res}}|^{1/N} = 2.4388$ (incremental $2.7940 > 1.8199$), real-interval elliptic existence does **not** directly bound $|\mathrm{src}_{\mathrm{res}}|^{1/N}$: real-axis boundedness does not prevent larger Taylor growth driven by closer complex-$\tau$ singularities.

---

## 3. Liouville-$\kappa$ divergence theorem and implications for Open Problem C

### 3.1 Numerical Liouville-$\kappa$ test (`[V]`)
Setting $\kappa_L = \kappa_*(15, 14) + 10^{-45}$ ($\Delta(15,14) = +2.308\mathrm{e}{-44}$) in the scalar PDE gives:
- $N = 14$: $\max_a |u_{14}^{(a)}| = 3.4024\mathrm{e}{+06}$, $(\max_a |u_{14}|)^{1/14} = 2.9279$.
- $N = 15$: $\max_a |u_{15}^{(a)}| = 2.2956\mathrm{e}{+49}$, $(\max_a |u_{15}|)^{1/15} = 1.9531\mathrm{e}{+03}$.
- $N = 30$: $\max_a |u_{30}^{(a)}| = 3.8038\mathrm{e}{+99}$, $(\max_a |u_{30}|)^{1/30} = 2.0861\mathrm{e}{+03}$.

### 3.2 Conditional Baire-category divergence theorem (`[P]`)
**Theorem (`[P]`, conditional on density of nonzero residue floors).** *Consider either the scalar PDE or the $\kappa$-deformed $G_2$ recursion on an open interval $J \subset (0, \infty)$. Suppose the set $\mathcal{R}_{\neq 0} = \{\kappa_*(N, a) \in J : N\lambda_1(\kappa_*) = r_+(a; \kappa_*)\,; \mathrm{res}_{N,a}(\kappa_*) \neq 0\}$ is dense in $J$. Then there exists a dense $G_\delta$ set of parameters $\kappa \in J$ for which the formal $c_a = 0$ power series has radius of convergence zero.*

*Proof.* For each integer $m \ge 1$, let $U_m = \{\kappa \in J : \exists\, (N,a) \text{ with } N \ge m \text{ and } |u_N^{(a)}(\kappa)|^{1/N} > m\}$. Because each $u_N^{(a)}(\kappa)$ is continuous away from the finitely many lower-order resonances $n \le N$, each $U_m$ is open in $J$. To see that $U_m$ is dense in $J$, let $I \subset J$ be any nonempty open subinterval. By hypothesis there exists $\kappa_* = \kappa_*(N, a) \in I$ with $N \ge m$ and nonzero residue $\mathrm{res}_{N,a}(\kappa_*) \neq 0$. Since $\mathrm{res}_{N,a}(\kappa)$ is continuous at $\kappa_*$, there exists $\delta > 0$ such that for $0 < |\kappa - \kappa_*| < \delta$, $|\mathrm{res}_{N,a}(\kappa)| \ge \frac{1}{2}|\mathrm{res}_{N,a}(\kappa_*)|$ while $|\Delta(N, a; \kappa)| \to 0$, so $|u_N^{(a)}(\kappa)| \sim c/|\Delta| \to \infty$; hence $|u_N^{(a)}(\kappa)|^{1/N} > m$ on a nonempty open subset of $I$. By the Baire category theorem, $\bigcap_{m=1}^\infty U_m$ is a dense $G_\delta$ subset of $J$ on which $\limsup_{N\toinfty} |u_N|^{1/N} = \infty$. $\square$

### 3.3 Exact remaining bottleneck for Open Problem C (`[OPEN]`)
Combined with our verification that every tested resonance in both the scalar PDE and full 64-digit $G_2$ has a strictly nonzero residue floor (`[V]`), Theorem 3.2 pins down what any proof of convergence at $\kappa = 1$ must do:
1. Purely geometric or elliptic arguments that do not distinguish Diophantine $\kappa = 1$ from Liouville $\kappa$ cannot prove convergence.
2. A convergence proof at $\kappa = 1$ must combine the Phase 19 Diophantine bound (`[P]`: $|\Delta(N, a)| \ge 384/(7931 N^3)$) with a multiscale / KAM / Eliasson–Gentile / renormalization bound controlling accumulated small-divisor chains using the derivative-cancellation structure of $\mathrm{src}_N^{(a)}$.

Open Problem C remains **`[OPEN]`**.

---

## 4. Phase 19 patches from independent audit (verdict: "AGREE IN SUBSTANCE WITH TWO MINOR FIXES")

### 4.1 Patch 1 — Diophantine proof, Step 3 (one-sentence clarification) [P]

Phase 19 Step 3 wrote: "$u \bmod 8$ depends only on $N \bmod 8$ ... Checking the eight classes $N \equiv 0,\dots,7 \pmod 8$ gives $(u,v)\bmod 8$ ...". Corrected statement:

> Because $u = (73N^2 - 49N)/2 + 15 - 3A^2$ and $v = 7N(N-1)/2$ are divided by 2, shifting $N \to N + 8$ shifts both $u$ and $v$ by $+4 \pmod 8$, so $(u, v) \bmod 8$ has period **16** in $N$, not 8 (e.g. $N = 0$ gives $(4, 0)$ while $N = 8$ gives $(0, 4)$); however, since $(u + 4)^2 \equiv u^2 \pmod 8$ for every integer $u$, the quantity $u^2 - v^2 \bmod 8$ **does** have period 8 in $N$ and is identically $0 \pmod 8$, so the conclusion $128 \mid I$ is unchanged.

The rest of the proof (Steps 1, 2, 4) and the bound $|N\lambda_1 - r_+(a)| \ge 384/(7931\,N^3)$ are unchanged [P].

Check [V] (verify_phase20_standalone.py, Part 5): over $0 \le N < 64$ and odd $1 \le A < 64$, $(u,v)\bmod 8$ is independent of odd $A$, has period 16 in $N$, and $N \to N+8$ shifts both components by $+4 \bmod 8$; $N=0$ gives $(4,0)$, $N=8$ gives $(0,4)$, $N=16$ gives $(4,0)$. The full list for $N = 0..15$ is $(4,0),(0,0),(5,7),(3,5),(2,2),(2,6),(3,1),(5,3),(0,4),(4,4),(1,3),(7,1),(6,6),(6,2),(7,5),(1,7)$. $u^2-v^2 \equiv 0 \pmod 8$ on every realised class and repeats with period 8. Direct check for $2 \le N < 130$, odd $5 \le A < 133$: $384 \nmid I$ in 0 cases, $I = 0$ in 0 cases.

### 4.2 Patch 2 — Borel-plane Padé table in 140-digit Decimal [V]

The Phase 19 Borel Hankel solve used float64 np.linalg.lstsq. Here the same system for the Borel transform $\sum c_N z^N/N!$ of LG, B11 and B66 (from sing_N145_metric.txt) is solved by Gaussian elimination with partial pivoting in decimal.Decimal at 140 digits, and the denominator roots are found with the Aberth–Ehrlich method in Decimal complex arithmetic (all polynomial residuals $< 10^{-20}$). Residues are $|P(z_0)/Q'(z_0)|$ in the Borel variable $z$. A pole is flagged as a Froissart (spurious pole–zero) artifact when its residue is $< 10^{-5}$; the LG [15/15] pole at 8.2115 has residue $9.10\mathrm{e}{-04}$ and is counted as genuine, matching the independent audit.

Nearest non-Froissart $|z|$ [V]:

| series | [15/15] | [25/25] | [35/35] | [45/45] | [55/55] |
|---|---|---|---|---|---|
| LG | 8.2115 | 16.5079 | 22.9412 | 29.8022 | **35.1974** |
| B11 | 10.9263 | 18.4339 | 25.5716 | 30.8299 | 28.8865 |
| B66 | 10.5651 | 18.1401 | 25.7309 | 29.8474 | 35.2891 |

Froissart poles found (filtered out of the table above) [V]:
- LG [35/35]: conjugate doublet $3.907146 \pm 14.115644\,i$, $|z| = 14.6464$, $|\text{residue}| = 7.359\mathrm{e}{-08}$.
- B11 [15/15]: $+4.3073$, $|\text{residue}| = 1.12\mathrm{e}{-09}$.
- B11 [45/45]: conjugate doublet $-19.1174 \pm 2.2469\,i$, $|z| = 19.2490$, $|\text{residue}| = 2.47\mathrm{e}{-13}$.

Comparison with independent 130-digit audit LG values [V]:

| LG order | this package | independent audit | difference |
|---|---|---|---|
| [15/15] | 8.2115 | 8.211 | +0.0005 |
| [25/25] | 16.5079 | 16.508 | −0.0001 |
| [35/35] | 22.9412 | 22.941 | +0.0002 |
| [45/45] | 29.8022 | 29.802 | +0.0002 |
| [55/55] | 35.1974 | 35.138 | **+0.0594** |

- The [15/15]–[45/45] values and the [35/35] Froissart doublet location (14.6464) agree with the independent audit.
- **Discrepancy 1, LG [55/55]:** this package gets 35.1974, while the independent audit reports 35.138. The value 35.1974 is stable when the working precision is changed from 60 to 140 to 220 digits, and the pole has a large residue ($1.78\mathrm{e}{+29}$), so it is not a Froissart artifact. The [55/55] system is very sensitive to the input coefficients: perturbing the stored LG coefficients by relative $10^{-25}$ moves this pole by up to about 0.05. The stored LG values carry about 25 significant digits, so differences in input rounding or in implementation could plausibly explain a shift of this size, but this is **not** established; the discrepancy is [OPEN] pending comparison of the exact inputs and conventions.
- **Discrepancy 2, doublet residue:** this package gets $|\text{residue}| = 7.359\mathrm{e}{-08}$ in $z$ (the residue in the scaled variable $w = z/35$ is $2.103\mathrm{e}{-09}$); the pole–zero distance of the doublet is $5.4\mathrm{e}{-13}$. None of these equals the independent audit's 4.77e-9, so the residue convention behind 4.77e-9 is not reproduced here [OPEN]. The classification of the doublet as Froissart is the same in both audits.
- Qualitative conclusion unchanged [V]: after removing Froissart artifacts, the nearest Borel-plane poles keep moving outward with the Padé order, consistent with an entire Borel transform.
