# SAM-3 $S^3 \times S^3$ $G_2$ Cone — Phase 19: Open Problem C — $(79,66)$ Dissection, Diophantine Bound, Residue-Floor Test

**Date:** Saturday, December 19, 2026 (America/Chicago, UTC-6)  
**Scope:** Direct attack on Open Problem C: convergence or divergence of the formal $c_a = 0$ pure-power-law $G_2$ series around the Bryant–Salamon / Brandhuber et al. cone tip. Phase 11 Theorem A is untouched.  
**Status convention:** `[P]` proved rigorously, `[V]` verified numerically to high precision, `[OPEN]` genuinely open.  
**Number policy:** Every computed number in this report is printed by `verify_phase19_standalone.py` (see `verify_phase19_standalone.log`). Analytic constants derived in the proofs are stated with their derivation.

---

## Executive summary

| Item | Status | Finding |
|---|---|---|
| 1. $(N=79,a=66)$ suppression | `[V]` | $\|T_{66}(79\lambda_1)\|_2 = 20457.91$ but $\|u\|/\|S\| = 0.003337$, a suppression of $6.1303\mathrm{e}{+}06$. The pole projection satisfies $|\langle w_0,S\rangle|/\|S\| = 6.380269\mathrm{e}{-06}$, so the pole piece $-(\sqrt{c_{66}}/\Delta)\langle w_0,S\rangle/\|S\| = +0.13040349$ is $O(1)$; the regular piece $-y_{\mathrm{bot}}^H D_{4,1}S/\|S\| = -0.12707696$ cancels a fraction $0.9745$ of it, leaving $+0.00332653$. |
| 2. Residue-floor mechanism (scalar elliptic model) | `[V]` | In the $\kappa$-tuned local 2D elliptic scalar PDE the pole at exact $(79,66)$ resonance is **genuine**: $\mathrm{src}_{79}^{(66)}$ falls to a nonzero floor $-3.83237603\mathrm{e}{+}29$ and $u_{79}^{(66)}$ then grows as $1/\Delta$. The floor is small relative to the smooth amplitude: $|\mathrm{src}_{\mathrm{res}}|/|u_{\mathrm{smooth}}| = 7.909551\mathrm{e}{-15}$ at $(79,66)$. Whether $G_2$ has the same nonzero-floor structure is `[OPEN]`. |
| 3. Diophantine bound | `[P]` | For all integers $N \ge 2$ and all even $a \ge 4$: $|N\lambda_1 - r_+(a)| \ge 384/(7931\,N^3) > 0.0484/N^3$. |
| 4. Majorant / Nash–Moser routes | `[P]` obstruction (Phases 12–13) / `[OPEN]` | Positive majorants diverge factorially (Phase 12–13). The Nash–Moser / Neumann-inversion gap is identified below, without a full proof. |
| 5. Borel / complex $\tau$-plane | `[V]` | Nearest Borel–Padé poles move outward with order (e.g. LG $[55/55]$: $39.34$), consistent with an entire Borel transform and $s=0$. $\tau$-plane poles cluster on the positive real axis near $+0.49$. |
| 6. Bonus checks | `[V]` | Re-centred Taylor expansion about $\tau=-0.30$ loses stability by $k=20$; $\tau_*$ stays `[OPEN]`. |

**Open Problem C remains `[OPEN]`.** No convergence proof and no divergence proof is claimed.

---

## 1. Dissection of $(N=79, a=66)$ `[V]`

Data: `pole_bracket_N86.txt` (64-digit source $S_N^{(a)}$ and solution $u_N^{(a)}$) and `geom_80d.txt`. Here $\Delta = N\lambda_1 - r_+(a)$, and $T_a(\lambda)$ is the linearized solution operator.

| $N$ | $a$ | $\Delta$ | $\|T_a\|_2$ | $1/\sigma_{\min}(M)$ | $\|u\|/\|S\|$ | $|\langle w_0,S\rangle|/\|S\|$ | $|\langle v_0,u\rangle|/\|u\|$ |
|---|---|---|---|---|---|---|---|
| 6 | 6 | +0.036161 | 332.35 | 27.6539 | 0.492986 | 1.694813e-03 | 0.995632 |
| 23 | 20 | -0.073380 | 494.62 | 13.6277 | 0.052153 | 3.199522e-04 | 0.984777 |
| 28 | 24 | +0.114505 | 378.36 | 8.7332 | 0.023737 | 3.690929e-04 | 0.911859 |
| 45 | 38 | +0.069677 | 969.65 | 14.3519 | 0.002276 | 1.300365e-04 | 0.753762 |
| 62 | 52 | +0.030879 | 2972.85 | 32.3848 | 0.006176 | 4.425823e-05 | 0.972858 |
| 77 | 66 | -2.854530 | 40.16 | 0.3503 | 0.002434 | 3.110920e-03 | 0.999000 |
| 78 | 66 | -1.430101 | 80.64 | 0.6993 | 0.002917 | 1.584529e-03 | 0.999728 |
| **79** | **66** | **-0.005672** | **20457.91** | **176.3132** | **0.003337** | **6.380269e-06** | **0.997778** |
| 80 | 66 | +1.418757 | 82.29 | 0.7048 | 0.003682 | 1.618336e-03 | 0.995145 |
| 81 | 66 | +2.843186 | 41.32 | 0.3517 | 0.003951 | 3.284681e-03 | 0.992458 |

Decomposition along the pole identity $\langle v_0,u_N\rangle = -(\sqrt{c_a}/\Delta)\langle w_0,S_N\rangle - y_{\mathrm{bot}}^H D_{4,1}S_N$ (identity checked on this bracket to max relative error $5.70\mathrm{e}{-10}$), normalized by $\|S_N\|$:

| $N$ | $\Delta$ | pole term | regular term | sum $=\langle v_0,u\rangle/\|S\|$ | $|$sum$|$/$|$pole$|$ |
|---|---|---|---|---|---|
| 77 | -2.854530 | +0.12633383 | -0.12390485 | +0.00242899 | 0.01923 |
| 78 | -1.430101 | +0.12843960 | -0.12552586 | +0.00291373 | 0.02269 |
| 79 | -0.005672 | +0.13040349 | -0.12707696 | +0.00332653 | 0.02551 |
| 80 | +1.418757 | +0.13222881 | -0.12856789 | +0.00366091 | 0.02769 |
| 81 | +2.843186 | +0.13392243 | -0.13000456 | +0.00391786 | 0.02925 |

Answers to the three candidate causes, for $(79,66)$:
- **(a) Orthogonality of the source to the left pole vector: yes, numerically** `[V]`. $|\langle w_0,S\rangle|/\|S\| = 6.380269\mathrm{e}{-06}$, and it scales proportionally to $\Delta$ across $N=77..81$ (e.g. $1.584529\mathrm{e}{-03}$ at $N=78$, $\Delta=-1.430101$). So the pole piece stays $O(1)$ instead of growing like $1/|\Delta|$.
- **(b) Angular decay:** at fixed $N=79$, $\|u_{79}^{(a)}\|$ falls steadily through $a=66$: ratio$(a/a{-}2)$ = $0.15507$ ($a=64$), $0.11303$ ($a=66$), $0.07804$ ($a=68$). At $N=96$ the profile is similarly smooth through $a^*=80$ ($0.13016$, $0.12254$, $0.12558$). At $N=62$ it is **not** smooth near $a^*=52$ ($2.10387$ at $a=50$, $0.29909$ at $a=52$) `[V]`. So angular decay alone does not explain the suppression at every near-resonance.
- **(c) Definition of the $20{,}458$ factor:** $20457.91$ is the operator norm $\|T_{66}(79\lambda_1)\|_2$; the inverse smallest non-gauge singular value of $M_{66}(79\lambda_1)$ is $176.3132$. The solution lies almost entirely along the pole direction ($|\langle v_0,u\rangle|/\|u\| = 0.997778$), so the smallness is in the source projection, not in the direction of $u$.
- A second cancellation then acts between the $O(1)$ pole piece and the regular piece (fraction $0.9745$). Both pieces vary smoothly with $N$, so this cancellation is a property of the smooth background, not of the resonance `[V]`.

## 2. Residue-floor mechanism in a scalar elliptic model `[V]`; transfer to $G_2$ `[OPEN]`

Model: $(\lambda+3)(\lambda+4)u - \kappa\,c_a u = \kappa\,c_a\,[u^2]$, $c_a = 3a(a+2)$, computed in 65-digit `Decimal` arithmetic, with $\kappa$ tuned to $\kappa_*$ where $79\lambda_1(\kappa_*) = r_+(66;\kappa_*)$: $\kappa_* = 1.000042171612706236626702713255$.

| $dk=\kappa-\kappa_*$ | $\Delta$ | $\mathrm{src}_{79}^{(66)}$ | $u_{79}^{(66)}$ | $\Delta\cdot u_{79}^{(66)}$ |
|---|---|---|---|---|
| 1e-4 | +1.3449e-02 | -1.12314883e+40 | -4.84525116e+43 | -6.51622451e+41 |
| 1e-8 | +1.3449e-06 | -1.14946260e+36 | -4.95868575e+43 | -6.66894333e+37 |
| 1e-12 | +1.3449e-10 | -1.15329726e+32 | -4.97522815e+43 | -6.69119124e+33 |
| 1e-16 | +1.3449e-14 | -3.94732252e+29 | -1.70284199e+45 | -2.29015456e+31 |
| 1e-20 | +1.3449e-18 | -3.83238752e+29 | -1.65326000e+49 | -2.22347166e+31 |
| 1e-24 | +1.3449e-22 | -3.83237603e+29 | -1.65325504e+53 | -2.22346499e+31 |
| 1e-36 | +1.3449e-34 | -3.83237603e+29 | -1.65325504e+65 | -2.22346499e+31 |

Reading `[V]`: down to $|\Delta| \sim 10^{-10}$ the source shrinks proportionally to $\Delta$ and $u$ stays near $-4.97\mathrm{e}{+}43$. Below $|\Delta| \sim 10^{-14}$ the source stops shrinking at the nonzero floor $-3.83237603\mathrm{e}{+}29$, and $u$ grows as $1/\Delta$. So in this model the apparent cancellation is an **exponentially small but nonzero** resonant residue, not an exact identity.

| $N$ | $a$ | $\kappa_*$ | $|\mathrm{src}_{\mathrm{res}}|$ | $|u_{\mathrm{smooth}}|$ | ratio |
|---|---|---|---|---|---|
| 7 | 6 | 0.8722679 | 2.510808e+02 | 2.516056e+04 | 9.979143e-03 |
| 10 | 8 | 0.8695048 | 7.915209e+04 | 1.592646e+07 | 4.969848e-03 |
| 15 | 14 | 1.0454830 | 3.998988e+04 | 3.541063e+06 | 1.129319e-02 |
| 20 | 16 | 0.9253304 | 2.061248e+04 | 5.572427e+09 | 3.699013e-06 |
| 28 | 24 | 0.9975443 | 6.680183e+07 | 6.203054e+13 | 1.076918e-06 |
| 35 | 30 | 1.0053605 | 2.841065e+10 | 3.442450e+17 | 8.253031e-08 |
| 45 | 38 | 0.9990821 | 6.590941e+14 | 4.310748e+23 | 1.528955e-09 |
| 62 | 52 | 0.9997065 | 1.304096e+22 | 4.220903e+33 | 3.089613e-12 |
| 79 | 66 | 1.0000422 | 3.832376e+29 | 4.845251e+43 | 7.909551e-15 |

From $(20,16)$ onward the ratio falls rapidly with $N$ `[V]`; the first three rows do not follow that trend. A clean exponential rate is not fitted here.

**Limits of this test, stated plainly:**
- $\kappa$ is a parameter of the scalar model. The $G_2$ problem has no such parameter, so $G_2$ cannot be tuned onto exact resonance. Whether the $G_2$ pole projection has a nonzero floor at exact resonance is `[OPEN]`. The degree-6 check in Section 5 is consistent with the zero sitting at $r_+(a)$, but it cannot resolve a floor below about $10^{-9}$.
- The statement that a Liouville-type $\kappa$ with super-exponentially small divisors would make the scalar series diverge is a heuristic extrapolation `[OPEN]`; it was not computed.

## 3. Diophantine lower bound `[P]`

**Theorem `[P]`.** *For every integer $N\ge 2$ and every even integer $a\ge 4$,* $|N\lambda_1 - r_+(a)| \ge 384/(7931\,N^3)$.

*Proof.* Let $A=a+1$ (odd, $\ge 5$), $P = N\sqrt{97} - 7(N-1)$, $Q=\sqrt{12A^2-11}$. Then $2(N\lambda_1 - r_+(a)) = P-Q$ and $P^2-Q^2 = U - V\sqrt{97}$ with integers $U = 146N^2-98N+60-12A^2$, $V = 14N(N-1) > 0$. Hence
$$2\Delta = \frac{I(N,A)}{(P+Q)\,(U+V\sqrt{97})},\qquad I(N,A)=U^2-97V^2\in\mathbb Z.$$
1. $I\ne 0$: otherwise $\sqrt{97}=|U|/V$ would be rational.
2. $3\mid I$: $U\equiv 2N(N-1)\equiv V \pmod 3$ and $97\equiv 1\pmod 3$.
3. $128\mid I$: $V = 28\cdot\tfrac{N(N-1)}2$ is divisible by $4$. For odd $A$, $A^2\equiv 1\pmod 8$, so $60-12A^2 \equiv 0 \pmod{16}$, and $146N^2-98N = 2N(73N-49)$ is divisible by $4$; hence $4\mid U$. Write $U=4u$, $V=4v$, so $I = 16(u^2-97v^2)$ and we need $8\mid(u^2-97v^2)$. Now $97\equiv 1\pmod 8$, and $u \bmod 8$ depends only on $N\bmod 8$ because changing $A$ among odd residues changes $A^2$ by a multiple of $8$ and $U$ by a multiple of $96$, hence $u$ by a multiple of $24$. Checking the eight classes $N\equiv 0,\dots,7\pmod 8$ gives $(u,v)\bmod 8$ equal to $(4,0),(0,0),(5,7),(3,5),(2,2),(2,6),(3,1),(5,3)$, and in every case $u^2-v^2\equiv 0\pmod 8$. Thus $128\mid I$, and with step 2, $384\mid I$, so $|I|\ge 384$.
4. If $|\Delta|\ge 1$ the claim is trivial. If $|\Delta|<1$: $P = N(\sqrt{97}-7)+7 < 6.349N$; $Q<P+2$ so $P+Q<13.698N$; $|U-V\sqrt{97}| = 2|\Delta|(P+Q)<2(P+Q)$, so $|U+V\sqrt{97}| < 2V\sqrt{97}+2(P+Q) < 289.47N^2$ for $N\ge 2$. Hence the denominator is $< 7931N^3$ and $|\Delta| \ge 384/(7931N^3) > 0.0484/N^3$. $\square$

Checks `[V]`: exhaustive residue check over a full period (N mod 128, odd A mod 128): 384 does not divide I in 0 cases; I = 0 in 0 cases (N>=2). Scan $N=2..20000$: min $|\Delta| / [384/(7931 N^3)] = 161.32$; min over $N$ of $N\cdot\min_a|\Delta(N,a)| = 0.216968$. The proved constant is $384/7931 = 0.048418$; the asymptotic constant is $0.122196$. The scan shows the bound is far from sharp on this range, and the data are consistent with a stronger $O(1/N)$ lower bound, which is **not** proved here `[OPEN]`.

## 4. Proof routes and the remaining gap

- **Positive majorants** `[P]` (Phases 12–13): the residue norm $\sqrt{c_a}\sim\sqrt3\,a$ and the bounded-step resonance chain make every norm-based positive majorant diverge factorially.
- **Fuchsian / Briot–Bouquet** `[P]` (Phases 12–13): not applicable, because link derivatives carry no factor of $\tau$ and $r_+(a)\to\infty$.
- **Self-detuning:** $r_+(a) = \sqrt3\,a + \beta + O(1/a)$ with $\beta = \sqrt3 - 7/2 = -1.767949 \ne 0$ `[P]` (expansion), so $2r_+(a)-r_+(2a)\to\beta\ne 0$: a resonant mode's square is detuned. This does not help against coupling to fixed low modes, which drives the resonance chain.
- **Nash–Moser / Neumann inversion:** the Diophantine bound makes $(DF(0))^{-1}$ lose only polynomially many derivatives. The gap `[OPEN]`: expanding $(DF(0)-D\mathcal N(u))^{-1}$ as a Neumann series multiplies resolvents whose norms grow like $O(N)$ along the resonance chain, and no bound controlling the signed sum of those products is known. Inverting $DF(u)$ as a 2D elliptic boundary-value problem needs outer data, which generically turns on $c_a\ne 0$ (Phase 18). This paragraph is a diagnosis, not a theorem.
- **Candidate route** `[OPEN]`: prove that the resonant component of the $G_2$ source is bounded by $e^{-\gamma N}$ times the smooth amplitude, uniformly in $a\sim cN$. Combined with the `[P]` bound $O(N^{-3})$, this would give convergence. No such estimate is proved.

## 5. Borel plane, complex $\tau$-plane, zero-offset `[V]`

Nearest $[M/M]$ Padé poles of the Borel transform $\sum c_N z^N/N!$ (min $|z|$):

| series | [15/15] | [25/25] | [35/35] | [45/45] | [55/55] |
|---|---|---|---|---|---|
| LG | 8.21 | 17.14 | 23.61 | 31.21 | 39.34 |
| B11 | 4.31 | 18.43 | 24.38 | 31.72 | 39.76 |
| B66 | 10.57 | 18.14 | 24.47 | 31.69 | 39.74 |

The nearest poles move outward roughly linearly with $M$, which is the Padé signature of an entire function and agrees with the Phase 18 Gevrey fit $s\approx 0$ `[V]`. This is evidence, not a proof of entireness.

$\tau$-plane Padé poles, 8 nearest (LG, B11, B66; $N\le 145$):
- LG [65/65]: +0.49250+0.00000i, +0.49664+0.00000i, +0.50440+0.00000i, +0.51635+0.00000i, +0.44237+0.27457i, +0.44237-0.27457i, +0.39047+0.34660i, +0.39047-0.34660i
- B11 [65/65]: +0.49465+0.00000i, +0.50057+0.00000i, +0.50976+0.00000i, +0.52286+0.00000i, +0.54105+0.00000i, +0.46616+0.31789i, +0.46616-0.31789i, +0.40302+0.39648i
- B66 [65/65]: +0.49363+0.00000i, +0.49966+0.00000i, +0.50874+0.00000i, +0.52164+0.00000i, +0.53953+0.00000i, +0.45270+0.33577i, +0.45270-0.33577i, +0.56477+0.00000i

The closest poles are real and positive, near $+0.49$, followed by further real poles, the standard Padé representation of a cut on the positive real axis `[V]`. The complex poles lie farther out and move with order, so no stable complex singularity closer than $\tau_0\approx +0.49154$ is seen. Individual modes $a=2,4,6,8$ ($N\le 100$) show the same pattern, with occasional order-dependent complex poles (e.g. $a=8$ [45/45]: $+0.45313\pm 0.08086\,i$, absent at [35/35]).

Zero $r_*(a)$ of $\langle w_0(a),S_N^{(a)}\rangle$ by interpolation degree:

| $a$ | deg 1 | deg 3 | deg 5 | deg 6 |
|---|---|---|---|---|
| 20 | 2.901e-03 | 2.937e-05 | 4.942e-07 | 5.489e-07 |
| 38 | 5.412e-04 | 1.326e-05 | 7.436e-07 | 1.609e-07 |
| 52 | 3.961e-04 | 4.072e-06 | 5.175e-09 | 6.885e-09 |
| 66 | 7.799e-05 | 9.942e-08 | 5.370e-09 | 6.726e-10 |

(Entries are $|r_*-r_+|$.) Degree 6 improves on degree 5 at $a=38$ and $a=66$ but not at $a=20$ or $a=52$ `[V]`. All values are consistent with $r_*=r_+(a)$ within interpolation error; they do not exclude a floor below about $10^{-9}$.

## 6. Bonus checks

Re-centred Taylor expansion of $B_{11}$ about $\tau_1=-0.30$: difference between coefficients computed from $N\le 145$ and from $N\le 125$:

| $k$ | 0 | 5 | 10 | 15 | 20 | 30 |
|---|---|---|---|---|---|---|
| difference | 5.47e-34 | 5.41e-23 | 1.73e-14 | 3.73e-07 | 1.25e+00 | 2.14e+11 |

The re-centred coefficients are reliable only up to about $k=15$ and are useless by $k=20$ `[V]`, so this route does not determine $\tau_*$ independently; $\tau_*$ stays `[OPEN]`.

Local existence with $c_a\ne 0$: Phase 11 Theorem A `[P]` gives local existence for the branch carrying decaying boundary modes $c_a r^{r_+(a)}$, via the vertical Mellin contour. The slice $c_a=0$ for all $a\ge 4$ is infinite-codimension (Phase 18) and is not covered `[OPEN]`.

## Verdict

Open Problem C is `[OPEN]`. Established: the $(79,66)$ suppression comes from the source projection vanishing proportionally to $\Delta$, followed by a cancellation with the regular term `[V]`; a scalar elliptic model shows this can coexist with a genuine, exponentially small nonzero resonant residue `[V]`; and $|N\lambda_1-r_+(a)|\ge 384/(7931N^3)$ `[P]`. Missing: a proof that the $G_2$ resonant source component is exponentially small for all $N$.
