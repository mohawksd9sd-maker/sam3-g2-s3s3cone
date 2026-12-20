# SAM-3 $S^3 \times S^3$ $G_2$ Cone — Phase 21: Open Problem C — Nonlinear Siegel–Bryuno Separation, Semilinear Convergence Proof, and Positive-Majorant Obstruction

**Date:** Sunday, December 20, 2026 (America/Chicago, UTC-6)  
**Scope:** Multiscale / Siegel–Bryuno small-divisor attack on Open Problem C (convergence of the formal $c_a = 0$ pure-power-law $G_2$ series around the Bryant–Salamon / Brandhuber et al. cone tip), starting from the 2D scalar model and mapping to full $G_2$. Phase 11 Theorem A is untouched.  
**Status convention:** `[P]` proved rigorously with no gaps, `[V]` verified numerically to high precision, `[OPEN]` genuinely open.  
**Number policy:** Every computed number and analytic constant check in this report is reproduced by `verify_phase21_standalone.py` (see `verify_phase21_standalone.log`).

---

## Executive summary

| Item | Status | Finding |
|---|---|---|
| 0. Audit check | `[V]` | Independent Phase 20 audit returned **"AGREE"** (Dec 20, 2026): integrity, hygiene, and reproducibility passed (8/8 SHA256SUMS, isolated rerun, 0-byte diff). Two small, non-blocking editorial cleanups for the v1.4.0 catalog are recorded in Section 6, and the analytic target is a bound on the resonant component of the full $G_2$ source. |
| 1. Attack A — Diophantine scan to $N = 10^7$ | `[V]` | Worst-case near-resonance over $2 \le N \le 10^7$, even $a \ge 4$: $(629040, 517320)$ with $|\Delta| = 1.0624\mathrm{e}{-07}$ and $N|\Delta| = 6.6829\mathrm{e}{-02}$. Empirical Diophantine exponent is $\mu = 1$ ($\min N^2|\Delta| = 1.3018$ at $N=6$ is never beaten up to $N = 10^7$). |
| 2. Lemma A — Homogeneous linear Diophantine bound | `[P]` | For all integers $n \ge 1$ and even $m \ge 2$: $|n\lambda_1 - \sqrt{3},m| \ge 96 / (2243,n^3) > 0.042799 / n^3$, via $I_0(n, 2k) = U_0^2 - 97V_0^2 = 192(12k^4 - 73k^2 n^2 + 12n^4) \ne 0$. |
| 3. Theorem 1 — Nonlinear Siegel–Bryuno Separation Lemma | `[P]` | For any $0 < \delta \le 1/4$, any $N_1 > N_2 \ge 2$, and any even $a_1, a_2 \ge 4$ with $|\Delta(N_1, a_1)| < \delta$ and $|\Delta(N_2, a_2)| < \delta$, we have $N_1 - N_2 \ge 0.21,\delta^{-1/6}$. |
| 4. Theorem 2 — Semilinear / Pure-Small-Divisor Convergence | `[P]` | Combining Theorem 1, Phase 19's bound, and Bryuno's tree-counting lemma proves **strictly positive radius of convergence $R > 0$ at $\kappa = 1$** for the semilinear control PDE $(\lambda+3)(\lambda+4)u - c_a u = [u^2]$ (and for the no-derivative-loss positive majorant $W_{\mathrm{no}N}$ keeping exact $1/|\Delta|$ small divisors). **Small divisors $1/|\Delta|$ alone are completely harmless at $\kappa = 1$.** |
| 5. Theorem 3 — Impossibility of Purely Positive Majorants | `[P]` | For the quasilinear 2D scalar PDE with $c_a$ on the RHS (both nonlocal $3a(a+2)$ and local $3a^2$), **every** purely positive tree majorant $W_N^{(a)}$ blows up factorially ($W_N \ge \frac{1}{2} c_0^{N-1} N!$, $R = 0$) — **even if all small divisors are removed by capping $|\Delta| \ge 1$** ($W_{\mathrm{cap}, N}^{1/N} \approx 0.23 N$). |
| 6. Attack C — Cancellation anatomy & Full $G_2$ lift | `[V]` | Cancellation in $\mathrm{src}_N^{(a)}$ is **global across all $k = 1,\dots,N-1$** (within-$k$: $0.825$; across-$k$: $4.40\mathrm{e}{-05}$ at nonlocal $(79,66)$ and $2.85\mathrm{e}{-03}$ at local $(70,60)$). Full $G_2$ satisfies $|T_{a_*(N)}(N\lambda_1)|_2 \ge 0.869,N$ across $N=2..100$ (matching $\sqrt{c_a}/|\Delta|$ within $2.78%$ for $N\ge 15$), confirming the exact same Theorem 3 obstruction. |
| 7. Open Problem C overall status | `[OPEN]` | Small divisors alone are solved (`[P]`). Closing convergence for the quasilinear scalar PDE and full $G_2$ at $\kappa = 1$ now reduces cleanly to a single remaining barrier: proving the global nonlinear cancellation of the $O(N)$ derivative factor along the resonant line $a \approx (\lambda_1/\sqrt{3}) N$. |

---

## 1. Attack A — Sharp Diophantine Structure of $|\Delta(N, a)|$ `[V]` / `[P]`

Recall $\lambda_1 = (-7 + \sqrt{97})/2 \approx 1.424428900898$ and $r_+(a) = (-7 + \sqrt{12(a+1)^2 - 11})/2 = \sqrt{3}(a+1) - \frac{7}{2} - \frac{11}{4\sqrt{3}(a+1)} + O(a^{-3})$. Thus
$$\Delta(N, a) = N\lambda_1 - r_+(a) = 2\sqrt{3}\left(\gamma N - \frac{a}{2} + \delta_0\right) + O(a^{-1}), \qquad \gamma = \frac{\lambda_1}{2\sqrt{3}} \approx 0.4111972047.$$

### 1.1 Empirical Diophantine scan to $N = 10^7$ `[V]`

Scanning all $2 \le N \le 10^7$ and even $a \ge 4$ in 128-bit IEEE quad precision (`attack_a_diophantine.c`, verified in 80-digit `Decimal` at the record hit):

| $N$ | $a$ | $|\Delta(N,a)|$ | $N|\Delta|$ | $N^2|\Delta|$ | $N^3|\Delta|$ | $|M(N,a)|$ |
|---:|---:|---:|---:|---:|---:|---:|
| 2 | 4 | $2.151142\mathrm{e}{+00}$ | $4.302\mathrm{e}{+00}$ | $8.605\mathrm{e}{+00}$ | $1.721\mathrm{e}{+01}$ | $2.254\mathrm{e}{+00}$ |
| 6 | 6 | $3.616126\mathrm{e}{-02}$ | $2.170\mathrm{e}{-01}$ | $1.302\mathrm{e}{+00}$ | $7.811\mathrm{e}{+00}$ | $1.655\mathrm{e}{+02}$ |
| 62 | 52 | $3.087870\mathrm{e}{-02}$ | $1.914\mathrm{e}{+00}$ | $1.187\mathrm{e}{+02}$ | $7.359\mathrm{e}{+03}$ | $1.486\mathrm{e}{+03}$ |
| 79 | 66 | $5.671725\mathrm{e}{-03}$ | $4.481\mathrm{e}{-01}$ | $3.540\mathrm{e}{+01}$ | $2.796\mathrm{e}{+03}$ | $1.023\mathrm{e}{+04}$ |
| 383 | 316 | $1.332670\mathrm{e}{-03}$ | $5.104\mathrm{e}{-01}$ | $1.955\mathrm{e}{+02}$ | $7.487\mathrm{e}{+04}$ | $2.060\mathrm{e}{+05}$ |
| 4009 | 3298 | $9.016610\mathrm{e}{-05}$ | $3.615\mathrm{e}{-01}$ | $1.449\mathrm{e}{+03}$ | $5.810\mathrm{e}{+06}$ | $3.169\mathrm{e}{+07}$ |
| 227797 | 187340 | $1.350088\mathrm{e}{-06}$ | $3.075\mathrm{e}{-01}$ | $7.006\mathrm{e}{+04}$ | $1.596\mathrm{e}{+10}$ | $1.202\mathrm{e}{+11}$ |
| 629040 | 517320 | $1.062400\mathrm{e}{-07}$ | $6.683\mathrm{e}{-02}$ | $4.204\mathrm{e}{+04}$ | $2.644\mathrm{e}{+10}$ | $4.217\mathrm{e}{+12}$ |

Summary over $2 \le N \le 10^7$:
- $\min |\Delta| = 1.0623996541\mathrm{e}{-07}$ (at $N=629040, a=517320$)
- $\min N|\Delta| = 6.6829187840\mathrm{e}{-02}$
- $\min N^2|\Delta| = 1.3018052133$ (at $N=6, a=6$; never beaten up to $N = 10^7$)
- $\min N^3|\Delta| = 7.8108312796$ (at $N=6, a=6$)
- Continued fraction of $\gamma = \lambda_1 / (2\sqrt{3})$: $[0, 2, 2, 3, 5, 1, 4, 12, 2, 29, 1, 4, 1, 18, 1, 10, 1, 1, 1, 10, 17, 1, 67, 2, 3, \dots]$, showing typical algebraic-number behavior (empirical exponent $\mu = 1$). Because $\gamma \in \mathbb{Q}(\sqrt{3}, \sqrt{97})$ has algebraic degree $4$, Phase 19's elementary $O(N^{-3})$ bound is the exact Liouville exponent ($d - 1 = 3$); as Theorem 2 below proves, $O(N^{-3})$ is already more than sufficient for Bryuno convergence.

### 1.2 Lemma A — Homogeneous Linear Diophantine Bound `[P]`

**Lemma A `[P]`.** *For every integer $n \ge 1$ and every even integer $m \ge 2$,*
$$|n\lambda_1 - \sqrt{3},m| \ge \frac{96}{2243,n^3} > \frac{0.042799}{n^3}.$$

*Proof.* If $|n\lambda_1 - \sqrt{3},m| \ge 1$, the bound holds trivially since $1 > 96/2243$. Assume $|n\lambda_1 - \sqrt{3},m| < 1$. Set $P_0 = 2n\lambda_1 = n(\sqrt{97}-7) > 0$ and $Q_0 = 2\sqrt{3},m > 0$, so $2(n\lambda_1 - \sqrt{3},m) = P_0 - Q_0$ and $|P_0 - Q_0| < 2$. Writing $m = 2k$ ($k \ge 1$),
$$P_0^2 - Q_0^2 = U_0 - V_0\sqrt{97}, \qquad U_0 = 146n^2 - 12m^2, \quad V_0 = 14n^2 > 0.$$
Multiplying numerator and denominator by $(P_0+Q_0)(U_0+V_0\sqrt{97})$ gives
$$2(n\lambda_1 - \sqrt{3},m) = \frac{I_0(n, 2k)}{(P_0+Q_0)(U_0+V_0\sqrt{97})}, \qquad I_0(n, 2k) = U_0^2 - 97V_0^2 = 192,(12k^4 - 73k^2n^2 + 12n^4).$$
The quadratic $12x^2 - 73x + 12$ has discriminant $73^2 - 576 = 4753 = 49\cdot 97$, which is not a square; hence $12k^4 - 73k^2n^2 + 12n^4 \ne 0$ for all $(n,k) \ne (0,0)$, so $|I_0(n, 2k)| \ge 192$.
For the denominator, $Q_0 < P_0 + 2$ implies $P_0 + Q_0 < 2P_0 + 2 \le (4\lambda_1 + 2)n < 7.70,n$. Also $|P_0^2 - Q_0^2| = |P_0-Q_0|(P_0+Q_0) < 2(4\lambda_1+2)n \le 2(4\lambda_1+2)n^2$, so
$$|U_0 + V_0\sqrt{97}| \le |P_0^2 - Q_0^2| + 2V_0\sqrt{97} < \bigl(2(4\lambda_1+2) + 28\sqrt{97}\bigr)n^2 < 291.2,n^2.$$
Since $(4\lambda_1+2)\bigl(2(4\lambda_1+2)+28\sqrt{97}\bigr) = 2241.2934 < 2243$, we obtain $2|n\lambda_1 - \sqrt{3},m| > 192/(2243,n^3)$, i.e., $|n\lambda_1 - \sqrt{3},m| \ge 96/(2243,n^3)$. $\square$

---

## 2. Attack B — Nonlinear Siegel–Bryuno Separation & Semilinear Convergence `[P]`

### 2.1 Theorem 1 — Nonlinear Siegel–Bryuno Separation Lemma `[P]`

**Theorem 1 `[P]`.** *Let $0 < \delta \le 1/4$. Suppose $N_1 > N_2 \ge 2$ and even $a_1, a_2 \ge 4$ satisfy $|\Delta(N_1, a_1)| < \delta$ and $|\Delta(N_2, a_2)| < \delta$. Then*
$$N_1 - N_2 \ge 0.21,\delta^{-1/6}.$$

*Proof.* Set $n = N_1 - N_2 \ge 1$, $A_j = a_j + 1 \ge 5$, and $m = a_1 - a_2 = A_1 - A_2 \in 2\mathbb{Z}$.
1. **Positivity of $m$:** $r_+(a_1) - r_+(a_2) > n\lambda_1 - 2\delta \ge \lambda_1 - 1/2 > 0.924 > 0$, so $a_1 > a_2$ and hence $m \ge 2$ is even.
2. **Nonlinear remainder bound:** Writing $r_+(a) = \sqrt{3},A - \frac{7}{2} - \frac{11}{2,D(A)}$ with $D(A) = \sqrt{12A^2-11} + 2\sqrt{3},A$, we have $r_+(a_1) - r_+(a_2) = \sqrt{3},m + E(A_1, A_2)$, where
$$0 < E(A_1, A_2) = \frac{11}{2},\frac{D(A_1) - D(A_2)}{D(A_1)D(A_2)}.$$
For all $A \ge 5$, $D'(A) = \frac{12A}{\sqrt{12A^2-11}} + 2\sqrt{3} \le \frac{60}{17} + 2\sqrt{3} < 7.00$ and $D(A) \ge (\frac{17}{5} + 2\sqrt{3})A > 6.864,A$. Thus $E(A_1, A_2) < \frac{11}{2}\frac{7.00,m}{6.864^2 A_1 A_2} < 0.82,m/(A_1 A_2)$.
From $|\Delta(N_j, a_j)| < 1/4$, $\sqrt{3},A_j > r_+(a_j) + \frac{7}{2} > N_j\lambda_1 + 3.25 > \lambda_1 N_j$, so $A_j > (\lambda_1/\sqrt{3})N_j$. Also $\sqrt{3},m < n\lambda_1 + 2\delta \le (\lambda_1 + 0.5)n$, so $m < \frac{\lambda_1+0.5}{\sqrt{3}}n$. Combining these yields
$$0 < E(A_1, A_2) < \frac{1.35,n}{N_1 N_2} < \frac{1.35,n}{N_2^2}.$$
3. **Case split:** By the triangle inequality and Lemma A ($c_{\mathrm{lin}} = 96/2243$),
$$\frac{c_{\mathrm{lin}}}{n^3} \le |n\lambda_1 - \sqrt{3},m| \le 2\delta + \frac{1.35,n}{N_2^2}.$$
Let $c_* = \sqrt{2.70 / c_{\mathrm{lin}}} \approx 7.9426$.
- **Case 1 ($N_2 \ge c_*,n^2$):** Then $1.35,n/N_2^2 \le c_{\mathrm{lin}}/(2n^3)$, so $2\delta \ge c_{\mathrm{lin}}/(2n^3)$, giving $n \ge (c_{\mathrm{lin}}/4)^{1/3}\delta^{-1/3} > 0.2203,\delta^{-1/3} > 0.21,\delta^{-1/6}$ (since $\delta \le 1/4$).
- **Case 2 ($N_2 < c_*,n^2$):** By Phase 19's proved Diophantine bound, $\delta > |\Delta(N_2, a_2)| \ge c_{19}/N_2^3$ ($c_{19} = 384/7931$), so $N_2 > (c_{19}/\delta)^{1/3}$. Thus $n > (N_2/c_*)^{1/2} > c_*^{-1/2} c_{19}^{1/6},\delta^{-1/6} > 0.2142,\delta^{-1/6} > 0.21,\delta^{-1/6}$.

In both cases, $N_1 - N_2 \ge 0.21,\delta^{-1/6}$. $\square$

*(Empirical check `[V]` over all 145 near-resonances with $|\Delta| < 0.05$ for $N \le 5000$: $\min (N_1 - N_2)\delta^{1/6} = 8.6890 \ge 0.21$.)*

### 2.2 Theorem 2 — Convergence of the Semilinear Control and Pure-Small-Divisor Majorant `[P]`

**Theorem 2 `[P]`.** *At $\kappa = 1$, the formal pure-power-law series $u(\tau,\theta) = \sum_{N\ge 1} \tau^N \sum_a u_N^{(a)}\cos(a\theta)$ of the semilinear control PDE $(\lambda+3)(\lambda+4)u - c_a u = [u^2]$ ($u_1^{(2)} = 1$, $c_a = 3a(a+2)$) — and its positive-term majorant $W_{\mathrm{semilin}, N}^{(a)}$ — has strictly positive radius of convergence $R_{\mathrm{semilin}} \ge e^{-539.01} > 0$. The same holds for any positive-term tree majorant whose node multiplier is bounded by $C / \min(1/4, |\Delta(N, a)|)$ (such as $W_{\mathrm{no}N}$).*

*Proof.* Expand $u_N^{(a)}$ over rooted binary trees $T$ with $N$ leaves ($a_{\mathrm{leaf}} = 2$, $a_v \in \{a_{v_1}+a_{v_2}, |a_{v_1}-a_{v_2}|\}$). Note $a_v = 2$ has $|\Delta(N_v, 2)| = (N_v - 1)\lambda_1 > 1.42$, so small divisors only occur for even $a_v \ge 4$. For each integer scale $k \ge 2$, set $L_k = 0.21\cdot 2^{k/6}$ and let $S_k(T)$ be the number of nodes $v \in T$ with $|\Delta(N_v, a_v)| < 2^{-k}$.

**Bryuno Counting Lemma (`[P]`):** For every binary tree $T$ of order $N \ge 1$ and every $k \ge 2$, $S_k(T) \le \max(0, 2N/L_k - 1)$.  
*Induction on $N$:*
- If $N < L_k$: for every $v \in T$, $N_v \le N < 0.21\cdot 2^{k/6} < (0.04841\cdot 2^k)^{1/3}$ (true for all $k \ge 2$), so Phase 19 gives $|\Delta(N_v, a_v)| > 2^{-k}$; hence $S_k(T) = 0$.
- If $N \ge L_k$: let $r$ be the root with child subtrees $T_1, T_2$ ($N_1 + N_2 = N$).
  - If $r$ is not of scale $\ge k$: $S_k(T) = S_k(T_1) + S_k(T_2) \le 2N/L_k - 1$ immediately from the induction hypothesis on $T_1, T_2$.
  - If $r$ is of scale $\ge k$: let $w_1,\dots,w_q$ be the highest descendants of $r$ of scale $\ge k$ (pairwise-disjoint subtrees with $\sum_{j=1}^q N_{w_j} \le N$). Then $S_k(T) = 1 + \sum_{j=1}^q S_k(T_{w_j})$.
    - If $q = 0$: $S_k(T) = 1 \le 2N/L_k - 1$.
    - If $q \ge 2$: $S_k(T) \le 1 + \sum_{j=1}^q (2N_{w_j}/L_k - 1) \le (1 - q) + 2N/L_k \le 2N/L_k - 1$.
    - If $q = 1$: $(r, w_1)$ is a nested pair of scale $\ge k$, so Theorem 1 gives $N - N_{w_1} \ge L_k$, i.e. $N_{w_1} \le N - L_k$. Hence $S_k(T) = 1 + S_k(T_{w_1}) \le 1 + (2N_{w_1}/L_k - 1) = 2N_{w_1}/L_k \le 2N/L_k - 2 < 2N/L_k - 1$.

Now for the semilinear multiplier, $|M_{\mathrm{no-}c_a}(N_v, a_v)| = [|\Delta(N_v, a_v)|(N_v\lambda_1 - r_-(a_v))]^{-1} \le |\Delta(N_v, a_v)|^{-1}$. Partitioning nodes into $|\Delta| \ge 1/4$ and scale $k \ge 2$ ($2^{-(k+1)} \le |\Delta| < 2^{-k}$, counted by $n_k(T) \le S_k(T) \le 2N/L_k$), every tree $T$ of order $N$ satisfies
$$\prod_{v \in T} |M_{\mathrm{no-}c_a}(N_v, a_v)| \le 4^{N-1} \prod_{k=2}^\infty (2^{k+1})^{S_k(T)} \le 4^N \exp\!\left(N,\frac{2\ln 2}{0.21}\sum_{k=2}^\infty (k+1)2^{-k/6}\right) = B^N,$$
with $\sum_{k=2}^\infty (k+1)2^{-k/6} = 81.2300032740$ and $\ln B = 537.6182$. Summing over the Catalan number $C_{N-1} \le 4^N$ of binary trees (each internal node's $\frac{1}{2}+\frac{1}{2}$ mode-sign weights sum to $1$) gives $\sum_a |u_N^{(a)}| \le (4B)^N$, so $R_{\mathrm{semilin}} \ge (4B)^{-1} = e^{-539.0045} > 0$. $\square$

### 2.3 Four-way majorant decomposition (`[V]`)

Numerical comparison up to $N = 120$ cleanly separates the small-divisor effect ($1/|\Delta|$) from the quasilinear derivative factor ($O(N)$):

| $N$ | Nonlocal $|u|^{1/N}$ | Nonlocal $W^{1/N}$ | Nonlocal $W_{\mathrm{cap}}^{1/N}$ ($|\Delta|\ge 1$) | Nonlocal $W_{\mathrm{no}N}^{1/N}$ (exact $1/|\Delta|$) | Semilinear $W^{1/N}$ (no $c_a$) |
|---:|---:|---:|---:|---:|---:|
| 10 | 2.26652 | 3.87066 | 3.61909 | 2.58696 | 0.053364 |
| 40 | 3.37533 | 13.04415 | 10.65617 | 4.30962 | 0.050922 |
| 79 | 3.68284 | 25.71140 | 19.05143 | 5.12559 | 0.054408 |
| 100 | 3.76266 | 31.23486 | 23.35364 | 5.11019 | 0.051802 |
| 120 | 3.81637 | 36.57181 | 27.44477 | 5.16423 | 0.051593 |

For the local 2D PDE ($c_a = 3a^2$) at $N = 120$: $|u|^{1/N} = 5.34353$, $W^{1/N} = 36.74514$, $W_{\mathrm{cap}}^{1/N} = 27.88438$ ($W_{\mathrm{cap}}^{1/N}/N = 0.23237$), and $W_{\mathrm{no}N}^{1/N} = 5.03838$ (bounded).

---

## 3. Theorem 3 — Impossibility of Purely Positive Majorants for the Quasilinear PDE `[P]`

**Theorem 3 `[P]`.** *For the quasilinear 2D scalar PDE with $c_a$ on the RHS (both nonlocal $c_a = 3a(a+2)$ and local $c_a = 3a^2$), the positive-term majorant $W_N^{(a)}$ — and even the no-small-divisor capped majorant $W_{\mathrm{cap}, N}^{(a)}$ obtained by replacing $|\Delta(N,a)|$ with $\max(|\Delta(N,a)|, 1)$ — has radius of convergence $R = 0$: specifically, there exists an active mode sequence $a_k \equiv 2k \pmod 4$ and a constant $c_0 > 0$ ($c_0 = 0.108798$ nonlocal, $c_0 = 0.069017$ local) such that*
$$W_N^{(a_N)} \ge W_{\mathrm{cap}, N}^{(a_N)} \ge \frac{1}{2},c_0^{N-1},N! \qquad \text{for all } N \ge 2.$$

*Proof.* Set $s = \lambda_1/\sqrt{3} \approx 0.822394 \in (0, 2)$. Define the active resonant walk recursively: $a_1 = 2$, and for $k \ge 2$, choose $a_k \in \{a_{k-1} + 2, |a_{k-1} - 2|\}$ (restricted to $a_k \ge 2$) minimizing $|a_k - s k|$.
- By induction on $k \ge 3$, $|a_k - sk| \le 2$ (at $k = 2$, $a_2 = 4$ gives $|4 - 2s| = 2.3552$; for $k \ge 3$, if $x = a_{k-1} - s(k-1) \in [-2, 2]$, then $\min(|x + 2 - s|, |x - 2 - s|) \le 2$, and whenever $a_{k-1} = 2$ we have $sk \ge 3s > 2.46$, so the step is upward to $a_k = 4 \ge 2$). Moreover $a_k \equiv 2k \pmod 4$ at every step.
- Along this walk, $|\Delta(k, a_k)|$ is uniformly bounded ($O(1)$), while $c_{a_k} = \Theta(k^2)$ and $k\lambda_1 - r_-(a_k) = \Theta(k)$; hence $|M_{\mathrm{cap}}(k, a_k)| = c_{a_k}/[\max(|\Delta(k,a_k)|, 1)(k\lambda_1 - r_-(a_k))] \ge c_0,k$ for all $k \ge 2$.
- At every step $k \ge 2$, the convolution for mode $a_k$ contains the positive contribution from $(k-1, a_{k-1}) \times (1, 2)$ (twice for $k \ge 3$, weight $2\cdot\frac{1}{2} = 1$; once for $k = 2$, weight $\frac{1}{2}$). By induction, $W_{\mathrm{cap}, N}^{(a_N)} \ge \frac{1}{2}\prod_{k=2}^N |M_{\mathrm{cap}}(k, a_k)| \ge \frac{1}{2},c_0^{N-1},N!$. By Stirling's formula, $(W_{\mathrm{cap}, N}^{(a_N)})^{1/N} \ge (c_0/e)N(1 - o(1)) \to \infty$, so $R = 0$. $\square$

---

## 4. Attack C — Cancellation Anatomy & Full $G_2$ Lift `[V]`

### 4.1 Convolution cancellation anatomy `[V]`

Because Theorem 3 rules out all purely positive majorants even without small divisors, convergence of the actual signed series $u_N^{(a)}$ relies on sign cancellation inside $\mathrm{src}_N^{(a)} = \sum_{k=1}^{N-1} \mathrm{src}_{N,k}^{(a)}$. Decomposing the cancellation into within-$k$ vs. across-$k$:

- **Nonlocal $(79, 66)$:** $\mathrm{src} = +4.895336\mathrm{e}{+39}$, $\sum |\text{terms}| = 1.347042\mathrm{e}{+44}$; within-$k$ ratio $\sum_k |\mathrm{src}_k|/\sum|\text{terms}| = 0.8251$, across-$k$ ratio $|\mathrm{src}|/\sum_k |\mathrm{src}_k| = 4.4044\mathrm{e}{-05}$.
- **Local $(70, 60)$** (where $|\Delta| = 0.714$ is $O(1)$, not small): $\mathrm{src} = -1.490975\mathrm{e}{+46}$, $\sum |\text{terms}| = 6.326412\mathrm{e}{+48}$; within-$k$ ratio $= 0.8279$, across-$k$ ratio $= 2.8468\mathrm{e}{-03}$.

In both cases, partial sums $\sum_{k=1}^{K}$ remain $O(\max_k |\mathrm{src}_k|)$ until $K \approx N/2$. The cancellation is therefore **global across all orders $k = 1,\dots,N-1$**, not a finite-order local Eliasson bubble cancellation.

### 4.2 Full $G_2$ linear operator norm along the resonant line `[V]`

Computing $|T_{a_*(N)}(N\lambda_1)|_2$ directly from `geom_80d.txt` across $2 \le N \le 100$ (where $a_*(N) \ge 4$ is the nearest even mode to $N\lambda_1/\sqrt{3} - 1$):

| $N$ | $a_*$ | $|\Delta|$ | $|T_{a_*}|_2$ | $\sqrt{c_{a_*}}/|\Delta|$ | ratio | $(\prod_{k=2}^N |T|_2)^{1/N}$ | $(\prod_{k=2}^N |T_{\mathrm{cap}}|_2)^{1/N}$ |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 6 | 6 | $3.616\mathrm{e}{-02}$ | $3.323\mathrm{e}{+02}$ | $3.318\mathrm{e}{+02}$ | 1.0015 | 10.523 | 5.403 |
| 15 | 14 | $1.061\mathrm{e}{+00}$ | $2.394\mathrm{e}{+01}$ | $2.442\mathrm{e}{+01}$ | 0.9800 | 17.063 | 10.552 |
| 28 | 24 | $1.145\mathrm{e}{-01}$ | $3.784\mathrm{e}{+02}$ | $3.779\mathrm{e}{+02}$ | 1.0013 | 30.288 | 17.246 |
| 45 | 38 | $6.968\mathrm{e}{-02}$ | $9.696\mathrm{e}{+02}$ | $9.691\mathrm{e}{+02}$ | 1.0005 | 44.688 | 25.574 |
| 62 | 52 | $3.088\mathrm{e}{-02}$ | $2.973\mathrm{e}{+03}$ | $2.972\mathrm{e}{+03}$ | 1.0002 | 59.420 | 33.770 |
| 79 | 66 | $5.672\mathrm{e}{-03}$ | $2.046\mathrm{e}{+04}$ | $2.046\mathrm{e}{+04}$ | 1.0000 | 75.521 | 41.901 |
| 100 | 84 | $1.272\mathrm{e}{+00}$ | $1.152\mathrm{e}{+02}$ | $1.157\mathrm{e}{+02}$ | 0.9957 | 91.463 | 51.844 |

Across all $2 \le N \le 100$, $\min |T_{\mathrm{cap}}|_2 / N = 0.869144$ and $|T_{a_*}|_2$ matches $\sqrt{c_{a_*}}/|\Delta|$ to within $2.78%$ for all $N \ge 15$. Thus full $G_2$ has the **exact same $O(N/|\Delta|)$ resonant derivative factor** and the exact same Theorem 3 positive-majorant obstruction as the 2D scalar model.

---

## 5. Honest Assessment of Open Problem C `[OPEN]`

Phase 21 splits Open Problem C cleanly into two halves:
1. **Small divisors $1/|\Delta(N, a)|$ at $\kappa = 1$ — SOLVED `[P]`:** Theorems 1 and 2 prove rigorously that the nonlinear spectrum $N\lambda_1 - r_+(a)$ satisfies a power-law Siegel–Bryuno separation lemma ($N_1 - N_2 \ge 0.21,\delta^{-1/6}$), so small divisors alone cannot cause divergence at $\kappa = 1$.
2. **Quasilinear $O(N)$ derivative factor on the resonant line — `[OPEN]`:** Theorem 3 proves that any naive positive-term tree majorant diverges factorially ($N!$) even with all small divisors removed, because of the $O(N)$ derivative factor along $a \approx (\lambda_1/\sqrt{3})N$. In the actual PDE, global across-$k$ nonlinear cancellation suppresses this $O(N)$ factor (and cancels $1/|\Delta|$ down to the exponentially small Phase 20 residue floor). Proving convergence at $\kappa = 1$ therefore requires a **quasilinear KAM / Nash–Moser / holomorphic normal-form** scheme that removes the $O(N)$ derivative loss at every scale while applying Theorem 1's separation lemma to the remaining $1/|\Delta|$ small divisors.

Open Problem C remains **`[OPEN]`**.


---

## 6. Phase 20 editorial cleanups from independent audit (verdict: "AGREE", Dec 20, 2026) — errata for the v1.4.0 catalog

These are two small, non-blocking wording cleanups to the Phase 20 report. Neither changes any Phase 20 result or label. The Phase 20 files themselves are left unchanged here; these notes are recorded for the v1.4.0 catalog.

### 6.1 Phase 20 Theorem 3.2 (Baire-category proof) — cleanup 1

Phase 20 wrote: "By the Baire category theorem, $\bigcap_{m=1}^\infty U_m$ is a dense $G_\delta$ subset of $J$ ..." Corrected statement:

> Let $\mathcal{R}$ be the countable set of all exact resonant values $\kappa_*(n, b)$ at which the formal series has a zero divisor and is therefore undefined. The dense $G_\delta$ set in the conclusion is $\left(\bigcap_{m=1}^\infty U_m\right) \cap (J \setminus \mathcal{R})$, which consists strictly of non-resonant $\kappa$ where the formal series is well-defined at every order and has radius of convergence zero. (Removing the countable set $\mathcal{R}$ preserves density and the $G_\delta$ property in $J$.) In the density step, only finitely many resonances with $N < m$ lie in any compact subinterval of $I$, which is why density of $\mathcal{R}_{\neq 0}$ supplies a nonzero-residue resonance with $N \ge m$ inside $I$ after deleting the finitely many lower-order resonances.

Status unchanged: `[P]` conditional on density of nonzero residue floors.

### 6.2 Phase 20 Section 4.2 (B11 Borel Padé) — cleanup 2

Phase 20 Section 4.2 ended: "after removing Froissart artifacts, the nearest Borel-plane poles keep moving outward with the Padé order, consistent with an entire Borel transform." Softened wording:

> After removing Froissart artifacts, the nearest non-Froissart Borel-plane poles of $LG$ and $B66$ move strictly outward with the Padé order, while $B11$ shows an overall outward trend ($10.9$ to $28.9$–$30.8$) with a slight dip at $[55/55]$ ($28.8865$ vs $30.8299$ at $[45/45]$). This is consistent with an entire Borel transform.

Status unchanged: `[V]`; the two Phase 20 numerical mismatches with the independent audit (LG [55/55], [35/35] doublet residue) remain `[OPEN]` as stated in Phase 20.
