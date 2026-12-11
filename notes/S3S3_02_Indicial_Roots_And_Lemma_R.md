# SAM-3 S3S3-02 — Step 2: indicial roots on C(S³×S³): closed-form root pattern, multiplicity rule, and Lemma R

*Historical working note (11 Dec 2026), kept as the record. The checked statements and every final count are in `docs/`; where this note and a doc differ, the doc is the checked version. References: CP3-nn are notes of the CP³ release [CP3Release]; doc 06 and doc 08 are docs of the flag-cone release [FlagRelease]; docs 165 and 166 are earlier exploratory SAM-3 notes that are not part of this package.*

Originator: **Shawn Dykes** (SAM-3). Date: Friday, Dec 11, 2026. No complete G₂ metric or gluing is claimed. Files: `results/s3s3_exact_lemmaR.json`, `results/s3s3_reptheory.json`, `results/s3s3_pencil_int.json`, `results/s3s3_pencil_gamma.json`, `results/s3s3_pencil_seed.json` (logs in results/).

## 1. Link spectrum [P]
(Y) holds on S³×S³ (S3S3-01 §2), and the CP3-03 argument uses only (I1)–(I3) and general NK facts. So on every SU(2)³ sector with Casimir c:
- 1-forms: S = 0 on df, −4 on J df, and −2 ± √(c+4) on E± (J swaps E₊ and E₋).
- Coclosed 1-forms have Δ-spectrum {c+4 on J df} ∪ {c+2 ± √(c+4)}.
- Coclosed 2-forms have spectrum contained in {c} ∪ {c+7 ± √(4c+25)} ∪ {ν+2}.

Here c = (3/2)[a(a+2)+b(b+2)+c(c+2)] (S3S3-01 §3). Exceptional sectors, as on CP³:
- (0,0,0), with no 1-forms;
- the adjoint orbit (2,0,0), (0,2,0), (0,0,2), with c = 12. There the Killing fields sit at c+2−√(c+4) = 10 = 2·Ric, and L = d*P₀d vanishes on E₋.
- c = 6 never occurs, since a(a+2) takes the values 0, 3, 8, 15, …

## 2. Lemma R on S³×S³ [P]
**Statement.** For every SU(2)³ sector and every λ > 0, the genuine excess of M(λ) is g·[(λ+3)(λ+4) = c], with **g = n₂ − 2n₁** (c ≠ 0, 12). In the exceptional sectors there is no positive genuine root.

**Proof.** The CP3-07 proof applies word for word, because every identity it uses (E0–E6) holds verbatim on S³×S³ (`s3s3_exact_lemmaR.json`, all true). The only sector-dependent inputs are:
- (Y), proven above;
- invertibility of L on coclosed 1-forms: L = 2c/3 − 4 on J df (zero only if c = 6, which never occurs) and ½c + S on E (zero only on E₋ when c = 12);
- the facts that T-singular rates c = 4(λ+1)(λ+3) and γ-roots meet only at λ = 0, −3, and that |E₊| = |E₋|.

For c = 12, (λ+3)(λ+4) = 12 and 4(λ+1)(λ+3) = 12 both give λ = 0, so neither case arises for λ > 0. The count g = (n₂ − n₁ − n₀) − (n₁ − n₀) uses Λ²m = Λ²₁ ⊕ Λ²₆ ⊕ Ω₀ with Λ²₆ ≅ m as H-modules (H ⊂ SU(3)) and surjectivity of d* : Ω₀ → coclosed 1-forms (L invertible).

**Multiplicity pattern** (exact table of 204 sorted sectors with a+b+c ≤ 16, `sectors_sorted_a_ge_b_ge_c`): in the 204 sorted sectors a ≥ b ≥ c₃ with a+b+c₃ ≤ 16, g = n₂ − 2n₁ is not defined in (0,0,0) and (2,0,0), nor in the sectors with n₀ = n₁ = n₂ = 0 (see docs/02 §3); on every other sector it takes the values 0, 1, 2, 3. By Hom vector:

| [n₀, n₁, n₂, n₃] | g | number of sectors |
|---|---|---|
| [1, 6, 15, 20] | 3 | 4 |
| [1, 6, 14, 18], [1, 4, 10, 14] | 2 | 6, 9 |
| [1, 6, 13, 16], [1, 4, 9, 12], [1, 2, 5, 8], [0, 2, 5, 6], [0, 0, 1, 2] | 1 | 5, 6, 7, 12, 16 |
| [1, 6, 12, 14], [1, 4, 8, 10], [1, 2, 4, 6], [0, 2, 4, 4] | 0 | 1, 1, 1, 7 |

g > 0 in 65 of the 204 sectors.

## 3. Closed-form root pattern [P]
Genuine positive roots: **λ = (−7 + √(1 + 6[a(a+2)+b(b+2)+c(c+2)]))/2** in sectors with g > 0. The lowest (`lowest_genuine_roots`):

| λ | sector | g |
|---|---|---|
| 1.424429 | (2,2,0) | 1 |
| 2.520797 | (4,0,0) | 1 |
| 2.764982 | (3,2,1) | 1 |
| 3.226812 | (3,3,0), (4,1,1) | 1 each |
| 4.066373 | (3,3,2), (5,1,0) | 1 each |
| 4.262087 | (4,2,2) | 2 |
| 4.452987 | (4,3,1) | 1 |
| 4.821658 | (5,2,1) | 1 |
| 5.0 | (4,4,0) | 1 |

These are exactly the doc 165 candidate rates that sit on the γ-branch: 1.424429 (2,2,0), 2.520797 (4,0,0), 2.764982 (3,2,1), 3.226812 (3,3,0), (4,1,1). The other doc 165 candidates (1, 1.405125, 2, 2.567764, 2.720153, 3, 3.324555, 3.557439, 4) are therefore **not** genuine roots: Lemma R gives excess 0 there. (Doc 165's entries for (2,2,2) at 3.324555 and 4, and for (4,1,1) at 4, are off the γ-branch, so they are not genuine either; (2,2,2) has g = 0 in any case.)

**Integer resonances.** (k+3)(k+4) = c ⇔ x² + y² + z² = (2/3)(k+3)(k+4) + 3 with (x,y,z) = (a+1, b+1, c+1). This needs k ≡ 0 or 2 (mod 3). With g > 0 and k ≤ 60 (`integer_resonances_with_g_pos_k_le_60`):
- (k, sector, g) = (5, (4,4,0), 1), (9, (6,6,2), 1), (9, (8,4,0), 1), (12, (8,8,0), 1), (17, (10,8,8), 3), (20, (12,10,8), 3), (20, (14,10,4), 2), …
- 42 entries in total up to k = 60.

## 4. Numerical checks [C]
- **Integer rates k = 1..6** in all 93 sectors with a+b+c even and ≤ 12 (sorted, plus all orderings for a+b+c ≤ 6; 78 carry forms): exact n_k = numerical Hom dims everywhere, and excess = kernel jump = prediction everywhere, H_ii true, no grey zone (`s3s3_pencil_int.json`, `all_as_predicted: true`). The only nonzero excess is (4,4,0) at k = 5, excess 1, as predicted, and the same jump doc 166 saw. The adjoint sectors (2,0,0) etc. have no jump at k = 1 (doc 166's finding, now explained: c = 12 gives no positive root).
- **Each sector's own γ-root and T-singular rate** (`s3s3_pencil_gamma.json`): see S3S3-04 §3 for the numbers.
