# 03 — Theorem R on S³×S³: the genuine indicial roots at λ > 0 are exactly the γ-roots

*Shawn Dykes (originator, SAM-3). License: CC-BY-4.0.* Code: `checks/s3s3_engine.py`, `checks/s3s3_exact_lemmaR.py` → `results/s3s3_exact_lemmaR.json`.

## 1. Statement
**Theorem 3.1 [P].** For every SU(2)³ sector W (Casimir c) and every real λ > 0, dim ker M(λ) = (n₀ + n₁) + g·[(λ+3)(λ+4) = c], where n₀ + n₁ is the dimension of the injective gauge image and g = n₂ − 2n₁ for W not in {(0,0,0)} ∪ the adjoint orbit (c = 12). In those exceptional sectors there is no positive γ-root, so the genuine excess is 0 for all λ > 0.

## 2. Exact inputs [P]
`results/s3s3_exact_lemmaR.json`: the 18 identity records E0–E6 of [CP3Release, docs 03–05] hold verbatim on S³×S³ with λ a free symbol, and each has a control (one coefficient perturbed, or a non-vanishing part) that fails; `all_ok` is true. They cover: gauge forms lie in ker M(λ) (E0); the slice operator on primitive (1,1)-forms Ω₀ (E1–E2); the gauge slice map T (E3); L := d*P₀d = ½Cas + S − ½dd* + (1/6)J dd* J⁻¹ (E4); the operator on Λ²₆ (E5); and the family-(c) rows (E6).

The sector-dependent consequences: L = 2c/3 − 4 on J df (zero only if c = 6, which never occurs) and L = ½c − 2 ± √(c+4) on E± (zero only on E₋ with c = 12), so L is invertible on coclosed 1-forms outside the exceptional sectors, and L > 0 on E₊ for every c > 0.

## 3. Proof
The proof of [CP3Release, doc 03, Theorem 3.1] applies word for word: it uses only E0–E5, (I1)–(I3), diagonalisability of S, Λ²m = ℝω ⊕ Λ²₆ ⊕ Ω₀ with Λ²₆ ≅ m as H-modules (H ⊂ SU(3)), and the count g = (n₂ − n₁ − n₀) − (n₁ − n₀) from surjectivity of d* : Ω₀ → coclosed 1-forms (L invertible). Case 1 (T invertible) gives excess g at a γ-root and 0 otherwise; Case 2 (T-singular rate c = 4(λ+1)(λ+3)) gives excess |E₋| − |E₊| = 0. The two conditions meet only at λ ∈ {0, −3}.

*Exceptional sectors.* In (0,0,0) there are no 1-forms, so δ = d*γ = 0 and T reduces to its ω-block λ + 3 ≠ 0; the Ω₀-part gives (λ+3)(λ+4)γ = 0, so γ = 0 for λ > 0. For c = 12 (the orbit of (2,0,0)): T is singular only where 12 = 4(λ+1)(λ+3), i.e. at λ = 0, so Case 1 applies for every λ > 0. On coclosed 1-forms S + 2λ + 6 equals 2λ + 2 on J df, 2λ + 8 on E₊ and 2λ > 0 on E₋ (where S = −2 − √16 = −6), so δ = 0. Then ((λ+3)(λ+4) − 12)γ = 0 with (λ+3)(λ+4) > 12 for λ > 0 forces γ = 0. Hence the genuine excess is 0 in both exceptional cases for every λ > 0. ∎

## 4. Remarks
- **3.2 (what is used).** Only E0–E5 and (I1)–(I3). No literature input on the cone enters Theorem R.
- **3.3 (checks [C]).** At each sector's γ-root and T-singular rate (doc 07 §2) the numerical excess and kernel jump equal the prediction in every pair computed; on S³×S³ the T-singular rates are non-integers in small sectors, so Case 2 is tested directly.
