# SAM-3 S3S3-03 — Step 3: is there a rate-1 mode on C(S³×S³), which sectors does the first genuine mode reach, and the analogue of w-parity

*Historical working note (11 Dec 2026), kept as the record. The checked statements and every final count are in `docs/`; where this note and a doc differ, the doc is the checked version. References: CP3-nn are notes of the CP³ release [CP3Release]; doc 06 and doc 08 are docs of the flag-cone release [FlagRelease]; docs 165 and 166 are earlier exploratory SAM-3 notes that are not part of this package.*

Originator: **Shawn Dykes** (SAM-3). Date: Friday, Dec 11, 2026. No complete G₂ metric or gluing is claimed. A negative result means "not found within the framework tested".

## 1. There is no genuine rate-1 mode on C(S³×S³) [P]
By Lemma R (S3S3-02), a genuine root at λ = 1 needs (1+3)(1+4) = 20 = c = (3/2)[a(a+2)+b(b+2)+c(c+2)], i.e. a(a+2)+b(b+2)+c(c+2) = 40/3, which is not an integer (`rate1_possible: false`). So no SU(2)³ sector has a genuine rate-1 indicial root.
- This proves doc 166's numerical finding: the (2,0,0) triplet is closed and coclosed (coclosed 2-form eigenvalue 20 on the f/Y branches) but has no pencil kernel jump at rate 1.
- More generally, integer genuine rates need k ≡ 0 or 2 (mod 3). The first one is k = 5 in (4,4,0) (S3S3-02 §3).
- So the CP³ seed (rate 1, the (0,2) sector) has **no analogue at rate 1** on S³×S³.

## 2. The first genuine mode and its seed rate [P]
The lowest genuine positive root is **λ₁ = (−7 + √97)/2 = 1.424429** in the S₃-orbit (2,2,0), (2,0,2), (0,2,2), with g = 1 in each (`lowest_genuine_roots`). Since 97 is not a square, λ₁ is irrational, like the flag-cone rate 2.178908 (whose γ-equation (λ+3)(λ+4) = 32 is the same form).
- Numerically [C], the pencil in (2,2,0) has kernel jump 1 and excess 1 at λ₁ (`s3s3_pencil_seed.json`, rate 1.424429).

## 3. No resonance at any level j ≥ 2 for an irrational seed [P]
Let a seed have rate λ_s = (−7 + r)/2, with r = √(1+4c_s) irrational. The level-j term then has rate jλ_s.
- Suppose jλ_s is a genuine root of some sector, i.e. jλ_s = (−7 + r′)/2 with r′ = √(1+4c′).
- Then r′ = jr − 7(j−1), and squaring gives 1 + 4c′ = j²r² + 49(j−1)² − 14j(j−1)r.
- The left side is rational and r is irrational, so 14j(j−1) = 0, i.e. j = 1.

So for j ≥ 2 the level rate is never an indicial root, in any sector (Lemma R: the genuine roots at λ > 0 are exactly the γ-roots). This holds for the seed λ₁ and for every irrational γ-root seed. It also holds for any combination of modes with the same rate, such as the Z₃- or S₃-orbit sum.
- [superseded: docs/04 §3] **Consequence (within the framework tested).** At a non-root λ > 0, ker M(λ) is exactly the gauge image, which has constant dimension because the gauge map is injective for λ > 0 (CP3-07, valid here). So rank M(λ) is generic. rank Y(λ) is also generic by H_ii (S3S3-04), and Y(λ) ⊂ left null M(λ). With H_i at generic λ (doc 08, one literature input (K)), the left null space at λ = jλ_s is spanned by the identity rows. Doc 06 Lemma A and Lemma B then solve every level j ≥ 2 **without logs**. The formal expansion seeded by the λ₁-mode is non-resonant at every order, the analogue of the flag-cone outcome, not the CP³ log pattern.
- Not covered: seeds that mix modes with different rates (rates Σ jᵢλᵢ), and integer seeds. Example: the k = 5 mode in (4,4,0). Its level-4 rate 20 is a genuine integer root in (12,10,8) and (14,10,4), which the S₃-orbit seed reaches at level 4 (labels ≤ 16, sum ≤ 32) but the single seed (4,4,0) does not (its third label stays 0). So logs could appear for the orbit seed, with m = 1 by S3S3-04.

## 4. Reach and the analogue of w-parity [P]
- Level-j sectors lie in V^{⊗j} (Clebsch–Gordan in each factor).
  - From the single seed sector (2,2,0) the reached sectors are (a, b, 0) with a, b even and ≤ 2j: the third factor stays trivial.
  - From the Z₃- (or S₃-) symmetric seed (2,2,0) ⊕ (2,0,2) ⊕ (0,2,2) they are (a, b, c) with a, b, c even, each ≤ 2j, and a+b+c ≤ 4j.
  - Forms exist only when a+b+c is even, because the centre (−1,−1,−1) of ΔSU(2) acts trivially on m.
- **Symmetry selection.** The analogue of the CP³ choice "U(2)-invariant and w-even" is a seed vector invariant under a subgroup K of the symmetry group SU(2)³ ⋊ S₃ (S3S3-01 §4). The natural one in (2,2,0) is the Killing pairing, invariant under K = Δ₁₂SU(2) × SU(2)₃ and under the swap of factors 1 and 2. A K-invariant vector exists in (a, b, c) iff a = b and c = 0, so that seed reaches only (a, a, 0), a even. The swap of factors 1, 2 is a transposition, which acts by φ ↦ −φ (S3S3-01 §4); since the invariant pairing on V_{a/2} is symmetric for integer spin, no further parity cut appears.
- **Why no parity rule is needed for solvability here.** On CP³, w-parity mattered because resonances occur at infinitely many levels (Pell family) and one must know which resonant sectors the seed reaches. For the λ₁ seed on S³×S³ no level j ≥ 2 is resonant in any sector (§3), so the reach rule affects only which sectors appear, not solvability.

## 5. Checks [C]
`s3s3_pencil_seed.json`: rates jλ₁ (j = 1..6) in every sorted sector with labels even, each ≤ 12, sum ≤ 24, and dim ≤ 400 (larger sectors listed under `skipped_for_size`). The only nonzero excess is (2,2,0) at j = 1, and H_ii holds throughout. Numbers are in S3S3-04 §3.
