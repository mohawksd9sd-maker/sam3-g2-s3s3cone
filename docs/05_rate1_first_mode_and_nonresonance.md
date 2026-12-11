# 05 — No rate-1 mode, the first genuine mode, non-resonance and reach

*Shawn Dykes (originator, SAM-3). License: CC-BY-4.0.* Data: `results/s3s3_reptheory.json`. Exact checks: `tests/test_arithmetic.py`.

## 1. No genuine rate-1 mode [P]
Within the framework of this release (SU(2)³-isotypic sectors, formal expansion, λ > 0) there is no genuine rate-1 mode. By Theorem R a genuine root at λ = 1 needs (1+3)(1+4) = 20 = c = (3/2)[a(a+2) + b(b+2) + c₃(c₃+2)], i.e. a(a+2) + b(b+2) + c₃(c₃+2) = 40/3. The left side is an integer, so this has no solution in any SU(2)³ sector. More generally an integer genuine root k needs (2/3)(k+3)(k+4) to be an integer, i.e. k ≡ 0 or 2 (mod 3). In the adjoint orbit (c = 12), which carries the closed and coclosed rate-1 candidates, there is no positive genuine root at all (doc 03 §1).

## 2. The first genuine mode [P]
The genuine roots are λ = (−7 + √(1 + 4c))/2 in sectors with g > 0. The smallest c with g > 0 is c = 24, in the S₃-orbit of (2,2,0), with g = 1; so λ₁ = (−7 + √97)/2 ≈ 1.424429. The next lowest genuine roots are ≈ 2.520797 in (4,0,0), ≈ 2.764982 in (3,2,1) and ≈ 3.226812 in (3,3,0) and (4,1,1), each with g = 1 (`lowest_genuine_roots`). 97 is not a square, so λ₁ is irrational. Numerically [C], the (2,2,0) pencil has kernel jump 1 and excess 1 at λ₁ (doc 07 §2).

## 3. Non-resonance at every level j ≥ 2 [P]
Let λ_s = (−7 + r)/2 with r = √(1 + 4c_s) irrational. If jλ_s = (−7 + r′)/2 with r′ = √(1 + 4c′) for some sector, then r′ = jr − 7(j − 1), and squaring gives 1 + 4c′ = j²r² + 49(j−1)² − 14j(j−1)r. The left side is rational and r is irrational, so j(j−1) = 0, i.e. j = 1. Hence for j ≥ 2 no level rate jλ₁ is a γ-root in any sector, and by Theorem R it is not a genuine indicial root. This covers every vector in the λ₁-eigenspace, including the Z₃- or S₃-symmetric sum.

## 4. What is not covered [O]
- Seeds that mix modes of different rates (level rates Σ jᵢλᵢ) and integer seeds. Example: the k = 5 mode in (4,4,0) (the first integer genuine root; the integer genuine roots with g > 0 and k ≤ 60 number 42, beginning k = 5 (4,4,0), k = 9 (6,6,2) and (8,4,0), k = 12 (8,8,0)). Its level-4 rate 20 is a genuine root in (12,10,8) and (14,10,4), which an S₃-orbit seed of that mode reaches at level 4, so logarithms could occur there, with at most one extra power of log r per resonance by Theorem S.

## 5. Reach [P]
Level-j terms of a seed in a sector (a, b, c₃) lie in its j-fold tensor power (Clebsch–Gordan in each factor). From the single sector (2,2,0) the reached sectors lie in (a, b, 0) with a, b even and ≤ 2j; from the S₃-orbit seed they are (a, b, c₃) with all labels even, each ≤ 2j, and a + b + c₃ ≤ 4j. Since no level j ≥ 2 is resonant in any sector (§3), the reach rule affects only which sectors appear, not solvability; no analogue of the CP³ parity rule is needed.
