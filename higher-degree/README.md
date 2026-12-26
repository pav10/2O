# Higher degree: the lifting problem in degrees 6, 7 and 8

This folder extends the degree ≤ 5 classification of
Kala–Yatsyna, *Even better sums of squares over quintic and cyclotomic fields*
(arXiv:2402.03850), to degrees 6, 7 and 8.

**Result.** No totally real field of degree 6, 7 or 8 admits a universal ℤ-form.
Together with the degree ≤ 5 theorem, the totally real fields of degree ≤ 8 with a
universal ℤ-form are exactly ℚ, ℚ(√5) and ℚ(ζ₇+ζ₇⁻¹).

The write-up with all proofs is [`notes/degrees6-7.pdf`](notes/degrees6-7.pdf)
(source [`notes/degrees6-7.tex`](notes/degrees6-7.tex)). The verification status
is listed in §9 of the notes (degree 8: §8.5–8.6).

## Why the degree ≤ 5 method does not extend, and what replaces it

In degree ≤ 5, Mordell–Ko turns a universal ℤ-form into "every element of 2O⁺ is a
sum of squares". That statement fails in rank 6 because of E₆. It also leads to a
house bound (1+√11) that is far too large to enumerate in degree 6.

Here the basic object is the **variance lattice** Λ_K = O_K/ℤ with the form Var.
Everything starts from condition (N) of [KY1, Prop. 3.1]: α = Σ M_ij ω_i ω_j with
M ⪰ 0 half-integral. From (N):

* **Tensor floor.** Tensor rank s ≤ 6 gives s/γ_s² ≥ 1, and ≥ 3/2 for s ≥ 2.
* **Budget–cost.** τ(α) = Tr(α)/d ≥ ν(K) = min Var on O_K∖ℤ, for every totally
  positive α ∉ ℤ.
* **Rigidity.** If τ(α) < (3/2)ν(K), then α = y² + cy + b with Var(y) ≤ τ(α).
  Equivalently, 4α − κ is a square in K for some κ ≡ 0, 3 (mod 4) in an explicit
  range, which is testable by factoring one degree-12 polynomial.
* **Relative versions** of the last two hold over every subfield F.
* **Downspread.** Budget–cost applied to x₁ − n and −x₁ − n′ gives
  ν(K) ≤ (5+√21)/2 for a sextic. Over a subfield F, it gives
  e·ν_{K/F} ≥ 2(ν_{K/F} − δ_F)², where δ_F is a "positive covering constant" of O_F.
* **E₆ threshold.** Even rank-6 lattices have det ≥ 3. Hence for
  Tr α < 3(3d_K)^{1/6} (≥ 29.47), (N) ⟺ 2α = Σ x_k² with Σ x_k ∈ 2O_K.
  This is used as an independent check.

## What was computed (degree 6)

| step | objects | outcome |
|---|---|---|
| A: shortest vector x₁ generates K | 2,088,667 real-rooted sextics with Var ≤ 4.79 → 40,764 pass the root filters → 15,720 irreducible | all 15,720 excluded inside ℤ[x₁] (NS 873, BC 5,062, RG 9,785); **no field computed** |
| B: x₁ in a subfield F | F ∈ {ℚ(√5), ℚ(√2), ℚ(ζ₇)⁺, ℚ(ζ₉)⁺}; relative enumeration | 62 order-level survivors → 18 fields |
| maximal-order tests | 18 fields | 12 fail relative rigidity, 1 fails rigidity |
| condition (N) | 5 fields | each fails (N) at an explicit α of trace ≤ 14 |

The five final certificates:

| K | d_K | witness α (min. poly) | Tr α |
|---|---|---|---|
| ℚ(√5, ζ₇⁺) | 300125 | x⁶−14x⁵+73x⁴−182x³+227x²−133x+29 | 14 |
| ℚ(√2, ζ₇⁺) | 1229312 | 2−√2 | 12 |
| ℚ(√2, ζ₉⁺) | 3359232 | 2−√2 | 12 |
| x⁶−9x⁴+24x²−17 | 7138368 | x³−6x²+9x−3 | 12 |
| x⁶−9x⁴+24x²−19 | 7978176 | x³−6x²+9x−3 | 12 |

## Degree 7

The same theory applies with ν(K) ≤ (11+√105)/4 ≈ 5.31. The tensor rank is ≤ 6, and
s/γ_s² ≥ 3/2 still holds. A septic field has no proper subfields, so only the case "x₁
generates K" occurs. To keep the output small, two order-level tests run inside the C
enumerator (mode `strong`):

* **NS:** c·x₁² + b·x₁ and x₁³ + a·x₁² + b·x₁ must not have smaller variance than x₁.
* **RIG:** rigidity for the downspread elements α±. This needs 4α − κ = z² in K. Since
  K = ℚ(α), the conjugates of z are ±√(4σⱼα − κ), and some sign pattern must give
  integral elementary symmetric functions.

| step | count |
|---|---|
| real-rooted septics with Var ≤ 5.31 (leaves) | 533,562,406 |
| excluded by downspread / quadratic / NS / RIG | 531,897,850 / 41,498 / 2,532 / 1,619,004 |
| remaining | 1,522 (23 irreducible) |
| exact tests in ℤ[x₁]: NS / BC / RG | 5 / 3 / 15 |
| **survivors** | **0**; no number field is computed |

`run_degree7.sh` reproduces this in about 1 minute on 4 cores, using the tree
pruning of §8 of the notes. The output is identical to the original ~30 minute run.

## Sharpenings (towards degree 8; §8 of the notes)

* **One universal form (via Oh, PAMS 128 (2000)).** For d ≤ 8, condition (N) holds for α
  iff α is represented over O_K by Φ_d = ½·Q of the even part of an n-universal lattice
  of minimal rank: ½(E₆⊥D₇) for d = 6, ½(E₈⊥D₇) for d = 7, ½(E₈⊥D₈) for d = 8. So K has a
  universal ℤ-form iff Φ_d is universal over K.
* **Sharpened rigidity.** In α = y² + cy + b, the constant κ = 4b − c² = Q(e)Q(r) − B(e,r)²
  is ≥ 0 by Cauchy–Schwarz. Hence:
  * every window element with τ(α) < min(3ν/2, ν + 3/4) is a **square in O_K**;
  * relatively, 4β − γ² is totally ≥ 0 in O_F.
* **Effects of sharpened rigidity:**
  * degrees 2 and 3 need no (N) at all;
  * in degree 6, 17 of the 18 Case-B fields die by rigidity, and only ℚ(√5, ζ₇⁺) needs (N);
  * in degree 6, F = ℚ(√2) is impossible in Case B, and F = ℚ(ζ₉)⁺ forces K = ℚ(ζ₃₆)⁺,
    which then fails rigidity.
* **Integrality-refined ν bound** (`src/refined_bound.py`): per trace class, ν ≤ 4.25
  (d = 6), 4.86 (d = 7), 5.50 (d = 8).
* **Tree pruning** (always on in filtered modes). Even centred moments satisfy
  M₄, M₆ ≥ aᵏ + bᵏ, and the middle roots lie in a window. The output is unchanged bit for
  bit, and the leaf count drops: degree 6 from 2.09M to 0.18M, degree 7 from 534M to 7.6M.

The second paper (arXiv 0807.2099, hosted on hbs.edu) could not be downloaded from this
environment because both hosts are blocked, so it is not used here.

## Degree 8

**Case A (x₁ generates K): the rung split.** Let n = ⌈θ₁⌉ − 1, the lower rung, and
m = min(3ν/2, ν + 3/4). If τ(x₁ − n) < m, the square dichotomy makes x₁ − n = y² with
y ∈ O_K. Then one enumerates y instead of x₁: p₂(y) and p₄(y) are fixed, and |p₁(y)| is
small. The upper rung is symmetric. Otherwise both extreme conjugates lie a full unit
further out (θ₁ ≤ ⌊τ−m⌋+1, θ₈ ≥ ⌈τ+m⌉−1), and the tree pruning then collapses the tree.
`enum6.c` takes the arguments `X`, `YL` and `YU` for the three modes.

| step | count |
|---|---|
| leaves (all three modes, ν ≤ 3+2√2) | 6,012,361 (37 s on 4 cores; the plain run was days) |
| distinct polynomials / irreducible | 13,187 / 82 |
| exact tests in ℤ[x₁]: NS / BC / RG | 7 / 1 / 70 |
| maximal order (4 fields) | all fail sharpened rigidity |

Validation: on all 60 subtrees with S ≤ 24, every difference between the split run and
the plain run is either reducible or certified by `verify_split.gp` (99 + 5 and 46).
Degrees 6 and 7 were checked the same way.

**Case B (x₁ in a subfield F).**

* **Square forcing** (`sqforce8.gp`): every window element of F must be a square in K.
  * Of the 10 quartic F that pass NS/BC, 6 have ν(O_F) < Var(x₁). The other 4 force an
    octic field that still has a window non-square.
  * ℚ(√2) forces ℚ(ζ₁₆)⁺, then ℚ(ζ₃₂)⁺, which again has a window non-square.
  * ℚ(√5) forces nothing.
* **F = ℚ(√5)** (`rel8.gp`), with ν_{K/F} ≤ 4.21:
  * *Relative quartics* (`run_q4_par.sh`): 468,986 in the boxes. The exact relative
    downspread test (with the actual covering value for each target) removes 450,708.
    NSR/BCR removes 7,316, and 815 remain. Only 10 residues of c₁ mod 4 are needed, by
    √5 ↦ −√5.
  * *Intermediate quartic F′ = F(β)*: only d = 725 and ℚ(√2,√5) remain, and neither forces
    anything. The relative quadratics K/F′ (`enum_e2g8`, with an exact relative downspread
    prefilter) leave 52 + 97.
  * The 964 survivors give 390 fields. 386 fail relative sharpened rigidity (RGR2), 2 fail BCR,
    and 2 survive. Both fail condition (N) at α of trace 18 in the quartic subfield of
    discriminant 725 (minimal polynomial x⁴−9x³+27x²−31x+11):

| K | d_K | note |
|---|---|---|
| x⁸−2x⁷−12x⁶+26x⁵+17x⁴−36x³−5x²+11x−1 | 5⁴·29⁴ | Galois closure (D₄) of the quartic of discriminant 725 |
| x⁸−3x⁷−4x⁶+13x⁵+5x⁴−13x³−4x²+3x+1 | 5⁴·29²·1249 | non-Galois quadratic extension of that quartic |

`run_degree8.sh` reproduces everything. Case A takes about 1 minute. Case B takes about 2–3
hours on 4 cores, mostly the relative quartics and the maximal-order tests of 390 fields.

## Checks

* `enum6.c` matches an exact-arithmetic re-implementation (`enum_check.gp`,
  Sturm sequences) on all 2,088,667 leaves in degree 6, and brute force in
  degrees 3–5.
* Run in degrees 2–5, the same pipeline recovers exactly the Kala–Yatsyna
  classification: ℚ(√5) and ℚ(ζ₇)⁺ survive, and everything else is killed. The
  (N) witnesses are 2−√2 in ℚ(√2) and 2−ζ₉−ζ₉⁻¹ in ℚ(ζ₉)⁺. Degree 4 leaves three
  fields, all failing (N).
* Every (N)-witness is confirmed twice: by the M-search (`condN.gp`) and by the
  sum-of-squares search below the E₆ threshold (`sos2.gp`).
* Every exclusion made by the in-enumerator tests (NS/RIG) on an irreducible
  polynomial was re-checked in exact arithmetic (`verify_strong.gp`). That is
  15,714 polynomials in degree 6 and 857,103 in degree 7, with no disagreements.
  In degree 7 the enumerator also agrees leaf by leaf with `enum_check.gp` on the
  48 subtrees with the fewest leaves (2,267,434 leaves).
  `validate.sh D` reruns these checks.

### Degree 8 checks (`validate8.sh`)

* **Case A exclusions re-checked exactly.** All 108,159 exclusions of irreducible
  polynomials made inside the split enumerator (NS, sharpened RIG, y-budget) were redone in
  exact arithmetic (`verify_split.gp`), with 0 disagreements. The other 484,381 excluded
  polynomials are reducible.
* **Condition (N) checked directly.** For all 392 field exclusions (Case A: 4 RG2;
  Case B: 386 RGR2, 2 BCR), `certN8.gp` decides (N) at the element the test names. (N)
  fails in every case, so each excluded octic field has a second, independent certificate.
* **Relative-quartic candidates confirmed by brute force.** `check_q4.gp` searches
  power-sum boxes and tests real-rootedness exactly (norm polynomial, Sturm). For all 16
  residues of c₁ it returns exactly the candidate set of `enum_q4`.
* **End-to-end reproduction.** `run_degree8.sh` was rerun from scratch in a clean copy and
  reproduces every count and the final list of 390 fields with their verdicts.
* **Rigorous covering constants.** `deltaF.py` now accepts a lattice point only with a 1e-9
  margin, so its bounds are rigorous despite floating point. With finer grids every constant
  used in the proofs is at or above its rigorous bound (table in §4 of the notes). The old
  4-decimal constants had been rounded down by about 2e-5, but the finer grids cover this
  without changing any enumeration.
* **Split versus plain enumeration.** The two agree on all 115 subtrees of Case A
  (`compare_split.sh`), up to polynomials that are reducible or certified exactly: 144 found
  only by the plain run (137 reducible, 7 certified) and 46 only by the split run (all
  reducible).

## Files

```
run_degree6.sh          end-to-end reproduction, degree 6 (gcc, PARI/GP >= 2.15, python3+numpy)
run_degree7.sh          end-to-end reproduction, degree 7
run_degree8.sh          end-to-end reproduction, degree 8
run_sanity.sh           the same machinery in degrees 2-5 (answer key: Kala-Yatsyna)
validate.sh D           independent checks (exact re-check of C exclusions, enumerator)
src/enum6.c             Robinson/Rolle enumerator (compile with -DDEG=d); root filters and
                        tree pruning; mode "strong" adds the NS/RIG tests, "sharp" uses the
                        sharpened rigidity, "why"/"whysharp" print the reason for each exclusion
src/run_enum_par.sh     parallel driver for the enumerator
src/verify_strong.gp    exact re-check of the NS/RIG exclusions made in C
src/sharp.gp            sharpened rigidity (kappa >= 0): sqshape2, oshape2, fieldtest2
src/refined_bound.py    integrality-refined bound for nu per trace class
src/run_split_par.sh    degree-8 Case A: rung-split enumeration (modes X, YL, YU)
src/verify_split.gp     exact certificate for polynomials excluded only by the split
src/sqforce8.gp         Case B square forcing (subfields F, forced quadratic extensions)
src/rel8.gp             degree-8 Case B over Q(sqrt5): relative quartics, intermediate F',
                        relative quadratics over F' with exact relative downspread
src/run_q4_par.sh       parallel driver for the relative quartics
src/collect8.gp         maximal-order tests (fieldtest2) for the Case B survivors
src/witness_k1_d8.gp    (N) search for the degree-8 field of discriminant 5^4 29^4
src/certN8.gp           (N) decided at every degree-8 exclusion certificate
src/check_q4.gp         brute-force check of the relative-quartic candidates
src/compare_split.sh    rung split versus plain enumeration, differences certified
validate8.sh            the degree-8 checks
run_degree9_caseB.sh    degree 9, Case B
src/rel9.gp             degree 9: relative cubics over a cubic field, absolute field tests
src/run_c3_par.sh       resumable driver for the degree-9 relative cubics
src/witness_last_d9.gp  (N) witness for the last degree-9 Case B field
src/run_enum.sh         runs the enumerator over all (a1,a2)
src/enum_check.gp       exact re-implementation of the enumerator, for validation
src/lift6.gp            variance lattice of an order: nu, totally positive elements of small
                        trace, rigidity search, rigidity-via-squares test (sqshape)
src/order_filter.gp     order-level tests NS / BC / RG for Case A
src/deltaF.py           certified upper bounds for the positive covering constants delta_F
src/rel6.gp             Case B: relative enumeration over F and order-level tests in O_F[y]
src/field6.gp           maximal-order tests: BC, RG and relative BC/RG over all subfields
src/condN.gp            exact decision procedure for condition (N)
src/sos2.gp             independent check: sums of squares with parity + E6 threshold
src/witness.gp          search for an (N)-witness by increasing trace
src/pipeline.gp         drivers used by run_degree6.sh
results/                all outputs (status of every candidate, survivors, witnesses)
notes/                  LaTeX write-up
```

## Degree 9 (partial)

The theory holds for d ≤ 9, since the tensor floor covers rank 8. The bound is ν ≤ 6.34, or 6
after the integrality refinement.

* **Case B is done** (`run_degree9_caseB.sh`, about 5 hours on 4 cores).
  * The only proper subfields are cubic, and [K:F] = 3 is odd. So a window non-square of F
    is an immediate contradiction, and this excludes ℚ(ζ₉)⁺.
  * F = ℚ(ζ₇)⁺ (ν = 14/9) needs the relative cubics over O_F, with ν_{K/F} ≤ 4.0011.
    There are 125,985 candidates. The exact relative downspread test removes 118,158 and the
    order-level tests remove 3,134, leaving 380 polynomials and 64 nonic fields.
  * One field fails sharpened rigidity, and (N) also fails at its element. The other 63
    fail condition (N) at an explicit element (`results/d9/caseB_z7/witness_all.txt`), the
    last one at trace 27.
* **Case A is not done.** The split enumerator was validated against the plain one on all
  60 subtrees with S ≤ 24. But the tree grows too fast: S = 24 takes 20 s and S = 28 takes
  more than 2 minutes, while S goes up to 54. About 90% of the leaves fail only the final
  rung test, which cannot be applied higher in the tree. Degree 9 needs a new theoretical
  restriction in Case A.

## Beyond degree 9 (`notes/degrees6-7.pdf`, end of §9)

* **Tensor floor up to rank 43** (Lemma "floor43", `src/hermite_floor.gp`, `results/hermite_floor.txt`):
  with Blichfeldt's bound for γ_s, s/γ_s² ≥ 1 for s ≤ 43 and ≥ 3/2 for 2 ≤ s ≤ 19.  So budget–cost,
  downspread (ν(K) ≤ ((d+4)+√((d+4)²−16))/4), the quadratic filter and the relative inequalities hold
  for d ≤ 44; rigidity, sharpened rigidity, square dichotomy and the rung split for d ≤ 20.  No assumption
  on the codifferent.
* **The obstacle is the enumeration.** Degree 9, Case A, mode X: S = 22, 24, 26 give 29,836, 333,456 and
  3,269,769 leaves (×10 per ΔS = 2), with S up to 54.  By Hermite, S ≥ 28 needs root discriminant ≥ 13.3;
  a discriminant bound of that size for nonic fields with a universal ℤ-form would make Case A feasible.
* **Nonic fields with root discriminant ≤ 14** (Voight's complete list of 11 fields; `src/voight9.gp`,
  `results/d9/voight_rd14.txt`): each fails the square dichotomy at a rung element of a short vector of
  Λ_K, so none admits a universal ℤ-form.
* **Upper bounds for the root discriminant in degree 9 are far from 13.3:** about 25.8 (classical) and 45.7
  (all forms) in the principal case with L ≅ ℤ⁹, from the linear programme combined with the lower
  bound over all small-prime configurations; nothing usable for E₈⊥ℤ or a non-principal codifferent.

## Siegel's formula by ideal classes (`notes/etype-zeta.pdf`)

A separate line of attack, following Kala–Yatsyna's E-type argument and Kala–Melistas, that removes
the **principal codifferent** hypothesis from their discriminant bounds.

* **Class version of Siegel's formula** (Prop. 2.1): one identity per wide ideal class C,
  Σ_ℓ b_ℓ(2d) Σ_{ν∈T_ℓ} a_C(ν) = (−1)^d |Δ|^{3/2} ζ(2; C⁻¹[𝔇]) / (4π²)^d, where
  a_C(ν) sums N𝔟 over the divisors 𝔟 of ν𝔇 in C. Checked to 32–38 digits in degrees 3, 4, 6
  (`src/etype_zeta_checks.gp`, `src/etype_zeta_checks6.gp`).
* **Condition (1.1):** for ν ∈ T_{m(K)}, the only principal divisor of ν𝔇 is O_K. It follows from a
  universal ℤ-form when d ≤ 43 ([KY1, Cor. 4.5, Lemma 4.6]); no principality is assumed.
* **Theorem 1.1:** if m(K) = r_d (automatic for d = 2, 3, 4, 5, 7) and (1.1) holds, then every ideal in
  the class of 𝔇 has norm ≥ (|Δ|/(A_d c_d))^{1/2}, hence |Δ| ≤ (A_d c_d G_d²)^{d−1}, and R_K is bounded.
  The key inputs: (1.1) ⟺ #T_{r_d} = |Δ|^{3/2} ζ(2;[𝔇]) / A_d; #T_ℓ ≪ |Δ|^{1/2} (Poisson summation
  over the trace-zero codifferent, whose dual is the variance lattice); a shortest trace-zero ξ ∈ O^∨
  gives ξ𝔇 ∈ [𝔇] of norm ≪ |Δ|^{(d−2)/(2d−2)}.
* **Corollary 1.2:** bounds 13 (d = 2) and 3621 (d = 3); exact certificates for all other fields give
  an independent proof that Q(√5) and Q(ζ₇)⁺ are the only quadratic/cubic fields with a universal ℤ-form
  (`results/etype/cert_cubic_disc_le_3621.txt`). Bounds for d ≥ 4 are huge (`results/etype/constants.txt`).
* **Census** (`src/etype_census.sh`): among the LMFDB lists, (1.1) holds only for discriminants 49,
  725, 1125, 14641; it fails for all 9,859 cubic and 19 quartic fields with non-principal different.
* **What remains for d ≥ 6 with m(K) < r_d** (§7): the sums over T_ℓ, m(K) < ℓ ≤ r_d, i.e. the
  shells of t_δ ⊗ Q above the minimum. This, not the codifferent, is the obstacle (also in the
  principal case).

| file | contents |
|---|---|
| `src/etype_zeta.gp` | library: Siegel coefficients, T_ℓ, partial ζ(2;C), formula (2.1), condition (1.1), certificates, constants |
| `src/etype_zeta_checks.gp`, `src/etype_zeta_checks6.gp` | checks of (2.1), sign table of b_ℓ(2d), d = 2 certificates |
| `src/etype_estimates.gp`, `src/etype_constants.gp` | Lemmas 4.1–4.3 on sample fields; Table 1 for all d ≤ 43 |
| `src/etype_census.gp`, `src/etype_census.sh` | census drivers (field lists from `pav10/variance/data/fields`) |
| `results/etype/` | outputs of all of the above |

## Towards degree 43 (`notes/roadmap-d43.pdf`)

Programme for all degrees d ≤ 43 (the range of Kitaoka's E-type theorem).  Second version: the first
version bounded divisor sums σ(νD) by those of the integer N(νD), following the proof of Kala–Melistas,
Lemma 2.3; that inequality is false (in Q(√5), σ(11O) = 144 > 133 = σ(121)), see Remark 2.2.

* **Siegel as a counting problem** (Lemmas 2.1, 2.3): σ(a) ≤ N(a) ζ_K(2) ∏_{p|a}(1 + 1/Np), and
  |Δ|^{3/2}/(4π²)^d ≤ Σ_ℓ |b_ℓ(2d)| #T_ℓ X_ℓ H_K(X_ℓ), X_ℓ = (ℓ/d)^d|Δ|, where H_K(X) is the largest
  ∏(1 + 1/Np) over sets of prime ideals with ∏ Np ≤ X.
* **Principal codifferent** (Theorem 3.1): O^∨ = δ₀O with δ₀ ∈ T_{m(K)}; L = (O, Tr(δ₀xy)) is unimodular
  with min m(K); its minimal vectors are units and #T_{m(K)} = |Min L|/2; T_ℓ ⊆ δ₀·{ωᵗMω : M ⪰ 0
  half-integral, Tr(MG) = ℓ}. Hence a rank-independent bound |Δ| ≤ B(d) for every d ≤ 43 (Cor. 3.2).
* **Exact identity** (Cor. 3.3): for d ∈ {2,3,4,5,7}, |Δ|^{3/2} ζ(2;[O]) = d (2d−1)! ζ(2d); this leaves
  Q(√5), Q(ζ₇)⁺, 725, 14641 and kills degree 7 (checked to 30 digits, `results/etype/principal_check.txt`).
* **The lattice L** (§4): L ≅ ℤ^d for d ≤ 8 (E₈ excluded by the class identity: |Δ| < 2.86·10⁶).
  If L ≅ ℤ^d: orthonormal basis of units w₁ = 1, …, w_d with δ₀ Σ w_i² = 1, and at most one prime
  ideal of norm 2.
* **Lower bound** (§5, `src/pair_bound.gp`, `results/etype/pair_bound.txt`): two elements of T_ℓ force
  |Δ|^{1/d} ≥ (√5/2) d/ℓ in every totally real field (equality for Q(√5)).  If L ≅ ℤ^d, the units
  w_i ± w_j give |Δ|^{1/d} ≥ ρ_d (Laguerre zeros, Stieltjes), ρ_d/d from 1.118 (d = 2) to 1.614
  (ρ₄₃ = 69.42), above the GRH bound for every d ≥ 8; each prime ideal of norm q raises it (congruences
  w_i ≡ ±w_j mod p).
* **Fixed-threshold certificates** (Prop. 4.3): if (O_K, Tr(δxy)) ≅ ℤ^d for some δ ≫ 0, a universal
  ℤ-form forces every β with Tr(δβ) ≤ 8 to be represented by ½(E₈⊥D₈), and every β with Tr(δβ) ≤ 5 to
  have 2β = Σx_k², Σx_k ∈ 2O (Mordell–Ko, as in `sos2.gp`).  **Corollary 4.4:** Q(ζ_p)⁺ has no universal
  ℤ-form for every prime 11 ≤ p ≤ 103 (β = 2 − ω, δ = β/p, Tr(δβ) = 3; `src/cyclotomic_check.gp`,
  `results/etype/cyclotomic.txt`; KY2, Prop. 7.3, for p ≥ 29, which is stated for p ≥ 7 but fails at p = 7).
* **Exact test when r_d = 2** (§7, Prop. 7.1; `src/siegel_T2.gp`, `results/etype/siegel_T2_abelian.txt`): in the
  principal case with L = ℤ^k ⊥ L₀ (min L₀ ≥ 2), a universal ℤ-form forces T₁ = δ₀{w_i²} and
  T₂ = δ₀·I₂ (explicit: 2w_i², w_i²+w_j²+c w_iw_j, x² for |x|² = 2), so Siegel's identity becomes
  |Δ|^{3/2}ζ_K(2)/(4π²)^d·(−1)^d − b₁k = b₂ Σ_{I₂} σ.  No enumeration of T_ℓ.  All 36 principal abelian
  fields of degree 9, 10, 11, 13 and conductor ≤ 200 with a totally positive generator fail it for all
  forms (S₂ integral to 40 digits, ratio S₂/Σ_{I₂}σ from 1.8 to 5·10⁶); 4 of them have L = ℤ^k ⊥ E₈, so
  L ≅ ℤ^d is not automatic for d ≥ 9.
* **Census in degree ≤ 8** (`src/principal_census.gp`, `results/etype/principal_census_abelian.txt`): of 128
  totally real abelian fields of conductor ≤ 100, only Q(√5) and Q(ζ₇)⁺ pass Theorem 3.1 and the Prop. 4.3
  witness search (8 runs of degree 7–8 hit a precision limit).
* **Twisted windows** (Prop. 8.1, all fields, d ≤ 43): for δ ∈ O^∨ totally positive and μ = min Tr(δx²),
  Tr(δβ) < 3μ/2 forces β to be a square (d ≤ 19), and Tr(δβ) < c_d μ forces 2β = Σx_k², Σx_k ∈ 2O.
* **Numbers** (§6, `src/zd_principal.py`, `src/siegel_rows.gp`, `src/psdcount_split.c`): Siegel's
  identity as an exact rational LP with dual certificates; corrected upper bounds for L ≅ ℤ^d in
  `results/etype/zd_bounds.txt` (classical 100.1, all forms 204.3 at d = 43).  Splitting by the numbers
  of prime ideals of norm 2, 3, 4, 5, 7 (box covering, `results/etype/zd_cover.txt`) first gave
  classical forms for 16 ≤ d ≤ 43.
* **Units w_i ± w_j** (Lemma 4.2(4)): if L ≅ ℤ^d with orthonormal units w_i, then Tr(δ₀(w_i ± w_j)²) = 2 and
  Lemma 8.2 (a non-unit x has Tr(δx²) ≥ μ(δ) + 2) make every w_i ± w_j a unit.  So the ±w_i have 2d distinct
  nonzero residues modulo every prime: **every prime ideal has norm ≥ 2d+1 (odd) or ≥ d+1 (even)**.  Equality
  in Q(√5) (norm 5) and Q(ζ₇)⁺ (norm 7).  With only these norms in the divisor factor (mode `large`,
  `results/etype/zd_largeprimes.txt`), the LP fails at D = ρ_d^d for classical forms, 13 ≤ d ≤ 43, and all
  forms, d = 34, 35, 37–43 (no box covering needed).
* **Class [O] divisor bound** (Lemma 6.2; mode `large class`, `results/etype/zd_largeprimes_class.txt`): use
  Siegel's identity for the class [O] (etype-zeta Prop. 2.1; a restricted Hilbert modular form, so all LP
  relations hold).  Then only principal divisors of β = ν/δ₀ count.  By Lemma 8.2, (β) has ≤ ℓ−1 principal
  prime factors (≤ ℓ−2 if non-principal ones occur, and then ≥ 2 of those); by Cor. 8.3 none lies above 2
  unless 2 is prime.  This cuts the divisor factor of the top layer from 1.29 to 1.08 (d = 33).
  **No field of degree 12 ≤ d ≤ 43 with principal codifferent, L ≅ ℤ^d and a classical universal ℤ-form,
  and none with any universal ℤ-form for 33 ≤ d ≤ 43** (Theorem 6.1).  Remaining factors over ρ_d:
  classical 1.03 (d = 11) to 1.36 (d = 6); all forms ≤ 1.67, < 1.03 at d = 31, 32.  Q(√5), Q(ζ₇)⁺ stay below.
* **Elements of nearly maximal norm** (Lemma 6.3, all totally real fields; `src/amgm.py`): distinct ν ∈ T_ℓ differ by
  a nonzero element of O^∨, so ∏_s|ν_s − ν'_s| ≥ 1/|Δ|.  Multiplying over k elements with N(ν) ≥ θ(ℓ/d)^d and
  maximising coordinatewise ∏|x_a − x_b|∏x_a^p e^{−qx_a} (Stieltjes: zeros of L_k^{(2p−1)}, discriminant in
  closed form, Szegő (6.71.6)) bounds k explicitly.  Then Σ_ν N(ν) ≤ (ℓ/d)^d(θ#T_ℓ + (1−θ)(k−1)).  E.g. d = 31,
  ℓ = 5, |Δ|^{1/31} ≤ 50.16: fewer than 92 elements have N(ν) ≥ 0.7(5/31)^31, factor 0.700 on the top layer.
  Used with |Δ| ≤ D₁ (an established threshold) and iterated (mode `amgm`, `results/etype/zd_amgm.txt`):
  **no field of degree 11 ≤ d ≤ 43 with principal codifferent, L ≅ ℤ^d and a classical universal ℤ-form, and
  none with any universal ℤ-form for 31 ≤ d ≤ 43** (Theorem 6.1).  Remaining factors over ρ_d: classical 1.03
  (d = 10) to 1.30 (d = 6); all forms ≤ 1.59, < 1.04 for 28 ≤ d ≤ 30.  Random-configuration check of the
  lemma: `src/amgm_check.py`, `results/etype/amgm_check.txt`.  The lemma was suggested by the sampled AM–GM
  loss (about 10^-2 on average) in Q(ζ₆₁)⁺, Q(ζ₆₇)⁺ (`src/cyclo_basis.gp`, `src/amgm_slack.py`).
* **Factorization length** (Lemma 8.2, Cor. 8.3, all fields, d ≤ 43; `src/factorlen.gp`): by KY1, Lemma 4.6,
  a product γ of j non-units has Tr(δγ) ≥ μ(δ) + j, μ(δ) = min Tr(δ·) on O⁺.  Hence every integer n is a
  product of at most (n−1)m(K) ≤ (n−1)r_d non-units; if m(K) = 1 then 2 is irreducible (inert if h = 1).
  For r_d = 2 a reducible 2 forces m(K) = r_d, where `notes/etype-zeta.pdf` bounds |Δ| for every class of
  the codifferent.  Census (`results/etype/factorlen_abelian.txt`, 403 abelian fields, 2 ≤ d ≤ 15,
  conductor ≤ 200): 220 lack units of some signature; of the other 183, 50 have j₂ > r_d and 16 more
  j₃ > 2r_d; 117 survive (among them Q(√5), Q(ζ₇)⁺ and their compositum).
* **Reduction to self-minimal elements** (Prop. 8.4): Siegel's formula for the class C = [𝔇] counts pairs
  (δ, α), δα ∈ T_ℓ, with weight N(δ𝔇), and gives |Δ|^{1/2} ≤ (4π²)^d Σ_μ n_μ (μ/d)^d Σ_{ℓ≥μ} |b_ℓ| a_d(ℓ/μ),
  where n_μ is the number of U⁺-orbits of self-minimal δ ∈ O^∨ of trace μ (points of O^∨ in the normal
  cone at 1 of conv O⁺, a fundamental domain for U⁺, since the vertices of conv O⁺ are the totally
  positive units).  Sharp in order of magnitude; recovers Cor. 3.2 in the principal case.  Exact form for
  r_d = 2, m(K) = 1 (not implemented).  Theorem 5.2 (P = ∅) holds for (𝔟, Tr(λxy)) ≅ ℤ^d.
* **Size of n_μ** (Lemma 8.5, Cor. 8.6, Prop. 8.7; `src/selfmin_box.gp`, `results/etype/selfmin_box.txt`):
  with V(K) = min Var(x) over x ∈ O∖ℤ, the trace-zero codifferent has covering radius ≤ (d−1)^{3/2}/(2√(dV))
  (Banaszczyk).  Hence V(K) > (d−1)⁴/4 forces m(K) = 1 (and 2 irreducible for universal fields).  Under a
  universal form every δ ∈ O^∨ of trace μ with |dσ_j(δ)/μ − 1| ≤ 1/9 is strictly self-minimal (KY1 Lemma 4.6,
  Cor. 4.5 and Schinzel's bound for units), so n_μ ≥ κ_{d−1}(μ/18d)^{d−1}|Δ|^{1/2}/√d once V(K) ≥ 81d(d−1)³/μ²;
  with #T_μ ≪ |Δ|^{1/2} this makes n_μ of exact order |Δ|^{1/2}.  So "n_μ = o(|Δ|^{1/2})" is the theorem in
  disguise, not a reduction; the missing input is condition (N) over 𝔟.  Cubic check: 13, 266, 736, 1356
  box points against volume/covolume 14.3, 260.3, 736.2, 1352.5, all self-minimal.  Thresholds are
  astronomical (d = 9: |Δ| > 10^213 for primitive fields).
* **Condition (N) up to a denominator** (Theorem 8.8, Cor. 8.9; `src/nK.gp`, `results/etype/nK_abelian.txt`):
  take an integral 𝔤 with 𝔤²𝔇 = (κ) principal (Hecke), κ ≫ 0, λ = κ⁻¹.  Then O^∨ = λ𝔤², (𝔤, Tr(λxy)) is
  unimodular, and for ν ∈ T_ℓ the integer κν ∈ 𝔤² is ωᵗMω by (N) over O, so T_ℓ ⊆ λ{ωᵗMω} with the
  Gram matrix of the overlattice L' = (O, Tr(λxy)) ⊇ L_𝔤 (index N𝔤, min L' ≥ m(K)/η).  Hence
  #T_ℓ ≤ a_d(ℓη(K)/m(K)) and |Δ| ≤ B(d, η(K)), where η(K) = least max σ_j(g)² over g in such 𝔤
  (η ≤ n(K)², n(K) = least integer in such 𝔤).  Principal case: η = 1 (Cor. 3.2).  Universal fields with
  |Δ| → ∞ need η(K) → ∞.  Census: the 16 non-principal abelian fields with all unit signatures
  (d ≤ 15, conductor ≤ 200, all h = 3) have n(K) ∈ {2, 3, 7} and η(K) ≤ 9.
* **Explicit bounds** (Theorem 8.10, Prop. 8.11, Lemma 8.12, Table 2; `src/zd_nonprincipal.py`,
  `results/etype/zd_nonprincipal.txt`): if moreover (𝔤, Tr(λxy)) ≅ ℤ^d and g ∈ 𝔤 has max σ_j(g)² = E, then
  ν ↦ g²ν maps T_ℓ injectively to λ{cᵗMc : Tr M ≤ Eℓ}, so #T_ℓ ≤ Σ_{t≤Eℓ} #S_t(ℤ^d), m(K) = 1 and
  |Δ|^{1/d} ≥ ρ_d.  Prop. 8.11 uses Siegel's formula for the class of 𝔇 via the pairs (δ, α) of Prop. 8.4:
  S_ℓ ≤ #T_ℓX_ℓ + Σ_{μ<ℓ} #T_μ A_{μℓ} X_μ (no divisor factor), or S_ℓ ≤ #T_ℓ X_ℓ ∏(1−1/Np)⁻¹.
  **Lemma 8.12 (cross terms):** for δ self-minimal of trace μ, the α with Tr(δα) = ℓ are y² (y ∈ L_δ of norm ℓ)
  when ℓ < 2μ and ℓ/μ < min_{2≤s≤d} s/γ_s²; at ℓ = 3μ/2 also y₁² − y₁y₂ + y₂² for hexagonal planes of minimal
  vectors (rank-2 case forced by det B ≥ 3/4, det G ≥ 3μ²/4).  The number of norm-ℓ vectors of an integral
  lattice of minimum μ is bounded by an exact Delsarte LP for integral antipodal codes, C(d; μ, ℓ)
  (sharp: 6, 24, 240 for d = 2, 4, 8; C(16;2,2) = 480 = |D₁₆ roots|, C(16;2,3) ≈ 5157).  For d = 16, E = 1.5
  this replaces A₂₃ ≤ #T₃ ≈ 1.2·10⁵ by ≈ 2658.  Classical, E = 1.5: |Δ|^{1/d} ≤ 29.2 (d = 9), 33.4 (12),
  38.4 (16), 49.6 (20), 58.6 (25), 110 (30), 238 (43), but E < 2 cannot occur (Lemma 8.11); at E = 2 the
  bounds are 2.5–13.7× ρ_d (d ≤ 37).  d = 16, E = 4: 507 (first version 5203).  No exclusions.  For d ≥ 36 the
  Hermite floor is too close to 1 and nothing changes.
  New classical counts c_k(12).  The nonic fields of conductor 133, 171 have (𝔤, Tr λxy) ≅ ℤ⁹ (189: ℤ ⊥ E₈);
  three have η = 6.285 → |Δ|^{1/9} ≤ 1640.
* **Where the gap is** (Lemma 8.11, Cor. 8.14; `results/etype/zd_nonprincipal_conditional.txt`, mode `conditional`):
  Kronecker's theorem gives η(K) ≥ 2 in the non-principal case (equality only for g = ±√2), so Table 2 now
  starts at E = 2 (classical bounds 2.5–13.7× ρ_d for 6 ≤ d ≤ 37).  If condition (N) held over 𝔤 itself for
  twisted traces ≤ 12 (i.e. E = 1), the same LP would exclude classical forms in every degree 17 ≤ d ≤ 33
  with lattice ℤ^d; with traces ≤ r_d only, d ∈ {18, 20–23, 25, 30}.  So for 17 ≤ d ≤ 33 the whole gap is
  (N) over O versus (N) over 𝔤, a local question: a representation κν = Q(v), v ∈ O^r, lies in 𝔤^r iff its
  reduction mod 𝔤 (always isotropic) vanishes.  For d ≤ 16 and d ≥ 34 a gap remains at E = 1 (AM–GM norm
  bound; Hermite floors near 1).  Problem 9.3 now asks for (N) over 𝔤 at traces ≤ 12.
* **Condition (N) over a prime ideal** (Theorem 8.15, Cor. 8.18; modes `glue`, `lstar`,
  `results/etype/zd_nonprincipal_glue.txt`, `results/etype/zd_nonprincipal_lstar.txt`): let 𝔭 have degree f,
  norm q = p^f, 𝔭²𝔇 = (κ), and (𝔭, Tr(λxy)) ≅ ℤ^d with orthonormal c_j.  The **glue code** C_𝔭 ⊆ F_p^d is the
  image of O/𝔭 under x ↦ (p⟨x, c_j⟩ mod p)_j; it has dimension f (unimodularity) and no zero coordinate
  (condition (1.1) applied to λc_j² ∈ T₁).  With w = its minimum weight and s = least support of a 2-dim
  subcode, a universal form gives (N) over 𝔭 for every twisted trace ℓ < B(𝔭) = min(w/p, s/p²).  Proof: the glue
  ē ∈ F_q ⊗ (ℤ/p)^r of a representation is isotropic; if it has tensor rank 1, every coordinate in the support
  of its codeword costs ≥ 1/p (p | Q(z_j)); otherwise ≥ 1/p² on a support ≥ s.  Degree 1: w = d, B = d/p;
  norm 4: s = d, B = min(w/2, d/4).  L*_d (least trace bound that excludes, via the LP): 4 for d = 17–23, 25;
  6 for 24, 26–31; 7 for 32, 33; none ≤ 12 for d ≤ 16 or d ≥ 34.  **Cor. 8.18:** for 17 ≤ d ≤ 33, B(𝔭) > L*_d
  rules out classical universal forms (degree 1 and norm 2 or 3 always; norm 5 for d = 21, 22, 23, 25, 31;
  norm 4 if d ≠ 24 and w > 2L*_d, i.e. no column type of the code occupies d − 2L*_d or more coordinates).
* **Collision lemma** (Lemma 8.16, Cor. 8.17): if (𝔤, Tr λxy) ≅ ℤ^d and T₁ = {λc_j²}, then for x ∈ 𝔤 with
  Tr(λx²) ≤ 2 the ideal (x𝔤⁻¹)² has no principal divisor ≠ O (Lemma 8.2 plus KY1 4.5, 4.6), so the c_j are
  nonzero and distinct up to sign modulo 𝔤².  For a prime 𝔭 with B(𝔭) > 1: N𝔭 ≥ 2d+1 (odd) or ≥ d+1.  Hence,
  for **all forms and every d ≤ 43, without an LP**: a degree-1 prime of norm p < d in the square-root class
  with lattice ℤ^d excludes the field, and so does a norm-4 prime with w(𝔭) ≥ 3 (d ≥ 5).  B(𝔭) > 4 forces
  p = 2 and f ≥ 5 (d ≤ 36), so Cor. 8.18 now matters only for primes above 2 of degree ≥ 5.
* **Exact layer T₂ and staircase** (Lemma 6.4; mode `exact2`, `results/etype/zd_exact2.txt`, `zd_exact2_small.txt`):
  δ₀·2w_i² has a_[O] = 1 + 2^d (2 is irreducible, Cor. 8.3) and δ₀(w_i ± w_j)² has a_[O] = 1 (units), so only
  C(d,2) (classical) or 3C(d,2) (all forms) elements of T₂ need the general bound.  Lemma 6.3 is used with all
  thresholds θ = 0.98, …, 0.02 at once (staircase).  **Theorem 6.1 now: no field of degree 3 ≤ d ≤ 43 with
  principal codifferent and L ≅ ℤ^d admits a classical universal ℤ-form**; all forms excluded for 31 ≤ d ≤ 43,
  bounds within 1.33 of ρ_d for 6 ≤ d ≤ 30.  Consistency: Q(√5) (classical x²+y²+z²) survives at d = 2;
  Q(ζ₇)⁺ is excluded for classical forms, and indeed 3 of its 15 elements of T₂ need half-integral matrices
  (`src/zeta7_T2.gp`, `results/etype/zeta7_T2.txt`), so it has no classical universal form; for all forms it
  survives (3.71 > 3.659).  Other lattices L ≇ ℤ^d: see the bullets on Thms 6.21 and 6.23 (Problem 9.1).
* **Other lattices, principal case** (Prop. 6.5, Cor. 6.6; `src/zk_lattice.py`, `results/etype/zk_lattice*.txt`):
  L = ℤ^k ⊥ L₀ with min L₀ ≥ 2.  By Kitaoka's E-type property, norm-2 tensors with an L₀ part are pure root ⊗ n,
  and the root elements are units (Lemma 8.2), so T₂ is almost exact; T₃ (classical) is ℤ^k-part, unit ⊗ root
  combinations, or norm-3 vectors of L₀.  Lower bounds: (d/k)ρ_k (Remark 4.5) or the a = 0 pair bound for a D_d
  frame of roots.  **For 3 ≤ d ≤ 13, no field with principal codifferent admits a classical universal
  ℤ-form, for every lattice L.**  E.g. ℤ ⊥ E₈ (d = 9): a₁ ≤ 1, a₂ ≤ 513 + 120, so |Δ|^{1/9} < 8.8 < 9.
  ℤ⁴ ⊥ E₈ (d = 12) needs the E₈ roots in the lower bound: on a Weyl chamber Σ log(q·y) is concave, so a tangent
  plane certifies g₈ ≤ 0.0948630 (`src/e8_roots.py`), giving |Δ|^{1/12} ≥ 15.81, while the programme with T₂…T₅,
  the character-sum bound for non-principal divisors (((1+x)^n + (1−x)^n)/2, Hölder + convexity) and Lemma 6.3
  fails there (`results/etype/zk_lattice_e8.txt`).  ℤ ⊥ E₈, ℤ² ⊥ E₈, ℤ ⊥ D₁₂⁺ are excluded for all forms too.
* **Uniform arguments, principal case** (Thm 6.7, Thm 6.8, Lemma 6.9, Thm 6.10, Cor 6.11).  *Large minimum* (`src/large_min.py`,
  `results/etype/large_min.txt`): if m = min L ≥ max(2, r_d − 1), the layers T_m, T_{m+1} are exact squares of units
  (classical: tensors of rank ≥ 2 have norm ≥ 2m), so Siegel's identity depends only on (N_m, N_{m+1}), which the theta
  series Σ a_j θ₃^{d−8j} Δ₈^j puts on a line.  Lemma 6.3 applied to the N_m/2 unit squares of norm 1/|Δ| is a *lower*
  bound for |Δ|.  Every case allowed by Rains–Sloane is excluded: m = 2, d ∈ {14–17, 19}; m = 3, d ∈ {23, 25};
  m = 4, d ∈ {24–29, 31}.  *Norm-1 vectors* (`src/zk_general.py`, `results/etype/zk_general.txt`): L = ℤ^k ⊥ L₀,
  k ≥ 1, L₀ ∈ {E₈, D₁₂⁺, E₇²⁺, A₁₅⁺, E₈², D₁₆⁺, D₈²⁺, A₁₁E₆⁺}, with #T_ℓ (ℓ ≤ 5) bounded by multisets of vectors
  (Mordell–Ko), prime norms > a from A_a inside the roots, and lower bounds (d/rank R)/g_R from each root component
  (certified g_R for E₆, E₇, E₈, A₁₁, A₁₅, D₈, D₁₂, D₁₆: `src/root_products.py`, `results/etype/root_products.txt`):
  all 32 pairs with 14 ≤ d ≤ 19 excluded.  *Rank 18* (Lemma 6.9, Thm 6.10; `src/rank18_search.gp`,
  `src/rank18.py`, `results/etype/rank18*.txt`): the four rank-18 lattices without norm-1 vectors (count from
  Chenevier, *Unimodular hunting*, arXiv:2410.18788, Table 1.2) are found as p-neighbours of ℤ¹⁸ with distinct root
  systems A₉², D₆³, A₁₇A₁, D₁₀E₇A₁.  A D_n in the roots forces odd prime norms ≥ 2n − 1 (residues of x_{e₁±e_j} are
  disjoint orbits of t ↦ c − t, c = x_{2e₁}); this is needed for ℤ ⊥ D₆³⁺ (19.63 vs 19.76 otherwise).  L₀ (d = 18,
  with T₄–T₆ bounded by multisets) and ℤ ⊥ L₀ (d = 19) are excluded.  **No field of degree 3 ≤ d ≤ 19 with
  principal codifferent admits a classical universal ℤ-form** (Cor 6.11).
* **Degrees 20 and 21** (Lemmas 6.12, 6.13, Thm 6.14; `src/unimod_search.gp`, `src/unimod_construct.gp`,
  `src/prime_phi.py`, `src/prime_cover.py`, `src/general_d20.py`, `results/etype/unimod/`, `results/etype/general/`):
  all lattices without norm-1 vectors of rank 19–23 (3, 12, 12, 28, 49: Chenevier's Table 1.2; determined by root
  system) found by p-neighbours of ℤⁿ and 2-neighbours of found lattices, plus D₂₀⁺, E₈ ⊥ D₁₂⁺, E₈ ⊥ E₇²⁺, E₈ ⊥ A₁₅⁺.
  *Lemma 6.12*: a prime of norm p^f gives an additive surjection L → F_p^f nonzero on all vectors of norm ≤ m(K)+1
  (units); a DFS finds the least f (mostly 2, 4, 8, 3, 9, 5, 7, 11 excluded when m = 2).  *Lemma 6.13*: unit squares
  δ₀x² colliding mod 𝔭 differ by an element of δ₀𝔭 (δ₀𝔭² if 𝔭 | 2), so small primes *raise* the Lemma 6.3 lower bound;
  failing cases are covered by a tree over the numbers of primes of the small norms (two LPs per node: guessed window
  end D₁), with the least number of collisions over all admissible residue maps (22A₁: all 22 roots collide mod a
  prime of norm 4, by the S(3,6,22) structure of its norm-3 vectors).  **No field of degree 3 ≤ d ≤ 22 with
  principal codifferent admits a classical universal ℤ-form.**
* **Degree 23** (Lemmas 6.13, 6.14, Thm 6.15; `src/rerun_safe.py`, `src/rerun_higher.py`, `src/gain_cover.py`,
  `src/l22_cover.py`, `results/etype/general/safe_*.txt`, `d23_L22.txt`).  *Repeated-factor correction*: the divisor
  factor over a multiset of norms (`prime_cover.hgen`) treated each listed norm as a distinct prime; with
  Σ_{t≤a} y^t ≤ (1+y) Σ_j y^{2j} the bound becomes max_j hgen(Y/P_j) Π_{i≤j} (1 − q_i^{−2})^{−1} (`hsafe`), and every
  computation that used it (first pass in degree 23, all covers in degrees 20–23) was repeated; the degree 20–22 first
  passes used the older bounds, which count multiplicities.  *Higher congruences* (Lemma 6.13): the lower bound gains
  Σ_{a<b} v_𝔭(x_a² − x_b²) log N𝔭, and counting x_a ≡ ±x_b mod 𝔭^j for every j gives, for 23 points, 916 (norm 2) and
  349 (norm 3) instead of 506 and 253 (`prime_cover.pgain`).  *Frame lemma* (Lemma 6.14): for L = ℤ ⊥ L₂₂ (roots 22A₁),
  δ₀⁻¹ = 1 + ½Σ x_i² over the 22 root units, and the glue code (self-dual, contains the all-one word) gives Σ x_i ∈ 2O;
  hence every prime of norm 2 or 3 divides the different, at most 11 of each.  Results: the first pass excludes 104 of
  115 pairs, the box cover 9 more (16A₁: 1808 boxes), ℤ ⊥ A₂¹⁰⁺ needs the higher congruences (1171 boxes), and ℤ ⊥ L₂₂
  falls to a one-parameter cover over the total gain G (fractional knapsack for the divisor factor of the small primes):
  14 intervals up to G_max = 28952, lower bound rising from 23 to 2377.  **No field of degree 3 ≤ d ≤ 23 with
  principal codifferent admits a classical universal ℤ-form.**
* **Degree 24** (Lemma 6.16, Thm 6.17; `src/poitou.py`, `src/unimod24.gp`, `src/degree24.py`, `src/rank24.py`,
  `src/z_o23.py`, `results/etype/unimod/rank24.txt`, `phi24_3.txt`, `results/etype/general/d24_*.txt`).  r₂₄ = 5.
  *Explicit formula* (Lemma 6.16): Weil–Poitou with F(x) = f(x/c)/cosh(x/2), f(x) = (1−|x|)cos πx + sin π|x|/π, gives an
  unconditional lower bound that rises with each prime ideal of small norm (24.07 with none, 27.92 with two of norm 2,
  37.72 with six); below the root discriminant for ℚ(√5), ℚ(ζ₇)⁺ and four fields of degree 5–8 (ratio 0.976–0.9999).
  Used at the lower corner of every box.  *Rank 24*: the 156 odd lattices without norm-1 vectors (Chenevier) and the
  24 Niemeier lattices, found by 2-neighbours of the even lattices and of the even neighbours of the odd ones, and
  separated by root system plus the histogram, over norm-3 vectors v, of the sorted per-component counts of roots with
  r·v = ±1 (149 root systems only).  Odd ones have N₃ = 4096 (shadow).  *Results*: k ≥ 2: 64 of 67 in the first pass, 3
  by box covers; k = 1: 41 of 48 with roots, 6 by box covers, 16A₁ by a cover with Lemma 6.16 (487 boxes), ℤ ⊥ O₂₃ (units ±1 only)
  by Lemma 6.16 alone (457 boxes); k = 0, m = 2: 140 of 178 with root-system bounds, 32 more with Lemma 6.12, the last 6
  (8A₁, 12A₁, 16A₁, 24A₁ odd; 24A₁, 12A₂ Niemeier) by box covers (3–93 boxes); odd Leech (m = 3, T₃ and T₄ exact)
  with Lemma 6.12 on its vectors of norm ≤ 4 (residue degrees ≥ 4, 3, 2, 2, 2, 2 above 2, …, 13); Leech by Thm 6.7.
  **No field of degree 3 ≤ d ≤ 24 with principal codifferent admits a classical universal ℤ-form.**
* **Degree 25** (Thm 6.18; `src/unimod25.gp`, `src/degree25.py`, `src/rank25.py`, `src/z_noroots.py`,
  `results/etype/unimod/rank25.txt`, `phi24_2.txt`, `phi25_3.txt`, `results/etype/general/d25_*.txt`).  r₂₅ = 4, so
  minimum ≥ 3 is Thm 6.7.  *Rank 25*: all 368 lattices without norm-1 vectors (327 root systems; Chenevier), found by
  2-neighbours of ℤ ⊥ L₂₄ and then of found lattices along sums of a few short vectors (the last one, D₅A₁₉, needs
  this); all have roots, and N₃ = 3600 + 2N₂ (the shadow has no vector of norm ¼).  *Results*: k ≥ 2: 111 of 115 in the
  first pass, 4 by covers (5–9 boxes), ℤ² ⊥ O₂₃ 17 boxes; k = 1: 137 of 178 with roots, 41 by covers with Lemma 6.16
  (3–627 boxes), ℤ ⊥ Leech 533 and ℤ ⊥ odd Leech 509 boxes; k = 0: 267 of 368, 95 more with Lemma 6.12, the last 6
  (2A₁, 6A₁, 10A₁, 14A₁, 2A₂, A₂A₁⁷) by covers (3–59 boxes).
  **No field of degree 3 ≤ d ≤ 25 with principal codifferent admits a classical universal ℤ-form.**
* **Classification-free criterion, degrees 14–31** (Lemmas 6.19, 6.20, Thm 6.21; `src/uniform.py`,
  `results/etype/general/uniform_sweep.txt`).  *Trade-off*: with c fixed, a prime ideal of norm q adds g_q(c) to the
  lower bound of Lemma 6.16 and multiplies the divisor sums of Siegel's identity for [O_K] by at most q/(q−1); the
  ratio g_q/(2 log(q/(q−1))) is ≥ ρ ≈ 1.03–1.33 for all q < Q (Q = 64, 128, 256), so the small prime ideals can be moved
  to the lower bound, and a field exists only if V(B^d)(4π²)^d B^{−3d/2} · Q/(Q−1) · (B/P₀)^{d/(2ρ)} ≥ 1, with V the
  linear programme with divisor factor from the prime ideals of norm ≥ Q only.  *Theta series*: L₀ enters only through
  N_b, b ≤ 6, which are affine in a₂ (and s₀ = −2^{n−36}a₃, the number of characteristic vectors of norm n − 24, for
  n ≥ 24); admissible = a₀ = 1, a₁ = −2n, N_b ≥ 0 even, shadow coefficients ≥ 0 integral, N₂ ≤ R(n).  *Lemma 6.20*:
  a component D_r (r ≥ 5) of L₀ has n − r ∈ {0, 8} or ≥ 12, with L₀ = D_n^+ if n = r and r even if n − r = 8 (the
  complement N of D_r becomes unimodular of minimum ≥ 2 after adjoining the class glued to e₁); checked against all
  known root systems of ranks 19–25.  *Result*: all 1928 families (k, n, s₀, m) of degrees 14–31 besides ℤ^d are
  excluded by one strip each, criterion ≤ 0.912; ℤ^d is Thm 6.1.
  **No field of degree 3 ≤ d ≤ 31 with principal codifferent admits a classical universal ℤ-form**; for d ≤ 25 this
  reproves the classification-based theorems without lattice lists, residue degrees or covers.
* **Degrees 32–43: the principal classical case is complete** (Lemma 6.22, Thm 6.23, Cor 6.24; `src/uniform.py` mode
  `poly`, `results/etype/general/uniform_sweep_32_43.txt`).  *Lemma 6.22*: for ℓ ≤ 8 every integral M ∈ S_ℓ(L) is a sum
  of squares, except, for ℓ = 8, one matrix per orthogonal summand E₈ (AM–GM on Tr(NH) with det N·det H ≤ (ℓ/r)^r,
  Mordell–Ko for r ≤ 5, unimodular lattices of rank ≤ 8, det-2 lattices glued to A₁); so T₇, T₈ are bounded by multisets
  (+ ≤ 5 for T₈), contrary to the earlier belief that T₇ was out of reach.  *Polytope*: with 3–4 free theta coefficients,
  the region N_b ≥ 0 (b ≤ 14), 14 shadow coefficients ≥ 0, N₂ ≤ R(n) is cut into strips in N₂, and the extreme N_b, b ≤ 8,
  are LPs (HiGHS) certified exactly by rational dual vectors (Farkas vectors for empty strips); E₈⁴, D₁₆⁺², E₈⁵, D₂₀⁺²,
  E₈²D₂₄⁺ etc. lie inside.  The Lemma 6.3 factors at the iterated upper bound for |Δ| are needed only for k = 0, m = 2,
  d = 40–43.  *Result*: 390 families and 84 cases D_n⁺, all excluded, criterion ≤ 0.866 (two strips for d = 42, 43,
  k = 0, one otherwise).  **No field of degree 3 ≤ d ≤ 43 with principal codifferent admits a classical universal
  ℤ-form.**  Open (Problem 9.1): non-classical forms with L ≇ ℤ^d (M only half-integral; T_ℓ bounded through Φ₈).
* **Lemma 6.3 in the non-principal case** (`src/zd_nonprincipal.py`, modes `amgm`, `condamgm`): the near-maximal-norm
  factor applies to the main and cross terms of Prop. 8.12 (any field).  With η(K) ≥ 2 the gain is about 1%
  (d = 9, E = 2: 49.5 → 48.9; `results/etype/zd_nonprincipal_amgm.txt`).  Under condition (N) over 𝔤 (E = 1) it
  extends **Cor. 8.14 to 14 ≤ d ≤ 33** (was 17–33; also d = 29 with L = r_d) and **Cor. 8.18 to 14 ≤ d ≤ 33** with
  L* = 4 (d = 14–23, 25), 5 (29), 6 (24, 26–28, 30, 31), 7 (32, 33)
  (`results/etype/zd_nonprincipal_conditional_amgm.txt`).  Still open with E = 1: d ≤ 13 (19.66 vs 19.12 at
  d = 13) and d ≥ 34 (Hermite floors).
* **Condition (N) at primitive elements** (Prop. 8.19): δ ∈ O^∨ is *primitive* if δ𝔇 has no principal divisor ≠ O.
  (1) Every ν ∈ T_ℓ is δγ with γ ∈ O⁺ and δ primitive self-minimal of trace ≤ ℓ (descent by Lemma 8.2).
  (2) δ𝔇 then has ≤ D(Cl_K) − 1 prime factors (zero-sum free; Davenport constant).  (3) (N) holds at δ if
  δ𝔇 = 𝔠² with 𝔠 in the class of 𝔤⁻¹.  (4) For classical Q, (N) at primitive self-minimal δ of trace ≤ L
  gives T_ℓ ⊆ λ{cᵗMc : M integral} for all ℓ ≤ L, since Q(v)Q(n) = (Q⊗Q)(v⊗n) with v⊗n ∈ 𝔤⊗(N⊗N).  So
  Problem 9.3 needs (N) only at primitive self-minimal non-square elements of trace ≤ 12; for Cl = ℤ/3 (the
  nonic fields) δ𝔇 is one prime or two primes in one class.  (N) is locally always true; the question is
  global (representation by the O-lattice 𝔤⊗N).  Not proved.
* **Non-principal nonic fields** (`src/nonprincipal_check.gp`, `results/etype/nonprincipal_nonic.txt`): the
  5 abelian nonic fields of conductor ≤ 200 with non-principal codifferent (conductors 133, 171, 189;
  h = 3, all unit signatures) fail condition (N) at an element of a cubic subfield (minimal polynomial
  x³−8x²+15x−7, conductor 19, or 2−ζ₉−ζ₉⁻¹), confirmed at every conjugate.  With Prop. 7.1, none of the
  50 abelian fields of degree 9, 10, 11, 13 and conductor ≤ 200 has a universal ℤ-form.
* **Open** (§9): is L ≅ ℤ^d for d ≥ 9? all forms for 9 ≤ d ≤ 30, classical d = 9, 10;
  the non-principal case: bound η(K) for universal fields, or prove condition (N) over 𝔟 for elements
  of twisted trace ≤ r_d (for r_d = 2 only fields with m(K) = 1, where 2 is irreducible); bounding n_μ is
  equivalent to the conclusion for fields with large V(K).
