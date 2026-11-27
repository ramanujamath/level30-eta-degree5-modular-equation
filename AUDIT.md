# Audit of the original manuscript

**Original:** *A Ramanujan-Type Degree–Five Modular Equation for a Level–30 Eta Quotient*, by Sumit Kumar Jha, 41 pages (`ramanujan_level30_modular_equation_final.pdf`).
**Rewrite:** `paper/main.tex` (compiled to `paper/main.pdf`).
**Checks:** `verification/`. There are 170 automated checks and all pass; run `python3 verification/run_all.py`.

Every explicit formula, polynomial, expansion, cusp-order table, valuation table and numerical value in the original was recomputed independently. **No mathematical result of the original turned out to be false.** The problems were in presentation, normalisation, and in how some proofs were put together. Each item below gives what was wrong and what the rewrite does about it. Section numbers refer to the original.

## A. Points that needed correction

| # | Location | Issue | Resolution |
|---|----------|-------|------------|
| A1 | §6, reduced Frobenius equation | After substituting Y = X⁵ + 5Z and dividing by 5, the original prints the result mod 5 as `2X²Z + W(X²−1)² + 3X⁵ + 3X³ + 4X²`. Two lines later it says the Z-derivative is `2X²⁰`. The actual reduction is **X¹⁸ times** the printed expression (`check_A`, Prop. 3.3). So the derivative 2X²⁰ is right, but the displayed equation has silently been divided by X¹⁸. | Both statements are now made with the factor X¹⁸ written out. |
| A2 | §6, Hensel's lemma "in Z₅((q))" | Z₅((q)) is not 5-adically complete: a 5-adically convergent sum of Laurent series can have unbounded pole order. So Hensel's lemma does not apply there as stated. | Rephrased as Newton iteration in (Z/5ᵏZ)((q))[W]. There the ideal (5) is nilpotent, and the root congruent to U⁵ is unique modulo every 5ᵏ. |
| A3 | §9.3, after Thm 6 | "The case k = 2 is the previously obtained family" refers to a result that appears nowhere in the paper. | Removed. The rewrite instead notes that k ≥ 2 (mod 25) and k ≥ 3 (mod 125) are needed: the natural k = 1 and k = 2 analogues fail (`check_A`). |
| A4 | §13.2, Enge–Schertz hypothesis | The condition is written e(p₂ − 1) = 24. The Enge–Schertz condition is e(p₁ − 1)(p₂ − 1) ≡ 0 (mod 24). With p₁ = 2 the two agree numerically, but the formula as printed is not the hypothesis of the theorem. | Stated correctly. |
| A5 | §7 ("special fibre") | The nodal reduction, its multiplicative normalisation, and the claim that "the q-expansion selects S = R⁵" are heuristic. Nothing later depends on them. | Kept as a clearly labelled **Remark**, not as a result. |

## B. Gaps in proofs, now closed

| # | Location | Issue | Resolution |
|---|----------|-------|------------|
| B1 | Thms 11, 14, 15 (logical order) | The exact degree [Q(J_r):Q] = 5^r was first proved from the Enge–Schertz upper bound plus a ramification lower bound. Later (§14.4) the paper itself notes that [Q(t_r):Q] = 5^r follows from the modular equation alone. The two routes were mixed, so it was unclear what depends on class field theory. | **Restructured.** §10 of the rewrite proves the following from the modular equation and 5-adic Newton polygons only: irreducibility, degree 5^r, total ramification at 5, Q(t_r) = Q(J_r), the inclusions Q(t_r) ⊂ Q(t_{r+1}), the relative quintics, and the Eisenstein property. Class field theory (§11) is used **only** to identify K(J_r) with the ring class subfield and to get the dihedral / anticyclotomic structure. |
| B2 | §13.3, "compatible 5-adic place" | Branch selection used an inductively built compatible embedding of a growing compositum. That is unnecessary, and the induction as written relies on facts proved only later. | Replaced. Once M_r(t_r) = 0 is known, **any** embedding into an algebraic closure of Q₅ works. The only global input is t_{r+1} ≠ t_{r−1}, which follows from archimedean monotonicity. |
| B3 | Thm 14, proof | The claim that "β occurs as the simple downward root" of F(T, α) for every root α of M_r needs the downward root of F(T, α) to be a root of M_{r−1}. This was not justified. | Added the missing step: α is by construction an upward child of some root γ of M_{r−1}. By symmetry F(γ, α) = 0, and γ has the valuation of the unique downward root, so γ is that root. |
| B4 | §13.6, Q(J_r) ⊂ Q(J_{r+1}) | Derived only through ring class fields. | Also proved directly. Under any 5-adic embedding, t_r is the unique root of F(t_{r+1}, S) of valuation 5^{−r}, so every automorphism fixing t_{r+1} fixes t_r. |
| B5 | Thm 3, pole bound | The bound deg(U₅F) ≤ 5 deg F was justified informally ("pullback multiplies by 5, trace cannot create poles"). | Now Lemma 2.4, proved via the degree-5 correspondence for U₅ when 5 \| N and push-forward of divisors. |
| B6 | Thm 9 | The branches of H^{1/12}, H^{1/4} were left implicit. The PDF rendering of P = (H⁵/H₅)^{1/12} was also garbled. | Everything is written in terms of the eta quotient x = η(2τ)η(3τ)/(η(τ)η(6τ)), so no root needs choosing: P = x⁵/x(5τ) and Q = (x(5τ)/x)³ are eta quotients. |

## C. Presentation and notation

* **Overloaded symbols.** The original uses one letter for several unrelated objects. The rewrite gives each one its own name:

  | Object | Original | Rewrite |
  |---|---|---|
  | the degree-5 polynomial | *H* | Φ = Φ₀ + WΦ₁ |
  | the level-6 function | *H* | H (kept) |
  | multiplier | *P* | P (kept) |
  | J_r = P(t_r) polynomial | *P* | Λ |
  | traces U₅(Uᵐ) | *T_m* | 𝒯_m |
  | Chebyshev polynomials | *T_m* | T_p |
  | reverse branches | *T_j* | u_j |
  | Chebyshev 2nd kind | *U_m* | not needed |
  | weight-2 form | *Ω* | Ω (kept) |
  | ring class field | *Ω_r* | ℛ_r |
  | 2-torsion subgroup | *A_r* | A_r (kept) |
  | degree-5 coefficients | *A(X,Y)* | Φ₀ |
  | discriminant | *D_r* | Δ_r |
  | q d/dq | *D* | D (kept) |
  | the quintic R₃ | *R₃* | M₁ (identical) |
  | ξ and its eta form | *ξ*, *Ξ* | ξ only |

* **Duplicated material** (U₅ defined twice, the eᵢ listed twice, P(T) and M₁ displayed three times, two "total ramification" corollaries) has been merged.
* **Undefined or under-defined notions** are now defined in §2: Γ₀(N), X₀(N), cusps and their widths, the Ligozat order formula, the eta-multiplier criterion with its character, valence and Sturm principles, the Atkin operator, Newton polygons, ring class fields, and anticyclotomic extensions.
* Jargon such as "upward/downward branches", "5-ary tree" and "Frobenius branch" is either defined where first used or replaced by plain statements.

## D. Independent confirmations added

* **Class-field identification, numerically.** The Frobenius pattern predicted by K(J_r) = ℛ_r^{A_r} was checked against the factorisation of M_r modulo every good prime p < 20 000 (r = 1) and p < 60 000 (r = 2). The prediction is: 1 root if p is inert in Q(√−30); deg M_r roots if p splits and its class lies in A_r; no root otherwise. This holds without exception (`check_D`). It confirms the use of Enge–Schertz independently of their paper.
* **M₃ computed.** The degree-125 polynomial M₃ was computed explicitly (coefficients up to 76 digits, written to `verification/M3_coefficients.txt`). It is monic and integral, its 5-adic Newton polygon is a single segment of slope −1/125, and t₃ = X₃ − X₃⁻¹ ≈ 8.87·10²⁵ is a root to 300 digits.
* **A factorisation behind §13.3.** X⁶Y⁶ F(X − 1/X, Y − 1/Y) = R(X,Y) · Y⁶R(X, −1/Y), where R(X,Y) = (X⁵−Y)(Y⁵−X) − 5X³Y³. This makes the elimination step exact (`check_C`).
* **Apéry expansion.** g = Σ Aₙhⁿ was checked directly, so the cited normalisation of h is confirmed.
* **Group structure.** Cl(O_r) ≅ C_{5^r} × C₂ × C₂ was checked by explicit composition of forms for r ≤ 3.

## E. References

* LMFDB 15.a6: confirmed. It is y² + xy + y = x³ + x² − 5x + 2, Cremona 15a3, j = 13997521/225, torsion Z/2 × Z/4.
* Hemmecke–Paule–Radu, *Computer-assisted construction of Ramanujan–Sato series for 1/π*: confirmed to exist (Ramanujan J.; also RISC Report 25-01). Volume and article number were kept as given.
* Paudel–Sellers–Wang, arXiv:2609.13131: not checked online during this audit. Only G(0,0,0) = 2, G(0,0,1) = U − 2 and the Chebyshev recurrence in p are used, and these are quoted as in the original.

## F. Verification map

Numbering is that of the rewrite (`paper/main.pdf`).

| Script | Covers |
|---|---|
| `check_A_qseries.py` | §3: U, Newman conditions, cusp orders. Thm 3.1: the weight-18 form vanishes through q¹⁵⁰ (Sturm bound 108). Prop 3.2. Thm 4.1: zero through q⁶⁷⁴, against the recomputed bound 155. Prop 4.3. Props 5.1, 5.2, 5.4. Thm 5.3 (through q¹²⁵). Thm 5.5 for 5 ≤ m ≤ 25. Cor 5.6. Thms 6.2–6.4, plus failure of the k = 1 and k = 2 analogues. Prop 7.1 and Beukers' g = Σ Aₙhⁿ |
| `check_B_singular_values.py` | Prop 7.2 (exact factorisation over Q(√2); values to 120 digits). Thm 8.1. (9.1). Thm 9.1. Props 9.2–9.5, including an exact characteristic-polynomial derivation of the degree-10 polynomial of U(τ₃) |
| `check_C_tower.py` | Lemma 10.1 (exact factorisation). The a_j. Lemma 10.3. Thm 10.4 for r ≤ 2, with M₃ explicit and its Newton polygon. Cor 10.5 numerically (t_r is a root of M_r for r ≤ 3). Λ, C₁, Θ₁, M₂ of §10.5. Thm 10.6 as a polynomial identity. Thm 10.7 for r = 1 |
| `check_D_class_groups.py` | Prop 11.1 for r ≤ 3, by composition of forms. Cyclicity of (O_K/5^r)^×/(Z/5^r)^× for r ≤ 5. The Frobenius test of Thm 11.3 (Remark 11.5) |
