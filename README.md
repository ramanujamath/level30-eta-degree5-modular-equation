# A Ramanujan-type degree-five modular equation for a level-30 eta quotient

**Sumit Kumar Jha**, Greater Noida, Uttar Pradesh, India (sumitkumarjha75@gmail.com)

This repository holds the manuscript (LaTeX source and PDF), an audit of the earlier version, and pure-Python scripts that reproduce every computation used in the proofs.

## The paper in brief

The subject is the level-30 eta quotient

$$U(\tau)=\frac{\eta(2\tau)^3\eta(3\tau)^3}{\eta(\tau)^2\eta(6\tau)^2\eta(10\tau)\eta(15\tau)}=q^{-1}+2+2q+q^2-q^3+\cdots,$$

which appears in the three-parameter Rogers–Ramanujan family of Paudel, Sellers and Wang. The main results:

* **Elliptic curve.** With the weight-two form Ω = η(τ)η(3τ)η(5τ)η(15τ) + 2η(2τ)η(6τ)η(10τ)η(30τ), the function W = q(dU/dq)/Ω satisfies W² = U(U−1)(U−4)(U−5). This curve is birational to LMFDB 15.a6.
* **Degree-5 relation.** There is an explicit relation Φ₀(U(τ),U(5τ)) + W(τ)Φ₁(U(τ),U(5τ)) = 0, of degree 5 in U(5τ). Modulo 5 it reduces to the Frobenius relation U(5τ) ≡ U(τ)⁵.
* **Atkin operator.** U₅(U) = 3 − ξ, U₅(U²) = 13 − 5ξ², U₅(U³) = 60 − 25ξ³ and U₅(U⁴) = 281 − 125ξ⁴, where ξ is an explicit eta quotient. A five-term recurrence gives U₅(Uᵐ) for every m.
* **Congruences.** Three infinite families of coefficient congruences for powers of U, modulo 5, 25 and 125.
* **Reciprocal equation and CM recursion.** In the Apéry–Beukers coordinate x = η(2τ)η(3τ)/(η(τ)η(6τ)), the relation becomes (x⁵ − x(5τ))(x(5τ)⁵ − x) = 5(x·x(5τ))³. At τ = i/√(6·5ⁿ) it gives a recursion that starts from the golden ratio.
* **The 5-adic tower.** The invariants J_r = H(i/(5^r√30)) + H(i/(5^r√30))⁻¹ have degree exactly 5^r, and 5 is totally ramified in Q(J_r). Their minimal polynomials satisfy Res_S(M_r(S), F(T,S)) = M_{r−1}(T)⁵ M_{r+1}(T) for one fixed symmetric sextic F. Each step is an Eisenstein quintic.
* **Class field theory.** K(J_r), with K = Q(√−30), is the subfield of the ring class field of conductor 5^r fixed by the 2-torsion. It is dihedral of degree 2·5^r over Q, and the union over r is the anticyclotomic Z₅-extension of K.

## Repository layout

| Path | Contents |
|---|---|
| `paper/main.tex`, `paper/main.pdf` | The rewritten manuscript (21 pages) |
| `AUDIT.md` | Audit of the earlier version: corrections, closed gaps, notation changes, independent confirmations |
| `original/` | The earlier version that was audited |
| `verification/` | Verification scripts (Python standard library only) |
| `verification/M3_coefficients.txt` | The degree-125 class polynomial M₃ |

## Reproducing the computations

```bash
python3 verification/run_all.py
```

This runs 170 exact checks in about 25 seconds and needs no third-party packages. The checks use integer and rational arithmetic, plus the `decimal` module for high-precision numerics.

| Script | What it checks |
|---|---|
| `check_A_qseries.py` | q-series identities: the elliptic relation (Sturm bound), the degree-5 relation (valence bound), reduction mod 5, U₅ traces, the Newton recurrence, the congruence towers, the Apéry parameter |
| `check_B_singular_values.py` | the singular value at i/√6, the reciprocal equation, the CM recursion, x₃ and U(τ₃), Lucas limits |
| `check_C_tower.py` | the sextic F, Newton polygons, the class polynomials M₁, M₂, M₃ (degrees 5, 25, 125), the relative quintics, the Eisenstein property |
| `check_D_class_groups.py` | the class groups Cl(Z + 5^r O_K) for r ≤ 3, and a Frobenius test of the class-field identification for all good primes p < 20 000 (r = 1) and p < 60 000 (r = 2) |

## Building the PDF

```bash
cd paper && latexmk -pdf main.tex
```
