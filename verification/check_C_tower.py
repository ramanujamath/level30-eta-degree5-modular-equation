"""Part C: the symmetric sextic F, the 5-adic Newton polygons and the
recursive class polynomials M_0, M_1, M_2, M_3.

  Lemma 10.1  X^6 Y^6 F(X - 1/X, Y - 1/Y) = R(X,Y) * Y^6 R(X, -1/Y) with
              R(X,Y) = (X^5 - Y)(Y^5 - X) - 5 X^3 Y^3,  hence F(t_{r+1}, t_r) = 0;
              F(T,1) = (T-1) M_1(T)
  Sec. 10.2   F(1+u,1+e) = sum a_j(e) u^j (printed a_j)
  Lemma 10.3  Newton polygon of F(1+u, s) for v_5(s-1) = 5^{-r}
  Thm 10.4    Res_S(M_r(S), F(T,S)) = M_{r-1}(T)^5 M_{r+1}(T)  for r = 1, 2;
              Newton polygons of M_1(1+u), M_2(1+u), M_3(1+u)
  Sec. 10     J = Lambda(t);  C_1;  relative quintic Theta_1;  M_2 printed;
  Thm 10.6    universal relative quintic;  Thm 10.7 Eisenstein property (r = 1)
  numerics   t_r = X_r - 1/X_r for r = 0..3 are roots of M_r, F(t_{r+1}, t_r) = 0
"""
import sys
import os
import time
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from fractions import Fraction as Fr
from decimal import Decimal as D
from l30lib import (check, summary, mv_add, mv_mul, mv_pow, mv_subs, mv_var, mv_const,
                    mv_coeff_in, mv_sub, mv_eval, pmul, padd, psub, pscale, pdivmod, pnorm,
                    peval, pcompose, ppow, resultant, lagrange_interp, irreducible_mod_p,
                    vp, newton_polygon, set_precision, eta_real, dpi, real_root_newton, pderiv)

NV = 2
F_terms = {
    (6, 0): 1, (0, 6): 1, (5, 5): -1, (5, 3): -5, (3, 5): -5, (5, 1): -5, (1, 5): -5,
    (3, 3): -20, (3, 1): -10, (1, 3): -10, (2, 2): 5, (4, 0): 5, (0, 4): 5,
    (2, 0): 15, (0, 2): 15, (1, 1): 19, (0, 0): -5,
}
F = dict(F_terms)
M0 = [-1, 1]
M1 = [-16, -20, -40, -5, -10, 1]


def F_in_S(T0):
    """F(T0, S) as a univariate polynomial in S."""
    out = [0] * 7
    for (a, b), c in F.items():
        out[b] += c * T0 ** a
    return pnorm(out)


print("== Lemma 10.1: from the CM recursion to the sextic ==")
check("F(T,S) = F(S,T)", all(F.get((b, a), 0) == c for (a, b), c in F.items()))
# G(X,Y) = X^6 Y^6 F(X - 1/X, Y - 1/Y): substitute T^a -> X^{6-a}(X^2-1)^a etc.
G = {}
for (a, b), c in F.items():
    px = pmul([0] * (6 - a) + [1], ppow([-1, 0, 1], a))
    py = pmul([0] * (6 - b) + [1], ppow([-1, 0, 1], b))
    for i, ci in enumerate(px):
        for j, cj in enumerate(py):
            if ci and cj:
                G[(i, j)] = G.get((i, j), 0) + c * ci * cj
G = {k: v for k, v in G.items() if v}
R = {(5, 5): 1, (6, 0): -1, (0, 6): -1, (1, 1): 1, (3, 3): -5}
# check R(X,Y) = (X^5 - Y)(Y^5 - X) - 5X^3Y^3
Rcheck = mv_add(mv_mul({(5, 0): 1, (0, 1): -1}, {(0, 5): 1, (1, 0): -1}), {(3, 3): -5})
check("R(X,Y) = (X^5-Y)(Y^5-X) - 5X^3Y^3 expands as X^5Y^5 - X^6 - Y^6 + XY - 5X^3Y^3", Rcheck == R)
# divide G by R with respect to Y (R has Y-leading term -Y^6)
rem = dict(G)
quot = {}
while True:
    ydeg = max((k[1] for k in rem), default=-1)
    if ydeg < 6:
        break
    for (i, j), c in list(rem.items()):
        if j == ydeg:
            # term c X^i Y^j = (-c X^i Y^{j-6}) * (-Y^6) + ...
            m = {(i, j - 6): -c}
            quot = mv_add(quot, m)
            rem = mv_sub(rem, mv_mul(m, R))
            break
check("X^6 Y^6 F(X-1/X, Y-1/Y) = R(X,Y) * (cofactor) exactly", rem == {})
cof2 = {}
for (i, j), c in R.items():
    cof2[(i, 6 - j)] = cof2.get((i, 6 - j), 0) + c * (-1) ** j
check("the cofactor is Y^6 R(X, -1/Y):  X^6Y^6 F(X-1/X, Y-1/Y) = R(X,Y) Y^6 R(X,-1/Y)",
      quot == {k: v for k, v in cof2.items() if v})

print("\n== Section 10.2: bottom of the tower and the coefficients a_j ==")
F1S = F_in_S(1)
check("F(1,S) = (S-1) M_1(S)", F1S == pmul([-1, 1], M1))
# F(1+u, 1+v)
Fuv = {}
for (a, b), c in F.items():
    pu = ppow([1, 1], a)
    pv = ppow([1, 1], b)
    for i, ci in enumerate(pu):
        for j, cj in enumerate(pv):
            Fuv[(i, j)] = Fuv.get((i, j), 0) + c * ci * cj
aj = {}
for j in range(7):
    aj[j] = pnorm([Fuv.get((j, k), 0) for k in range(7)])
claimed = {
    0: pmul([0, 1], [-90, -150, -105, -35, -5, 1]),
    1: [-90, -426, -525, -345, -125, -25],
    2: pscale([30, 105, 115, 72, 25, 5], -5),
    3: pscale([21, 69, 72, 44, 15, 3], -5),
    4: pscale([7, 25, 25, 15, 5, 1], -5),
    5: pscale([5, 25, 25, 15, 5, 1], -1),
    6: [1],
}
for j in range(7):
    check(f"a_{j}(v) matches the printed polynomial", aj[j] == claimed[j])
check("M_1(1+u) = u^5 - 5u^4 - 35u^3 - 105u^2 - 150u - 90", pcompose(M1, [1, 1]) == [-90, -150, -105, -35, -5, 1])

print("\n== Lemma 10.3: Newton polygon of F(1+u, s) ==")


def val_min(poly, alpha):
    """min over monomials of v5(c_i) + i alpha, and the list of minimisers"""
    vals = [(vp(c, 5) + i * alpha, i) for i, c in enumerate(poly) if c]
    m = min(v for v, _ in vals)
    return m, [i for v, i in vals if v == m]


claimed_val = {0: (0, 6), 1: (0, 1), 2: (1, 3), 3: (1, 0), 4: (1, 0), 5: (0, 5), 6: (0, 0)}  # (const, mult of alpha)
ok = True
for j in range(7):
    c0, c1 = claimed_val[j]
    for alpha in (Fr(1, 25), Fr(1, 125), Fr(1, 625), Fr(1, 5 ** 8)):
        m, mins = val_min(aj[j], alpha)
        ok &= (m == c0 + c1 * alpha) and len(mins) == 1
# linear-in-alpha argument: the claimed minimising monomial is <= every other one at
# alpha = 0 and strictly smaller at alpha = 1/25, hence strictly smaller on (0, 1/25]
ok2 = True
for j in range(7):
    c0, c1 = claimed_val[j]
    for i, c in enumerate(aj[j]):
        if not c:
            continue
        lin = (vp(c, 5), i)              # value v5(c) + i alpha
        if lin == (c0, c1):
            continue
        at0 = lin[0] - c0
        at1 = (lin[0] + Fr(lin[1], 25)) - (c0 + Fr(c1, 25))
        ok2 &= at0 >= 0 and at1 > 0
check("v_5(a_j(v)) = (6a, a, 1+3a, 1, 1, 5a, 0) when v_5(v) = a = 5^{-r}, r = 2..8", ok)
check("... and for every a in (0, 1/25] (linear comparison of all monomials)", ok2)
# convexity: (0,6a) -> (1,a) -> (6,0) with the other points strictly above
ok = True
for alpha in (Fr(1, 25), Fr(1, 5 ** 6)):
    vals = [6 * alpha, alpha, 1 + 3 * alpha, Fr(1), Fr(1), 5 * alpha, Fr(0)]
    segs = newton_polygon(vals)
    ok &= segs == [(0, 1, -5 * alpha), (1, 6, -alpha / 5)]
check("Newton polygon: slopes -5a (length 1) and -a/5 (length 5)", ok)
# r = 1: v = t_1 - 1 is a root of m(v) = M_1(1+v); reduce a_1..a_6 modulo m and read valuations with v_5(v) = 1/5
m = pcompose(M1, [1, 1])
quot_vals = []
for j in range(1, 7):
    _, r = pdivmod([Fr(x) for x in aj[j]], [Fr(x) for x in m])
    if not r:
        quot_vals.append(None)
        continue
    terms = [vp(c, 5) + Fr(i, 5) for i, c in enumerate(r) if c]
    quot_vals.append(min(terms))
check("r = 1: F(1+u, t_1)/u has coefficient valuations (1/5, 8/5, 1, 1, 1, 0)",
      quot_vals == [Fr(1, 5), Fr(8, 5), 1, 1, 1, 0])
check("r = 1: its Newton polygon is one segment of slope -1/25",
      newton_polygon(quot_vals) == [(0, 5, Fr(-1, 25))])

print("\n== Section 10: J = Lambda(t), C_1, Theta_1 ==")
P = [2, 0, 36, 0, 105, 0, 112, 0, 54, 0, 12, 0, 1]
# X^12 + X^-12 = P(X - 1/X): compare X^12 P(X - 1/X) with X^24 + 1
acc = []
for k, c in enumerate(P):
    if c:
        t = pmul([0] * (12 - k) + [1], ppow([-1, 0, 1], k))
        acc = padd(acc, pscale(t, c))
check("X^12 + X^-12 = Lambda(X - 1/X) with Lambda = T^12+12T^10+54T^8+112T^6+105T^4+36T^2+2",
      acc == [1] + [0] * 23 + [1])
check("Lambda(1) = 322, Lambda'(1) = 1728", peval(P, 1) == 322 and peval(pderiv(P), 1) == 1728)
# C_1(Y) = Res_T(M_1(T), Y - P(T)) = prod (Y - P(alpha))
ys = list(range(6))
vals = [resultant([Fr(x) for x in M1], padd([Fr(y)], [Fr(-c) for c in P])) for y in ys]
C1 = lagrange_interp(ys, vals)
C1_claim = [-3062461682170912, -38351326832560, 60670882608560, -6962121607640, -2850986092490, 1]
check("C_1 = Res_T(M_1(T), Y - Lambda(T)) is the printed quintic", [int(c) for c in C1] == C1_claim and
      all(c.denominator == 1 for c in C1))
# Q_1: F(T,s) = (T-1) Q_1(T) modulo M_1(s)


def reduce_mod(poly_s, mod):
    return pdivmod([Fr(x) for x in poly_s], [Fr(x) for x in mod])[1]


Fcoef_T = {}
for (a, b), c in F.items():
    Fcoef_T.setdefault(a, [0] * 7)
    Fcoef_T[a][b] += c
FT = [reduce_mod(Fcoef_T.get(a, [0]), M1) for a in range(7)]     # coefficients in Q[s]/M1
# synthetic division by (T - 1)
qcoef = [None] * 6
carry = []
for a in range(6, 0, -1):
    carry = padd(FT[a], carry)
    qcoef[a - 1] = carry
remainder = padd(FT[0], carry)
remainder = reduce_mod(remainder, M1) if remainder else []
Q1_claim = {
    5: [1],
    4: [-15, -25, -40, -10, -10],
    3: [-10, -25, -40, -10, -10],
    2: [-90, -135, -240, -55, -60],
    1: [-75, -135, -235, -55, -60],
    0: [-155, -216, -435, -90, -110],
}
check("F(T, s) = (T-1) Theta_1(T) mod M_1(s) with the printed Theta_1",
      remainder == [] and all(pnorm(qcoef[k]) == [Fr(x) for x in Q1_claim[k]] for k in range(6)))

print("\n== Theorem 10.4: resultant recursion ==")


def res_tower(Mr, deg_out):
    pts = list(range(-(deg_out // 2), deg_out - deg_out // 2 + 1))
    MrF = [Fr(x) for x in Mr]
    vals = [resultant(MrF, [Fr(x) for x in F_in_S(t)]) for t in pts]
    return lagrange_interp(pts, vals)


t0 = time.time()
Res1 = res_tower(M1, 30)
q, r = pdivmod(Res1, ppow([Fr(-1), Fr(1)], 5))
M2 = q
check("Res_S(M_1(S), F(T,S)) = (T-1)^5 M_2(T), M_2 monic in Z[T] of degree 25",
      r == [] and len(M2) == 26 and M2[-1] == 1 and all(c.denominator == 1 for c in M2))
M2_claim = [-218322850816, -843472358400, -2061257142400, -3543529144000, -5074486942900,
            -6007079479120, -6304160494125, -5758355288575, -4775735746725, -3529372966575,
            -2392103875740, -1462435912500, -822322413300, -419624279700, -196445934750,
            -83580007530, -32386050750, -11338970250, -3582093500, -997593300, -250351760,
            -51088100, -9765725, -1146575, -154725, 1]
check("M_2 equals the printed degree-25 polynomial", [int(c) for c in M2] == M2_claim)
check("M_2 is irreducible mod 11", irreducible_mod_p(M2_claim, 11))
# Res_S(M1, Q1) computed in Q[s]/M1 agrees too (norm of Q_1)
for nm, Mr, deg in (("M_1", M1, 5), ("M_2", M2_claim, 25)):
    sh = pcompose([Fr(x) for x in Mr], [1, 1])
    segs = newton_polygon([vp(c, 5) for c in sh])
    check(f"Newton polygon of {nm}(1+u) is the single segment (0,1)-({deg},0)",
          segs == [(0, deg, Fr(-1, deg))])
Res2 = res_tower(M2_claim, 150)
q, r = pdivmod(Res2, ppow([Fr(x) for x in M1], 5))
M3 = q
check("Res_S(M_2(S), F(T,S)) = M_1(T)^5 M_3(T), M_3 monic in Z[T] of degree 125",
      r == [] and len(M3) == 126 and M3[-1] == 1 and all(c.denominator == 1 for c in M3),
      f"{time.time() - t0:.1f}s")
M3i = [int(c) for c in M3]
sh = pcompose([Fr(x) for x in M3i], [1, 1])
segs = newton_polygon([vp(c, 5) for c in sh])
check("Newton polygon of M_3(1+u) is the single segment (0,1)-(125,0): M_3 irreducible over Q_5",
      segs == [(0, 125, Fr(-1, 125))])
with open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "M3_coefficients.txt"), "w") as fh:
    fh.write("# M_3(T) = sum_{k=0}^{125} c_k T^k ; one line per k: k c_k\n")
    for k, c in enumerate(M3i):
        fh.write(f"{k} {c}\n")
print(f"    (M_3 written to M3_coefficients.txt; largest coefficient has {max(len(str(abs(c))) for c in M3i)} digits)")

print("\n== Theorems 10.6-10.7: relative quintic, Eisenstein ==")
# variables (T, R, S): check (T - R) Q(T) + F(R, S) == F(T, S)
NV3 = 3
Tv, Rv, Sv = mv_var(0, NV3), mv_var(1, NV3), mv_var(2, NV3)


def S_poly(coeffs):
    return {(0, 0, i): c for i, c in enumerate(coeffs) if c}


Aq = S_poly([0, 5, 0, 5, 0, 1])          # S^5 + 5S^3 + 5S
Bq = S_poly([0, 10, 0, 20, 0, 5])        # 5S^5 + 20S^3 + 10S
Cq = S_poly([15, 0, 5])                  # 5S^2 + 15
Dq = S_poly([0, 19, 0, -10, 0, -5])      # -5S^5 - 10S^3 + 19S
c5 = mv_const(1, NV3)
c4 = mv_sub(Rv, Aq)
c3 = mv_add(mv_mul(Rv, c4), mv_const(5, NV3))
c2 = mv_sub(mv_mul(Rv, c3), Bq)
c1 = mv_add(mv_mul(Rv, c2), Cq)
c0 = mv_add(mv_mul(Rv, c1), Dq)
Qr = {}
for k, ck in enumerate([c0, c1, c2, c3, c4, c5]):
    Qr = mv_add(Qr, mv_mul(ck, mv_pow(Tv, k, NV3)))
F3 = {(a, 0, b): c for (a, b), c in F.items()}
FR = {(0, a, b): c for (a, b), c in F.items()}
lhs = mv_add(mv_mul(mv_sub(Tv, Rv), Qr), FR)
check("(T - R) Theta_r(T) + F(R, S) = F(T, S) identically (B_5,B_3,B_2,B_1 as printed)", lhs == F3)
check("F(0,S) = S^6 + 5S^4 + 15S^2 - 5", F_in_S(0) == [-5, 0, 15, 0, 5, 0, 1])
# Eisenstein at the prime above 5 for r = 1: v_5(N_{E1/Q}(coefficient of Q_1(1+u)))
Q1 = [[Fr(x) for x in Q1_claim[k]] for k in range(6)]
# Q_1(1+u) = sum_k Q1[k] (1+u)^k
shifted = [[] for _ in range(6)]
for k in range(6):
    bk = ppow([1, 1], k)
    for i, b in enumerate(bk):
        shifted[i] = padd(shifted[i], pscale(Q1[k], b))
norms = []
for i in range(5):
    c = reduce_mod(shifted[i], M1)
    norms.append(resultant([Fr(x) for x in M1], c) if c else 0)
ok = vp(norms[0], 5) == 1 and all(n == 0 or vp(n, 5) >= 1 for n in norms[1:])
check("Theta_1(1+u) is Eisenstein at the prime of E_1 above 5 (norm valuations)", ok,
      "v5(N(coeffs)) = " + str([vp(n, 5) if n else "inf" for n in norms]))

print("\n== numerics: t_r = X_r - 1/X_r ==")
set_precision(420)
PI = dpi()
R_x = {1: -1, 2: 1, 3: 1, 6: -1}
X = {}
for r in range(0, 4):
    y = D(5) ** r * D(30).sqrt() / 6
    X[r] = eta_real(R_x, y)
t = {r: X[r] - 1 / X[r] for r in X}
check("t_0 = 1 (X_0 = phi)", abs(t[0] - 1) < D(10) ** -400)
check("t_0 < t_1 < t_2 < t_3", t[0] < t[1] < t[2] < t[3],
      ", ".join(f"t{r}={float(t[r]):.6g}" for r in t))


def Fnum(a, b):
    return sum(D(c) * a ** i * b ** j for (i, j), c in F.items())


def rel_check(poly, x, tol_digits=350):
    """|poly(x)| relative to the size of its terms, and the Newton correction."""
    pd = [D(c) for c in poly]
    val = peval(pd, x)
    size = sum(abs(c) * abs(x) ** k for k, c in enumerate(pd))
    der = peval([D(c) for c in pderiv(poly)], x)
    return abs(val) / size < D(10) ** -tol_digits and abs(val / der) / abs(x) < D(10) ** -tol_digits


check("M_1(t_1) = 0", rel_check(M1, t[1]))
check("M_2(t_2) = 0", rel_check(M2_claim, t[2]))
check("M_3(t_3) = 0", rel_check(M3i, t[3], 300))
ok = all(abs(Fnum(t[r + 1], t[r])) / (abs(t[r + 1]) ** 6 * abs(t[r]) ** 5) < D(10) ** -350 for r in range(3))
check("F(t_{r+1}, t_r) = 0 for r = 0, 1, 2", ok)
J1 = peval([D(c) for c in P], t[1])
check("J_1 = Lambda(t_1) = X_1^12 + X_1^-12 is a root of C_1",
      abs(J1 - (X[1] ** 12 + X[1] ** -12)) < D(10) ** -380 and rel_check(C1_claim, J1))

summary()
