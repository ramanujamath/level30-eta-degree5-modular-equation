"""Part A: q-series identities for the level-30 eta quotient U.

Checks (numbering follows the rewritten paper, paper/main.tex):
  Sec. 3    eta-quotient conditions, cusp orders, degrees
  Thm 3.1   elliptic relation W^2 = U(U-1)(U-4)(U-5) (Sturm-bound form)
  Prop 3.2  birational map to y^2+xy+y = x^3+x^2-5x+2, j-invariant
  Thm 4.1   degree-5 relation Phi_0(X,Y) + W Phi_1(X,Y) = 0 (valence bound 155)
  Prop 4.3  reduction mod 5 and the Frobenius lift mod 25
  Prop 5.1  U - 5 as an eta quotient;  Prop 5.2  xi as an eta quotient
  Thm 5.3   U_5(U^r) for r = 1..4
  Prop 5.4  reverse quintic (elementary symmetric functions)
  Thm 5.5   Newton recurrence;  Cor 5.6 (mod-5 residue rule)
  Thm 6.2-6.4 congruence towers mod 5, 25, 125
  Prop 7.1  Apery-Beukers parameter h and the relation with z = 1/U
"""
import sys
import os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from fractions import Fraction as Fr
from l30lib import (LS, eta_function, eta_quotient, euler, cusp_order, num_cusps,
                    divisors, index_gamma0, newman_conditions, eta_char_s, check,
                    summary, mv_var, mv_add, mv_mul, mv_pow, mv_from_univ, mv_subs,
                    mv_reduce_square, mv_const, mv_norm, pmul, padd, ppow, pscale)

R_U = {1: -2, 2: 3, 3: 3, 6: -2, 10: -1, 15: -1}
R_U5 = {1: 3, 2: -2, 3: -2, 6: 3, 5: -1, 30: -1}          # U - 5
R_XI = {2: -1, 3: -1, 5: -2, 30: -2, 10: 3, 15: 3}         # xi
R_XI1 = {1: -1, 6: -1, 10: -2, 15: -2, 5: 3, 30: 3}        # xi - 1
R_H = {1: -12, 2: 12, 3: 12, 6: -12}                       # H = 1/h (level 6)
R_G = {1: -5, 2: 7, 3: 7, 6: -5}                           # Apery g

print("== Section 3: the eta quotient U ==")
PREC = 700
U = eta_function(R_U, PREC)
check("U = q^-1 + 2 + 2q + q^2 - q^3 + q^6 + ... (17 terms as printed)",
      U.coeffs(-1, 16) == [1, 2, 2, 1, -1, 0, 0, 1, 1, -3, -1, -1, 3, 2, -3, 2, -1])
for name, r in [("U", R_U), ("U-5", R_U5), ("xi", R_XI), ("xi-1", R_XI1)]:
    s = eta_char_s(r)
    sq = (s.numerator ** 0.5).is_integer() and (s.denominator ** 0.5).is_integer()
    check(f"{name}: weight 0, Newman conditions at level 30, character trivial",
          sum(r.values()) == 0 and newman_conditions(r, 30) and sq, f"s = {s}")

ords = {c: cusp_order(R_U, 30, c) for c in divisors(30)}
check("cusp orders of U on X0(30): (c=1,2,3,5,6,10,15,30) -> (0,2,2,-1,0,-1,-1,-1)",
      [ords[c] for c in divisors(30)] == [0, 2, 2, -1, 0, -1, -1, -1])
check("every denominator c | 30 carries exactly one cusp", all(num_cusps(30, c) == 1 for c in divisors(30)))
deg_U = -sum(min(0, ords[c]) * num_cusps(30, c) for c in divisors(30))
check("U : X0(30) -> P^1 has degree 4", deg_U == 4)
check("[SL2(Z) : Gamma0(30)] = 72", index_gamma0(30) == 72)

print("\n== Theorem 3.1: elliptic relation ==")
f_r = {1: 1, 3: 1, 5: 1, 15: 1}
f1 = eta_function(f_r, PREC)                       # eta(t)eta(3t)eta(5t)eta(15t), = q + ...
f2 = f1.subs_qpow(2)
Omega = f1 + 2 * f2
check("f = eta(t)eta(3t)eta(5t)eta(15t) starts q - q^2 - q^3 + ...", f1.coeffs(1, 4) == [1, -1, -1])
DU = U.deriv_qdq()
Wser = DU * Omega.inv()
quart = U * (U - 1) * (U - 4) * (U - 5)
diff = Wser * Wser - quart
check("W^2 - U(U-1)(U-4)(U-5) vanishes to the working precision",
      diff.is_zero_below(diff.prec), f"checked through q^{diff.prec - 1}")
check("W = -q^-2 + ... (so W/(U(5-U)) -> 1 at infinity)", Wser.trim().v == -2 and Wser[-2] == -1)

# The Sturm-bound version used in the proof.  A0 = eta(2t)^3 eta(3t)^3 = q^{15/24} sA,
# B0 = eta(t)^2 eta(6t)^2 eta(10t) eta(15t) = q^{39/24} sB, C = eta(5t)eta(10t)eta(15t)eta(30t).
a, sA = eta_quotient({2: 3, 3: 3}, 300)
b, sB = eta_quotient({1: 2, 6: 2, 10: 1, 15: 1}, 300)
c, sC = eta_quotient({5: 1, 10: 1, 15: 1, 30: 1}, 300)
check("q-shifts: A0 -> 15/24, B0 -> 39/24, C -> 60/24", (a, b, c) == (Fr(15, 24), Fr(39, 24), Fr(60, 24)))
# B0 D A0 - A0 D B0 = q^{a+b} [ (a-b) sA sB + sB DsA - sA DsB ],  a - b = -1
wr = (-1) * sA * sB + sB * sA.deriv_qdq() - sA * sB.deriv_qdq()
qsB = LS(1, sB.c, sB.prec + 1)          # q^{b-a} sB = q sB
Om = eta_function(f_r, 300) + 2 * eta_function(f_r, 300).subs_qpow(2)   # = q * (...)
Om0 = LS(0, Om.c, Om.prec - 1)           # Omega / q
# total shift: first term q^{2(a+b)} = q^{9/2}; second: q^2 (Omega^2) * q^{4a} = q^{2 + 5/2} = q^{9/2}
lhs = wr * wr
rhs = Om0 * Om0 * sA * (sA - qsB) * (sA - 4 * qsB) * (sA - 5 * qsB)
G = sC * (lhs - rhs)
# G is the weight-18 form divided by q^{9/2 + 5/2} = q^7
check("weight-18 form (times C) has integral q-shift 7", 2 * (a + b) + c == 7)
check("weight-18 form vanishes through q^{150} (Sturm bound 18*72/12 = 108)",
      G.is_zero_below(150 - 7 + 1) and 18 * 72 // 12 == 108)
mult = {2: 12, 3: 12, 5: 1, 10: 1, 15: 1, 30: 1}     # multiplier mu^4 * mult(C)
check("eta conditions for the multiplier of A0^4 * C (sum d r_d, sum (30/d) r_d = 0 mod 24)",
      newman_conditions(mult, 30))

print("\n== Proposition 3.2: Weierstrass model 15.a6 ==")
# variables (U, W); W^2 = U(U-1)(U-4)(U-5)
NV = 2
Uv, Wv = mv_var(0, NV), mv_var(1, NV)
quartic = mv_from_univ([0, -20, 29, -10, 1], 0, NV)
# 4U^4 [ y^2 + x y + y - x^3 - x^2 + 5x - 2 ] with x = (2U-5)/U, y = (5W + 5U - 3U^2)/(2U^2)
xn = mv_from_univ([-5, 2], 0, NV)            # x = xn / U
yn = mv_add({(0, 1): 5}, mv_from_univ([0, 5, -3], 0, NV))   # y = yn / (2U^2)
U2 = mv_pow(Uv, 2, NV)
U3 = mv_pow(Uv, 3, NV)
U4 = mv_pow(Uv, 4, NV)
expr = mv_mul(yn, yn)                                      # 4U^4 y^2
expr = mv_add(expr, mv_mul(mv_const(2, NV), mv_mul(mv_mul(xn, yn), Uv)))  # 4U^4 * x y = 2 U xn yn
expr = mv_add(expr, mv_mul(mv_const(2, NV), mv_mul(yn, U2)))              # 4U^4 * y = 2U^2 yn
expr = mv_add(expr, mv_mul(mv_const(-4, NV), mv_mul(mv_pow(xn, 3, NV), Uv)))
expr = mv_add(expr, mv_mul(mv_const(-4, NV), mv_mul(mv_pow(xn, 2, NV), U2)))
expr = mv_add(expr, mv_mul(mv_const(20, NV), mv_mul(xn, U3)))
expr = mv_add(expr, mv_mul(mv_const(-8, NV), U4))
red = mv_reduce_square(expr, 1, quartic, NV)
check("x = 2 - 5/U, y = (5W/U^2 + 5/U - 3)/2 maps the quartic onto y^2+xy+y = x^3+x^2-5x+2",
      red == {})
a1, a2, a3, a4, a6 = 1, 1, 1, -5, 2
b2, b4, b6 = a1 * a1 + 4 * a2, 2 * a4 + a1 * a3, a3 * a3 + 4 * a6
b8 = a1 * a1 * a6 + 4 * a2 * a6 - a1 * a3 * a4 + a2 * a3 * a3 - a4 * a4
c4 = b2 * b2 - 24 * b4
Delta = -b2 * b2 * b8 - 8 * b4 ** 3 - 27 * b6 * b6 + 9 * b2 * b4 * b6
check("discriminant 225 = 3^2 5^2 and j = 13997521/225", Delta == 225 and Fr(c4 ** 3, Delta) == Fr(13997521, 225))

print("\n== Theorem 4.1: the degree-5 relation ==")
import pickle
X = U
Y = U.subs_qpow(5)


def poly2(coeffs_by_Y, Xs, Ys):
    """sum_j P_j(X) Y^j with P_j given as coefficient lists in X."""
    total = None
    Ypow = None
    for j, cx in enumerate(coeffs_by_Y):
        Ypow = LS(0, [1], 10**9) if j == 0 else (Ypow * Ys)
        px = None
        Xpow = None
        for i, cc in enumerate(cx):
            Xpow = LS(0, [1], 10**9) if i == 0 else Xpow * Xs
            if cc:
                term = cc * Xpow
                px = term if px is None else px + term
        if px is not None:
            t = px * Ypow
            total = t if total is None else total + t
    return total


# A(X,Y) and B(X,Y) as lists indexed by the power of Y, each a coefficient list in X
A_c = [
    [0, -625 * 2, 625 * 20, -625 * 29, 625 * 10, -625],
    [0, 125 * 10, -125 * 85, 125 * 117, -125 * 40, 125 * 4],
    [0, -25 * 20, 25 * 135, -25 * 177, 25 * 60, -25 * 6],
    [0, 5 * 45, -5 * 105, 5 * 120, -5 * 40, 5 * 4],
    [0, -135, 200, -110, 25, -2],
    [2],
]
B_c = [
    [0, 625 * 2, -625 * 5, 625],
    [0, -125 * 9, 125 * 20, -125 * 4],
    [0, 375, -750, 150],
    [-25, -50, 100, -20],
    [15, -25, 5],
]
# sanity: B's X-polynomials match the printed factored forms
check("B coefficients: 5(X^2-5X+3), -5(4X^3-20X^2+10X+5), 75X(2X^2-10X+5), -125X(2X-9)(2X-1), 625X(X^2-5X+2)",
      B_c[4] == pscale([3, -5, 1], 5) and B_c[3] == pscale([5, 10, -20, 4], -5)
      and B_c[2] == pscale([0, 5, -10, 2], 75)
      and B_c[1] == pscale(pmul([0, 1], pmul([-9, 2], [-1, 2])), -125)
      and B_c[0] == pscale([0, 2, -5, 1], 625))
Hq = poly2(A_c, X, Y) + Wser * poly2(B_c, X, Y)
check("A(U(t),U(5t)) + W(t) B(U(t),U(5t)) = O(q^181)", Hq.is_zero_below(181), f"zero through q^{Hq.prec - 1}")

# cusp orders on X0(150)
R_Y = {5 * d: e for d, e in R_U.items()}
cs = divisors(150)
oX = {c: cusp_order(R_U, 150, c) for c in cs}
oY = {c: cusp_order(R_Y, 150, c) for c in cs}
check("ord_c U(t) on X0(150) = (0,10,10,-1,0,-1,-1,-1,-1,-1,-1,-1)",
      [oX[c] for c in cs] == [0, 10, 10, -1, 0, -1, -1, -1, -1, -1, -1, -1])
check("ord_c U(5t) on X0(150) = (0,2,2,0,0,2,2,-5,0,-5,-5,-5)",
      [oY[c] for c in cs] == [0, 2, 2, 0, 0, 2, 2, -5, 0, -5, -5, -5])
monos = []
for j, cx in enumerate(A_c):
    for i, cc in enumerate(cx):
        if cc:
            monos.append((i, j, 0))
for j, cx in enumerate(B_c):
    for i, cc in enumerate(cx):
        if cc:
            monos.append((i, j, 1))
poles = {}
for cc in cs:
    oW = 2 * oX[cc] if oX[cc] < 0 else 0
    m = min(i * oX[cc] + j * oY[cc] + e * oW for i, j, e in monos)
    poles[cc] = -min(0, m)
check("pole bound table (c|150) = (0,0,0,5,0,5,5,25,5,25,25,25)",
      [poles[c] for c in cs] == [0, 0, 0, 5, 0, 5, 5, 25, 5, 25, 25, 25])
check("numbers of cusps per denominator = (1,1,1,4,1,4,4,1,4,1,1,1)",
      [num_cusps(150, c) for c in cs] == [1, 1, 1, 4, 1, 4, 4, 1, 4, 1, 1, 1])
bound = sum(poles[c] * num_cusps(150, c) for c in cs if c != 150)
check("total pole degree away from infinity is 155 < 181", bound == 155)

print("\n== Proposition 4.3: reduction mod 5 ==")
NV = 3
Xv, Yv, Wv3 = mv_var(0, NV), mv_var(1, NV), mv_var(2, NV)


def to_mv(coeffs):
    out = {}
    for j, cx in enumerate(coeffs):
        for i, cc in enumerate(cx):
            if cc:
                out[(i, j, 0)] = cc
    return out


Amv, Bmv = to_mv(A_c), to_mv(B_c)
check("A = 2Y^4 (Y - X^5) mod 5", {k: v % 5 for k, v in Amv.items() if v % 5} == {(0, 5, 0): 2, (5, 4, 0): 3})
check("B = 0 mod 5", all(v % 5 == 0 for v in Bmv.values()))
Hmv = mv_add(Amv, mv_mul(Wv3, Bmv))
sub = mv_add(mv_pow(Xv, 5, NV), {(0, 1, 0): 5})            # Y -> X^5 + 5Z (Z in slot 1)
H2 = mv_subs(Hmv, 1, sub, NV)
check("H(X, X^5+5Z, W) is divisible by 5", all(v % 5 == 0 for v in H2.values()))
H3 = {k: (v // 5) % 5 for k, v in H2.items() if (v // 5) % 5}
expected = {}
# X^18 [ 2X^2 Z + W (X^2-1)^2 + 3X^5 + 3X^3 + 4X^2 ]   mod 5
for k, v in [((20, 1, 0), 2), ((22, 0, 1), 1), ((20, 0, 1), -2), ((18, 0, 1), 1),
             ((23, 0, 0), 3), ((21, 0, 0), 3), ((20, 0, 0), 4)]:
    expected[k] = v % 5
check("H(X,X^5+5Z,W)/5 = X^18 [2X^2 Z + W(X^2-1)^2 + 3X^5 + 3X^3 + 4X^2] mod 5", H3 == expected)
dZ = {k: v for k, v in H3.items() if k[1] == 1}
check("its Z-derivative is 2X^20 mod 5 (a unit in F_5((q)))", dZ == {(20, 1, 0): 2})
# q-series: (U(5t) - U^5)/5 = U^3 + U + 3 + 2W(U - 1/U)^2  (mod 5)
U5 = U ** 5
d = Y - U5
check("U(5t) = U(t)^5 mod 5", all(x % 5 == 0 for x in d.trim().c[: 300]))
Zs = LS(d.v, [x // 5 for x in d.c], d.prec)
Ui = U.inv()
rhs = U ** 3 + U + 3 + 2 * Wser * (U - Ui) * (U - Ui)
dd = Zs - rhs
check("U(5t) = U^5 + 5[U^3 + U + 3 + 2W(U - U^-1)^2] mod 25",
      all(dd[n] % 5 == 0 for n in range(dd.v, 400)), "through q^399")

print("\n== Section 5: the second coordinate xi and the operator U_5 ==")
U5m = eta_function(R_U5, PREC)
check("U - 5 = eta(t)^3 eta(6t)^3 / (eta(2t)^2 eta(3t)^2 eta(5t) eta(30t))",
      (U - 5 - U5m).is_zero_below(PREC - 2))
ords5 = [cusp_order(R_U5, 30, c) for c in divisors(30)]
check("U - 5 has simple poles exactly at c = 5,10,15,30", [min(0, o) for o in ords5] == [0, 0, 0, -1, 0, -1, -1, -1])
xi_def = (1 + Wser * (U * (5 - U)).inv()) * Fr(1, 2)
xi_def = LS(xi_def.v, [int(x) if Fr(x).denominator == 1 else x for x in xi_def.c], xi_def.prec)
Xi = eta_function(R_XI, PREC)
Xi1 = eta_function(R_XI1, PREC)
check("xi := (1 + W/(U(5-U)))/2 equals the eta quotient Xi", (xi_def - Xi).is_zero_below(xi_def.prec))
check("Xi - Xi1 = 1", (Xi - Xi1 - 1).is_zero_below(PREC - 2))
check("xi = 1 + q^2 + q^3 + 2q^4 + 3q^5 + 5q^6 + 4q^7 + 9q^8 + 10q^9 + ...",
      Xi.coeffs(0, 10) == [1, 0, 1, 1, 2, 3, 5, 4, 9, 10])
check("U(U-5) xi (xi-1) = 1", (U * U5m * Xi * Xi1 - 1).is_zero_below(PREC - 5))
for nm, r, exp in [("Xi", R_XI, [-1, -1, -1, 0, -1, 2, 2, 0]), ("Xi1", R_XI1, [-1, -1, -1, 2, -1, 0, 0, 2])]:
    check(f"cusp orders of {nm} on X0(30)", [cusp_order(r, 30, c) for c in divisors(30)] == exp)
check("Xi has degree 4 on X0(30) (poles only at c=1,2,3,6)",
      -sum(min(0, cusp_order(R_XI, 30, c)) for c in divisors(30)) == 4)

traces = {}
Upow = LS(0, [1], 10**9)
for m in range(1, 5):
    Upow = Upow * U
    traces[m] = Upow.U(5)
cr = {1: 2, 2: 8, 3: 35, 4: 156}
for m in range(1, 5):
    check(f"[q^0] U^{m} = {cr[m]}", (U ** m)[0] == cr[m])
for m, (c0, k) in {1: (3, 1), 2: (13, 5), 3: (60, 25), 4: (281, 125)}.items():
    lhs = traces[m]
    rhs = c0 - k * Xi ** m
    check(f"U_5(U^{m}) = {c0} - {k} xi^{m}  (= c_m + 5^(m-1)(1 - xi^m))",
          (lhs - rhs).is_zero_below(126) and c0 == cr[m] + k, f"zero through q^{min(lhs.prec, 126) - 1}")
check("pole bound 24r <= 96 < 126 for r <= 4", 24 * 4 < 126)

# elementary symmetric functions of the reverse branches (polynomials in xi)
p = {1: [15, -5], 2: [65, 0, -25], 3: [300, 0, 0, -125], 4: [1405, 0, 0, 0, -625]}   # p_m = 5 T_m
e = {}
e[1] = p[1]
e[2] = pscale(padd(pmul(e[1], p[1]), pscale(p[2], -1)), Fr(1, 2))
e[3] = pscale(padd(padd(pmul(e[2], p[1]), pscale(pmul(e[1], p[2]), -1)), p[3]), Fr(1, 3))
e[4] = pscale(padd(padd(padd(pmul(e[3], p[1]), pscale(pmul(e[2], p[2]), -1)), pmul(e[1], p[3])),
                   pscale(p[4], -1)), Fr(1, 4))
claimed = {1: [15, -5], 2: [80, -75, 25], 3: [175, -400, 375, -125], 4: [130, -875, 2000, -1875, 625]}
for k in range(1, 5):
    check(f"e_{k} from Newton's identities matches the printed formula", [Fr(x) for x in e[k]] == [Fr(x) for x in claimed[k]])
e5 = U ** 3 * (U5m * U5m).inv()
check("e_5 = U^3/(U-5)^2 = U^5 xi^2 (xi-1)^2", (e5 - U ** 5 * Xi ** 2 * Xi1 ** 2).is_zero_below(e5.prec))


def xi_poly(c, S):
    out = None
    pw = LS(0, [1], 10**9)
    for i, cc in enumerate(c):
        if i:
            pw = pw * S
        if cc:
            t = cc * pw
            out = t if out is None else out + t
    return out


Ecoef = {k: xi_poly(claimed[k], Xi) for k in range(1, 5)}
Ecoef[5] = e5
# Newton recurrence T_m = e1 T_{m-1} - e2 T_{m-2} + e3 T_{m-3} - e4 T_{m-4} + e5 T_{m-5}
T = {0: LS(0, [1], 10**9)}
T.update(traces)
Upow = U ** 4
ok = True
for m in range(5, 26):
    Upow = Upow * U
    actual = Upow.U(5)
    pred = Ecoef[1] * T[m - 1] - Ecoef[2] * T[m - 2] + Ecoef[3] * T[m - 3] - Ecoef[4] * T[m - 4] + Ecoef[5] * T[m - 5]
    dif = actual - pred
    lim = min(dif.prec, 100)
    ok &= dif.is_zero_below(lim)
    T[m] = actual
check("Newton recurrence for U_5(U^m), 5 <= m <= 25 (through q^99)", ok)
ok = True
for s in range(0, 5):
    for r in range(0, 5):
        dif = T[5 * s + r] - (U ** s) * T[r]
        ok &= all(dif[n] % 5 == 0 for n in range(dif.v, min(dif.prec, 100)))
check("U_5(U^{5s+r}) = U^s U_5(U^r) mod 5 for 0 <= s,r <= 4", ok)
ok = all(T[5 * s + 3][n] % 5 == 0 for s in range(5) for n in range(T[5 * s + 3].v, 100))
check("U_5(U^{5s+3}) = 0 mod 5", ok)

print("\n== Theorems 6.2-6.4: congruence towers ==")


def tower(mod, k, s, r, const, inner_pow_q, inner_exp, N=60):
    """check U_5(U^{5^k s + r}) == const * U(q^{inner_pow_q})^{inner_exp}  (mod `mod`)"""
    m = 5 ** k * s + r
    Um = eta_function(R_U, 5 * N + m + 10, mod)
    P = Um ** m
    lhs = P.U(5)
    Uq = eta_function(R_U, N + 10, mod).subs_qpow(inner_pow_q) if inner_pow_q > 1 else eta_function(R_U, N + 10, mod)
    rhs = const * (Uq ** inner_exp) if inner_exp else LS(0, [const], 10**9, mod)
    lo = min(lhs.v, rhs.trim().v if inner_exp else 0)
    hi = min(lhs.prec, rhs.prec, N)
    return all((lhs[n] - rhs[n]) % mod == 0 for n in range(lo, hi))


ok = all(tower(5, k, s, 2, 3, 5 ** (k - 1), s) for k in (1, 2, 3) for s in (0, 1, 2) if 5 ** k * s + 2 < 300)
check("Thm 6.2: U_5(U^{5^k s+2}) = 3 U(q^{5^(k-1)})^s mod 5   (k=1,2,3; s=0,1,2)", ok)
ok = all(tower(25, k, s, 3, 10, 5 ** (k - 1), s) for k in (2, 3) for s in (1, 2) if 5 ** k * s + 3 < 300)
check("Thm 6.3: U_5(U^{5^k s+3}) = 10 U(q^{5^(k-1)})^s mod 25  (k=2,3; s=1,2)", ok)
check("Thm 6.3 fails for k = 1 (so k >= 2 is needed): s = 1",
      not tower(25, 1, 1, 3, 10, 1, 1))
ok = all(tower(125, 3, s, 4, 281, 1, 25 * s) for s in (1, 2))
check("Thm 6.4: U_5(U^{125 s+4}) = 281 U(q)^{25 s} mod 125  (s = 1,2)", ok)
check("Thm 6.4 fails for k = 2 (so k >= 3 is needed): U_5(U^{29}) vs 281 U(q^{1/5})^{25}",
      not tower(125, 2, 1, 4, 281, 1, 5))  # the natural k=2 analogue, 281 * U(q)^5
# coefficient forms (mod 5 tower, k = 2, s = 1): a_{27}(5N) = 0 mod 5 unless 5 | N; a_{27}(25 n) = 3 a_1(n)
P27 = (eta_function(R_U, 400) ** 27)
ok = all(P27[5 * N] % 5 == 0 for N in range(-5, 70) if N % 5) and \
    all((P27[25 * n] - 3 * U[n]) % 5 == 0 for n in range(-1, 14))
check("coefficient form: a_27(5N) = 0 (mod 5) if 5 does not divide N; a_27(25n) = 3 a_1(n) (mod 5)", ok)

print("\n== Proposition 7.1: the Apery-Beukers parameter ==")
h = eta_function({1: 12, 2: -12, 3: -12, 6: 12}, 300)
Hs = eta_function(R_H, 300)
check("h = (U-5)^2 / (U^3 xi)", (h * U ** 3 * Xi - U5m * U5m).is_zero_below(250))
z = U.inv()
one = LS(0, [1], 10**9)
w = one - 5 * z
rel = z * h * h + w ** 3 * h - z * w ** 5
check("z h^2 + (1-5z)^3 h - z(1-5z)^5 = 0 with z = 1/U", rel.is_zero_below(250))
# h as a power series in z: iterate h = z(1-5z)^5 / ((1-5z)^3 + z h) on formal power series in z
Nz = 12
zf = [Fr(0), Fr(1)] + [Fr(0)] * (Nz - 2)


def tr(a):
    return (list(a) + [Fr(0)] * Nz)[:Nz]


def smul(a, b):
    return tr(pmul(a, b))


def sinv(a):
    out = [Fr(0)] * Nz
    out[0] = 1 / a[0]
    for k in range(1, Nz):
        out[k] = -sum(a[j] * out[k - j] for j in range(1, k + 1) if j < len(a)) / a[0]
    return out


wz = tr([1, -5])
hz = tr([0, 1])
for _ in range(Nz + 2):
    hz = smul(smul(zf, ppow(wz, 5)), sinv(tr(padd(ppow(wz, 3), smul(zf, hz)))))
check("h = z - 10z^2 + 24z^3 + 5z^4 + 2z^5 + 0z^6 - 5z^7 - 25z^8 - 111z^9 + ...",
      hz[:10] == [0, 1, -10, 24, 5, 2, 0, -5, -25, -111], str([int(x) for x in hz[:10]]))
# Apery numbers g = sum A_n h^n
g = eta_function(R_G, 200)


def apery(n):
    from math import comb
    return sum(comb(n, k) ** 2 * comb(n + k, k) ** 2 for k in range(n + 1))


acc = LS(0, [0], 200)
hp = LS(0, [1], 10**9)
for n in range(0, 60):
    acc = acc + apery(n) * hp
    hp = hp * h
check("g = eta(2t)^7 eta(3t)^7/(eta(t)^5 eta(6t)^5) = sum A_n h^n (Apery numbers)",
      (g - acc).is_zero_below(60))
check("H := 1/h = U^3 xi/(U-5)^2", (Hs * U5m * U5m - U ** 3 * Xi).is_zero_below(250))
H5 = Hs.subs_qpow(5)
check("H(5t) = U^3 (U-5)^2 xi^5", (H5 - U ** 3 * U5m * U5m * Xi ** 5).is_zero_below(250))

summary()
