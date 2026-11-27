"""Part B: singular values and the CM recursion (numerical + exact algebra).

  Prop 7.2   h(i/sqrt6) = (sqrt2-1)^4 and the resulting values of U and xi
  Thm 8.1    reciprocal degree-5 equation (checked at several points)
  (9.1)      Fricke symmetry x(-1/(6t)) = x(t)
  Thm 9.1    CM recursion (x_n^5 - x_{n-2})(x_{n-2}^5 - x_n) = 5 (x_n x_{n-2})^3
  Prop 9.2   x_1 = phi;  Prop 9.3  x_3: quintic g_3 over Q(sqrt5), N_3, M_1
  Prop 9.4   U(tau_3) and its degree-10 polynomial
  Prop 9.5   Chebyshev / Lucas limits and the first-order error term
All decimal checks use 150-300 significant digits; exact identities use
rational / quadratic-field arithmetic.
"""
import sys
import os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from fractions import Fraction as Fr
from decimal import Decimal as D, getcontext
from l30lib import (check, summary, set_precision, dpi, dexp, eta_real, QF, pmul, padd,
                    psub, pnorm, pdivmod, peval, pscale, irreducible_mod_p, disc, dec,
                    real_root_newton, pcompose)

set_precision(160)
PI = dpi()
SQ2, SQ5, SQ6, SQ10, SQ30 = (D(k).sqrt() for k in (2, 5, 6, 10, 30))
PHI = (1 + SQ5) / 2

R_U = {1: -2, 2: 3, 3: 3, 6: -2, 10: -1, 15: -1}
R_XI = {2: -1, 3: -1, 5: -2, 30: -2, 10: 3, 15: 3}
R_h = {1: 12, 2: -12, 3: -12, 6: 12}
R_x = {1: -1, 2: 1, 3: 1, 6: -1}


def close(a, b, digits=120):
    return abs(a - b) <= D(10) ** (-digits) * max(D(1), abs(b))


print("== Proposition 7.2: the point tau = i/sqrt(6) ==")
y0 = 1 / SQ6
hval = eta_real(R_h, y0)
check("h(i/sqrt6) = (sqrt2 - 1)^4  (Beukers)", close(hval, (SQ2 - 1) ** 4))
# exact factorisation in Q(sqrt2)[z]
s2 = QF(0, 1, 2)
hh = (s2 - 1) ** 4
w = [QF(1, 0, 2), QF(-5, 0, 2)]                 # 1 - 5z


def qpow(p, e):
    out = [QF(1, 0, 2)]
    for _ in range(e):
        out = pmul(out, p)
    return out


lhs = psub(pmul([QF(0, 0, 2), QF(1, 0, 2)], psub(qpow(w, 5), [hh * hh])), pscale(qpow(w, 3), hh))
quad1 = [s2 - 1, 5 * (s2 - 3), QF(25, 0, 2)]
quad2 = [3 - 2 * s2, 1 - 2 * s2, QF(5, 0, 2)]
rhs = pscale(pmul(pmul(quad1, quad1), quad2), QF(-1, 0, 2))
check("z((1-5z)^5 - h^2) - h(1-5z)^3 = -(25z^2+5(sqrt2-3)z+sqrt2-1)^2 (5z^2+(1-2sqrt2)z+3-2sqrt2)",
      pnorm(psub(lhs, rhs), QF(0, 0, 2)) == [] or all(c == 0 for c in psub(lhs, rhs)))
Uval = eta_real(R_U, y0)
zval = 1 / Uval
zc = (3 + SQ5 - SQ2 - SQ10) / 10
check("z(i/sqrt6) = 1/U = (3 + sqrt5 - sqrt2 - sqrt10)/10", close(zval, zc))
check("U(i/sqrt6) = (5/2)(1 + 2 sqrt2 + sqrt5)", close(Uval, D(5) / 2 * (1 + 2 * SQ2 + SQ5)))
# this root is the smaller positive root of quad1 and is not a root of quad2
r1 = ((3 - SQ2) - SQ5 * (SQ2 - 1)) / 10
r2 = ((3 - SQ2) + SQ5 * (SQ2 - 1)) / 10
q2disc = (1 - 2 * SQ2) ** 2 - 20 * (3 - 2 * SQ2)
check("q-branch is the smaller root of the repeated quadratic; second quadratic has no real roots",
      close(zval, r1) and r1 < r2 and q2disc < 0)
xival = eta_real(R_XI, y0)
check("xi(i/sqrt6) = 1/2 + sqrt2/5 + sqrt5/10", close(xival, D(1) / 2 + SQ2 / 5 + SQ5 / 10))

print("\n== Theorem 8.1: reciprocal degree-5 equation, Fricke symmetry ==")
ok_rec, ok_fr, ok_x = True, True, True
for y in (D("0.31"), D("0.5"), D("0.77"), D("1.3")):
    x = eta_real(R_x, y)
    x5 = eta_real(R_x, 5 * y)
    ok_rec &= close((x ** 5 - x5) * (x5 ** 5 - x), 5 * (x * x5) ** 3, 100)
    ok_fr &= close(eta_real(R_x, 1 / (6 * y)), x, 100)
    U_ = eta_real(R_U, y)
    xi_ = eta_real(R_XI, y)
    P, Q = U_ / (U_ - 5), (U_ - 5) * xi_
    ok_x &= close(P, x ** 5 / x5, 100) and close(Q, (x5 / x) ** 3, 100) and \
        close((P - 1) * (P * Q * Q - 1), 5 * P * Q, 100)
check("P = U/(U-5) = x^5/x(5t), Q = (U-5) xi = (x(5t)/x)^3 and (P-1)(PQ^2-1) = 5PQ", ok_x)
check("(x^5 - x(5t))(x(5t)^5 - x) = 5 (x x(5t))^3 at four points", ok_rec)
check("x(-1/(6t)) = x(t) at four points", ok_fr)

print("\n== Section 9: the CM recursion ==")


def xn(n):
    """x(tau_n), tau_n = i/sqrt(6*5^n); use Fricke to evaluate at y >= 1/sqrt6."""
    # tau_n = i / sqrt(6 5^n);  Fricke: x(tau_n) = x(i sqrt(5^n/6)) = x(tau_{-n})
    yy = (D(5) ** n / 6).sqrt()
    return eta_real(R_x, yy if yy > y0 else 1 / (6 * yy))


xs = {n: xn(n) for n in range(-3, 10)}
check("x_{-n} = x_n (n = 1,2,3)", all(close(xs[-n], xs[n], 100) for n in (1, 2, 3)))
ok = all(close((xs[n] ** 5 - xs[n - 2]) * (xs[n - 2] ** 5 - xs[n]), 5 * (xs[n] * xs[n - 2]) ** 3, 90)
         for n in range(-1, 8))
check("CM recursion holds for n = -1..7", ok)
check("x_1 = phi = (1+sqrt5)/2", close(xs[1], PHI))
check("x_0 = (sqrt2 + 1)^{1/3}", close(xs[0] ** 3, SQ2 + 1))
qmax = dexp(-2 * PI * SQ30 / 6)
check("q = exp(-2 pi sqrt30/6) < 0.004 (used for monotonicity)", qmax < D("0.004"), f"q = {qmax:.6f}")
check("x_3 > exp(pi 5^{3/2}/(6 sqrt6)) > e^2", xs[3] > dexp(PI * D(125).sqrt() / (6 * SQ6)) > dexp(2))
check("x_3 = 10.91229902428569929882987944446...", str(xs[3])[:34] == "10.9122990242856992988298794444607")

# the quintic over Q(sqrt5) satisfied by x_3
s5 = QF(0, 1, 5)
ph = (1 + s5) / 2
quintic = [-(11 + 5 * s5) / 2, -(5 + 3 * s5) / 2, -(5 + s5) / 2, -(15 + 7 * s5) / 2, -(5 + 2 * s5), QF(1, 0, 5)]


def qfeval(p, xd):
    return sum((c.to_decimal() * xd ** i for i, c in enumerate(p)), D(0))


check("x_3 is a root of X^5 - (5+2sqrt5)X^4 - ((15+7sqrt5)/2)X^3 - ((5+sqrt5)/2)X^2 - ((5+3sqrt5)/2)X - (11+5sqrt5)/2",
      abs(qfeval(quintic, xs[3])) < D(10) ** -100)
# (X^5 - phi)(phi^5 - X) - 5 (X phi)^3 = (X - phi) * quintic * (-1)
sext = psub(pmul(padd([-ph], [QF(0, 0, 5)] * 5 + [QF(1, 0, 5)]), [ph ** 5, QF(-1, 0, 5)]),
            [QF(0, 0, 5)] * 3 + [5 * ph ** 3])
prod = pscale(pmul([-ph, QF(1, 0, 5)], quintic), QF(-1, 0, 5))
check("(X^5 - phi)(phi^5 - X) - 5(X phi)^3 = -(X - phi) * quintic", all(c == 0 for c in psub(sext, prod)))
conj = [c.conj() for c in quintic]
P3 = pmul(quintic, conj)
P3 = [c.a for c in P3]
check("all coefficients of quintic*conj are rational", all(c.b == 0 for c in pmul(quintic, conj)))
P3_claim = [-1, -10, 10, 0, -5, 4, 5, 0, -10, -10, 1]
check("norm to Q is N_3 = X^10 - 10X^9 - 10X^8 + 5X^6 + 4X^5 - 5X^4 + 10X^2 - 10X - 1",
      [int(c) for c in P3] == P3_claim)
check("N_3 is irreducible mod 13", irreducible_mod_p(P3_claim, 13))
R3 = [-16, -20, -40, -5, -10, 1]
# X^5 R3(X - 1/X) == P3(X)
acc = [Fr(0)] * 11
for k, c in enumerate(R3):
    # (X - 1/X)^k X^5 = X^{5-k} (X^2 - 1)^k
    t = [Fr(1)]
    for _ in range(k):
        t = pmul(t, [-1, 0, 1])
    t = [Fr(0)] * (5 - k) + t
    acc = padd(acc, pscale(t, c))
check("N_3(X) = X^5 M_1(X - 1/X),  M_1 = T^5 - 10T^4 - 5T^3 - 40T^2 - 20T - 16",
      [int(c) for c in acc] == P3_claim)
check("M_1 is irreducible mod 11", irreducible_mod_p(R3, 11))
dR3 = disc(R3)
check("disc(M_1) = 331776000000 = 576000^2", dR3 == 331776000000 == 576000 ** 2)
rho3 = xs[3] - 1 / xs[3]
check("rho_3 = x_3 - 1/x_3 = 10.8206593067730... is a root of M_1",
      abs(peval([D(c) for c in R3], rho3)) < D(10) ** -100 and abs(rho3 - D("10.8206593067730")) < D("5e-14"))

print("\n== Proposition 9.4: U(tau_3) ==")
U3 = 5 * xs[3] ** 5 / (xs[3] ** 5 - xs[1])
check("U(tau_n) = 5 x_n^5/(x_n^5 - x_{n-2}) agrees with the eta product at n = 3",
      close(U3, eta_real(R_U, 1 / D(750).sqrt()), 60))
check("U(tau_3) = 5.0000522854553811009748730148235...", str(U3)[:33] == "5.0000522854553811009748730148235")
xi3 = (xs[3] ** 5 - xs[1]) * xs[1] ** 2 / (5 * xs[3] ** 3)
check("xi(tau_3) = (x_3^5 - x_1) x_1^2/(5 x_3^3) agrees with the eta product",
      close(xi3, eta_real(R_XI, 1 / D(750).sqrt()), 60))
# exact: characteristic polynomial of u = 5x^5/(x^5 - phi) on Q(sqrt5)[X]/(quintic), then norm
mod = quintic


def rem(p):
    return pdivmod(p, mod)[1]


def mulmod(a, b):
    return rem(pmul(a, b))


x5 = rem([QF(0, 0, 5)] * 5 + [QF(1, 0, 5)])
den = padd(x5, [-ph])
# invert den modulo the quintic via extended Euclid
def ext_gcd(a, b):
    r0, r1, s0, s1 = a, b, [QF(1, 0, 5)], []
    while r1:
        qq, rr = pdivmod(r0, r1)
        r0, r1 = r1, rr
        s0, s1 = s1, psub(s0, pmul(qq, s1))
    return r0, s0


g, sinv = ext_gcd(den, mod)            # sinv * den = g (mod quintic) with deg g = 0
inv_den = pscale(sinv, 1 / g[0])
inv_den = rem(inv_den)
u = mulmod(pscale(x5, QF(5, 0, 5)), inv_den)
# multiplication matrix of u in basis 1, X, ..., X^4
cols = []
b = [QF(1, 0, 5)]
for i in range(5):
    col = mulmod(u, b)
    cols.append(col + [QF(0, 0, 5)] * (5 - len(col)))
    b = mulmod(b, [QF(0, 0, 5), QF(1, 0, 5)])
M = [[cols[j][i] for j in range(5)] for i in range(5)]
# Faddeev-LeVerrier characteristic polynomial
n = 5
I = [[QF(1 if i == j else 0, 0, 5) for j in range(n)] for i in range(n)]


def mm(A, B):
    return [[sum((A[i][k] * B[k][j] for k in range(n)), QF(0, 0, 5)) for j in range(n)] for i in range(n)]


coeffs = [QF(1, 0, 5)]
Mk = [[QF(0, 0, 5)] * n for _ in range(n)]
ck = QF(1, 0, 5)
for k in range(1, n + 1):
    Mk = [[Mk[i][j] + (I[i][j] * ck) for j in range(n)] for i in range(n)]
    AM = mm(M, Mk)
    tr_ = sum((AM[i][i] for i in range(n)), QF(0, 0, 5))
    ck = tr_ * Fr(-1, k)
    coeffs.append(ck)
    Mk = AM
cp = list(reversed(coeffs))     # low degree first
N10 = pmul(cp, [c.conj() for c in cp])
claim10 = [-5, -95625, 74375, -35850, 19835, -12275, 5485, -1550, 265, -25, 1]
check("exact minimal-polynomial computation gives the printed degree-10 polynomial for U(tau_3)",
      all(c.b == 0 for c in N10) and [int(c.a) for c in N10] == claim10)
check("U(tau_3) is a root of it (numerically)", abs(peval([D(c) for c in claim10], U3)) < D(10) ** -80)
check("that polynomial is irreducible mod 13", irreducible_mod_p(claim10, 13))

print("\n== Proposition 9.5: Chebyshev values and Lucas limits ==")
set_precision(320)
PI = dpi()
SQ6 = D(6).sqrt()


def cheb2T(p, x):          # 2 T_p(x/2) via the recurrence G_{p+1} = x G_p - G_{p-1}
    g0, g1 = D(2), x
    if p == 0:
        return g0
    for _ in range(p - 1):
        g0, g1 = g1, x * g1 - g0
    return g1


def lucas(m):
    a, b = 2, 1
    for _ in range(m):
        a, b = b, a + b
    return a


def fib(m):
    a, b = 0, 1
    for _ in range(m):
        a, b = b, a + b
    return a


xs = {}
for n in range(1, 8):
    yy = (D(5) ** n / 6).sqrt()
    xs[n] = eta_real(R_x, yy)
xs[-1] = xs[1]
ok = True
ratios = []
for n in range(3, 8):
    Un = 5 * xs[n] ** 5 / (xs[n] ** 5 - xs[n - 2])
    lead = 5 * dexp(-4 * PI * (D(5) ** n).sqrt() / (5 * SQ6))
    ratios.append((Un - 5) / lead)
    for p in range(1, 6):
        G = cheb2T(p, Un - 2)
        err = (G - lucas(2 * p)) / (5 * p * fib(2 * p) * dexp(-4 * PI * (D(5) ** n).sqrt() / (5 * SQ6)))
        if n == 7:
            ok &= abs(err - 1) < D("1e-6")
check("2T_p(3/2) = L_{2p}: values 2, 3, 7, 18, 47, 123, 322",
      [int(cheb2T(p, D(3))) for p in range(7)] == [2, 3, 7, 18, 47, 123, 322])
check("(U(tau_n) - 5) / (5 exp(-4 pi 5^{n/2}/(5 sqrt6))) -> 1",
      abs(ratios[-1] - 1) < D("1e-10") and abs(ratios[-1] - 1) < abs(ratios[0] - 1),
      "ratios " + ", ".join(f"{float(r):.12f}" for r in ratios))
check("G(0,0,p;tau_7) - L_{2p} ~ 5 p F_{2p} exp(-4 pi 5^{7/2}/(5 sqrt6)) for p = 1..5", ok)

summary()
