"""Small exact-arithmetic toolkit used by the verification scripts.

Everything here is pure Python (standard library only), so the checks run
without SymPy, PARI or Sage.  It provides

* truncated Laurent series in q with integer (or modular) coefficients,
  and Dedekind eta quotients built from Euler products;
* dense univariate polynomials over any field-like Python type
  (int/Fraction, quadratic-field elements, integers mod p);
* sparse multivariate polynomials (dict of exponent tuples);
* resultants, Rabin irreducibility tests over F_p, Newton polygons;
* high-precision real evaluation of eta quotients at purely imaginary
  points via the decimal module.
"""
from fractions import Fraction
from decimal import Decimal, getcontext
import itertools

# ----------------------------------------------------------------------
# reporting
# ----------------------------------------------------------------------
_RESULTS = []


def check(name, cond, detail=""):
    """Record and print one check; raise at the end if anything failed."""
    status = "PASS" if cond else "FAIL"
    line = f"[{status}] {name}"
    if detail:
        line += f"  ({detail})"
    print(line, flush=True)
    _RESULTS.append((name, bool(cond)))
    return bool(cond)


def summary():
    bad = [n for n, ok in _RESULTS if not ok]
    print(f"\n{len(_RESULTS) - len(bad)}/{len(_RESULTS)} checks passed.")
    if bad:
        print("FAILED:")
        for n in bad:
            print("   ", n)
        raise SystemExit(1)


# ----------------------------------------------------------------------
# truncated Laurent series  sum_{n >= v} c[n-v] q^n,  known for n < prec
# ----------------------------------------------------------------------
class LS:
    __slots__ = ("v", "c", "prec", "mod")

    def __init__(self, v, c, prec, mod=None):
        self.v, self.prec, self.mod = v, prec, mod
        c = list(c[: max(0, prec - v)])
        if mod:
            c = [x % mod for x in c]
        self.c = c

    # coefficient of q^n
    def __getitem__(self, n):
        if n >= self.prec:
            raise IndexError(f"q^{n} beyond precision {self.prec}")
        i = n - self.v
        return self.c[i] if 0 <= i < len(self.c) else 0

    def coeffs(self, lo, hi):
        return [self[n] for n in range(lo, hi)]

    def _m(self, other):
        return self.mod or getattr(other, "mod", None)

    def __add__(self, o):
        if not isinstance(o, LS):
            o = LS(0, [o], self.prec, self.mod)
        v = min(self.v, o.v)
        p = min(self.prec, o.prec)
        end = min(p, max(self.v + len(self.c), o.v + len(o.c)))
        return LS(v, [self[n] + o[n] for n in range(v, end)], p, self._m(o))

    __radd__ = __add__

    def __neg__(self):
        return LS(self.v, [-x for x in self.c], self.prec, self.mod)

    def __sub__(self, o):
        return self + (-o)

    def __rsub__(self, o):
        return (-self) + o

    def __mul__(self, o):
        if not isinstance(o, LS):
            return LS(self.v, [o * x for x in self.c], self.prec, self.mod)
        v = self.v + o.v
        p = min(self.prec + o.v, o.prec + self.v)
        n = min(p - v, len(self.c) + len(o.c) - 1)
        if n <= 0:
            return LS(v, [], p, self._m(o))
        a, b = self.c[:n], o.c[:n]
        m = self._m(o)
        out = [0] * n
        for i, x in enumerate(a):
            if x:
                lim = n - i
                for j, y in enumerate(b[:lim]):
                    out[i + j] += x * y
                if m and i % 64 == 63:
                    out = [z % m for z in out]
        return LS(v, out, p, m)

    __rmul__ = __mul__

    def trim(self):
        """Strip leading zeros (valuation becomes exact)."""
        k = 0
        while k < len(self.c) and self.c[k] == 0:
            k += 1
        return LS(self.v + k, self.c[k:], self.prec, self.mod)

    def inv(self):
        s = self.trim()
        if not s.c:
            raise ZeroDivisionError("series is zero to working precision")
        a0 = s.c[0]
        if s.mod:
            a0i = pow(a0, -1, s.mod)
        else:
            if a0 not in (1, -1):
                raise ValueError("leading coefficient must be a unit (+-1)")
            a0i = a0
        n = len(s.c)
        out = [0] * n
        out[0] = a0i
        for k in range(1, n):
            acc = 0
            for j in range(1, k + 1):
                acc += s.c[j] * out[k - j]
            out[k] = -a0i * acc
            if s.mod:
                out[k] %= s.mod
        # 1/(q^v * unit): valuation -v, precision prec - 2v
        return LS(-s.v, out, s.prec - 2 * s.v, s.mod)

    def __truediv__(self, o):
        if isinstance(o, LS):
            return self * o.inv()
        return LS(self.v, [x // o if x % o == 0 else Fraction(x, o) for x in self.c],
                  self.prec, self.mod)

    def __pow__(self, e):
        if e < 0:
            return self.inv() ** (-e)
        if e == 0:
            return LS(0, [1], 10**9, self.mod)
        result, base = None, self
        while e:
            if e & 1:
                result = base if result is None else result * base
            e >>= 1
            if e:
                base = base * base
        return result

    def deriv_qdq(self):
        """D = q d/dq."""
        return LS(self.v, [(self.v + i) * x for i, x in enumerate(self.c)],
                  self.prec, self.mod)

    def subs_qpow(self, k):
        """F(q) -> F(q^k)."""
        out = [0] * ((len(self.c) - 1) * k + 1) if self.c else []
        for i, x in enumerate(self.c):
            out[i * k] = x
        return LS(self.v * k, out, self.v * k + (self.prec - self.v) * k
                  - (k - 1), self.mod)

    def U(self, p):
        """Atkin operator: sum a(p n) q^n."""
        lo = -((-self.v) // p)
        hi = -((-self.prec) // p)
        return LS(lo, [self[p * n] for n in range(lo, hi)], hi, self.mod)

    def is_zero_below(self, N):
        return all(self[n] == 0 for n in range(self.v, N))

    def first_nonzero(self):
        for n in range(self.v, self.prec):
            if self[n] != 0:
                return n
        return None

    def reduce(self, m):
        return LS(self.v, self.c, self.prec, m)


def euler(d, prec, mod=None):
    """f_d(q) = prod_{n>=1} (1 - q^{dn}) as a power series known to q^{prec}."""
    c = [0] * prec
    c[0] = 1
    for n in range(1, (prec - 1) // d + 1):
        step = d * n
        for i in range(prec - 1, step - 1, -1):
            c[i] -= c[i - step]
        if mod:
            c = [x % mod for x in c]
    return LS(0, c, prec, mod)


def eta_quotient(r, prec, mod=None):
    """prod eta(d tau)^{r_d}.  Returns (qshift, series) with the series
    equal to prod f_d^{r_d}; qshift = sum d r_d / 24 (a Fraction)."""
    shift = Fraction(sum(d * e for d, e in r.items()), 24)
    s = LS(0, [1], prec, mod)
    for d, e in r.items():
        f = euler(d, prec, mod)
        if e < 0:
            f = f.inv()
        for _ in range(abs(e)):
            s = s * f
    return shift, s


def eta_function(r, prec, mod=None):
    """Weight-zero (integral q-shift) eta quotient as a Laurent series."""
    shift, s = eta_quotient(r, prec, mod)
    assert shift.denominator == 1, f"non-integral q-shift {shift}"
    shift = int(shift)
    return LS(s.v + shift, s.c, s.prec + shift, mod)


# ----------------------------------------------------------------------
# eta-quotient bookkeeping on X_0(N)
# ----------------------------------------------------------------------
def divisors(n):
    return [d for d in range(1, n + 1) if n % d == 0]


def gcd(a, b):
    while b:
        a, b = b, a % b
    return abs(a)


def phi(n):
    return sum(1 for k in range(1, n + 1) if gcd(k, n) == 1)


def cusp_order(r, N, c):
    """Ligozat order (in the local parameter) of prod eta(d tau)^{r_d} at a
    cusp of X_0(N) with denominator c | N."""
    s = sum(Fraction(gcd(c, d) ** 2 * e, d) for d, e in r.items())
    return Fraction(N, 24 * c * gcd(c, N // c)) * s


def num_cusps(N, c):
    return phi(gcd(c, N // c))


def index_gamma0(N):
    out = Fraction(N)
    for p in range(2, N + 1):
        if N % p == 0 and all(p % q for q in range(2, p)):
            out *= Fraction(p + 1, p)
    return int(out)


def newman_conditions(r, N):
    s1 = sum(d * e for d, e in r.items())
    s2 = sum((N // d) * e for d, e in r.items())
    return s1 % 24 == 0 and s2 % 24 == 0


def eta_char_s(r):
    """s = prod d^{r_d}; the character is d -> ((-1)^k s / d)."""
    s = Fraction(1)
    for d, e in r.items():
        s *= Fraction(d) ** e
    return s


# ----------------------------------------------------------------------
# dense univariate polynomials: list of coefficients, low degree first
# ----------------------------------------------------------------------
def pnorm(a, zero=0):
    a = list(a)
    while a and a[-1] == zero:
        a.pop()
    return a


def padd(a, b):
    n = max(len(a), len(b))
    return pnorm([(a[i] if i < len(a) else 0) + (b[i] if i < len(b) else 0)
                  for i in range(n)])


def psub(a, b):
    return padd(a, [-x for x in b])


def pmul(a, b):
    if not a or not b:
        return []
    out = [0] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        if x:
            for j, y in enumerate(b):
                out[i + j] += x * y
    return pnorm(out)


def pscale(a, c):
    return pnorm([c * x for x in a])


def ppow(a, e):
    out = [1]
    for _ in range(e):
        out = pmul(out, a)
    return out


def pdivmod(a, b):
    """Division over a field (coefficients support /)."""
    a = pnorm(a)
    b = pnorm(b)
    if not b:
        raise ZeroDivisionError
    q = [0] * max(0, len(a) - len(b) + 1)
    r = list(a)
    lb = b[-1]
    while len(r) >= len(b) and r:
        if isinstance(lb, int) and isinstance(r[-1], int):
            c = r[-1] * lb if lb in (1, -1) else Fraction(r[-1], lb)
        else:
            c = r[-1] / lb
        k = len(r) - len(b)
        q[k] = c
        for i, y in enumerate(b):
            r[i + k] -= c * y
        r = pnorm(r)
    return pnorm(q), r


def peval(a, x):
    acc = 0
    for c in reversed(a):
        acc = acc * x + c
    return acc


def pderiv(a):
    return pnorm([i * a[i] for i in range(1, len(a))])


def pcompose(a, b):
    """a(b(x))."""
    out = []
    for c in reversed(a):
        out = padd(pmul(out, b), [c])
    return out


def resultant(a, b):
    """Res(a, b) over a field via the Euclidean algorithm.
    Coefficients must support exact division (Fraction, field elements)."""
    a, b = pnorm(a), pnorm(b)
    if not a or not b:
        return 0
    res = 1
    while True:
        da, db = len(a) - 1, len(b) - 1
        if db == 0:
            return res * b[0] ** da
        _, r = pdivmod(a, b)
        if not r:
            return 0
        dr = len(r) - 1
        # Res(a,b) = (-1)^{da db} lc(b)^{da-dr} Res(b, r)
        if (da * db) % 2:
            res = -res
        res = res * b[-1] ** (da - dr)
        a, b = b, r


def disc(a):
    n = len(a) - 1
    r = resultant([Fraction(x) for x in a], [Fraction(x) for x in pderiv(a)])
    sign = -1 if (n * (n - 1) // 2) % 2 else 1
    return sign * r / a[-1]


def lagrange_interp(xs, ys):
    """Newton divided differences; returns coefficient list (Fractions)."""
    n = len(xs)
    coef = [Fraction(y) for y in ys]
    for j in range(1, n):
        for i in range(n - 1, j - 1, -1):
            coef[i] = (coef[i] - coef[i - 1]) / (xs[i] - xs[i - j])
    poly = [coef[-1]]
    for i in range(n - 2, -1, -1):
        poly = padd(pmul(poly, [-xs[i], 1]), [coef[i]])
    return poly


# ----------------------------------------------------------------------
# polynomials over F_p and Rabin's irreducibility test
# ----------------------------------------------------------------------
def fp_norm(a, p):
    return pnorm([x % p for x in a])


def fp_mul(a, b, p):
    return fp_norm(pmul(a, b), p)


def fp_mod(a, m, p):
    a = fp_norm(a, p)
    inv = pow(m[-1], -1, p)
    while len(a) >= len(m):
        c = a[-1] * inv % p
        k = len(a) - len(m)
        for i, y in enumerate(m):
            a[i + k] = (a[i + k] - c * y) % p
        a = fp_norm(a, p)
    return a


def fp_gcd(a, b, p):
    a, b = fp_norm(a, p), fp_norm(b, p)
    while b:
        a, b = b, fp_mod(a, b, p)
    if a:
        inv = pow(a[-1], -1, p)
        a = [x * inv % p for x in a]
    return a


def fp_powmod(base, e, m, p):
    out = [1]
    b = fp_mod(base, m, p)
    while e:
        if e & 1:
            out = fp_mod(fp_mul(out, b, p), m, p)
        b = fp_mod(fp_mul(b, b, p), m, p)
        e >>= 1
    return out


def prime_factors(n):
    out, d = [], 2
    while d * d <= n:
        if n % d == 0:
            out.append(d)
            while n % d == 0:
                n //= d
        d += 1
    if n > 1:
        out.append(n)
    return out


def irreducible_mod_p(f, p):
    """Rabin test for f in Z[x] reduced mod p (degree must not drop)."""
    f = [int(x) for x in f]
    fp = fp_norm(f, p)
    n = len(f) - 1
    if len(fp) - 1 != n:
        return False
    x = [0, 1]
    # x^{p^n} == x mod f
    t = x
    for _ in range(n):
        t = fp_powmod(t, p, fp, p)
    if fp_norm(psub(t, x), p) != []:
        return False
    for q in prime_factors(n):
        t = x
        for _ in range(n // q):
            t = fp_powmod(t, p, fp, p)
        g = fp_gcd(psub(t, x), fp, p)
        if len(g) > 1:
            return False
    return True


# ----------------------------------------------------------------------
# p-adic valuations and Newton polygons
# ----------------------------------------------------------------------
def vp(x, p):
    x = Fraction(x)
    if x == 0:
        return None
    v = 0
    n, d = x.numerator, x.denominator
    while n % p == 0:
        n //= p
        v += 1
    while d % p == 0:
        d //= p
        v -= 1
    return v


def newton_polygon(vals):
    """Lower convex hull of points (i, vals[i]) (vals[i] None = +inf).
    Returns list of (start, end, slope) segments."""
    pts = [(i, Fraction(v)) for i, v in enumerate(vals) if v is not None]
    hull = []
    for pt in pts:
        while len(hull) >= 2:
            (x1, y1), (x2, y2) = hull[-2], hull[-1]
            # keep hull[-1] only if it lies strictly below segment hull[-2]..pt
            if (y2 - y1) * (pt[0] - x1) >= (pt[1] - y1) * (x2 - x1):
                hull.pop()
            else:
                break
        hull.append(pt)
    segs = []
    for (x1, y1), (x2, y2) in zip(hull, hull[1:]):
        segs.append((x1, x2, (y2 - y1) / (x2 - x1)))
    return segs


# ----------------------------------------------------------------------
# quadratic fields Q(sqrt d)
# ----------------------------------------------------------------------
class QF:
    """a + b sqrt(d) with Fraction a, b."""
    __slots__ = ("a", "b", "d")

    def __init__(self, a, b=0, d=None):
        self.a, self.b, self.d = Fraction(a), Fraction(b), d

    def _c(self, o):
        if isinstance(o, QF):
            return o
        return QF(o, 0, self.d)

    def __add__(self, o):
        o = self._c(o)
        return QF(self.a + o.a, self.b + o.b, self.d)

    __radd__ = __add__

    def __neg__(self):
        return QF(-self.a, -self.b, self.d)

    def __sub__(self, o):
        return self + (-self._c(o))

    def __rsub__(self, o):
        return self._c(o) - self

    def __mul__(self, o):
        o = self._c(o)
        return QF(self.a * o.a + self.d * self.b * o.b,
                  self.a * o.b + self.b * o.a, self.d)

    __rmul__ = __mul__

    def conj(self):
        return QF(self.a, -self.b, self.d)

    def norm(self):
        return self.a * self.a - self.d * self.b * self.b

    def __truediv__(self, o):
        o = self._c(o)
        n = o.norm()
        t = self * o.conj()
        return QF(t.a / n, t.b / n, self.d)

    def __rtruediv__(self, o):
        return self._c(o) / self

    def __pow__(self, e):
        out = QF(1, 0, self.d)
        for _ in range(e):
            out = out * self
        return out

    def __eq__(self, o):
        o = self._c(o)
        return self.a == o.a and self.b == o.b

    def __ne__(self, o):
        return not self == o

    def __hash__(self):
        return hash((self.a, self.b, self.d))

    def __repr__(self):
        return f"({self.a} + {self.b}*sqrt({self.d}))"

    def to_decimal(self):
        return Decimal(self.a.numerator) / Decimal(self.a.denominator) + \
            Decimal(self.b.numerator) / Decimal(self.b.denominator) * \
            Decimal(self.d).sqrt()


# ----------------------------------------------------------------------
# sparse multivariate polynomials: dict {exponent tuple: coefficient}
# ----------------------------------------------------------------------
def mv_norm(p):
    return {k: v for k, v in p.items() if v != 0}


def mv_add(p, q):
    out = dict(p)
    for k, v in q.items():
        out[k] = out.get(k, 0) + v
    return mv_norm(out)


def mv_sub(p, q):
    return mv_add(p, {k: -v for k, v in q.items()})


def mv_mul(p, q):
    out = {}
    for k1, v1 in p.items():
        for k2, v2 in q.items():
            k = tuple(a + b for a, b in zip(k1, k2))
            out[k] = out.get(k, 0) + v1 * v2
    return mv_norm(out)


def mv_pow(p, e, nvars):
    out = {(0,) * nvars: 1}
    for _ in range(e):
        out = mv_mul(out, p)
    return out


def mv_const(c, nvars):
    return {(0,) * nvars: c} if c else {}


def mv_var(i, nvars):
    k = [0] * nvars
    k[i] = 1
    return {tuple(k): 1}


def mv_subs(p, i, q, nvars):
    """Substitute variable i -> polynomial q."""
    out = {}
    cache = {0: mv_const(1, nvars)}
    for k, v in p.items():
        e = k[i]
        if e not in cache:
            cache[e] = mv_pow(q, e, nvars)
        rest = list(k)
        rest[i] = 0
        term = mv_mul({tuple(rest): v}, cache[e])
        out = mv_add(out, term)
    return out


def mv_from_univ(coeffs, i, nvars):
    out = {}
    for e, c in enumerate(coeffs):
        if c:
            k = [0] * nvars
            k[i] = e
            out[tuple(k)] = c
    return out


def mv_coeff_in(p, i):
    """View p as polynomial in variable i: returns {exp: poly-in-others}."""
    out = {}
    for k, v in p.items():
        rest = list(k)
        e = rest[i]
        rest[i] = 0
        out.setdefault(e, {})[tuple(rest)] = v
    return out


def mv_eval(p, point):
    acc = 0
    for k, v in p.items():
        t = v
        for x, e in zip(point, k):
            if e:
                t = t * x ** e
        acc = acc + t
    return acc


def mv_reduce_square(p, i, q, nvars):
    """Reduce p modulo  var_i^2 = q  (q free of var_i)."""
    out = {}
    pw = {0: mv_const(1, nvars)}
    for k, v in p.items():
        e = k[i]
        rest = list(k)
        rest[i] = e % 2
        half = e // 2
        if half not in pw:
            pw[half] = mv_pow(q, half, nvars)
        out = mv_add(out, mv_mul({tuple(rest): v}, pw[half]))
    return out


# ----------------------------------------------------------------------
# high-precision reals
# ----------------------------------------------------------------------
def set_precision(digits):
    getcontext().prec = digits


def dpi():
    """pi to the current decimal precision (Machin)."""
    getcontext().prec += 10

    def arctan_inv(n):
        x = Decimal(1) / n
        x2 = x * x
        s, t, k = x, x, 1
        eps = Decimal(10) ** (-getcontext().prec)
        while True:
            t = -t * x2
            term = t / (2 * k + 1)
            if abs(term) < eps:
                break
            s += term
            k += 1
        return s

    p = 4 * (4 * arctan_inv(5) - arctan_inv(239))
    getcontext().prec -= 10
    return +p


def dexp(x):
    return Decimal(x).exp()


def eta_real(r, y, terms=None):
    """prod eta(d i y)^{r_d} for real y > 0 (all values are positive reals)."""
    pi = dpi()
    q = dexp(-2 * pi * Decimal(y))
    eps = Decimal(10) ** (-getcontext().prec - 5)
    val = Decimal(1)
    for d, e in r.items():
        qd = q ** d
        prod = Decimal(1)
        t = qd
        while t > eps:
            prod *= (1 - t)
            t *= qd
        val *= prod ** e
    shift = Fraction(sum(d * e for d, e in r.items()), 24)
    val *= dexp(-2 * pi * Decimal(y) * Decimal(shift.numerator) / Decimal(shift.denominator))
    return val


def real_root_newton(f, x0, iters=200):
    """Newton iteration for a real root of an exact polynomial f (list)."""
    df = pderiv(f)
    x = Decimal(x0)
    fd = [Decimal(c.numerator) / Decimal(c.denominator) if isinstance(c, Fraction)
          else Decimal(c) for c in f]
    dfd = [Decimal(c.numerator) / Decimal(c.denominator) if isinstance(c, Fraction)
           else Decimal(c) for c in df]
    for _ in range(iters):
        fx = peval(fd, x)
        dx = peval(dfd, x)
        step = fx / dx
        x -= step
        if step == 0 or abs(step) < Decimal(10) ** (-getcontext().prec + 3):
            break
    return x


def dec(x):
    if isinstance(x, Fraction):
        return Decimal(x.numerator) / Decimal(x.denominator)
    if isinstance(x, QF):
        return x.to_decimal()
    return Decimal(x)
