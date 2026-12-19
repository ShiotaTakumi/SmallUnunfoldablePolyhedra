"""Exact arithmetic in a field Q(sqrt(b_1), ..., sqrt(b_s)) obtained by adjoining square roots.

When a path of faces is unfolded, every hinge rotation multiplies the coordinates by a cosine and a
sine that contain the lengths sqrt(N_f) of the integer face normals. So even for rational input the
coordinates are rational linear combinations of products of these square roots. They are kept
exactly as

    x = sum_k c_k sqrt(k)      (each k a product of distinct elements of a base B, c_k rational),

where B is a coprime base: positive integers, no two with a common factor, none a perfect square.
Then the numbers sqrt(k), for k a product of a subset of B, are linearly independent over Q
(Kummer theory: the product of a non-empty subset of B is not a square). Hence

  - x = 0 if and only if every c_k = 0, so zero is decided exactly;
  - if x != 0, interval arithmetic with enough digits always decides its sign.

The base is built from the integers that occur (numerators and denominators of the squared lengths
of the normals) with gcd only; no factorisation is needed.
"""
from fractions import Fraction
from math import gcd, isqrt

from mpmath import iv


def coprime_base(numbers):
    """A coprime base for a set of positive integers: each of them is a product of powers of its elements."""
    work = sorted({n for n in numbers if n > 1})
    changed = True
    while changed:
        changed = False
        for i in range(len(work)):
            for j in range(i + 1, len(work)):
                a, b = work[i], work[j]
                g = gcd(a, b)
                if g > 1:
                    rest = [x for t, x in enumerate(work) if t not in (i, j)]
                    work = sorted({x for x in rest + [a // g, b // g, g] if x > 1})
                    changed = True
                    break
            if changed:
                break
    return work


class SqrtContext:
    """Writes sqrt(r), for positive rationals r, with square roots of products of the base."""

    def __init__(self, rationals):
        nums = []
        for r in rationals:
            r = Fraction(r)
            assert r > 0
            nums += [r.numerator, r.denominator]
        base = coprime_base(nums)
        self.base = [b for b in base if isqrt(b) ** 2 != b]      # the elements that are not squares
        self.squares = [b for b in base if isqrt(b) ** 2 == b]

    def _split(self, n):
        """(q, k) with n = q^2 * k, where k is a product of distinct elements of the base."""
        q, k = 1, 1
        for b in self.squares:
            while n % b == 0:
                n //= b
                q *= isqrt(b)
        for b in self.base:
            e = 0
            while n % b == 0:
                n //= b
                e += 1
            if e:
                q *= b ** (e // 2)
                if e % 2:
                    k *= b
        if n != 1:
            raise ValueError("number not covered by the coprime base")
        return q, k

    def sqrt(self, r):
        """sqrt(r) as a QF."""
        r = Fraction(r)
        qa, ka = self._split(r.numerator)
        qb, kb = self._split(r.denominator)
        # sqrt(a/b) = sqrt(a) sqrt(b) / b
        g = gcd(ka, kb)
        k = (ka // g) * (kb // g)
        c = Fraction(qa * qb * g, r.denominator)
        return QF({k: c})


class QF:
    """sum_k c_k sqrt(k), stored as {k: Fraction} without zero terms."""

    __slots__ = ("c",)

    def __init__(self, c=None):
        self.c = c if c is not None else {}

    @staticmethod
    def of(x):
        if isinstance(x, QF):
            return x
        x = Fraction(x)
        return QF({1: x} if x else {})

    def __add__(self, other):
        other = QF.of(other)
        c = dict(self.c)
        for k, v in other.c.items():
            w = c.get(k, 0) + v
            if w:
                c[k] = w
            else:
                c.pop(k, None)
        return QF(c)

    __radd__ = __add__

    def __neg__(self):
        return QF({k: -v for k, v in self.c.items()})

    def __sub__(self, other):
        return self + (-QF.of(other))

    def __rsub__(self, other):
        return QF.of(other) - self

    def __mul__(self, other):
        if not isinstance(other, QF):
            x = Fraction(other)
            if not x:
                return QF()
            return QF({k: v * x for k, v in self.c.items()})
        c = {}
        for k1, v1 in self.c.items():
            for k2, v2 in other.c.items():
                g = gcd(k1, k2)
                k = (k1 // g) * (k2 // g)
                w = c.get(k, 0) + v1 * v2 * g
                if w:
                    c[k] = w
                else:
                    c.pop(k, None)
        return QF(c)

    __rmul__ = __mul__

    def is_zero(self):
        return not self.c

    def __eq__(self, other):
        return (self - QF.of(other)).is_zero()

    def __hash__(self):
        return hash(frozenset(self.c.items()))

    def interval(self):
        """An interval (mpmath.iv, at the current precision iv.dps) that contains the value."""
        s = iv.mpf(0)
        for k, v in self.c.items():
            t = iv.mpf(v.numerator) / v.denominator
            s += t if k == 1 else t * iv.sqrt(iv.mpf(k))
        return s

    def sign(self):
        """The exact sign (-1, 0 or 1). Zero is read off the coefficients; otherwise the precision of
        the interval is doubled until the interval excludes 0."""
        if not self.c:
            return 0
        if len(self.c) == 1 and 1 in self.c:
            return 1 if self.c[1] > 0 else -1
        dps = iv.dps
        try:
            while True:
                x = self.interval()
                if x.a > 0:
                    return 1
                if x.b < 0:
                    return -1
                iv.dps *= 2
        finally:
            iv.dps = dps

    def __float__(self):
        return float(self.interval().mid)

    def __repr__(self):
        return " + ".join(f"{v}*sqrt({k})" if k != 1 else f"{v}" for k, v in sorted(self.c.items())) or "0"
