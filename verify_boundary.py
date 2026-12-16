"""Exact first-step comparison for the two-site counterexample.

Run with Python 3.10+ and the standard library. The interval operations
use fractions throughout. Decimal brackets used in the test are exact
rationals. This checks a feasible point on the BDCA ray and does not
require computing its minimizer.
"""
from fractions import Fraction as Q
from math import isqrt


class Interval:
    """Closed rational intervals, restricted to divisors of positive sign."""

    def __init__(self, lo, hi=None):
        self.lo = Q(lo)
        self.hi = Q(hi) if hi is not None else self.lo
        if self.hi < self.lo:
            raise ValueError("Invalid endpoints")

    def __neg__(self):
        return Interval(-self.hi, -self.lo)

    def __add__(self, other):
        y = box(other)
        return Interval(self.lo + y.lo, self.hi + y.hi)

    __radd__ = __add__

    def __sub__(self, other):
        return self + (-box(other))

    def __rsub__(self, other):
        return box(other) + (-self)

    def __mul__(self, other):
        y = box(other)
        z = [a*b for a in (self.lo, self.hi) for b in (y.lo, y.hi)]
        return Interval(min(z), max(z))

    __rmul__ = __mul__

    def __truediv__(self, other):
        y = box(other)
        if y.lo <= 0:
            raise ValueError("Expected strictly positive divisor")
        return self * Interval(1/y.hi, 1/y.lo)

    def check(self, lo, hi):
        if not Q(lo) < self.lo <= self.hi < Q(hi):
            raise ArithmeticError("Enclosure outside claimed bracket")


def box(x):
    return x if isinstance(x, Interval) else Interval(x)


def cubic(d, b, scale):
    """Enclose the positive solution of x^3 + d x = b for varying d,b."""
    d, b = box(d), box(b)
    if d.lo <= 0 or b.lo <= 0:
        raise ValueError("The cubic data must be positive")

    def bracket(dd, bb):
        lo, hi = 0, scale
        while Q(hi, scale)**3 + dd * Q(hi, scale) < bb:
            hi *= 2
        while hi - lo > 1:
            mid = (hi + lo) // 2
            x = Q(mid, scale)
            if x**3 + dd*x <= bb:
                lo = mid
            else:
                hi = mid
        return Q(lo, scale), Q(hi, scale)

    # The positive root increases in b and decreases in d.
    return Interval(bracket(d.hi, b.lo)[0], bracket(d.lo, b.hi)[1])


def verify():
    scale = 1 << 64
    j = Q(51, 16)
    # h0 = sqrt(35)/4. All values below are per site.
    k = isqrt(35 * scale**2 // 16)
    h0 = Interval(Q(k, scale), Q(k+1, scale))
    t0 = cubic(1 + 3*h0*h0, 2, scale)

    def energy(h, t):
        p, q = h*h, t*t
        return (p*p + 6*p*q + q*q)/2 + p + q - 4*t - j*p

    L = 1 + 3*(h0*h0 + t0*t0)
    residual = h0*(1 + h0*h0 + 3*t0*t0 - j)
    hp = h0 - residual/(L - 36*h0*h0*t0*t0/L - j)
    tp = cubic(1 + 3*hp*hp, 2, scale)
    paired = energy(hp, tp)

    # DCA produces (x_plus, x_minus). Evaluate the feasible extrapolation
    # given by twice the DCA point minus the common starting point.
    x_plus = cubic(1, j*h0 + 2, scale)
    x_minus = cubic(1, j*h0 - 2, scale)
    ray = energy(x_plus + x_minus - h0, x_plus - x_minus - t0)
    paired.check("-2.944577", "-2.944576")
    ray.check("-2.944856", "-2.944855")
    if ray.hi >= paired.lo:
        raise ArithmeticError("Strict ordering failed")
    return paired, ray


if __name__ == "__main__":
    verify()
    print("PASS  per-site paired Newton cost in (-2.944577, -2.944576)")
    print("PASS  per-site feasible ray cost in (-2.944856, -2.944855)")
