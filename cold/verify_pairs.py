"""Independently verify a global bound for a tridiagonal paired quartic.

    python verify_pairs.py certificate.json [--bits 60]

Input vectors a,d,b,h,t,j have length m. The vector e has length m-1.
J is symmetric tridiagonal with diagonal j and off-diagonal e. Require
a,d,h > 0 and b,e >= 0. The proposed solution (h,t) is unconstrained
in the original problem. Its h must be positive for this checker.
The objective on a trial point (y,z) is

    sum_i [ a_i/2 (y_i^4 + 6 y_i^2 z_i^2 + z_i^4)
          + d_i (y_i^2 + z_i^2) - 2 b_i z_i ] - y^T J y.

All proof arithmetic uses integers or rational numbers. JSON floats are
interpreted as the exact binary64 values returned by Python's JSON parser.
The field eps is an absolute gap tolerance. Increasing bits refines the
root brackets and never relaxes the requested tolerance.

Write w_i=(Jh)_i/h_i. For any y, y^T(diag(w)-J)y is the sum over edges
(i,k) of e_ik h_i h_k (y_i/h_i-y_k/h_k)^2. This is nonnegative, with
equality at h. Thus replacing J by diag(w) separates the problem and
bounds the global minimum from below. No solver-provided bound is used.
"""
import argparse
from decimal import Decimal, ROUND_CEILING, ROUND_FLOOR, localcontext
from fractions import Fraction
import json
import math


def _ratio(value):
    if type(value) is int:
        return value, 1
    if type(value) is float and math.isfinite(value):
        return value.as_integer_ratio()
    raise ValueError("Expected finite integer or binary64 input.")


def _grid(doc, bits):
    if not isinstance(doc, dict) or not set("adbhjte").issubset(doc) or "eps" not in doc:
        raise ValueError("Expected keys a,d,b,h,t,j,e,eps.")
    if type(bits) is not int or bits < 1:
        raise ValueError("bits must be a positive integer.")
    if not isinstance(doc["a"], list) or not doc["a"]:
        raise ValueError("At least one pair is required.")
    m = len(doc["a"])
    grid = 1 << bits
    vals = {}
    for key in "adbhjte":
        v = doc[key]
        if not isinstance(v, list) or len(v) != m - int(key == "e"):
            raise ValueError(f"Incorrect vector length for {key}.")
        vals[key] = [_ratio(x) for x in v]
        grid = max(grid, max((q for p, q in vals[key]), default=1))
    # Every denominator is a power of two, so all grid conversions are exact.
    arrays = {k: [p * (grid // q) for p, q in v] for k, v in vals.items()}
    for key in "adh":
        if min(arrays[key]) <= 0:
            raise ValueError(f"{key} must have strictly positive entries.")
    for key in "be":
        if any(x < 0 for x in arrays[key]):
            raise ValueError(f"{key} must have nonnegative entries.")
    eps = Fraction(*_ratio(doc["eps"]))
    if eps < 0:
        raise ValueError("eps must be nonnegative.")
    return grid, arrays, eps


def _bracket(A, C, B, S, last):
    """Enclose S times the rising root of A x^3+C x=B.

    All grid points 0..last are on the increasing part of the cubic.
    The existence tests at the caller ensure the root precedes last+1,
    even if last+1 is past the turning point. Only test points <= last.
    """
    if B == 0:
        return 0, 0
    C2, B3 = C * S**2, B * S**3
    lo, hi = 0, last + 1
    while hi - lo > 1:
        mid = (lo + hi) // 2
        test = mid * (A * mid**2 + C2)
        if test == B3:
            return mid, mid
        if test < B3:
            lo = mid
        else:
            hi = mid
    return lo, hi


def _pair_lower(A, D, B, H, L, S):
    """Return a lower bound in units of 1/(2 S^5).

    a=A/S, d=D/S, b=B/S, lambda=w-d=L/(S H), H=S*h>0.
    At fixed z use y^2=max(0,lambda/a-3z^2). Symmetry and b>=0
    allow z>=0. The y=0 case is always feasible for every z and
    includes the boundary between the two branches. Its minimum is
    attained at a z^3+d z=b, with value -3a z^4/2-d z^2.
    """
    _, hi = _bracket(A, D, B, S, B * S // D)
    zero = -(3 * A * hi**4 + 2 * D * hi**2 * S**2)
    if L <= 0:
        return zero

    # For 0 <= z <= sqrt(lambda/(3a)), the objective after eliminating
    # y^2 is -4a z^4 + c z^2 - 2b z - lambda^2/(2a), c=d+3lambda.
    # An interior minimum must be a rising root of c z - 8a z^3=b.
    # The left endpoint can minimize only when b=0, also a rising root.
    A1, B1, C = A * H, B * H, D * H + 3 * L
    # The maximum of the cubic is attained at sqrt(c/(24a)).
    if C**3 < 54 * A1 * B1**2:
        return zero
    # If the branch ends before this maximum, compare the endpoint
    # value (d+lambda/3)*sqrt(lambda/(3a)) to b as well.
    if 8 * L < C and (3 * D * H + L)**2 * L < 27 * A1 * B1**2:
        return zero
    last = math.isqrt(C * S**2 // (24 * A1))
    lo, hi = _bracket(-8 * A1, C, B1, S, last)
    # At the root, the inner cost is 12a z^4 - c z^2 - lambda^2/(2a).
    # Insert opposite bracket ends for the positive and negative terms.
    # Floor division is downward even when the numerator is negative.
    inner = 24 * A * lo**4 + (-2 * C * H * A * hi**2 * S**2
                              - L**2 * S**4) // (A * H**2)
    return min(zero, inner)


def verify(doc, bits=60):
    """Return two Fraction bounds, or raise ValueError if the proof fails."""
    S, data, eps = _grid(doc, bits)
    h, e = data["h"], data["e"]
    lower = upper = 0
    for i, (A, D, B, H, T, J) in enumerate(zip(*(data[k] for k in "adbhtj"))):
        # C is S^2 (J h)_i. Keep the ratio defining w_i exact.
        C = J * H
        if i:
            C += e[i-1] * h[i-1]
        if i < len(e):
            C += e[i] * h[i+1]
        lower += _pair_lower(A, D, B, H, C - D * H, S)
        upper += (A * (H**4 + 6 * H**2 * T**2 + T**4)
                  + 2 * S**2 * (D * (H**2 + T**2) - C * H)
                  - 4 * B * T * S**3)
    den = 2 * S**5
    lower, upper = Fraction(lower, den), Fraction(upper, den)
    if lower > upper:
        raise ValueError("Inconsistent bounds.")
    if upper - lower > eps:
        raise ValueError(f"Gap {_display(upper-lower)} exceeds tolerance "
                         f"{_display(eps, up=False)}.")
    return lower, upper


def _display(v, up=True):
    with localcontext() as ctx:
        ctx.prec = 19
        ctx.rounding = ROUND_CEILING if up else ROUND_FLOOR
        return str(Decimal(v.numerator) / Decimal(v.denominator))


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("certificate")
    parser.add_argument("--bits", type=int, default=60)
    args = parser.parse_args()
    try:
        with open(args.certificate, encoding="utf-8") as file:
            doc = json.load(file)
        lower, upper = verify(doc, args.bits)
    except (OSError, ValueError) as exc:
        parser.exit(1, f"FAIL  {exc}\n")
    print(f"PASS  pairs={len(doc['a'])}  minimum bits={args.bits}")
    print(f"global lower bound  {_display(lower, up=False)}")
    print(f"primal upper bound  {_display(upper)}")
    print(f"absolute gap <= {_display(upper-lower)}")


if __name__ == "__main__":
    main()
