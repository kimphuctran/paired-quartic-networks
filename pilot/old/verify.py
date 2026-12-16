"""Replay a low-rank quartic global-gap certificate using the standard library.

Run python verify.py certificate.json.  The JSON object contains
a, d, b, x (length n vectors), U (n by r, 1 <= r <= 3), R (positive cube
radius), eps (absolute tolerance) and tree (string). The optional mode is
'sharp' (default) or 'hybrid'. The latter takes the larger of two rigorous
lower bounds on each terminal box before minimizing over boxes. Integers are exact.
JSON floating-point numbers denote the exact binary64 values obtained by
Python's JSON parser, not exact decimal numbers.

Tree encoding: a '0' is a terminal box. A '1' is an internal box followed by
its left and right subtrees in preorder. Start at [-R,R]^r. Bisect the longest
edge at its midpoint, breaking ties by the lowest coordinate. The left child
has the lower coordinate interval. Every leaf is checked, including any box
the search discarded. No solver-supplied objective or curvature is trusted.

The certified objective is F(x) = sum_i [a_i*x_i^4/4 + d_i*x_i^2/2 - b_i*x_i]
- ||U^T x||^2/2. Completing the square in z reduces min F to min f with
f(z) = ||z||^2/2 - sum_i phi_i^*(b_i + u_i^T z), phi_i(t)=a_i*t^4/4+d_i*t^2/2.
At a global minimizer z = U^T x. All checks use integer or rational arithmetic.
The optional precision controls enclosures, not the proof comparison.
"""
import argparse
from decimal import Decimal, ROUND_CEILING, ROUND_FLOOR, localcontext
from fractions import Fraction as Q
from itertools import combinations_with_replacement, product
import json
import math


def _number(t):
    if type(t) is int:
        return Q(t)
    if type(t) is float and math.isfinite(t):
        return Q.from_float(t)
    raise ValueError("Expected finite JSON numbers.")


def _vector(v, n):
    if not isinstance(v, list) or len(v) != n:
        raise ValueError(f"Expected a list of {n} numbers.")
    return tuple(map(_number, v))


def _down(q, scale):
    return Q(q.numerator * scale // q.denominator, scale)


def _root_bounds(a, d, s, scale):
    """Integer endpoints enclosing scale times the root of a*x^3+d*x=s."""
    if s == 0:
        return 0, 0
    # Clear all denominators at x = k / scale. The odd polynomial is
    # strictly increasing, so integer bisection requires no floating seed.
    A = a.numerator * d.denominator * s.denominator
    D = d.numerator * a.denominator * s.denominator * scale**2
    S = abs(s.numerator) * a.denominator * d.denominator * scale**3
    lo = 0
    hi = 1 << (((S // A).bit_length() + 2) // 3)
    while hi - lo > 1:
        k = (lo + hi) // 2
        if k * (A * k * k + D) <= S:
            lo = k
        else:
            hi = k
    if lo * (A * lo * lo + D) == S:
        hi = lo
    return (lo, hi) if s > 0 else (-hi, -lo)


def _scalar_bound(a, d, s, radius, scale, roots=None):
    """Return V,X,C with phi*(s+t) <= V + X*t + C*t^2/2 for |t|<=radius.

    Let x and y be the exact inverse derivatives at s and s+t. The twice
    normalized Taylor remainder, continuously extended at t=0, equals
      [d+a*(x^2+2*x*y+3*y^2)/2] / [d+a*(x^2+x*y+y^2)]^2.
    Its y derivative has sign -sign(x+y), as the remaining factor is
    a*(3*a*y^2+d)/[d+a*(x^2+x*y+y^2)]^3 > 0. Thus the worst argument
    is the projection of -s onto [s-radius,s+radius]. Endpoint operations
    below enclose that coefficient from above. Slope error is charged to V.
    """
    t_star = min(s + radius, max(s - radius, -s))
    xl, xh = _root_bounds(a, d, s, scale) if roots is None else roots
    yl, yh = _root_bounds(a, d, t_star, scale)
    x2hi, y2hi = max(xl*xl, xh*xh), max(yl*yl, yh*yh)
    # The sign of each root is fixed (possibly one endpoint is zero).
    x2lo, y2lo = min(xl*xl, xh*xh), min(yl*yl, yh*yh)
    xy = xl*yl, xl*yh, xh*yl, xh*yh
    S2 = scale**2
    num = d + a * Q(x2hi + 2*max(xy) + 3*y2hi, 2*S2)
    den = d + a * Q(max(0, x2lo + min(xy) + y2lo), S2)
    curvature = -_down(-min(1/d, num / (den*den)), scale)
    x2 = Q(x2hi, S2)
    value = d*x2/2 + 3*a*x2*x2/4
    value += Q(xh-xl, 2*scale) * radius
    return -_down(-value, scale), Q(xl+xh, 2*scale), curvature


def _solve(A, b):
    """Rational elimination. Return None if the square matrix is singular."""
    n = len(b)
    rows = [list(row) + [v] for row, v in zip(A, b)]
    for j in range(n):
        k = next((i for i in range(j, n) if rows[i][j]), None)
        if k is None:
            return None
        rows[j], rows[k] = rows[k], rows[j]
        for i in range(j+1, n):
            if rows[i][j]:
                q = rows[i][j] / rows[j][j]
                for h in range(j+1, n+1):
                    rows[i][h] -= q * rows[j][h]
    x = [Q(0)] * n
    for j in reversed(range(n)):
        rhs = rows[j][-1] - sum(rows[j][k]*x[k] for k in range(j+1, n))
        x[j] = rhs / rows[j][j]
    return x


def _box_min(g, H, w):
    """Exact minimum of g^T p + p^T H p/2 on |p_j| <= w_j.

    A minimizer in the relative interior of a face is stationary in its
    free coordinates. If that block is singular, moving along a nonzero
    null vector leaves the value constant until a smaller face is reached.
    It therefore suffices to inspect nonsingular stationary systems and
    vertices. Indefinite and singular H are allowed.
    """
    J = range(len(g))
    best = None
    for signs in product((-1, 0, 1), repeat=len(g)):
        fixed = [j for j in J if signs[j]]
        free = [j for j in J if not signs[j]]
        p = [s * h for s, h in zip(signs, w)]
        if free:
            A = [[H[j][k] for k in free] for j in free]
            rhs = [-g[j]-sum(H[j][k]*p[k] for k in fixed) for j in free]
            sol = _solve(A, rhs)
            if sol is None or any(abs(v) > w[j] for j, v in zip(free, sol)):
                continue
            for j, v in zip(free, sol):
                p[j] = v
        val = sum(v*h for v, h in zip(g, p))
        val += sum(p[j]*sum(H[j][k]*p[k] for k in J) for j in J) / 2
        best = val if best is None else min(best, val)
    return best


def _aggregate_matrix(rows, w, scale):
    """Enclose the third derivative tensor before taking absolute values.

    With D=d+3*a*x^2, the second and third derivatives of -phi* are
    -1/D and B=6*a*x/D^3. The fourth derivative has magnitude bounded by
    6*a/d^4 because |15*t-1| <= (1+3*t)^5 for t=a*x^2/d >= 0. For a
    scalar displacement y=u^T p we have |y| <= radius, so the fourth-order
    Taylor remainder costs at most a*radius^2*y^2/(4*d^4).

    For |p_j| <= w_j, let q_j = |p_j|/w_j <= 1. Then
    q_j*q_k*q_l <= (q_j^2 + q_k^2 + q_l^2)/3. By symmetry this bounds the
    cubic term's magnitude by sum_j p_j^2 sum_kl |T_jkl| w_k w_l / (6*w_j).
    """
    J = range(len(w))
    H = [[Q(j == k) for k in J] for j in J]
    tensor = {key: [Q(0), Q(0)] for key in combinations_with_replacement(J, 3)}
    for a, d, u, radius, (xl, xh) in rows:
        # Both endpoints lie on the same side of zero, including zero.
        dl = d + 3*a*Q(min(xl*xl, xh*xh), scale**2)
        dh = d + 3*a*Q(max(xl*xl, xh*xh), scale**2)
        C = -_down(-(1/dl + a*radius**2/(2*d**4)), scale)
        for j in J:
            for k in range(j+1):
                H[j][k] -= C*u[j]*u[k]
                H[k][j] = H[j][k]
        # Outward rounding prevents uncontrolled denominator growth.
        bl = _down(6*a*Q(xl, scale)/(dl if xl < 0 else dh)**3, scale)
        bh = -_down(-6*a*Q(xh, scale)/(dl if xh > 0 else dh)**3, scale)
        for (j, k, l), bounds in tensor.items():
            v = u[j]*u[k]*u[l]
            bounds[0] += v*(bl if v >= 0 else bh)
            bounds[1] += v*(bh if v >= 0 else bl)
    mag = {key: max(abs(lo), abs(hi)) for key, (lo, hi) in tensor.items()}
    for j in J:
        total = sum(mag[tuple(sorted((j, k, l)))]*w[k]*w[l]
                    for k in J for l in J)
        H[j][j] -= total/(3*w[j])
    return H


def _leaf(data, c, w, scale, mode='sharp', cutoff=None):
    """Build minorants about c and round the best exact minimum downward."""
    J = range(len(c))
    val = sum(t*t for t in c)/2
    g = list(c)
    H = [[Q(j == k) for k in J] for j in J]
    rows = []
    for a, d, b, u in data:
        s = b + sum(t*v for t, v in zip(c, u))
        radius = sum(abs(v)*h for v, h in zip(u, w))
        roots = _root_bounds(a, d, s, scale)
        V, X, C = _scalar_bound(a, d, s, radius, scale, roots)
        if mode == 'hybrid':
            rows.append((a, d, u, radius, roots))
        val -= V
        for j in J:
            g[j] -= X*u[j]
            for k in range(j+1):
                H[j][k] -= C*u[j]*u[k]
                H[k][j] = H[j][k]
    best = _down(val + _box_min(g, H, w), scale)
    if mode == 'hybrid' and (cutoff is None or best < cutoff):
        alt = _box_min(g, _aggregate_matrix(rows, w, scale), w)
        best = max(best, _down(val + alt, scale))
    return best


def _leaves(tree, R, r):
    stack = [((Q(0),)*r, (R,)*r)]
    for bit in tree:
        if not stack or bit not in "01":
            raise ValueError("Invalid tree encoding or trailing data.")
        c, w = stack.pop()
        if bit == "0":
            yield c, w
        else:
            j = w.index(max(w))
            h = w[j]/2
            nw = w[:j]+(h,)+w[j+1:]
            for delta in (h, -h):  # push right first
                stack.append((c[:j]+(c[j]+delta,)+c[j+1:], nw))
    if stack:
        raise ValueError("Tree does not cover the root box.")


def _check_radius(data, R):
    """Exclude stationary points outside the cube.

    M = max_j sum_i |u_ij| implies ||z||_inf <= M ||x||_inf. For M > 0
    and a supposed stationary point with ||z||_inf >= R, take i attaining
    ||x||_inf. Then t=|x_i| >= R/M and
    a_i*t^2 + d_i <= |b_i|/t + M ||u_i||_1. The left side increases
    and the right side is nonincreasing. A strict reverse inequality at
    R/M is sufficient to rule this out. If M=0 then z=0 identically.
    """
    M = max(sum(map(abs, col)) for col in zip(*(row[3] for row in data)))
    if M:
        t = R/M
        for i, (a, d, b, u) in enumerate(data):
            if t*(a*t*t+d) <= abs(b)+R*sum(map(abs, u)):
                raise ValueError(f"Insufficient cube radius at row {i}.")


def verify(cert, bits=80):
    """Return (lower, upper) as Fractions, or raise ValueError on failure."""
    required = {"a", "d", "b", "U", "x", "R", "eps", "tree"}
    if not isinstance(cert, dict) or not required.issubset(cert):
        raise ValueError(f"Expected an object with keys {sorted(required)}.")
    if type(bits) is not int or bits < 1:
        raise ValueError("bits must be a positive integer.")
    rows = cert["U"]
    if not isinstance(rows, list) or not rows or not isinstance(rows[0], list):
        raise ValueError("U must be a nonempty matrix.")
    n, r = len(rows), len(rows[0])
    if not 1 <= r <= 3:
        raise ValueError("This checker supports ranks 1 to 3.")
    U = [_vector(row, r) for row in rows]
    a, d, b, x = (_vector(cert[key], n) for key in ("a", "d", "b", "x"))
    R, eps = _number(cert["R"]), _number(cert["eps"])
    tree = cert["tree"]
    mode = cert.get("mode", "sharp")
    if mode not in ("sharp", "hybrid"):
        raise ValueError("Require mode 'sharp' or 'hybrid'.")
    if min(*a, *d, R) <= 0 or eps < 0 or not isinstance(tree, str):
        raise ValueError("Require a,d,R > 0, eps >= 0 and a string tree.")
    data = list(zip(a, d, b, U))
    _check_radius(data, R)
    upper = sum(ai*v**4/4 + di*v**2/2 - bi*v
                for (ai, di, bi, _), v in zip(data, x))
    upper -= sum(sum(v*t for v, t in zip(x, col))**2 for col in zip(*U))/2
    scale = 1 << bits
    # When a sharp bound already reaches the running minimum, its hybrid
    # bound cannot reduce that minimum. This shortcut gives the same result
    # as evaluating both models on every leaf.
    lower = None
    for c, w in _leaves(tree, R, r):
        bound = _leaf(data, c, w, scale, mode, cutoff=lower)
        lower = bound if lower is None else min(lower, bound)
    if lower > upper:
        raise ValueError("Inconsistent bounds.")
    if upper - lower > eps:
        raise ValueError(f"Gap {_display(upper-lower)} exceeds tolerance "
                         f"{_display(eps, up=False)}.")
    return lower, upper


def _display(v, up=True):
    """Outward decimal rounding for printing only."""
    with localcontext() as ctx:
        ctx.prec = 18
        ctx.rounding = ROUND_CEILING if up else ROUND_FLOOR
        return str(Decimal(v.numerator) / Decimal(v.denominator))


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("certificate")
    parser.add_argument("--bits", type=int, default=80)
    args = parser.parse_args()
    try:
        with open(args.certificate, encoding="utf-8") as file:
            cert = json.load(file)
        lower, upper = verify(cert, args.bits)
    except (ValueError, OSError) as exc:
        parser.exit(1, f"FAIL  {exc}\n")
    print(f"PASS  n={len(cert['a'])}  r={len(cert['U'][0])}  "
          f"leaves={cert['tree'].count('0')}  bits={args.bits}  "
          f"mode={cert.get('mode', 'sharp')}")
    print(f"global lower bound  {_display(lower, up=False)}")
    print(f"primal upper bound  {_display(upper)}")
    print(f"absolute gap <= {_display(upper-lower)}")
    print("Gap checked exactly against the supplied tolerance.")


if __name__ == "__main__":
    main()
