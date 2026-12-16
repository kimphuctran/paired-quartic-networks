"""Exact integer checks for sparse signed paired quartic graphs.

The binary64 coefficients and candidate vectors are the mathematical input.
This verifier reconstructs a lower bound independently of iteration code. It
also evaluates each pair of saved iterates exactly. No SciPy dependency.
"""
from decimal import Decimal, ROUND_CEILING, ROUND_FLOOR, localcontext
from fractions import Fraction
from pathlib import Path
import math
import csv
import gzip
import json
import sys

ROOT = Path(__file__).resolve().parent
TOL = Fraction(1, 10**6)


def ensure(ok, message):
    if not ok:
        raise ValueError(message)


def display(x, up=True):
    with localcontext() as ctx:
        ctx.prec = 19
        ctx.rounding = ROUND_CEILING if up else ROUND_FLOOR
        return str(Decimal(x.numerator)/Decimal(x.denominator))


def _int(x, S):
    ensure(type(x) in (float, int) and math.isfinite(x), "nonfinite data")
    p, q = x.as_integer_ratio()
    ensure(S % q == 0, "increase fixed-point precision")
    return p*(S//q)


def _vet(doc, S):
    m = len(doc['a'])
    ensure(m>=1 and type(doc['edges']) is list, "bad size")
    arrays = {}
    for key in 'adbje':
        v = doc[key]
        ensure(type(v) is list and len(v) == (len(doc['edges']) if key=='e' else m),
               "bad input dimension")
        arrays[key] = [_int(x, S) for x in v]
    signs = [0]*m
    adjacency = [[] for _ in range(m)]
    edges = []
    visited = set()
    for (i,k), w in zip(doc['edges'], arrays['e']):
        ensure(type(i) is int and type(k) is int and 0 <= i < k < m and w != 0,
               'invalid edge')
        ensure((i, k) not in visited, 'duplicate edge')
        visited.add((i, k))
        sign = 1 if w > 0 else -1
        adjacency[i].append((k,sign))
        adjacency[k].append((i,sign))
        edges.append((i,k,abs(w)))
    signs[0] = 1
    stack = [0]
    while stack:
        i = stack.pop()
        for k,sign in adjacency[i]:
            if signs[k] == 0:
                signs[k] = signs[i]*sign
                stack.append(k)
            ensure(signs[k] == signs[i]*sign, 'unbalanced edge signs')
    ensure(0 not in signs, 'disconnected graph')
    checks = []
    for A,D,B,J in zip(*(arrays[k] for k in 'adbj')):
        ensure(A>0 and D>0 and B>0 and J>0, 'nonpositive site data')
        ensure(15**2*A <= 16**2*D <= 17**2*A and 7*S <= 8*D <= 9*S
               and 29**2*D**3 <= 16**2*B**2*A <= 4*16**2*D**3
               and 25*D <= 8*J and 1000*J <= 3344*D,
               'outside site window')
        checks.append(math.isqrt(D*S*S//A))
    # Floor sqrt(d/a) on the grid, so checks+1 always gives an upper bound.
    row = [0]*m
    for i,k,w in edges:
        row[i] += w*(checks[k]+1)
        row[k] += w*(checks[i]+1)
    rho = max(Fraction(q, d*lo) for q,d,lo in zip(row,arrays['d'],checks))
    ensure(rho < Fraction(25,8), 'PSD condition via row bound failed')
    return arrays, signs, edges, rho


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



class ExactGraph:
    """Fixed dyadic grid, sufficient for these data. Reject inexact conversion."""
    def __init__(self, doc, bits=80):
        self.S = 1 << bits
        self.arrays, self.signs, self.edges, self.rho = _vet(doc, self.S)
        self.m = len(self.signs)
        self.sites = list(zip(*(self.arrays[k] for k in 'adbj')))

    def evaluate(self, state, certify=False):
        S = self.S
        ensure(len(state)==2 and all(len(v)==self.m for v in state), 'bad state')
        # Switch to nonnegative off-diagonals and consistently oriented means.
        h = [s*_int(x, S) for s,x in zip(self.signs,state[0])]
        t = [_int(x, S) for x in state[1]]
        ensure(min(h)>0, 'means violate sign convention')
        jh = [J*H for J,H in zip(self.arrays['j'], h)]
        for i,k,w in self.edges:
            jh[i] += w*h[k]
            jh[k] += w*h[i]
        lower = upper = 0
        for (A,D,B,J),H,T,C in zip(self.sites,h,t,jh):
            if certify:
                lower += _pair_lower(A, D, B, H, C-D*H, S)
            upper += (A*(H**4 + 6*H**2*T**2 + T**4)
                      + 2*S**2*(D*(H**2+T**2) - C*H) - 4*B*T*S**3)
        den = 2*S**5
        if certify:
            ensure(0 <= upper-lower and Fraction(upper-lower,den)<=TOL,
                   'insufficient global bound')
        return Fraction(upper,den), (Fraction(lower,den) if certify else None), h


def first_crossing(costs, lower, upper):
    for k,c in enumerate(costs):
        if c-lower <= TOL:
            return k
        ensure(c-upper > TOL, 'first true gap crossing cannot be resolved')
    raise ValueError('target missed')


def verify(doc):
    problem = ExactGraph(doc)
    pn, dc = doc['pn'], doc['dca']
    ensure(len(pn)==len(dc) and len(dc)>1 and pn[0]==dc[0], 'unequal start / length')
    upper, lower, _ = problem.evaluate(pn[-1], True)
    ep, ed, out = [], [], []
    for k,(p,d) in enumerate(zip(pn,dc)):
        cp,_,hp = problem.evaluate(p)
        cd,_,hd = problem.evaluate(d)
        ensure(cp>=lower and cd>=lower, 'objective below lower bound')
        mindiff = min(yd-yp for yd,yp in zip(hd,hp))
        ep.append(cp)
        ed.append(cd)
        out.append(dict(case=doc['case'], update=k, pn_gap_ub=display(cp-lower),
                       dca_gap_ub=display(cd-lower), dca_minus_pn_lb=display(cd-cp,False),
                       min_oriented_mean_difference_lb=display(Fraction(mindiff,problem.S),False)))
    best = min(ep+ed)
    kp = first_crossing(ep, lower, best)
    kd = first_crossing(ed, lower, best)
    ensure(kd==len(dc)-1, 'trace must end at DCA first crossing')
    summary = dict(case=doc['case'], topology=doc['topology'], seed=doc['seed'],
                   m=problem.m, n=2*problem.m, edges=len(problem.edges),
                   negative_edges=sum(w<0 for w in problem.arrays['e']),
                   max_row_ub=display(problem.rho),
                   window=int(problem.rho <= Fraction(162,1000)),
                   lower=display(lower,False), upper=display(upper),
                   gap_upper=display(upper-lower), pn_first=kp, dca_first=kd,
                   strict_objective=sum(cd>cp for cp,cd in zip(ep,ed)),
                   strict_means=sum(Decimal(r['min_oriented_mean_difference_lb'])>0 for r in out))
    return summary, out


def read(path):
    with gzip.open(path,'rt',encoding='utf-8') as fp:
        return json.load(fp)


def write(name, rows):
    with (ROOT/name).open('w',newline='') as fp:
        writer=csv.DictWriter(fp,fieldnames=rows[0].keys())
        writer.writeheader()
        writer.writerows(rows)


def replay():
    summaries, traces = [], []
    cases = sorted((ROOT/'proofs').glob('*.json.gz'))
    ensure(len(cases)==36, 'expected 36 case files')
    for path in cases:
        doc = read(path)
        ensure(path.name==doc['case']+'.json.gz','wrong case name')
        summary, rows = verify(doc)
        summaries.append(summary)
        traces.extend(rows)
        print(path.name, 'PASS', summary['pn_first'], summary['dca_first'], summary['gap_upper'])
    write('graphs.csv', summaries)
    write('trajectories.csv', traces)


if __name__ == '__main__':
    if len(sys.argv)>1:
        print(verify(read(sys.argv[1]))[0])
    else:
        replay()
