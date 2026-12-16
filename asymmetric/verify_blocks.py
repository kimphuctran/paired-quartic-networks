"""Rigorous separable-price audit of weighted unequal quartic blocks.

Only standard-library arithmetic is used. Treat each stored binary64 as the
exact dyadic number it represents. No initial bound from the solver is used.
"""
from fractions import Fraction as F
from decimal import Decimal, localcontext, ROUND_CEILING, ROUND_FLOOR
from pathlib import Path
from math import lcm, ceil, isfinite
import csv
import json
import sys

ROOT = Path(__file__).resolve().parent
TOL = F(1,10**6)
S = 2**64


def need(ok, msg):
    if not ok:
        raise ValueError(msg)


def number(x):
    need(type(x) in (float,int) and isfinite(x), "expected finite coefficient")
    return F(x)


def display(x, up=True):
    with localcontext() as ctx:
        ctx.prec = 18
        ctx.rounding = ROUND_CEILING if up else ROUND_FLOOR
        return str(Decimal(x.numerator)/Decimal(x.denominator))


def q_bounds(a,d,t):
    """Bound min_x a x^4/2+d x^2-2 t x for a,d positive."""
    # The minimizing magnitude u solves a*u^3+d*u=|t|.
    t = abs(t)
    if not t:
        return F(0),F(0)
    den = lcm(a.denominator,d.denominator,t.denominator)
    A = a.numerator*(den//a.denominator)
    D = d.numerator*(den//d.denominator)*S**2
    T = t.numerator*(den//t.denominator)*S**3
    lo,hi = 0, ceil(t*S/d)
    while hi-lo>1:
        k = (lo+hi)//2
        if k*(A*k*k+D) < T:
            lo=k
        else:
            hi=k
    # At u the optimum equals -3*a*u^4/2-d*u^2, decreasing in u.
    def value(k):
        return F(-k*k*(3*A*k*k+2*D), 2*den*S**4)
    return value(hi),value(lo)


def endpoint(site, price, z):
    """Enclose the concave part only. Both endpoints are exact fractions."""
    low = high = F(0)
    for a,d,b,v,x in site:
        l,u=q_bounds(a,d,b+price*z)
        low+=v*l
        high+=v*u
    return low,high


def box_lower(price, left, right, qleft, qright):
    """Exact minimum of price*z^2 plus the chord through the lower endpoints."""
    slope = (qright-qleft)/(right-left)
    z = min(right,max(left,-slope/(2*price)))
    return price*z*z+qleft+slope*(z-left)


def audit_site(site, price, upper, budget, max_splits=2000):
    """Return local lower bound, or a witness that this price is insufficient."""
    amin=min(a for a,d,b,v,x in site)
    bmax=max(abs(b) for a,d,b,v,x in site)
    R=F(1)
    # A joint minimizer has z equal to the weighted mean and X=max |x_l|.
    # Then amin*X^3 <= bmax + price*X. Choose a strict exterior root bound.
    while amin*R**3 <= bmax+price*R:
        R*=2
    left,_=endpoint(site,price,-R)
    right,_=endpoint(site,price,R)
    stack=[(-R,R,left,right,0)]
    bound=None
    n_splits=0
    depth=0
    while stack:
        l,r,cl,cr,level=stack.pop()
        depth=max(depth,level)
        lower=box_lower(price,l,r,cl,cr)
        if lower>=upper-budget:
            bound=lower if bound is None else min(bound,lower)
            continue
        if n_splits>=max_splits:
            return dict(status='budget_exhausted', splits=n_splits, depth=depth)
        z=(l+r)/2
        ql,qu=endpoint(site,price,z)
        n_splits+=1
        witness=upper-(price*z*z+qu)
        if witness>TOL:
            # One site suffices; every other site minimum is <= its own
            # incumbent value in the touching decomposition.
            return dict(status='price_insufficient',splits=n_splits,depth=depth,
                        z=z,witness=witness)
        stack.extend([(z,r,ql,cr,level+1),(l,z,cl,ql,level+1)])
    need(bound is not None and 0<=upper-bound<=budget, 'invalid local bounds')
    return dict(status='certified',splits=n_splits,depth=depth,bound=bound)


def unpack(doc):
    m=len(doc['a'])
    need(m>0 and all(len(doc[k])==m for k in ('a','d','b','mass','x','j')),
         'bad number of sites')
    sites=[]
    for i in range(m):
        size=len(doc['a'][i])
        need(size>0 and all(len(doc[k][i])==size for k in ('d','b','mass','x')),
             'inconsistent block size')
        mass=list(map(number,doc['mass'][i]))
        need(min(mass)>0,'nonpositive weight')
        site=[]
        for a,d,b,w,x in zip(*(doc[k][i] for k in ('a','d','b','mass','x'))):
            A,D=number(a),number(d)
            need(A>0 and D>0,'nonpositive quartic or quadratic coefficient')
            site.append((A,D,number(b),number(w)/sum(mass),number(x)))
        sites.append(site)
    h=[sum(v*x for a,d,b,v,x in site) for site in sites]
    need(all(h),'candidate requires nonzero means')
    j=list(map(number,doc['j']))
    jh=[d*u for d,u in zip(j,h)]
    jabs=[d*abs(u) for d,u in zip(j,h)]
    seen=set()
    for i,k,w in doc['edges']:
        need(type(i)==int and type(k)==int and 0<=i<k<m and (i,k) not in seen,
             'illegal or duplicate edge')
        seen.add((i,k))
        e=number(w)
        need(e>0,'positive edge required')
        jh[i]+=e*h[k]
        jh[k]+=e*h[i]
        jabs[i]+=e*abs(h[k])
        jabs[k]+=e*abs(h[i])
    price=[u/abs(v) for u,v in zip(jabs,h)]
    need(min(price)>0,'positive touching price required')
    cost=[sum(v*(a*x**4/2+d*x*x-2*b*x) for a,d,b,v,x in site)
          for site in sites]
    parts=[c-u*v for c,u,v in zip(cost,jh,h)]
    # Majorize the interaction at h by diag(price) on the displacement.
    shifts=[u-p*y for u,p,y in zip(jh,price,h)]
    shifted=[[(a,d,b+shift,v,x) for a,d,b,v,x in site]
             for site,shift in zip(sites,shifts)]
    # The additive constant at a site is shift*h.
    constants=[shift*y for shift,y in zip(shifts,h)]
    return shifted,price,parts,constants


def verify(doc):
    sites, price, parts, constants=unpack(doc)
    m=len(sites)
    results=[audit_site(s,p,u-c,TOL/m) for s,p,u,c in zip(sites,price,parts,constants)]
    row=dict(case=doc['case'],m=m,n=sum(map(len,sites)),
             blocks2=sum(len(s)==2 for s in sites),blocks3=sum(len(s)==3 for s in sites),
             blocks4=sum(len(s)==4 for s in sites),
             unequal_weights=sum(len(set(s))>1 for s in doc['mass']),
             primal_ub=display(sum(parts)),
             status='certified', lower='', gap_upper='', splits=sum(s['splits'] for s in results),
             max_depth=max(s['depth'] for s in results),
             certified_sites=sum(s['status']=='certified' for s in results),
             witness_site='', witness_z='', price_deficit_lb='',
             initial_suboptimality_lb='')
    bad=[i for i,s in enumerate(results) if s['status']=='price_insufficient']
    if bad:
        i=max(bad,key=lambda j:results[j]['witness'])
        row.update(status='price_insufficient',witness_site=i,
                   witness_z=str(results[i]['z']),
                   price_deficit_lb=display(results[i]['witness'],False))
    elif row['certified_sites']!=m:
        row['status']='budget_exhausted'
    else:
        L=sum(s['bound'] for s in results)+sum(constants)
        gap=sum(parts)-L
        need(0<=gap<=TOL,'invalid global bound')
        row.update(lower=display(L,False),gap_upper=display(gap))
    return row


def verify_all(doc):
    primary=verify(doc)
    rows=[dict(start='positive',**primary)]
    if 'x_signed' in doc:
        signed=dict(doc,x=doc['x_signed'])
        alternate=verify(signed)
        improvement=sum(unpack(doc)[2])-sum(unpack(signed)[2])
        rows[0]['initial_suboptimality_lb']=display(max(F(0),improvement),False)
        rows.append(dict(start='field',**alternate))
    return rows


def main():
    if len(sys.argv)>1:
        print(verify_all(json.loads(Path(sys.argv[1]).read_text())))
        return
    rows=[]
    for path in sorted((ROOT/'proofs').glob('*.json')):
        for row in verify_all(json.loads(path.read_text())):
            need(row['case']==path.stem,'wrong case name')
            rows.append(row)
            print(row['case'],row['start'],row['status'],row['gap_upper'],row['price_deficit_lb'],
                  row['initial_suboptimality_lb'],row['splits'],flush=True)
    need(sum(r['start']=='positive' for r in rows)==15,'expected 15 cases')
    with (ROOT/'audit.csv').open('w',newline='') as fp:
        out=csv.DictWriter(fp,fieldnames=rows[0].keys())
        out.writeheader()
        out.writerows(rows)


if __name__=='__main__':
    main()
