"""Small exact-arithmetic spatial branch-and-bound with pair prices.
Run python -B box_price.py. Python standard library only.
"""
import csv
import json
from itertools import product, count
from functools import lru_cache
from heapq import heappush, heappop
from fractions import Fraction as Q
from pathlib import Path
from math import sqrt, asinh, sinh

HERE = Path(__file__).resolve().parent
SCALE = 1 << 72
ONE = Q(1)
ZERO = Q(0)


def dot(x,y):
    return sum(a*b for a,b in zip(x,y))


def mv(A,x):
    return tuple(dot(r,x) for r in A)


def bracket(a,c,cap):
    # a*t^3+c*t=2 on an increasing interval [0,cap].
    # Callers use [0,1] for a=1 and [0,1/2] for a=-8, c>6.
    lo,hi = 0,int(SCALE*cap)
    C,D = c.numerator,c.denominator
    A,B,T = a*D,C*SCALE**2,2*D*SCALE**3
    assert hi*(A*hi**2+B)>=T
    while hi-lo>1:
        u=(lo+hi)//2
        if u*(A*u**2+B)>=T:
            hi=u
        else:
            lo=u
    return Q(lo,SCALE),Q(hi,SCALE)


@lru_cache(None)
def site(p):
    # Lower value g, lower and upper g', lower g''.
    c=1+3*p
    l,u=bracket(1,c,1)
    return (p*p/2+p-3*u**4/2-c*u*u,
            1+p+3*l*l,1+p+3*u*u,1-18*u*u/(c+3*u*u))


@lru_cache(None)
def high(w):
    lam=w-1
    c=1+3*lam
    assert c>6
    l,u=bracket(-8,c,Q(1,2))
    return lam-3*u*u,lam-3*l*l,12*l**4-c*u*u-lam*lam/2


def square(L,U):
    return ZERO if L<=0<=U else min(L*L,U*U)


@lru_cache(None)
def restricted(w,L,U):
    p,q=square(L,U),max(L*L,U*U)
    val=min(site(p)[0]-w*p,site(q)[0]-w*q)
    l,u,cost=high(w)
    if l<=q and u>=p:
        val=min(val,cost)
    return val


def problem(name):
    t=Q(1,10)
    if name=='pair':
        J=((Q(1,2),t),(t,Q(4)))
        lam=Q('24.356874596805')
        w=(Q(1,2)+t*lam,4+t/lam)
        a,v=t/lam,(lam,-ONE)
        box=((ZERO,Q(2)),(ZERO,Q(2)))
        assert w[0]>Q(8,3)
    elif name=='triangle':
        J=((Q(4),t,-t),(t,Q(4),t),(-t,t,Q(4)))
        w=(Q(41,10),)*3
        a,v=t,(ONE,-ONE,ONE)
        box=((ZERO,Q(2)),(Q(-2),Q(2)),(Q(-2),Q(2)))
    else:
        raise ValueError(name)
    for i,wi in enumerate(w):
        assert sum(map(abs,J[i]))<=5
        for j in range(len(w)):
            assert (wi if i==j else 0)-J[i][j]==a*v[i]*v[j]
    return J,w,a,v,box


def primal(J,h,t):
    return sum((x**4+6*x*x*y*y+y**4)/2+x*x+y*y-4*y
               for x,y in zip(h,t))-dot(h,mv(J,h))


def incumbent(J):
    # Floating DCA only proposes feasible points. Re-evaluate the exact cost.
    def cubic(y):
        return 2/sqrt(3)*sinh(asinh(1.5*sqrt(3)*y)/3)
    n=len(J)
    F=[tuple(map(float,row)) for row in J]
    best=None
    for signs in product([-1,1],repeat=n-1):
        h=[1.8]+[1.8*s for s in signs]
        for k in range(120):
            g=mv(F,h)
            h1=[(cubic(z+2)+cubic(z-2))/2 for z in g]
            if max(abs(x-y) for x,y in zip(h,h1))<2.e-15:
                break
            h=h1
        h=tuple(map(Q,h))
        t=tuple(sum(bracket(1,1+3*x*x,1))/2 for x in h)
        U=primal(J,h,t)
        if best is None or U<best[0]:
            best=(U,h,t)
    return best


def price_bound(w,a,v,box):
    A=B=ZERO
    val=ZERO
    for (l,u),vi,wi in zip(box,v,w):
        x,y=l*vi,u*vi
        A+=min(x,y)
        B+=max(x,y)
        val+=restricted(wi,l,u)
    return val+a*square(A,B)


def taylor_bound(J,w,box):
    h=tuple((l+u)/2 for l,u in box)
    jh=mv(J,h)
    val=-dot(h,jh)
    for (l,u),c,f,wi in zip(box,h,jh,w):
        g,dl,du,_=site(c*c)
        r=(u-l)/2
        R=max(abs(c*dl-f),abs(c*du-f))
        p=square(l,u)
        _,dlo,_,cur=site(p)
        k=dlo+2*p*cur if cur>=0 else ONE
        mu=k-wi
        # Minimum of mu*x^2 - 2*R*x for 0<=x<=r.
        x=min(r,R/mu) if mu>0 else r
        val+=g-2*R*x+mu*x*x
    return val


def solve(name,eps=Q(1,10**6),use_price=True,use_taylor=True):
    J,w,a,v,root=problem(name)
    U,h,t=incumbent(J)
    heap=[]
    ids=count()
    stats=dict(nodes=0,price_stronger=0,taylor_stronger=0,max_depth=0,peak_queue=0)
    leaves=[]
    def visit(box,depth,code):
        stats['nodes']+=1
        stats['max_depth']=max(depth,stats['max_depth'])
        bounds=[]
        if use_price:
            bounds.append(price_bound(w,a,v,box))
        if use_taylor:
            bounds.append(taylor_bound(J,w,box))
        if len(bounds)==2:
            stats['price_stronger']+=int(bounds[0]>bounds[1])
            stats['taylor_stronger']+=int(bounds[1]>bounds[0])
        lb=max(bounds)
        # Discard only leaves already known no better than the incumbent.
        if lb<U:
            heappush(heap,(lb,next(ids),box,depth,code))
            stats['peak_queue']=max(stats['peak_queue'],len(heap))
        else:
            leaves.append(code)
        return lb
    first=visit(root,0,"")
    while heap and U-heap[0][0]>eps:
        _,_,box,depth,code=heappop(heap)
        i=max(range(len(box)),key=lambda i:box[i][1]-box[i][0])
        l,u=box[i]
        mid=(l+u)/2
        for bit,interval in enumerate([(l,mid),(mid,u)]):
            visit(box[:i]+(interval,)+box[i+1:],depth+1,code+str(bit))
        if stats['nodes']>200000:
            raise RuntimeError('Node limit exceeded. No claim.')
    leaves.extend(z[-1] for z in heap)
    L=heap[0][0] if heap else U
    assert 0<=U-L<=eps
    mode='combined' if use_price and use_taylor else 'price' if use_price else 'taylor'
    record=dict(case=name,mode=mode,eps=float(eps),root_lower=float(first),
            root_gap=float(U-first),lower=float(L),upper=float(U),gap=float(U-L),**stats)
    exact=dict(case=name,mode=mode,eps=str(eps),upper=str(U),lower=str(L),
               gap=str(U-L),root_lower=str(first),h=list(map(str,h)),t=list(map(str,t)),
               w=list(map(str,w)),leaves=sorted(leaves),**stats)
    return record,exact


def main():
    rows=[]
    proofs=[]
    for name in ['pair','triangle']:
        for p,t in [(True,True),(False,True)]:
            record,proof=solve(name,use_price=p,use_taylor=t)
            print(record,flush=True)
            rows.append(record)
            proofs.append(proof)
    with (HERE/'summary.csv').open('w',newline='') as fp:
        out=csv.DictWriter(fp,fieldnames=rows[0].keys())
        out.writeheader()
        out.writerows(rows)
    (HERE/'certificates.json').write_text(json.dumps(proofs,indent=2)+'\n')


if __name__=='__main__':
    main()
