"""Exact positivity on a full parameter interval by rational coefficient tests."""
from fractions import Fraction as Q
from math import comb
from gain import add,poly,sq,mul,prepare,site
from functools import lru_cache

U=Q(1,4)
SCALE=Q(1,32)
# Use s=z_i^2 on the anchor, and y=h_j^2/q on the weak site, so z_j^2=rho*y.
# The displayed coefficient formula is evaluated as a polynomial in x=Delta.
def coefficients(k,x):
    r=1+x
    lam=x*SCALE
    delta=lam*x/4
    if k==0:
        p,w,d,b,c,_=site(0)
        A=p*p/2-lam-lam*lam*r
        B=poly(p*(d-w)+lam*r,0,3*p)
        C=poly(-c-lam*x+delta,-2*b,d,0,Q(1,2))
    else:
        p,w,d,b,c,_=site(1)
        l=poly(Q(7,5),-Q(7,5))
        h=add(mul(2,l),poly(-1))
        A=p*p/2-lam**2*r**3
        B=add(poly(p*(d-w),0,3*p),mul(lam*r**2,h))
        C=add(poly(-c+delta,-2*b,d,0,Q(1,2)),mul(-lam*r**2,sq(l)),mul(-2*lam**2*r**3,sq(sq(h))))
    D=add(mul(4*A,C),mul(-1,sq(B)))
    return poly(A),B,C,D

def crosscheck():
    for r in (Q(9,10),Q(31,32),Q(99,100)):
        x=1/r**2-1
        P,raw=prepare([site(0),site(r)],[(0,1,Q(1,4))],0,1,[0],SCALE)
        for k in (0,1):
            a,b,c=P[k]
            f=(1+x) if k else Q(1)
            assert coefficients(k,x)[:3]==(poly(a*f**2),mul(f,b),add(c,poly(raw/4)))

def transform(coef,left,right):
    # Coefficients of (1+u)^d f((left+right*u)/(1+u)).
    d=len(coef)-1
    out=[Q(0)]*(d+1)
    for k,c in enumerate(coef):
        for i in range(k+1):
            for j in range(d-k+1):
                out[i+j]+=c*comb(k,i)*left**(k-i)*right**i*comb(d-k,j)
    return out

@lru_cache(None)
def power(k,id):
    # degree in x of A,B,C,D at the two sites. Use forward differences.
    n=[[3,2,2,5],[5,3,5,10]][k][id]
    V=[coefficients(k,Q(i))[id] for i in range(n+2)]
    out=[poly() for i in range(n+1)]
    prod=[Q(1)]
    for l in range(n+1):
        for i,c in enumerate(prod):out[i]=add(out[i],mul(c,V[0]))
        prod=[(a-l*b)/(l+1) for a,b in zip([Q(0)]+prod,prod+[Q(0)])]
        V=[add(v,mul(-1,u)) for u,v in zip(V,V[1:])]
    assert V==[poly()]
    return out

def rect(k,id,a,b,l,r):
    # For B use the rays t=l +/- v instead of a finite interval (r=None).
    mat=[transform(s,a,b) for s in zip(*power(k,id))]
    if r is None:
        sign=1 if l>0 else -1
        m=[[sum(p[h]*comb(h,j)*l**(h-j)*sign**j for h in range(j,5)) for j in range(5)] for p in zip(*mat)]
    else:
        m=[transform(p,l,r) for p in zip(*mat)]
    if min(map(min,m))>=0: return ('plain',)
    A,B,C,D,E=zip(*m)
    assert min(A+C+D+E)>=0
    disc=[sum(4*A[i]*C[s-i]-B[i]*B[s-i] for i in range(len(B)) if 0<=s-i<len(B)) for s in range(2*len(B)-1)]
    minima={(0,3,Q(1,8),-Q(5,4)):Q(9),
            (1,2,Q(1),Q(2)):Q(3,1000),
            (1,3,Q(2,7),Q(4,5)):Q(8,1000)}
    assert disc[0]==disc[1]==0
    assert min(disc[2:])>=minima[k,id,l,r]
    return ('quadratic',float(min(v for v in disc if v)))
def run():
    crosscheck()
    checks=[]
    for k,T in [(0,Q(5,4)),(1,Q(4,5))]:
        for id in range(4):
            if id==0: pairs=[(Q(0),Q(1))]
            if id==1: pairs=[(T,None),(-T,None)]
            if id==2: pairs=[(Q(2),None),(-Q(1),None),(Q(1),-Q(1)),(Q(1),Q(2))]
            if id==3:
                root=[Q(1,8),Q(2,7)][k]
                pairs=[(root,T),(root,-T)]
            for l,r in pairs:
                result=rect(k,id,Q(0),U,l,r)
                checks.append(result[0])
                print(k,'ABCD'[id],l,r,result)
    assert len(checks)==18 and checks.count('plain')==15
    print('Uniform certificate passed.')
if __name__=='__main__':run()
