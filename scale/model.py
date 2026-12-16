"""Exact arithmetic for the connected matching experiments. Only the standard library."""
from fractions import Fraction as Q
from functools import lru_cache
from collections import defaultdict
from math import sqrt
import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'gram'))
from verify import BASES

if not __debug__:
    raise RuntimeError('Assertions must be enabled.')
TOL=Q(1,10**7)
EDGE=Q(1,4)
LINK=Q(1,32)
SCALE=2**72
q=Q(75,49)
anchor=(Q(3),Q(1),Q(259,64),Q(641,512),-Q(39299,8192))
weak=(q,Q(23,49),Q(110,49),Q(72,49),-Q(193,98))


def model(n,j):
    assert 1<=j<=n
    x=Q(j,4*n)
    a=((q/(1+x),*weak[1:]),anchor)
    assert all(w*p>2*(EDGE+2*LINK) for p,d,w,b,c in a)
    return a


def poly(pair):
    co=defaultdict(Q)
    for (p,d,w,b,c),z,t in zip(pair,'xy','ts'):
        co['']-=c
        co[z*2]=p*(d-w)+EDGE
        co[t*2]=d
        co[t]=-2*b
        co[z*4]=p*p/2
        co[t*4]=Q(1,2)
        co[''.join(sorted(z*2+t*2))]=3*p
    co['xy']=-2*EDGE
    return co


def gram_bound(pair,proof):
    co=poly(pair)
    d=proof['den']
    assert type(d)==int and d>0 and len(proof['gram'])==4
    for basis,m in zip(BASES,proof['gram']):
        n=len(basis)
        assert len(m)==n and all(len(r)==n for r in m)
        for i,u in enumerate(basis):
            for j,v in enumerate(basis):
                assert type(m[i][j])==int and m[i][j]==m[j][i]
                co[''.join(sorted(u+v))]-=Q(m[i][j],d)
        # Fraction-free Schur recursion with positive pivots.
        a=[row.copy() for row in m]
        prev=1
        for k in range(n):
            pivot=a[k][k]
            assert pivot>0
            for i in range(k+1,n):
                for j in range(k+1,n):
                    num=pivot*a[i][j]-a[i][k]*a[k][j]
                    assert num%prev==0
                    a[i][j]=num//prev
            prev=pivot
    assert all(v==0 for k,v in co.items() if k)
    return co['']


@lru_cache(None)
def site(kind,P):
    _,d,w,b,c=(weak,anchor)[kind]
    a=d+3*P
    lo,hi=0,2*SCALE
    A=a.numerator*b.denominator*SCALE**2
    B=b.numerator*a.denominator*SCALE**3
    D=a.denominator*b.denominator
    while hi-lo>1:
        t=(lo+hi)//2
        if t*(D*t*t+A)<B:lo=t
        else:hi=t
    l,u=Q(lo,SCALE),Q(hi,SCALE)
    return (P*P/2+(d-w)*P-3*u**4/2-a*u*u-c,
            d+P+3*l*l-w,d+P+3*u*u-w,1-18*u*u/(a+3*u*u),l)


def value(pair,point):
    X=dict(zip('xtys',point))
    v=Q(0)
    for key,c in poly(pair).items():
        for k in key:c*=X[k]
        v+=c
    return v


def trial(pair):
    # Floating Newton is used only to propose the feasible means.
    x,y=1.,1.
    for _ in range(10):
        diag=[];rhs=[]
        for (p,d,w,b,c),z,r in zip(pair,(x,y),(y,x)):
            p,d,w,b=map(float,(p,d,w,b))
            P=p*z*z
            t=.2
            for _ in range(8):
                t+=(b-t*(t*t+d+3*P))/(3*t*t+d+3*P)
            a=d+P+3*t*t-w
            dd=1-18*t*t/(d+3*P+3*t*t)
            diag.append(p*(a+2*P*dd)+.25)
            rhs.append(p*z*a+.25*(z-r))
        A,B=diag
        D=A*B-.0625
        x,y=x-(B*rhs[0]+.25*rhs[1])/D,y-(A*rhs[1]+.25*rhs[0])/D
    x,y=Q(x),Q(y)
    return (x,site(0,pair[0][0]*x*x)[4],y,site(1,pair[1][0]*y*y)[4])


ROOT=((Q(0),Q(2)),(Q(0),Q(2)))


def split(box):
    i=int(box[1][1]-box[1][0]>box[0][1]-box[0][0])
    l,u=box[i]
    m=(l+u)/2
    return [box[:i]+(iv,)+box[i+1:] for iv in [(l,m),(m,u)]]


def lower(pair,box):
    (l,u),(a,b)=box
    price=EDGE*max(Q(0),l-b,a-u)**2
    mid=[(x+y)/2 for x,y in box]
    tay=EDGE*(mid[0]-mid[1])**2
    for k,((p,d,w,_,_),z,(l,u)) in enumerate(zip(pair,mid,box)):
        P=p*l*l
        R=p*u*u
        v,dl,du,dd,_=site(k,P)
        high=(q,Q(3))[k]
        if not (P<=high<=R or (k==0 and l==0)):
            price+=max(Q(0),min(v,site(k,R)[0]))
        val,lo,hi,_,_=site(k,p*z*z)
        edge=EDGE*(z-mid[1-k])
        g=max(abs(p*z*lo+edge),abs(p*z*hi+edge))
        mu=p*(dl+2*P*dd if dd>=0 else d-w)
        r=(u-l)/2
        h=min(r,g/mu) if mu>0 else r
        tay+=val-2*g*h+mu*h*h
    return max(price,tay)


def branch(pair,upper):
    from heapq import heappush,heappop
    heap=[(lower(pair,ROOT),'',ROOT)]
    done=[]
    while heap and heap[0][0]<upper-TOL:
        _,code,node=heappop(heap)
        for bit,child in enumerate(split(node)):
            lb=lower(pair,child)
            path=code+str(bit)
            if lb>=upper:done.append(path)
            else:heappush(heap,(lb,path,child))
        assert len(done)+len(heap)<4096
    return sorted(done+[key for lb,key,box in heap])


def partition_bound(pair,leaves):
    codes=set(leaves)
    assert len(codes)==len(leaves)
    def visit(code,box):
        if code in codes:
            codes.remove(code)
            return lower(pair,box)
        assert len(code)<128 and any(t.startswith(code) for t in codes)
        left,right=split(box)
        return min(visit(code+'0',left),visit(code+'1',right))
    bound=visit('',ROOT)
    assert not codes
    return bound
