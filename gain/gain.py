"""Directed-block lower bounds. Exact Fraction arithmetic, no SDP or floating point."""
from fractions import Fraction as Q
from math import comb
if not __debug__:
    raise RuntimeError('Assertions must be enabled. Do not use python -O.')

# Polynomials in the contrast t, in ascending powers up to degree four.
def poly(*coeff):
    assert len(coeff)<=5
    return tuple(map(Q,coeff+(0,)*(5-len(coeff))))
def add(*P):
    return tuple(map(sum,zip(*P)))
def mul(c,P):
    return tuple(c*t for t in P)
def sq(P):
    assert not any(P[3:])
    return tuple(sum((P[i]*P[j] for i in range(3) for j in range(3) if i+j==k),Q(0)) for k in range(5))
def bern(P,sign):
    # (1-x)^4 P(sign*x/(1-x)) on [0,1].
    return tuple(sign**i*p/comb(4,i) for i,p in enumerate(P))
def halve(U):
    left,right=[],[]
    while U:
        left.append(U[0]);right.append(U[-1])
        U=tuple((a+b)/2 for a,b in zip(U,U[1:]))
    return tuple(left),tuple(right[::-1])

def positive(A,B,C,limit=85):
    # A p^2+B(t)p+C(t) >= 0 for p>=0. A positive. Test on both half-lines.
    if A<=0: return False
    D=add(mul(4*A,C),mul(-1,sq(B)))
    for sign in (-1,1):
        stack=[(0,*[bern(P,sign) for P in [B,C,D]])]
        while stack:
            depth,b,c,d=stack.pop()
            if min(c)>=0 and (min(b)>=0 or min(d)>=0): continue
            if depth>=limit: return False
            if any(c[k]<0 or (b[k]<0 and d[k]<0) for k in (0,-1)): return False
            for half in zip(halve(b),halve(c),halve(d)):
                stack.append((depth+1,*half))
    return True

# A rational instance uses z=h/sqrt(p_hat), s=z^2 and physical t.
q=Q(75,49)
def site(r):
    r=Q(r)
    # A zero tag denotes the separate anchor type.
    if r:
        assert Q(1,2)<=r<=1
        p,w,d,b,T=q*r*r,Q(110,49),Q(23,49),Q(72,49),Q(1)
        cost=-Q(3,2)-d
        rho=1/r**2
    else:
        p,w,d,b,T=Q(3),Q(259,64),Q(1),Q(641,512),Q(1,8)
        cost=(p**2+6*p*T**2+T**4)/2+(d-w)*p+d*T**2-2*b*T
        rho=Q(1)
    return (p,w,d,b,cost,rho)
def instance(tags,edges):
    vs=list(map(site,tags))
    for k,(p,w,d,b,c,rho) in enumerate(vs):
        assert w*p>2*sum(weight for u,v,weight in edges if k in (u,v))
    assert all(w>0 and i!=j and 0<=i<len(vs) and 0<=j<len(vs) for i,j,w in edges)
    return vs
def base(x):
    p,w,d,b,c,rho=x
    return [p*p/2,poly(p*(d-w),0,3*p),poly(-c,-2*b,d,0,Q(1,2))]
def adjust(P,a=0,b=poly(),c=poly()):
    P[:]=[P[0]+a,add(P[1],b),add(P[2],c)]
def prepare(vs,edges,i,j,path,scale):
    assert path[0]==0 and path[-1]==i and j not in path and len(set(path))==len(path)
    assert vs[0][0]==3
    ri,rj=vs[i][-1],vs[j][-1]
    diff=rj-ri
    assert diff>0
    lam=scale*diff
    ell=poly(Q(7,5)*rj,-Q(7,5)*rj)
    L=add(mul(2,ell),poly(-rj))
    # For paths entering i, the other endpoint is j and L=2*ell-rj.
    W={tuple(sorted((u,v))):w for u,v,w in edges}
    assert len(W)==len(edges)
    xi=rj
    g=lam**2/(4*W[tuple(sorted((i,j)))])
    P=[base(x) for x in vs]
    adjust(P[i],-lam-g*xi,poly(lam*ri))
    adjust(P[j],-g*xi,mul(lam,L),add(mul(-lam,sq(ell)),mul(-2*g/xi,sq(sq(L)))))
    adjust(P[0],b=poly(lam*diff),c=poly(-lam*diff))
    for u,v in zip(path,path[1:]):
        c=-(lam*diff)**2/(2*W[tuple(sorted((u,v)))])
        for node in (u,v):
            adjust(P[node],b=poly(c))
    return P,lam*diff
def check(vs,edges,i,j,path,scale):
    P,raw=prepare(vs,edges,i,j,path,scale)
    ids=path+[j]
    for k in ids:
        A,B,C=P[k]
        if not positive(A,B,add(C,poly(raw/(2*len(ids))))): return False
    return True
def certify(tags,w,scale=None):
    e=[(i,i+1,w) for i in range(len(tags)-1)]
    vs=instance(tags,e)
    i,j=len(tags)-2,len(tags)-1
    path=list(range(i+1))
    if scale is None:
        scale=Q(1)
        for k in range(100):
            if check(vs,e,i,j,path,scale):break
            scale/=2
        else: raise ValueError('No verified step')
    assert check(vs,e,i,j,path,scale)
    return scale,scale*(vs[j][-1]-vs[i][-1])**2/2

if __name__=='__main__':
    print('k, step multiplier, verified gain, upper bound, ratio')
    for k in (1,2,3,4,6,8,10,12,16,20,24,32):
        r=1-Q(1,2**k)
        c,b=certify([0,r],Q(1,4))
        U=(q*(1-r*r))**2/2
        print(k,c,float(b),float(U),float(b/U))
    print('Three vertices. Fixed step in Section 3.3:')
    print(certify([0,Q(7,8),Q(3,4)],Q(1,8),Q(1,256)))
    print('Three vertices. Automatic steps:')
    for x in [Q(1,2),Q(3,4),Q(7,8),Q(15,16)]:
        print(x,certify([0,(1+x)/2,x],Q(1,8)))
