"""Exact, standard-library verification of a radial and angular gap proof.
The certificate is for the input binary64 numbers. This verifier never calls
the numerical search. It rejects missing sectors or unsafe shells.
"""
import json,sys
from itertools import product,combinations
from old.verify import Q,_vector,_number,_root_bounds,_down,_display,_solve

def check(ok,why):
    if not ok: raise ValueError(why)
def dot(a,b):return sum(x*y for x,y in zip(a,b))
def mv(A,x):return [dot(row,x) for row in A]
def pd(A):
    B=[list(row) for row in A]
    for i in range(len(B)):
        if B[i][i]<=0:return False
        for j in range(i+1,len(B)):
            t=B[j][i]/B[i][i]
            for k in range(i+1,len(B)): B[j][k]-=t*B[i][k]
    return True

def copositive(H):
    """Check all negative stationary minima on all faces of the simplex.
    A negative minimum of smallest support has a nonsingular support matrix.
    """
    for size in range(1,len(H)+1):
        for J in combinations(range(len(H)),size):
            M=[[H[j][k] for k in J] for j in J]
            sol=_solve(M,[Q(1)]*size)
            if sol is not None and max(sol)<0: return False
    return True

def coeff(a,d,s,l,h,S):
    t=min(h,max(l,-s))
    xl,xh=_root_bounds(a,d,s,S)
    yl,yh=_root_bounds(a,d,t,S)
    xx,XX=sorted([xl*xl,xh*xh])
    yy,YY=sorted([yl*yl,yh*yh])
    prods=(xl*yl,xl*yh,xh*yl,xh*yh)
    den=d+a*Q(max(0,xx+min(prods)+yy),S*S)
    num=d+a*Q(XX+2*max(prods)+3*YY,2*S*S)
    C=-_down(-min(1/d,num/(den*den)),S)
    x2=Q(XX,S*S)
    val=d*x2/2+3*a*x2*x2/4+Q(xh-xl,2*S)*max(abs(h-s),abs(l-s))
    return -_down(-val,S),Q(xl+xh,2*S),C

def verify(doc,bits=80):
    n=len(doc['a'])
    check(1<=bits<=1000 and n>0,'Bad size')
    r=len(doc['U'][0])
    check(1<=r<=3 and len(doc['U'])==n,'Bad dimensions')
    S=1<<bits
    a,d,b,x=(_vector(doc[key],n) for key in ('a','d','b','x'))
    U=[_vector(row,r) for row in doc['U']]
    R,lam,eps=map(_number,(doc['R'],doc['lam'],doc['eps']))
    check(min(*a,*d,R,lam,eps)>0,'Nonpositive inputs')
    I=range(r)
    eye=[[Q(i==j) for j in I] for i in I]
    UT=list(zip(*U))
    check(pd([[lam*eye[i][j]-dot(UT[i],UT[j]) for j in I] for i in I]),'Bad spectral bound')
    J=R**2/(lam*sum(1/v for v in a))+min(d)-lam
    check(J>0 and J**2*R**2>lam*dot(b,b),'Bad outer radius')
    data=list(zip(a,d,b,U))
    W=sum(aa*v**4/4+dd*v**2/2-bb*v for (aa,dd,bb,_),v in zip(data,x))
    W-=sum(dot(col,x)**2 for col in UT)/2
    L=W-eps
    G=[[sum(u[i]*u[j]/dd for _,dd,_,u in data) for j in I] for i in I]
    check(pd(G),'Singular weighted Gram')
    inv=[_solve(G,row) for row in eye]
    k=[sum(3*bb*u[i]/(2*dd) for _,dd,bb,u in data) for i in I]
    B=mv(inv,k)
    C=-4*W-Q(9,4)*sum(bb*bb/dd for _,dd,bb,_ in data)+dot(k,B)
    A=[[eye[i][j]-inv[i][j] for j in I] for i in I]

    # V is stored as a list of generator vectors, not matrix rows.
    def visit(node,V):
        if 'i' in node:
            i,j=node['i'],node['j']
            q=_number(node['scale'])
            check(type(i)==int and type(j)==int and i in I and j in I and i!=j and q>0,'Invalid split')
            mid=[q*(s+t) for s,t in zip(V[i],V[j])]
            for index,child in ((i,'left'),(j,'right')):
                V2=V.copy()
                V2[index]=mid
                visit(node[child],V2)
            return
        lo,hi=_number(node['lo']),_number(node['hi'])
        check(0<=lo<=hi,'Bad shell')
        e=[sum(x) for x in zip(*V)]
        mu=min(mv(V,e))
        check(mu>0 and hi**2*mu**2>=R**2*dot(e,e),'Upper shell too narrow')
        if lo>0:
            p=max([Q(0)]+[dot(v,mv(A,w)) for v in V for w in V])
            q=max(mv(V,B))
            check(C>0 and p*lo**2+2*q*lo<=C,'Lower shell too narrow')
        anchor=_vector(node['z'],r)
        H=[[Q(0)]*(r+1) for _ in range(r+1)]
        H[0][0]=-2*L
        for i in I:
            for j in I:H[i+1][j+1]=dot(V[i],V[j])
        for aa,dd,bb,u in data:
            t=mv(V,u)
            l=min(t);h=max(t)
            s=bb+dot(u,anchor)
            val,m,kappa=coeff(aa,dd,s,bb+min(l*lo,l*hi),bb+max(h*lo,h*hi),S)
            delta=bb-s
            H[0][0]-=2*val+2*m*delta+kappa*delta*delta
            for i in I:
                H[0][i+1]-=(m+kappa*delta)*t[i]
                H[i+1][0]=H[0][i+1]
                for j in I:H[i+1][j+1]-=kappa*t[i]*t[j]
        # Round coefficients down: the homogeneous argument is nonnegative.
        H=[[_down(q,S) for q in row] for row in H]
        check(copositive(H),'Unproved cone')
    check(len(doc['roots'])==2**r,'Missing orthants')
    for signs,node in zip(product((-1,1),repeat=r),doc['roots']):
        visit(node,[[signs[i]*eye[i][j] for j in I] for i in I])
    return L,W

if __name__=='__main__':
    lo,hi=verify(json.load(open(sys.argv[1])))
    print('PASS',_display(lo,False),_display(hi))
