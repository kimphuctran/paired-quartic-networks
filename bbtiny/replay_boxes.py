"""Verify partition coverage, lower bounds and exact incumbent. No solver imports."""
from fractions import Fraction as F
from functools import lru_cache
import json
from pathlib import Path

Z=F(0)
O=F(1)
D=2**80


def check(ok,why):
    if not ok:
        raise ValueError(why)


@lru_cache(None)
def root(a,c):
    # Recompute at higher precision, reusing no solver routines.
    lo,hi=0,D if a==1 else D//2
    check((a==1 and c>=1) or (a==-8 and c>6),'root outside monotonicity range')
    s,t=c.as_integer_ratio()
    while hi-lo>1:
        m=(hi+lo)//2
        if a*t*m**3+s*D**2*m-2*t*D**3 < 0:
            lo=m
        else:
            hi=m
    return F(lo,D),F(hi,D)


def low_square(x,y):
    return min(x*x,y*y) if x*y>0 else Z


def fmin(p):
    u=root(1,1+3*p)[1]
    return p*(p+2)/2-u*u*(1+3*p+3*u*u/2)


def bounds(box,J,w,alpha,v,mode):
    lsum=usum=price=tail=Z
    c=[(x+y)/2 for x,y in box]
    for i,(l,u) in enumerate(box):
        p,q=low_square(l,u),max(l*l,u*u)
        if mode=='combined':
            lsum+=min(l*v[i],u*v[i])
            usum+=max(l*v[i],u*v[i])
            vals=[fmin(x)-w[i]*x for x in (p,q)]
            lam=w[i]-1
            r=1+3*lam
            za,zb=root(-8,r)
            if max(p,lam-3*zb*zb)<=min(q,lam-3*za*za):
                vals.append(12*za**4-r*zb*zb-lam*lam/2)
            price+=min(vals)
        x=c[i]**2
        field=sum(z*y for z,y in zip(J[i],c))
        slope=max(abs(c[i]*(1+x+3*z*z)-field) for z in root(1,1+3*x))
        slope=2*slope
        za,zb=root(1,1+3*p)
        d2=(1+3*p-15*zb*zb)/(1+3*p+3*zb*zb)
        mu=(1+p+3*za*za+2*p*d2 if d2>=0 else O)-w[i]
        rad=(u-l)/2
        drop=mu*rad*rad-slope*rad
        if mu>0 and slope<2*mu*rad:
            drop=-slope*slope/(4*mu)
        tail+=fmin(x)-field*c[i]+drop
    if mode=='combined':
        return max(tail,price+alpha*low_square(lsum,usum))
    return tail


def verify(doc):
    case,mode=doc['case'],doc['mode']
    check(mode in ('combined','taylor'),'mode')
    e=F(1,10)
    if case=='pair':
        J=[[F(1,2),e],[e,F(4)]]
        lam=F('24.356874596805')
        alpha,v=e/lam,[lam,-O]
        box=[(Z,F(2))]*2
    elif case=='triangle':
        J=[[F(4),e,-e],[e,F(4),e],[-e,e,F(4)]]
        alpha,v=e,[O,-O,O]
        box=[(Z,F(2)),(F(-2),F(2)),(F(-2),F(2))]
    else:
        raise ValueError('case')
    h,t,w=[[F(x) for x in doc[key]] for key in ('h','t','w')]
    n=len(J)
    check(len(h)==len(t)==len(w)==n,'dimension')
    U=Z
    for i in range(n):
        U+=(h[i]**4+6*h[i]**2*t[i]**2+t[i]**4)/2+h[i]**2+t[i]**2-4*t[i]
        for j in range(n):
            check(J[i][j]+alpha*v[i]*v[j]==(w[i] if i==j else Z),'invalid price')
            U-=h[i]*J[i][j]*h[j]
    L=F(doc['lower'])
    check(U==F(doc['upper']) and U-L==F(doc['gap']),'objective interval')
    check(0<=U-L<=F(doc['eps'])==F(1,10**6),'gap')
    codes=doc['leaves']
    check(2*len(codes)-1==doc['nodes'],'node count')
    tree={}
    for code in codes:
        node=tree
        for bit in code:
            check(bit in '01' and '$' not in node,'invalid prefix')
            node=node.setdefault(bit,{})
        check(not node,'duplicate or nested leaf')
        node['$']=True

    def visit(tree,box):
        if '$' in tree:
            check(bounds(box,J,w,alpha,v,mode)>=L,'insufficient lower bound')
            return
        check(set(tree)=={'0','1'},'uncovered sub-box')
        k=max(range(n),key=lambda j:box[j][1]-box[j][0])
        x,y=box[k]
        m=(x+y)/2
        for bit,interval in [('0',(x,m)),('1',(m,y))]:
            sub=box.copy()
            sub[k]=interval
            visit(tree[bit],sub)
    visit(tree,box)
    return U-L


if __name__=='__main__':
    docs=json.loads(Path(__file__).with_name('certificates.json').read_text())
    check(len(docs)==4 and {(x['case'],x['mode']) for x in docs}==
          {(c,m) for c in ('pair','triangle') for m in ('combined','taylor')},'missing run')
    for doc in docs:
        print(doc['case'],doc['mode'],'PASS',float(verify(doc)))
