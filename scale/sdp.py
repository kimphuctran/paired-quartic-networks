"""Small Gram SDP search on one directed edge, followed by exact projection."""
from model import BASES,poly,gram_bound,TOL,Q
import numpy as np
from itertools import combinations_with_replacement
from math import lcm
from scipy.linalg import block_diag,null_space

places=[(b,i,j) for b,base in enumerate(BASES)
        for i,j in combinations_with_replacement(range(len(base)),2)]
def key(b,i,j):
    return ''.join(sorted(BASES[b][i]+BASES[b][j]))
keys=sorted(set(key(*p) for p in places))
C=np.zeros((len(keys),len(places)))
groups={k:[] for k in keys}
for n,p in enumerate(places):
    k=key(*p)
    C[keys.index(k),n]=1+(p[1]!=p[2])
    groups[k].append(n)
M=null_space(C[1:])


def unpack(x):
    out=[np.zeros((len(b),len(b))) for b in BASES]
    for v,(b,i,j) in zip(x,places):
        out[b][i,j]=out[b][j,i]=v
    return out


D=np.array([np.hstack([A.ravel() for A in unpack(v)]) for v in M.T])


def initial(co):
    diag=[[250,co['tt'],co['xxxx'],.125,co['yyyy']/2,.5],[1,1,co['ttxx'],.125],
          [250,1,co['yyyy']/2,.5],[1,co['ssyy']]]
    blocks=[np.diag(d).astype(float) for d in diag]
    for b,i,j,t in [(0,2,4,-.0625),(0,4,5,-.0625),(1,0,1,-.25),
                    (0,0,1,co['t']/2),(2,0,1,co['s']/2),(0,0,2,(co['xx']-1)/2),
                    (2,0,2,(co['yy']-2)/2)]:
        blocks[b][i,j]=blocks[b][j,i]=t
    x=np.array([blocks[b][i,j] for b,i,j in places])
    assert np.max(abs(C[1:]@x-np.array([float(co[k]) for k in keys[1:]])))<1e-12
    return x


def barrier(x,mu,derivatives=True):
    mats=unpack(x)
    try:
        logdet=sum(np.log(np.diag(np.linalg.cholesky(A))).sum() for A in mats)
    except np.linalg.LinAlgError:
        return np.inf,None,None
    f=C[0]@x-2*mu*logdet
    if not derivatives:return f,None,None
    invs=[np.linalg.inv(A) for A in mats]
    g=M.T@C[0]-mu*D@np.hstack([a.ravel() for a in invs])
    H=mu*D@block_diag(*[np.kron(a,a) for a in invs])@D.T
    return f,g,H


def project(x,co):
    den=lcm(*(c.denominator for c in co.values()))*10**13
    z=[round(Q(float(t))*den) for t in x]
    for k in keys[1:]:
        inds=groups[k]
        weight=lambda i:1+(places[i][1]!=places[i][2])
        rem=int(den*co.get(k,0))-sum(weight(i)*z[i] for i in inds)
        i=min(inds,key=weight)
        assert rem%weight(i)==0
        z[i]+=rem//weight(i)
    mats=[[[0]*len(b) for _ in b] for b in BASES]
    for (b,i,j),v in zip(places,z):
        mats[b][i][j]=mats[b][j][i]=v
    return dict(den=den,gram=mats)


def search(pair,upper):
    co=poly(pair)
    x0=initial(co)
    v=np.zeros(M.shape[1])
    it=0
    for k in range(24):
        mu=5./4**k
        for _ in range(65):
            it+=1
            x=x0+M@v
            f,g,H=barrier(x,mu)
            step=np.linalg.solve(H,-g)
            if -g@step<mu*1e-8:break
            scale=1.
            while scale>=1e-10 and barrier(x0+M@(v+scale*step),mu,False)[0]>f+.1*scale*(g@step):
                scale/=2
            if scale<1e-10:break
            v+=scale*step
        x=x0+M@v
        if float(co[''])-C[0]@x>float(upper-TOL):
            proof=project(x,co)
            if 0<=upper-gram_bound(pair,proof)<=TOL:
                return proof,it
    raise ArithmeticError('No verified certificate at target precision')
