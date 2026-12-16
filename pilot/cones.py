"""Numerical radial exclusion and angular subdivision for quartic DC programs.
No reference solutions, labels or previously generated bounds are inputs.
See cones.md for derivations. Use independent checking when a proof is required.
"""
from functools import lru_cache
from itertools import product, combinations
import numpy as np
from old.c3dc import solve as box_search


@lru_cache(None)
def _supports(n):
    return [np.array(list(combinations(range(n), k))) for k in range(3, n+1)]


def _positive(A):
    """Sufficient numerical strict copositivity test, dimension at most four.
    A negative minimum over the simplex occurs on a principal support with
    Q^{-1}1 strictly negative. Small determinants are left unresolved.
    """
    diag = A.diagonal(axis1=1,axis2=2)
    good = np.all(diag > 1e-12, axis=1)
    scale = np.sqrt(np.maximum(diag,1e-18))
    H = A / scale[:,:,None] / scale[:,None,:]
    # Require margin after subtracting a small multiple of the all-ones matrix.
    H -= 1e-12
    good &= H.min(axis=(1,2)) > -1+3e-12
    pending = good & (H.min(axis=(1,2)) < 0.)
    for J in _supports(H.shape[-1]):
        k = np.flatnonzero(pending)
        if not len(k): break
        T = H[k][:,J[:,:,None],J[:,None,:]]
        reg = np.abs(np.linalg.det(T)) > 1e-13
        T[~reg] = np.eye(J.shape[1])
        sol = np.linalg.solve(T,np.ones(T.shape[:-1]+(1,)))[...,0]
        safe = np.all(reg & (np.max(sol,axis=-1)>1e-10),axis=1)
        good[k] &= safe
        pending[k] &= safe
    return good


def _init(P,trace=False):
    """Directional upper radius from ||x||, and stationary-shell constants."""
    U,d,b = P.U,P.d,P.b
    lam = np.linalg.eigvalsh(U.T@U)[-1]
    if trace: lam*=1+1e-10
    sigma = np.sqrt(lam)
    lo,hi = 0.,1.
    invsum = 1./np.sum(1./P.a)
    gamma = np.linalg.norm(b)
    def f(t):
        return (invsum*t*t+d.min()-lam)*t-gamma
    while f(hi)<=0:
        hi *= 2.
        if not np.isfinite(hi): raise ArithmeticError
    for _ in range(40):
        mid = (lo+hi)/2
        if f(mid)>0: hi=mid
        else: lo=mid
    R = sigma*hi*(1+(1e-9 if trace else 1e-11))
    G = U.T@((1./d)[:,None]*U)
    if np.linalg.cond(G)>1e9 or R<1e-8: raise ArithmeticError
    inv = np.linalg.inv(G)
    k = 1.5*U.T@(b/d)
    return R, P.I-inv, inv@k, float(k@inv@k-2.25*b@(b/d)),float(lam)


def _starts(P,Z):
    """Batched DCA warm-up and safeguarded reduced Newton iterations."""
    U = P.U
    for _ in range(4):
        Z=P.root(P.b+Z@U.T)@U
    for _ in range(22):
        X=P.root(P.b+Z@U.T)
        g=Z-X@U
        if np.max(abs(g))<1e-9: break
        H=P.I-U.T@((1./(P.d+3*P.a*X**2))[:,:,None]*U)
        lm=np.linalg.eigvalsh(H)[:,0]
        H+=np.maximum(0.,.09-lm)[:,None,None]*P.I
        p=np.linalg.solve(H,g[:,:,None])[:,:,0]
        # At a point with positive curvature, take a full Newton step when
        # it decreases f up to rounding. DCA is always an available backup.
        A=Z-p
        Y=P.root(P.b+A@U.T)
        def val(q,x):
            return .5*np.sum(q*q,axis=1)-np.sum((.75*P.a*x*x+.5*P.d)*x*x,axis=1)
        ok=val(A,Y)<=val(Z,X)+1.e-13
        Z=np.where(ok[:,None],A,Z-g)
    X=P.root(P.b+Z@U.T)
    vals=np.array([P.energy(x) for x in X])
    i=vals.argmin()
    return float(vals[i]), X[i], Z


def _cover(P,V,Z,lo,hi,target):
    """One anchor per cone, tested simultaneously on the batch."""
    U,b,d,a=P.U,P.b,P.d,P.a
    s=b+Z@U.T
    x=P.root(s)
    y=P.root(np.clip(-s,lo,hi))
    C=(d+a*(.5*x*x+x*y+1.5*y*y))/(d+a*(x*x+x*y+y*y))**2
    K=P.I-U.T@(C[:,:,None]*U)
    f=.5*np.sum(Z*Z,axis=1)-np.sum((.75*a*x*x+.5*d)*x*x,axis=1)
    g=Z-x@U
    Kz=(K@Z[:,:,None])[:,:,0]
    A=np.empty((len(Z),P.r+1,P.r+1))
    A[:,0,0]=2*(f-target)+np.sum(Z*(Kz-2*g),axis=1)
    vt=V.transpose(0,2,1)
    A[:,0,1:]=A[:,1:,0]=(vt@(g-Kz)[:,:,None])[:,:,0]
    A[:,1:,1:]=vt@K@V
    return _positive((A+A.transpose(0,2,1))/2)


def solve(P,eps=1e-6,max_cones=2048,max_depth=14,radial=True,trace=False):
    """Angular search with a conventional C3-DC fallback.
    'done' refers to a floating-point tolerance, not rational replay.
    """
    if eps<=0: raise ValueError('Require positive tolerance')
    count,depth,neval=0,0,0
    best=None
    def fallback():
        out=box_search(P,eps,mode='hybrid',start=best)
        out.update(cones=count,anchor_tests=neval,depth=depth,fallback=True)
        return out
    if P.r>3: return fallback()
    try:
        R,A,B,C0,lam=_init(P,trace)
        signs=np.array(list(product([-1.,1.],repeat=P.r)))
        V=signs[:,:,None]*P.I
        if trace:
            roots=[{} for _ in V]
            live=roots
        seeds=np.vstack([signs/np.sqrt(P.r),P.I,-P.I,np.zeros((1,P.r))])
        ub,best,pool=_starts(P,R*seeds)
        while len(V):
            if count+len(V)>max_cones or depth>max_depth: return fallback()
            count+=len(V)
            # Tight radial shell for all improving stationary points.
            c=V.sum(axis=2)
            norm=np.linalg.norm(c,axis=1)
            unit=c/norm[:,None]
            rho_hi=R/np.sum(unit[:,:,None]*V,axis=1).min(axis=1)
            rho_lo=np.zeros_like(rho_hi)
            C=C0-4*ub
            if radial and C>0.:
                p=np.max(V.transpose(0,2,1)@A@V,axis=(1,2))
                q=np.max(B@V,axis=1)
                # Replacing a nonpositive p by a positive one only relaxes.
                p=np.maximum(p,1e-10)
                D=np.sqrt(q*q+p*C)
                rho_lo=np.where(q>=0,C/np.maximum(D+q,1e-300),(D-q)/p)
                rho_lo=np.minimum(rho_lo*(1-(1.e-9 if trace else 1.e-10)),rho_hi)
            # No cone is eliminated solely on the radius test.
            rho_hi=rho_hi*(1+(1.e-9 if trace else 1.e-10))
            T=P.U@V
            l=T.min(axis=2)
            h=T.max(axis=2)
            lo=P.b+np.minimum(l*rho_lo[:,None],l*rho_hi[:,None])
            hi=P.b+np.maximum(h*rho_lo[:,None],h*rho_hi[:,None])
            # Both anchors are permitted to lie outside the current shell.
            anchor=pool[(unit@pool.T).argmax(axis=1)]
            target=ub-eps
            ok=_cover(P,V,anchor,lo,hi,target)
            neval+=len(V)
            k=np.flatnonzero(~ok)
            if len(k):
                trial=unit[k]*np.linalg.norm(P.U.T@best)
                ok[k]=_cover(P,V[k],trial,lo[k],hi[k],target)
                neval+=len(k)
                if trace: anchor[k]=trial
            if trace:
                for idx in np.flatnonzero(ok):
                    live[idx].update(z=anchor[idx].tolist(),lo=float(rho_lo[idx]),hi=float(rho_hi[idx]))
                live=[live[idx] for idx in np.flatnonzero(~ok)]
            V=V[~ok]
            if not len(V):
                result=dict(ub=ub,lb=target,gap=eps,x=best,done=True,nodes=0,
                            cones=count,anchor_tests=neval,depth=depth,fallback=False)
                if trace:
                    result['proof']=dict(U=P.U.tolist(),a=P.a.tolist(),d=P.d.tolist(),b=P.b.tolist(),
                                         x=best.tolist(),eps=eps,R=float(R),lam=lam,roots=roots)
                return result
            if P.r==1: return fallback()
            # Recover a missing basin using the directions that survive.
            if depth==4:
                val,xx,extras=_starts(P,R*unit[~ok])
                if val<ub: ub,best=val,xx
                pool=np.vstack([pool,extras])
            H=V.transpose(0,2,1)@V
            i,j=np.unravel_index(H.reshape(len(V),-1).argmin(axis=1),(P.r,P.r))
            ids=np.arange(len(V))
            new=V[ids,:,i]+V[ids,:,j]
            if trace:
                scale=1./np.linalg.norm(new,axis=1)
                new*=scale[:,None]
                left=[{} for _ in V]
                right=[{} for _ in V]
                for h,entry in enumerate(live):
                    entry.update(i=int(i[h]),j=int(j[h]),scale=float(scale[h]),left=left[h],right=right[h])
                live=left+right
            else:
                new/=np.linalg.norm(new,axis=1)[:,None]
            W=V.copy()
            V[ids,:,i]=new
            W[ids,:,j]=new
            V=np.concatenate([V,W])
            depth+=1
    except (ArithmeticError,np.linalg.LinAlgError):
        return fallback()
