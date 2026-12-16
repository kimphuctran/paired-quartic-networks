"""C3-DC. Low-rank quartic DC optimization, Python/NumPy, no specialized solver.
Floating point implementation. Use verify.py on an exported sharp or hybrid tree
for an independent, rationally checked bound. See paper for assumptions.
"""
from functools import lru_cache
import heapq
import itertools
import numpy as np


@lru_cache(None)
def faces(r):
    # Group faces by free set. Each column of S is a different fixed sign.
    all_faces = []
    for k in range(r+1):
        for free in itertools.combinations(range(r), k):
            fixed = tuple(i for i in range(r) if i not in free)
            S = np.array(list(itertools.product((-1.,1.), repeat=len(fixed)))).T
            all_faces.append((np.array(free,int), np.array(fixed,int), S))
    return all_faces


def boxqp(K,g,h):
    """Minimum of g'p+p'Kp/2 over -h <= p <= h (real arithmetic algorithm)."""
    r = len(h)
    if r == 1:
        p = -np.sign(g[0] if g[0] else 1.)*h[0]
        if K[0,0] > 0:
            p = min(h[0],max(-h[0],-g[0]/K[0,0]))
        return p*(g[0]+.5*K[0,0]*p), np.array([p])
    if r == 2:
        a,b,d = K[0,0],K[0,1],K[1,1]
        s,t = g
        m,n = h
        det = a*d-b*b
        if a>0 and det>0:
            x,y = (b*t-d*s)/det,(b*s-a*t)/det
            if abs(x)<=m and abs(y)<=n:
                return .5*(s*x+t*y),np.array([x,y])
        candidates = [(m,n),(m,-n),(-m,n),(-m,-n)]
        if d>0:
            for x in (-m,m):
                y=-(t+b*x)/d
                if abs(y)<=n: candidates.append((x,y))
        if a>0:
            for y in (-n,n):
                x=-(s+b*y)/a
                if abs(x)<=m: candidates.append((x,y))
        val,x,y=min((x*(s+.5*a*x+b*y)+y*(t+.5*d*y),x,y) for x,y in candidates)
        return val,np.array([x,y])
    val = np.inf
    for I,J,S in faces(r):
        P = np.empty((r,S.shape[1]))
        P[J] = h[J,None]*S
        if len(I):
            A = K[np.ix_(I,I)]
            try:
                np.linalg.cholesky(A)
                P[I] = np.linalg.solve(A, -g[I,None]-K[np.ix_(I,J)]@P[J])
            except np.linalg.LinAlgError:
                continue
            P = P[:,np.all(abs(P[I])<=h[I,None],axis=0)]
            if not P.shape[1]: continue
        vals = g@P+.5*(P*(K@P)).sum(0)
        j = vals.argmin()
        if vals[j]<val:
            val, arg = vals[j], P[:,j].copy()
    return val,arg


class Problem:
    """U is n by r. Arrays a,d,b are length n or broadcastable scalars."""
    def __init__(self,U,b,a=1.,d=1.):
        self.U = np.asarray(U,dtype=float)
        self.n,self.r = self.U.shape
        self.a,self.d,self.b = [np.broadcast_to(np.array(q,float),(self.n,)) for q in (a,d,b)]
        if not (self.n and self.r and np.all(self.a>0) and np.all(self.d>0)):
            raise ValueError('Require positive dimensions, a and d')
        if not all(np.isfinite(q).all() for q in [self.U,self.a,self.d,self.b]):
            raise ValueError('Require finite data')
        self.absU = abs(self.U)
        self.I = np.eye(self.r)
        self.M4 = 6*self.a/self.d**4
        self.scale = 2*np.sqrt(self.d/(3*self.a))
        self.factor = 3/(self.d*self.scale)
        self.U3 = None

    def root(self,s):
        return self.scale*np.sinh(np.arcsinh(self.factor*s)/3)

    def energy(self,x):
        z=self.U.T@x
        return float(((.25*self.a*x*x+.5*self.d)*x-self.b)@x-.5*(z@z))

    def grad(self,x):
        return (self.a*x*x+self.d)*x-self.b-self.U@(self.U.T@x)

    def lift(self,z):
        return self.root(self.b+self.U@z)

    def dca_step(self,x):
        return self.lift(self.U.T@x)

    def reduced(self,z):
        s=self.b+self.U@z
        x=self.root(s)
        val=.5*(z@z)-(.75*self.a*x*x+.5*self.d)@(x*x)
        return val,z-self.U.T@x,x

    def radius(self):
        # ||U^T x||_infty <= M ||x||_infty and a component attaining
        # ||x||_infty has a cubic stationary equation. A power of 2
        # satisfying the strict component test contains every optimum.
        M=self.absU.sum(0).max()
        R=1.
        if M == 0: return R
        while not np.all((self.a*(R/M)**2+self.d)*(R/M) >
                         abs(self.b)+R*self.absU.sum(1)):
            R*=2
            if not np.isfinite(R): raise ArithmeticError('Rescale inputs')
        return R

    def models(self,c,h,mode):
        # Yields (name, value at center, gradient, lower curvature matrix)
        U,a,d=self.U,self.a,self.d
        v,g,x=self.reduced(c)
        s=self.b+U@c
        w=self.absU@h
        if mode in ('sharp','hybrid'):
            y=self.root(np.clip(-s,s-w,s+w))
            C=(d+a*(.5*x*x+x*y+1.5*y*y))/(d+a*(x*x+x*y+y*y))**2
            yield 'sharp',v,g,self.I-U.T@(C[:,None]*U)
        if mode in ('aggregate','hybrid'):
            if self.U3 is None:
                self.U3=np.einsum('ij,ik,il->ijkl',U,U,U).reshape(self.n,-1)
            den=d+3*a*x*x
            T=((6*a*x/den**3)@self.U3).reshape((self.r,)*3)
            diag=(np.abs(T)@h@h)/(3*h)
            K=self.I-U.T@((1/den+self.M4*w*w/12)[:,None]*U)
            yield 'aggregate',v,g,K-np.diag(diag)
        if mode=='interval':
            y=self.root(np.maximum(0.,abs(s)-w))
            yield 'interval',v,g,self.I-U.T@((1/(d+3*a*y*y))[:,None]*U)
        if mode=='secant':
            # Convex conjugate chords on each projected interval
            l,r=s-w,s+w
            xl,xr=self.root(l),self.root(r)
            fl=(.75*a*xl*xl+.5*d)*xl*xl
            fr=(.75*a*xr*xr+.5*d)*xr*xr
            slopes=np.divide(fr-fl,2*w,out=x.copy(),where=w>0)
            yield 'secant',.5*c@c-.5*(fl+fr).sum(),c-U.T@slopes,self.I


def local(P,x0,boost=False,tol=1e-9,limit=3000):
    """DCA or BDCA with exact polynomial search on y+lambda(y-x), lambda>=0.
    Uses best evaluated iterate. Report iteration caps rather than hiding them.
    """
    x=np.array(x0,float)
    fx=P.energy(x)
    best,bx=fx,x
    for it in range(limit):
        y=P.dca_step(x)
        delta=y-x
        if np.linalg.norm(delta)<=tol*(1+np.linalg.norm(x)):
            fy=P.energy(y)
            return (fy,y,it+1,True) if fy<best else (best,bx,it+1,True)
        fy=P.energy(y)
        if boost:
            p=delta/np.linalg.norm(delta)
            v=P.U.T@p
            coeff=[P.a@(p**4),3*(P.a*y)@(p**3),
                   (P.d+3*P.a*y*y)@(p*p)-v@v,P.grad(y)@p]
            anchor=y
            for t in np.roots(coeff):
                if abs(t.imag)<1e-8*(1+abs(t.real)) and t.real>0:
                    u=anchor+t.real*p
                    fu=P.energy(u)
                    if fu<fy: y,fy=u,fu
        x,fx=y,fy
        if fx<best: best,bx=fx,x
    return best,bx,limit,False


def solve(P,eps=1e-6,mode='hybrid',start=None,max_nodes=500001,trace=False):
    """Best-first branch and bound. Never silently claim a tolerance at a cap.
    Model-only search; no local solver is required. If start is supplied,
    preserve it as an incumbent. The trace flag stores a complete dyadic tree.
    """
    if not (eps>0 and mode in ('sharp','aggregate','hybrid','secant','interval')):
        raise ValueError('invalid accuracy or mode')
    R=P.radius()
    bx=P.lift(np.zeros(P.r)) if start is None else np.asarray(start,float).copy()
    ub=P.energy(bx)
    heap=[]
    nodes=0
    agg_wins=0
    paths=set()
    history=[]
    def visit(c,h,path):
        nonlocal ub,bx,nodes,agg_wins
        best=-np.inf
        name=None
        for kind,v,g,K in P.models(c,h,mode):
            score,p=boxqp(K,g,h)
            lb=v+score
            if lb>best:
                best,arg,name=lb,p,kind
        if name is None or not np.isfinite(best): raise ArithmeticError('Invalid bound')
        if name=='aggregate': agg_wins+=1
        x=P.lift(c+arg)
        fx=P.energy(x)
        if fx<ub: ub,bx=fx,x
        nodes+=1
        heapq.heappush(heap,(best,nodes,c,h,path))

    visit(np.zeros(P.r),np.full(P.r,R),'')
    while True:
        lb=heap[0][0]
        if trace: history.append([nodes,ub,lb])
        if ub-lb<=eps or nodes+2>max_nodes: break
        _,_,c,h,path=heapq.heappop(heap)
        if trace: paths.add(path)
        j=h.argmax()
        hh=h.copy()
        hh[j]*=.5
        for direction,sign in enumerate((-1,1)):
            cc=c.copy()
            cc[j]+=sign*hh[j]
            visit(cc,hh,path+str(direction) if trace else '')
    out=dict(ub=float(ub),lb=float(lb),gap=float(ub-lb),x=bx,nodes=nodes,R=R,
             aggregate_wins=agg_wins,done=bool(ub-lb<=eps),mode=mode)
    if trace:
        def encode(path):
            return '1'+encode(path+'0')+encode(path+'1') if path in paths else '0'
        out.update(tree=encode(''),history=history)
    return out


def certificate(P,result,eps):
    """Export a sharp or hybrid partition for replay. Use smaller solver eps as buffer."""
    if result["mode"] not in ("sharp","hybrid") or 'tree' not in result:
        raise ValueError('Use mode sharp or hybrid and trace=True')
    return dict(mode=result["mode"],U=P.U.tolist(),a=P.a.tolist(),d=P.d.tolist(),b=P.b.tolist(),
                R=result['R'],x=result['x'].tolist(),tree=result['tree'],eps=eps)
