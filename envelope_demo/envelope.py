"""Dense reference solver for the best spatial pair-price bound.

Run python -B envelope.py to regenerate examples.csv, sweep.csv and rescue.json.
Only NumPy and the standard library are required. The envelope classifications
are numerical diagnostics. rescue.json also contains an exact rational gap bound
for the original two-site problem at j1=1/2.
"""
from pathlib import Path
from fractions import Fraction as Q
import csv
import json
import numpy as np

HERE = Path(__file__).resolve().parent


def tau(a, d, b, p):
    s = np.sqrt(d/(3*a)+p)
    return 2*s*np.sinh(np.arcsinh(b/(2*a*s**3))/3)


def transition(a, d, b):
    """Contact square q and envelope slope theta by scalar bisection."""
    T = tau(a, d, b, 0)
    c = d/a
    mask = 15*T*T > c
    lo, hi = np.zeros_like(T), T.copy()
    for _ in range(60):
        z = (lo+hi)*0.5
        poly = (c+T*T)**2 + z*(2*(c+T*T)*T-z*(16*c+24*T*T+z*(16*T+8*z)))
        lo = np.where(poly > 0, z, lo)
        hi = np.where(poly > 0, hi, z)
    z = np.where(mask, (lo+hi)*0.5, T)
    q = np.where(mask, (T-z)*(c+T*T+T*z+z*z)/(3*z), 0.)
    return q, d+a*(q+3*z*z)


def terms(a, d, b, h):
    """Return g(h^2), g'(h^2), d/dh[h g'(h^2)] and tau(h^2)."""
    p = h*h
    t = tau(a, d, b, p)
    u = t*t
    val = a/2*(p*p+6*p*u+u*u)+d*(p+u)-2*b*t
    slope = d+a*(p+3*u)
    curv = a*(1-18*a*u/(d+3*a*(p+u)))
    return val, slope, slope+2*p*curv, t


def solve(a, d, b, J, tol=2e-13):
    """Assume positive site inputs and a connected nonnegative symmetric J.

    Near a spectral or contact threshold, the boundary labels are diagnostic
    and should be resolved using exact parameters in the theorem.
    """
    a, d, b, J = (np.asarray(z, dtype=float) for z in (a, d, b, J))
    n = len(a)
    if not (a.shape == b.shape == d.shape == (n,) and J.shape == (n,n)
            and np.all(a>0) and np.all(d>0) and np.all(b>0)
            and np.all(J>=0) and np.allclose(J, J.T)):
        raise ValueError('Expected positive coefficients and symmetric attractive graph.')
    q, theta = transition(a,d,b)
    v = np.sqrt(q)
    g0 = terms(a,d,b,np.zeros(n))[0]
    ev = np.linalg.eigvalsh(np.diag(theta)-J)[0]
    edge = 64*np.finfo(float).eps*max(1.,np.max(theta),np.linalg.norm(J,np.inf))
    h = np.zeros(n)
    it = 0
    if ev >= -edge:
        label = 'zero' if ev>edge else 'spectral_boundary'
    else:
        A = np.sqrt(d/a)
        B2 = max(1.,np.max(q/A**2),np.max((J@A)/(d*A)-1))
        h = A*np.sqrt(B2)
        for it in range(80):
            val, slope, diag, t = terms(a,d,b,h)
            low = h<v
            r = h*np.where(low,theta,slope)-J@h
            if np.linalg.norm(r, np.inf) <= tol:
                break
            M = np.diag(np.where(low,theta,diag))-J
            new = h - np.linalg.solve(M,r)
            if np.min(new)<=0 or np.max(new-h)>1e-10:
                raise ArithmeticError('Numerical loss of positivity or order.')
            h = new
        else:
            raise RuntimeError('Iteration limit reached.')
        label = ('gap' if np.min(h-v)<-1e-10 else
                 'contact' if np.min(h-v)>1e-10 else 'contact_boundary')
    val, slope, diag, t = terms(a,d,b,h)
    env = np.where(h<v,g0+theta*h*h,val)
    w = np.where(h<v,theta,slope)
    return dict(diagnostic=label, eig_min=float(ev), iterations=it,
                high_count=int(np.sum(h>=v)), low_count=int(np.sum(h<v)),
                h=h, p=h*h, q=q, theta=theta, t=t, w=w,
                relaxation=float(env.sum()-h@J@h),
                feasible_at_relaxed_h=float(val.sum()-h@J@h),
                residual=float(np.max(abs(h*w-J@h))))


def flat(ans):
    result = {}
    for key,value in ans.items():
        if isinstance(value, np.ndarray):
            result.update({key+str(i+1):float(z) for i,z in enumerate(value)})
        else:
            result[key] = value
    return result


def two_site(j1):
    return np.ones(2),np.ones(2),np.full(2,2.),np.array([[j1,.1],[.1,4.]])


def exact_relaxation_bracket(ans):
    """Enclose the relaxation on the two-site gap example over rational inputs."""
    x,y = map(Q,map(float,ans['h']))
    assert 0<x and 0<y
    w = [Q(1,2)+y/(10*x), Q(4)+x/(10*y)]
    # At price w the zero-state cost is -5/2. Bracket the only other
    # possible minimum on the rising branch by exactly 96 dyadic cuts.
    zero = Q(-5,2)
    lower = Q(0)
    for wi in w:
        lam = wi-1
        c = 1+3*lam
        assert c>6 and lam>Q(3,4)
        l,r = Q(0),Q(1,2)
        for _ in range(96):
            mid = (l+r)/2
            if c*mid-8*mid**3<2:
                l = mid
            else:
                r = mid
        lower += min(zero,12*l**4-c*r**2-lam*lam/2)
    # Restrict the envelope from above by an explicit chord between 0 and
    # an approximate contact at site 1. No exact contact is assumed.
    P = Q(float(ans['q'][0]))
    assert 0<x*x<P
    z = Q(float(tau(1.,1.,2.,float(P))))
    t = Q(float(ans['t'][1]))
    def cost(p,t):
        return (p*p+6*p*t*t+t**4)/2+p+t*t-4*t
    upper = zero+x*x/P*(cost(P,z)-zero)+cost(y*y,t)-x*x/2-x*y/5-4*y*y
    assert 0<=upper-lower<Q(1,10**13)
    return lower,upper


def crossover():
    """Approximate j1 where the first site contacts the envelope."""
    a,d,b,J = two_site(.5)
    q,theta = transition(a,d,b)
    v = np.sqrt(q[0])
    lo,hi = v,3.
    for _ in range(60):
        y = (lo+hi)/2
        if y*(1+y*y+3*tau(1.,1.,2.,y*y)**2-4) < .1*v:
            lo = y
        else:
            hi = y
    return theta[0]-.1*(lo+hi)/(2*v)


def rescue():
    """Solve the unrelaxed strict-gap case. Check rationally for e=1/10."""
    a,d,b,J = two_site(.5)
    ans = solve(a,d,b,J)
    assert ans['diagnostic']=='gap'
    h = ans['h'].copy()
    for it in range(20):
        val,slope,diag,t = terms(a,d,b,h)
        r = h*slope-J@h
        if np.max(abs(r)) <= 2e-15:
            break
        h = h - np.linalg.solve(np.diag(diag)-J,r)
    else:
        raise RuntimeError('No accurate candidate.')
    # Interpret h,t as exact dyadics, and the original J12 as 1/10.
    x,y = ([Q(float(z)) for z in arr] for arr in (h,t))
    jx = [x[0]/2+x[1]/10, x[0]/10+4*x[1]]
    s = [abs(v*(1+v*v+3*u*u)-2) for u,v in zip(x,y)]
    rmax = [abs(u*(1+u*u+3*v*v)-w)+3*u*err*(2*abs(v)+err)
            for u,v,w,err in zip(x,y,jx,s)]
    # On g_2' increasing for p>=1, this proves x2>eta2.
    if not (x[0]>=0 and x[1]>1 and y[1]>s[1] and
            1+x[1]**2+3*(y[1]-s[1])**2>4):
        raise ValueError('Candidate outside the certified box.')
    # M = [[1/2,-1/10],[-1/10,1/4]] with det=23/200.
    f = sum((u**4+6*u*u*v*v+v**4)/2+u*u+v*v-4*v-u*w
            for u,v,w in zip(x,y,jx))
    l,r = rmax
    delta = sum(z*z for z in s)+(l*l/4+l*r/5+r*r/2)/Q(23,200)
    assert 0<delta<Q(1,10**24)
    low,high=exact_relaxation_bracket(ans)
    assert Q(35798193330,10**13)<f-delta-high<=f-low<Q(35798193331,10**13)
    return dict(h=h.tolist(),t=t.tolist(),original_updates=it,
                pair_bound_lower=str(low),pair_bound_upper=str(high),
                pair_suboptimality_lower=str(f-delta-high),
                pair_suboptimality_upper=str(f-low),
                estimated_pair_bound=ans['relaxation'],
                original_value=float(f),estimated_pair_gap=float(f)-ans['relaxation'],
                max_abs_R_upper=float(max(rmax)),max_abs_s=float(max(s)),
                exact_primal=str(f),exact_lower=str(f-delta),exact_gap_upper=str(delta),
                gap_upper_display=float(delta))


def write_csv(name, rows):
    with (HERE/name).open('w',newline='') as fp:
        out=csv.DictWriter(fp,fieldnames=rows[0].keys())
        out.writeheader()
        out.writerows(rows)


def main():
    rows=[]
    for i in range(10,501):
        j1 = i/100
        ans = solve(*two_site(j1))
        rows.append(dict(j1=j1,**flat(ans)))
    cross=crossover()
    print('Crossover',cross)
    assert all(r['diagnostic']==('contact' if r['j1']>cross else 'gap') for r in rows)
    write_csv('sweep.csv',rows)
    # Three heterogeneous vertices. All beta values are two.
    d = np.array([1.,.75,1.125])
    A = np.array([1.,1.25,.875])
    a,b = d/A**2,2*d*A
    adj = np.array([[0,.1,.08],[.1,0,.07],[.08,.07,0]])
    q,th = transition(a,d,b)
    v=np.sqrt(q)
    examples = [
        ('heterogeneous_high', d*np.array([2.9,3.65,3.65]), 'contact'),
        ('heterogeneous_zero', 1.5*d, 'zero'),
        ('heterogeneous_threshold_aligned', th-(adj@v)/v, 'spectral_boundary'),
        ('heterogeneous_threshold_unaligned', th-adj.sum(axis=1), 'spectral_boundary'),
        ('heterogeneous_gap', d*np.array([.5,3.65,3.65]), 'gap')]
    rows=[]
    for name,j,expected in examples:
        J = np.diag(j)+adj
        ans=solve(a,d,b,J)
        assert ans['diagnostic']==expected and np.min(np.linalg.eigvalsh(J))>0
        rows.append(dict(name=name,**flat(dict(a=a,d=d,b=b,j=j,**ans))))
        print(name,ans['diagnostic'],ans['iterations'],ans['relaxation'])
    write_csv('examples.csv',rows)
    proof = rescue()
    (HERE/'rescue.json').write_text(json.dumps(proof,indent=2)+'\n')
    print({k:v for k,v in proof.items() if not isinstance(v,str)})


if __name__=='__main__':
    main()
