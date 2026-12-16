"""Reproduce the cold-start study with a common deployed stopping test. Run make first."""
import os
for key in ('OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS'):
    os.environ[key]='1'
from pathlib import Path
import ctypes as C
from fractions import Fraction
import csv
import statistics
import numpy as np
from verify_pairs import verify, _display

ROOT=Path(__file__).resolve().parent
lib=C.CDLL(str(ROOT/'timing.so'))
double=C.c_double
int32=C.c_int
D=C.POINTER(double)
lib.batch.argtypes=[int32]*3+[D]*5+[D]*3+[C.POINTER(int32),D]
lib.batch.restype=int32
METHODS=['Block','DCA-Full','DCA-PN','DCA-Block','Cycle-Full','Cycle-PN','Cycle-Block','PN-DCA','DCA']
REPS=18
SIZES=[16,64,256,1024,4096]

def ptr(v):
    assert v.ndim==1 and v.flags.c_contiguous and v.dtype==np.float64
    return v.ctypes.data_as(D)

def generate(m,group,k):
    lo=np.array([224,240,464,800,2])
    hi=np.array([288,272,512,856,16])
    start={'original':160000,'fresh':410000,'corners':510000,'cluster':610000}[group]
    seed=start+10*m+k
    rng=np.random.default_rng(seed)
    dims=[m,m,m,m,m-1]
    if group in ('original','fresh'):
        raw=[rng.integers(l,r+1,n)/256 for l,r,n in zip(lo,hi,dims)]
    elif group=='corners':
        if k<2:
            raw=[rng.choice([l,r],n)/256 for l,r,n in zip(lo,hi,dims)]
        else:
            raw=[np.where(np.arange(n)%2==p,l,r)/256 for l,r,n,p in
                 zip(lo,hi,dims,[0,1,1,k-2,0])]
    else:
        if k==0: v=[224,240,512,800,16]
        elif k==1: v=[288,272,464,856,2]
        elif k==2: v=[256,256,488,828,9]
        else: v=[226,270,510,802,14]
        raw=[(x+(rng.uniform(-1,1,n)*.01 if k>=2 else np.zeros(n)))/256
             for x,n in zip(v,dims)]
    d,A,beta,c,e=raw
    return (d/(A*A),d,d*A*beta,d*c,e),seed

def off(h,e):
    y=np.zeros_like(h)
    y[1:]+=e*h[:-1]
    y[:-1]+=e*h[1:]
    return y

def response(h,a,d,b):
    s=np.sqrt((d+3*a*h*h)/(3*a))
    return 2*s*np.sinh(np.arcsinh(b/(2*a*s**3))/3)

def start_and_bound(data):
    """Cold reference computed outside all clocks. Keep only the bound and start."""
    a,d,b,j,e=data
    A=np.sqrt(d/a)
    H=A*np.sqrt(np.max((j+off(A,e)/A)/d-1))
    T=response(H,a,d,b)
    h=H.copy()
    # Untimed independent construction of a trial point for the rational bound.
    for _ in range(12):
        t=response(h,a,d,b)
        c=d+3*a*(h*h+t*t)
        p=c-j-(6*a*h*t)**2/c
        r=h*(d+a*(h*h+3*t*t)-j)-off(h,e)
        if np.max(abs(r))<1e-12:break
        for i in range(1,len(h)):
            w=e[i-1]/p[i-1]
            p[i]-=w*e[i-1]
            r[i]+=w*r[i-1]
        r[-1]/=p[-1]
        for i in range(len(h)-2,-1,-1):
            r[i]=(r[i]+e[i]*r[i+1])/p[i]
        h-=r
    else:
        raise RuntimeError('Reference construction failed')
    doc={key:v.tolist() for key,v in zip('adbjeht',(*data,h,t))}
    doc['eps']=1e-10
    L,U=verify(doc)
    return H,T,L,U

def exact_cost(data,x,y):
    # Evaluate E exactly on the binary64 inputs and final iterate. All are dyadic.
    S=1<<90
    def grid(v):
        out=[]
        for u in v:
            p,q=float(u).as_integer_ratio()
            assert S%q==0
            out.append(p*(S//q))
        return out
    a,d,b,j,e,h,t=map(grid,(*data,x,y))
    total=0
    for i,(A,D,B,J,H,T) in enumerate(zip(a,d,b,j,h,t)):
        total+=A*(H**4+6*H*H*T*T+T**4) + 2*S*S*(D*(H*H+T*T)-J*H*H) - 4*B*T*S**3
        if i: total-=4*e[i-1]*h[i-1]*H*S*S
    return Fraction(total,2*S**5)

def run_case(m,group,k):
    data,seed=generate(m,group,k)
    x=np.zeros_like(data[0])
    y=np.zeros_like(data[0])
    f,count,ms=double(),int32(),double()
    args=(*map(ptr,data),ptr(x),ptr(y),C.byref(f),C.byref(count),C.byref(ms))
    n=len(METHODS)
    times=[[] for _ in METHODS]
    vals={}
    batch=max(1,4096//m)
    for rep in range(-1,REPS):
        for index in range(n):
            method=(index+rep+seed)%n
            status=lib.batch(method,batch,m,*args)
            assert status==0 and np.isfinite(f.value) and np.isfinite(ms.value), (seed,method,status)
            if rep>=0:times[method].append(ms.value)
            if rep==-1:
                vals[method]=(count.value,f.value,x.copy(),y.copy())
            else:
                cnt,F,X,Y=vals[method]
                assert cnt==count.value and F==f.value and np.array_equal(X,x) and np.array_equal(Y,y)
    _,_,L,U=start_and_bound(data)  # Only after all timed calls
    rows=[]
    for method,name in enumerate(METHODS):
        count,F,X,Y=vals[method]
        exact=exact_cost(data,X,Y)
        assert 0<=exact-L<=Fraction(1,10**6) and abs(float(exact)-F)<1.e-8
        rows.append(dict(group=group,m=m,n=2*m,k=k,seed=seed,method=name,
                         lower=_display(L,False),ref_gap_upper=_display(U-L),
                         objective=F,exact_upper=_display(exact),gap_upper=_display(exact-L),
                         updates=count,batch=batch,ms=statistics.median(times[method]),
                         **{'ms'+str(i):u for i,u in enumerate(times[method],1)}))
    return rows

def main():
    rows=[]
    for group,n in [('original',4),('fresh',8),('corners',4),('cluster',4)]:
        for m in SIZES:
            for k in range(n):
                vals=run_case(m,group,k)
                rows.extend(vals)
                print(group,m,k,' '.join(f"{r['method']}={r['updates']}/{r['ms']:.5f}" for r in vals),flush=True)
            with open(ROOT/'timings.csv','w',newline='') as fp:
                w=csv.DictWriter(fp,fieldnames=rows[0].keys())
                w.writeheader();w.writerows(rows)

if __name__=='__main__':main()
