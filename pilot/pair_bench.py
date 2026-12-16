"""Reproduce the structured path benchmark. Run make first."""
import os
for s in ('OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS'):
    os.environ[s]='1'
import numpy as np
from pathlib import Path
import ctypes as C, csv, json, statistics, time
from verify_pairs import verify, _display

ROOT=Path(__file__).resolve().parent
lib=C.CDLL(str(ROOT/'native.so'))
D=C.POINTER(C.c_double)
I=C.c_int
IP=C.POINTER(I)
def ptr(v):
    assert v.dtype==np.float64 and v.flags.c_contiguous
    return v.ctypes.data_as(D)
lib.graph_base.argtypes=[I,I]+[D]*6+[I]+[D]*3+[IP]
lib.pair_newton.argtypes=[I]+[D]*8+[IP]
lib.baseline.argtypes=[I,I,I]+[D]*5+[I,D,D,IP]
def generate(m,seed):
    rng=np.random.default_rng(seed)
    # Different site scales and field strengths. Only nonzero coupling edges.
    d=rng.integers(224,289,m)/256
    amp=rng.integers(240,273,m)/256
    a=d/(amp*amp)
    b=d*amp*(rng.integers(464,513,m)/256)
    j=d*(rng.integers(800,857,m)/256)
    e=rng.integers(2,17,m-1)/256
    return a,d,b,j,e

def runsets(data,seed):
    a,d,b,j,e=data
    m=len(a)
    A=np.sqrt(d/a)
    off=np.zeros_like(A)
    off[1:]+=e*A[:-1]
    off[:-1]+=e*A[1:]
    upper=A*np.sqrt(max(1.,np.max((j+off/A)/d-1)))
    start=np.array([[upper,np.zeros(m)]])
    # Also put the competing solver in exactly the same eliminated state.
    tt=np.zeros(m)
    for it in range(10):
        tt-=(a*tt**3+(d+3*a*upper*upper)*tt-b)/(3*a*tt**2+d+3*a*upper*upper)
    start[0,1]=tt
    normal=np.random.default_rng(9000+seed).normal(size=(8,2,m))/np.sqrt(2.)
    zero=np.zeros_like(start)
    h,t=np.zeros(m),np.zeros(m)
    val,cnt=C.c_double(),I()
    end=(ptr(h),ptr(t),C.byref(val),C.byref(cnt))
    p=tuple(map(ptr,data))
    fn={'Pair-Newton':(lib.pair_newton,(m,*p,*end))}
    for method,alg in enumerate(['DCA','BDCA']):
        for key,x in [('warm',start),('zero',zero),('normal8',normal)]:
            fn[alg+'-'+key]=(lib.graph_base,(method,m,*p,ptr(x),len(x),*end))
    return fn,(h,t,val,cnt),(zero,start,normal)

def main():
    (ROOT/'proofs').mkdir(exist_ok=True)
    (ROOT/'results').mkdir(exist_ok=True)
    rows=[]
    for m in (16,64,256,1024,4096):
        for k in range(4):
            seed=160000+10*m+k
            data=generate(m,seed)
            fn,(h,t,val,cnt),keep=runsets(data,seed)
            key=f'path_{m}_{k}'
            status=fn['Pair-Newton'][0](*fn['Pair-Newton'][1])
            assert status==0
            obj={n:v.tolist() for n,v in zip('adbjeht',(*data,h,t))}
            obj['eps']=1e-6
            (ROOT/'proofs'/(key+'.json')).write_text(json.dumps(obj)+'\n')
            tic=time.perf_counter_ns()
            lower,upper=verify(obj)
            check_ms=(time.perf_counter_ns()-tic)/1.e6
            # Warm up on each case. Rotate order for the 7 timing passes.
            methods=list(fn)
            times={s:[] for s in methods}
            results={}
            for rep in range(-1,7):
                idx=(rep+k)%len(methods)
                for name in methods[idx:]+methods[:idx]:
                    f,args=fn[name]
                    tic=time.perf_counter_ns()
                    failed=f(*args)
                    ms=(time.perf_counter_ns()-tic)/1.e6
                    if rep>=0:times[name].append(ms)
                    results[name]=val.value,cnt.value,failed
            for name in methods:
                f,steps,fail=results[name]
                assert fail>=0
                rows.append(dict(case=key,seed=seed,m=m,n=2*m,method=name,
                      objective=f,lower=_display(lower,False),upper=_display(upper),
                      gap_upper=_display(upper-lower),success=int(f-float(lower)<=1.e-6),
                      sweeps=steps,failed=fail,ms=statistics.median(times[name]),
                      proof_ms=check_ms,**{'ms'+str(i):u for i,u in enumerate(times[name],1)}))
            with open(ROOT/'results'/'path.csv','w',newline='') as s:
                w=csv.DictWriter(s,fieldnames=rows[0].keys());w.writeheader();w.writerows(rows)
            print(key,'/ gap',_display(upper-lower),' / ms', [round(statistics.median(times[n]),4) for n in methods],flush=True)

if __name__=='__main__':main()
