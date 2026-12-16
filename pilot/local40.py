"""Optimized local controls on the original 40 cases. Run make first."""
from pair_bench import *
from cone_bench import cases
def main():
    rows=[]
    for i,(name,P) in enumerate(cases()):
        rng=np.random.default_rng(8820+i)
        starts=np.vstack([np.zeros((1,P.n)),rng.normal(size=(7,P.n))])
        data=[v.copy() for v in [P.U,P.a,P.d,P.b]]
        x=np.empty(P.n)
        val,cnt=C.c_double(),I()
        orig=json.load(open(ROOT/'old'/'certificates'/(name+'.json')))
        reference=P.energy(np.array(orig['x']))
        p=tuple(map(ptr,data))
        for method in range(3):
            for k in (1,8):
                args=(method,P.n,P.r,*p,ptr(starts),k,ptr(x),C.byref(val),C.byref(cnt))
                times=[]
                for rep in range(8):
                    tic=time.perf_counter_ns()
                    failed=lib.baseline(*args)
                    ms=(time.perf_counter_ns()-tic)/1.e6
                    if rep:times.append(ms)
                assert failed>=0 and abs(P.energy(x)-val.value)<1e-8
                rows.append(dict(case=name,n=P.n,r=P.r,method=['DCA','BDCA','Newton'][method],
                  starts=k,objective=val.value,ref=reference,success=int(val.value-reference<=1e-6),
                  ms=statistics.median(times),sweeps=cnt.value,failed=failed))
    with open(ROOT/'results'/'local40.csv','w',newline='') as s:
        w=csv.DictWriter(s,fieldnames=rows[0].keys());w.writeheader();w.writerows(rows)
if __name__=='__main__':main()
