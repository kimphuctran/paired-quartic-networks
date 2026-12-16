"""Fresh input seeds for checking how often the radial exclusion needs fallback."""
from cone_bench import *
def main():
    rows=[]
    for n in [24,128]:
        for r in [2,3]:
            for i in range(10):
                seed=310000+n*100+10*r+i
                rng=np.random.default_rng(seed)
                U=np.linalg.qr(rng.normal(size=(n,r)))[0]*np.linspace(1.7,1.52,r)
                P=Problem(U,.15*rng.normal(size=n),rng.uniform(.8,1.2,n),rng.uniform(.8,1.2,n))
                def run(solver):
                    P.U3=None
                    tic=time.perf_counter_ns()
                    a=solver(P,TARGET)
                    return a,(time.perf_counter_ns()-tic)/1.e6
                btimes,stimes=[],[]
                for rep in range(3):
                    if (rep+i)%2==0:
                        s,ts=run(solve); b,tb=run(box_search)
                    else:
                        b,tb=run(box_search);s,ts=run(solve)
                    btimes.append(tb);stimes.append(ts)
                assert s['done'] and b['done'] and abs(b['ub']-s['ub'])<1e-6
                bm,sm=map(median,(btimes,stimes))
                rows.append(dict(n=n,r=r,seed=seed,boxes=b['nodes'],cones=s['cones'],
                    fallback=int(s['fallback']),fallback_boxes=s['nodes'],box_ms=bm,
                    shell_ms=sm,speedup=bm/sm,box_ub=b['ub'],shell_ub=s['ub'],
                    box_lb=b['lb'],shell_lb=s['lb']))
    with open(ROOT/'results'/'fresh.csv','w',newline='') as stream:
        writer=csv.DictWriter(stream,fieldnames=rows[0].keys());writer.writeheader();writer.writerows(rows)
if __name__=='__main__':main()
