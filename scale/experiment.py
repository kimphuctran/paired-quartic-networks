"""Reproduce the local SDP and spatial subdivision comparison on matched edges."""
import os
for name in ['OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS']:
    os.environ[name]='1'
from pathlib import Path
import csv,json,sys
from statistics import median
from time import perf_counter_ns
from model import (Q,LINK,TOL,model,trial,value,branch,gram_bound,partition_bound,site)

HERE=Path(__file__).resolve().parent
SIZES=[5,12,25]
REPS=5


def measure(n,j,repeat):
    from sdp import search
    P=model(n,j)
    point=trial(P)
    U=value(P,point)
    result={'n':n,'j':j,'point':list(map(str,point)),'sdp_ms':[],'box_ms':[]}
    for r in range(repeat):
        for method in (('sdp','box') if (r+j)%2==0 else ('box','sdp')):
            site.cache_clear()
            t0=perf_counter_ns()
            if method=='sdp':
                proof,it=search(P,U)
                result['proof']=proof
                result['iterations']=it
            else:
                result['leaves']=branch(P,U)
            result[method+'_ms'].append((perf_counter_ns()-t0)/1e6)
    return result


def summarize(records):
    assert [(r['n'],r['j']) for r in records]==[(n,j) for n in SIZES for j in range(1,n+1)]
    for n in SIZES:
        group=[r for r in records if r['n']==n]
        total=Q(0)
        for j,r in enumerate(group,1):
            P=model(n,j)
            p=list(map(Q,r['point']))
            U=value(P,p)
            r['sdp']=gram_bound(P,r['proof'])
            r['box']=partition_bound(P,r['leaves'])
            for method in ('sdp','box'):
                assert r[method]>0 and 0<=U-r[method]<=TOL
                times=r[method+'_ms']
                assert len(times)==REPS and min(times)>0
            total+=U
            if j>1:total+=LINK*(p[2]-last)**2
            last=p[2]
        for k in [1,(n+1)//2,n]:
            selected=group[-k:]
            L=sum(r['sdp'] for r in selected)
            B=sum(r['box'] for r in selected)
            W=sum(r['sdp'] for r in group[:k])
            assert 0<L<=total and 0<B<=total and 0<W<=total
            cost=lambda method:sum(median(r[method+'_ms']) for r in selected)
            yield dict(m=2*n,selected=k,upper_gap=float(total),sdp_gain=float(L),
                       bottom_sdp_gain=float(W),box_gain=float(B),
                       sdp_fraction=float(L/total),box_fraction=float(B/total),
                       bottom_fraction=float(W/total),sdp_ms=cost('sdp'),box_ms=cost('box'),
                       evaluated_boxes=sum(2*len(r['leaves'])-1 for r in selected),
                       sdp_steps=sum(r['iterations'] for r in selected))


if __name__=='__main__':
    raw=HERE/'records.json'
    table=HERE/'summary.csv'
    if '--measure' in sys.argv:
        measure(5,1,1)
        records=[measure(n,j,REPS) for n in SIZES for j in range(1,n+1)]
        raw.write_text(json.dumps(records,indent=1)+'\n')
        rows=list(summarize(records))
        with table.open('w',newline='') as f:
            w=csv.DictWriter(f,fieldnames=rows[0].keys())
            w.writeheader()
            w.writerows(rows)
    else:
        rows=list(summarize(json.loads(raw.read_text())))
        with table.open() as f:
            assert list(csv.DictReader(f))==[{k:str(v) for k,v in r.items()} for r in rows]
        print('42 rational Gram certificates, 42 full partitions and 9 network summaries passed.')
    print(table.read_text())
