"""Path coupling sweep with a shared external target. Build timing.so first.
Run with --measure to generate timings, without the flag to check them.
"""
import sys
import csv
from statistics import median
from fractions import Fraction
from compare import (ROOT, np, C, double, int32, ptr, lib, start_and_bound,
                     exact_cost, METHODS, _display, REPS)

FILE=ROOT/'coupling.csv'
SIZES=(64,256,1024)
GAMMAS=(.125,.75,1.5,2.25,3.)
CONTROLS=(3,4,5)
SEEDS=range(5)


def solve(m,k,gamma,measure):
    seed=910000+10*m+k
    b=np.random.default_rng(seed).integers(464,513,m)/256
    one=np.ones(m)
    data=(one,one,b,3.25*one,np.full(m-1,gamma/2))
    H,T,L,U=start_and_bound(data)
    target=float(L)+.999e-6
    x,y=np.zeros(m),np.zeros(m)
    obj,n,ms=double(),int32(),double()
    args=(*map(ptr,(*data,H,T)),target,ptr(x),ptr(y),C.byref(obj),C.byref(n),C.byref(ms))
    batch=8192//m if measure else 1
    times={i:[] for i in CONTROLS}
    ends={}
    for rep in range(-1,REPS if measure else 0):
        for j in range(3):
            i=CONTROLS[(seed+rep+j)%3]
            status=lib.batch(i,batch,m,*args)
            assert status==0 and obj.value<=target and np.isfinite(ms.value)
            if rep<0:
                E=exact_cost(data,x,y)
                assert 0<=E-L<=Fraction(1,10**6)
                ends[i]=dict(m=m,k=k,seed=seed,gamma=gamma,method=METHODS[i],
                             updates=n.value,upper_gap=_display(E-L),objective=obj.value)
            else:
                assert ends[i]['updates']==n.value and ends[i]['objective']==obj.value
                times[i].append(ms.value)
    for i in CONTROLS:
        if measure:
            ends[i].update(ms=median(times[i]),batch=batch)
            ends[i].update({f'ms{r+1}':v for r,v in enumerate(times[i])})
        yield ends[i]


def report(rows):
    for gamma in GAMMAS:
        group=[r for r in rows if float(r['gamma'])==gamma]
        assert len(group)==45
        by={name:[r for r in group if r['method']==name] for name in ('PN','Full','Block')}
        print('gamma',gamma)
        for name,sub in by.items():
            ratio=[float(x['ms'])/float(y['ms']) for x,y in zip(sub,by['Block'])]
            print(name,'median steps',median(int(x['updates']) for x in sub),
                  'median method/block',round(median(ratio),4),
                  'wins against block',sum(t<1 for t in ratio),
                  'median us at 1024',round(median(float(x['ms'])*1000 for x in sub if int(x['m'])==1024),3))
    print('Maximum verified upper gap',max(float(r['upper_gap']) for r in rows))


def main(measure):
    rows=[row for gamma in GAMMAS for m in SIZES for k in SEEDS for row in solve(m,k,gamma,measure)]
    assert len(rows)==225
    if measure:
        with FILE.open('w',newline='') as stream:
            w=csv.DictWriter(stream,fieldnames=rows[0].keys())
            w.writeheader()
            w.writerows(rows)
    else:
        with FILE.open() as stream:
            archived=list(csv.DictReader(stream))
        assert len(archived)==len(rows)
        for r,v in zip(rows,archived):
            assert all(str(r[k])==v[k] for k in ('m','k','seed','gamma','method'))
            assert 0<=float(v['upper_gap'])<=1e-6
            assert median(float(v[f'ms{i+1}']) for i in range(REPS))==float(v['ms'])>0
        print('225 reconstructed endpoints passed. Differences in gap or counts',
              sum(str(r['upper_gap'])!=v['upper_gap'] or str(r['updates'])!=v['updates']
                  for r,v in zip(rows,archived)))
        rows=archived
    report(rows)


if __name__=='__main__':
    main('--measure' in sys.argv)
