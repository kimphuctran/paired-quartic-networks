"""Generate heterogeneous weighted quartic blocks and stationary candidates."""
import os
for key in ('OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS'):
    os.environ[key]='1'

from pathlib import Path
import numpy as np
import csv
import json

ROOT=Path(__file__).resolve().parent
KINDS=('pair','triple','quad','mixed','conflict')
CENTERS={2:[2.125,-1.8125],3:[2.125,.1875,-1.8125],
         4:[2.0625,2.1875,-1.875,-1.75]}


def generate(kind,m):
    seed=186000+1000*KINDS.index(kind)+m
    rng=np.random.default_rng(seed)
    sizes=[(i%3)+2 if kind in ('mixed','conflict') else 2+KINDS.index(kind)
           for i in range(m)]
    doc=dict(case=f'{kind}_{m:02}',seed=seed,a=[],d=[],b=[],mass=[])
    for i,r in enumerate(sizes):
        doc['a'].append((rng.integers(240,273,r)/256).tolist())
        doc['d'].append((rng.integers(240,273,r)/256).tolist())
        b=np.array(CENTERS[r])+rng.integers(-8,9,r)/256
        if kind=='conflict' and i==m//2:
            b-=.5625
        doc['b'].append(b.tolist())
        mass=np.full(r,64) if i%2==0 else rng.integers(63,66,r)
        if i%2==1 and np.all(mass==mass[0]):
            mass[0]=63 if mass[0]!=63 else 65
        doc['mass'].append(mass.tolist())
    doc['j']=(rng.integers(896,993,m)/256).tolist()
    doc['edges']=[[i,i+1,int(rng.integers(12,33))/256] for i in range(m-1)]
    return doc


def solve(doc, signed=False):
    m=len(doc['j'])
    J=np.diag(doc['j'])
    for i,k,e in doc['edges']:
        J[i,k]=J[k,i]=e
    a,d,b,mass=[np.concatenate(doc[key]) for key in ('a','d','b','mass')]
    size=np.array(list(map(len,doc['a'])))
    index=np.repeat(np.arange(m),size)
    w=mass/np.bincount(index,weights=mass)[index]
    s=np.sqrt(d/(3*a))
    def eval_mean(h):
        y=b+(J@h)[index]
        x=2*s*np.sinh(np.arcsinh(y/(2*a*s**3))/3)
        f=np.bincount(index,weights=w*x)
        deriv=np.bincount(index,weights=w/(3*a*x*x+d))
        return x,f,deriv
    start=np.full(m,2.25)
    if signed:
        start[np.bincount(index,weights=w*b)<0]*=-1
    h=start.copy()
    for it in range(50):
        x,f,v=eval_mean(h)
        err=np.max(abs(f-h))
        if err<1e-13:
            break
        h+=np.linalg.solve(np.eye(m)-v[:,None]*J,f-h)
        if np.min(h*start)<=0:
            raise ValueError('changed initial orthant')
    else:
        raise ValueError('no convergence')
    doc['x_signed' if signed else 'x']=[v.tolist() for v in np.split(x,np.cumsum(size[:-1]))]
    # Compare with ordinary DCA at the same fixed-point residual only.
    hd=start.copy()
    for it_dca in range(500):
        xd,fd,vd=eval_mean(hd)
        errd=np.max(abs(fd-hd))
        if errd<1e-13:
            break
        hd=fd
    else:
        raise ValueError('DCA iteration cap')
    return dict(case=doc['case'],seed=doc['seed'],start='field' if signed else 'positive',newton_updates=it,dca_updates=it_dca,
                newton_residual=err,dca_residual=errd,
                solution_difference=float(max(abs(x-xd))))


def main():
    (ROOT/'proofs').mkdir(exist_ok=True)
    records=[]
    for kind in KINDS:
        for m in (8,12,16):
            doc=generate(kind,m)
            records.append(solve(doc))
            if any(np.dot(mass,b)<0 for mass,b in zip(doc['mass'],doc['b'])):
                records.append(solve(doc,True))
            (ROOT/'proofs'/(doc['case']+'.json')).write_text(json.dumps(doc)+'\n')
    with (ROOT/'updates.csv').open('w',newline='') as fp:
        out=csv.DictWriter(fp,fieldnames=records[0].keys())
        out.writeheader()
        out.writerows(records)


if __name__=='__main__':
    main()
