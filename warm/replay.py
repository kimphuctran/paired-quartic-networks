"""Reconstruct the archived controls, without re-running the timing batches."""
import csv
from fractions import Fraction
from compare import (ROOT,SIZES,METHODS,generate,start_and_bound,ptr,C,double,int32,
                     lib,np,exact_cost,_display)

def require(condition,message):
    if not condition: raise ValueError(message)

def main():
    with (ROOT/'timings.csv').open() as fp:
        rows=list(csv.DictReader(fp))
    index={(r['group'],int(r['m']),int(r['k']),r['method']):r for r in rows}
    require(len(index)==len(rows)==600,'Rows missing or duplicated')
    count,changed,high=0,0,Fraction(0)
    for group,n in [('original',4),('fresh',8),('corners',4),('cluster',4)]:
        for m in SIZES:
            for k in range(n):
                data,seed=generate(m,group,k)
                H,T,L,U=start_and_bound(data)
                target=float(L)+.999e-6
                x,y=np.zeros_like(H),np.zeros_like(H)
                f,it,ms=double(),int32(),double()
                args=(*map(ptr,(*data,H,T)),target,ptr(x),ptr(y),C.byref(f),C.byref(it),C.byref(ms))
                for method,name in enumerate(METHODS):
                    key=(group,m,k,name)
                    row=index[key]
                    require(int(row['seed'])==seed and int(row['n'])==2*m,('seed/size mismatch',key))
                    status=lib.batch(method,1,m,*args)
                    require(status==0 and f.value<=target,('failed target',key))
                    E=exact_cost(data,x,y)
                    require(0<=E-L<=Fraction(1,10**6),('gap exceeds tolerance',key))
                    require(abs(float(E)-f.value)<1e-8,('incorrect returned objective',key))
                    if (row['gap_upper']!=_display(E-L) or row['lower']!=_display(L,False)
                        or row['exact_upper']!=_display(E) or int(row['updates'])!=it.value
                        or float(row['objective'])!=f.value or float(row['target'])!=target
                        or row['ref_gap_upper']!=_display(U-L)):
                        changed+=1
                    high=max(high,E-L)
                    count+=1
        print(group, 'verified', count, 'cumulative endpoints',flush=True)
    print('Maximum certified gap',_display(high))
    print('Rows differing from archived bounds, counts or objective',changed)
    if changed:
        print('Reconstructed endpoints meet the tolerance, but the floating-point run was not identical.')
if __name__=='__main__':main()
