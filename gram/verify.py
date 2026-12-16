"""Reproduce the sparse edge SOS certificate with Python integer arithmetic."""
import json
from pathlib import Path
from fractions import Fraction as Q
from collections import defaultdict

# x=h_1, t=t_1, y=h_2, s=t_2. The empty string denotes the constant 1.
BASES=[['','t','xx','xy','yy','tt'],['x','y','xt','yt'],['','s','yy','ss'],['y','ys']]
LB=Q('-7.415072124322')
POLY={'':-LB,'xx':Q(1,2),'tt':1,'yy':-3,'ss':1,'xy':Q(-1,5),'t':-4,'s':-4,
      'xxxx':Q(1,2),'tttt':Q(1,2),'yyyy':Q(1,2),'ssss':Q(1,2),'ttxx':3,'ssyy':3}

def check(ok, message):
    if not ok:
        raise ValueError(message)


def verify(doc):
    m=doc['numerators']
    d=doc['denominator']
    check(type(d)==int and d>0, 'Invalid denominator')
    check(len(m)==4, 'Expected exactly four parity blocks')
    coeff=defaultdict(int)
    for basis,block in zip(BASES,m):
        n=len(basis)
        check(len(block)==n and all(len(r)==n for r in block), 'Wrong dimensions')
        for i in range(n):
            for j in range(n):
                check(type(block[i][j])==int and block[i][j]==block[j][i], 'Not a symmetric integer matrix')
                key=''.join(sorted(basis[i]+basis[j]))
                coeff[key]+=block[i][j]
        # Eliminate by symmetric Schur complements, checking all pivots.
        a=[list(map(Q,r)) for r in block]
        for k in range(n):
            check(a[k][k]>0, 'A Gram pivot is nonpositive')
            for i in range(k+1,n):
                for j in range(k+1,n):
                    a[i][j]-=a[i][k]*a[k][j]/a[k][k]
    check(all(Q(coeff[k],d)==POLY.get(k,0) for k in set(coeff)|set(POLY)), 'Coefficient mismatch')
    p=list(map(Q,doc['point']))
    check(len(p)==4, 'Expected four primal coordinates')
    point=dict(zip('xtys',p))
    cost=Q()
    for mon,c in POLY.items():
        if mon:
            term=c
            for key in mon: term*=point[key]
            cost+=term
    check(0<=cost-LB<Q(529,10**15),'Primal gap out of range')
    return LB,cost


if __name__=='__main__':
    lo,hi=verify(json.loads(Path(__file__).with_name('witness.json').read_text()))
    print('PASS. All four rational Gram matrices are positive definite.')
    print('Exact lower bound',lo)
    print('Exact primal value',hi)
    print('Gap strictly less than 5.29e-13')
