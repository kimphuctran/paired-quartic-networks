"""Reconstruct a rational SOS lower bound with a logarithmic barrier.

NumPy and SciPy are used only to discover candidate Gram matrices. Verification
uses fractions and runs independently of the optimizer. The archived witness is
left untouched. If successful, the new proof is written to regenerated.json.
"""
import os
for name in ('OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS', 'OMP_NUM_THREADS'):
    os.environ[name] = '1'
import json
from itertools import combinations_with_replacement
from pathlib import Path
import numpy as np
from scipy.linalg import null_space, block_diag
from verify import BASES, POLY, verify

# An explicit interior point with constant coefficient 100.
diagonals = [[50, 1, .5, .125, .25, .5], [.5, 1, 3, .125],
             [50, 1, .25, .5], [1, 3]]
initial = [np.diag(d).astype(float) for d in diagonals]
for b, i, j, val in [(0,2,4,-.0625), (0,4,5,-.0625), (1,0,1,-.1),
                     (0,0,1,-2.), (2,0,1,-2.), (0,0,4,-1.25), (2,0,2,-1.25)]:
    initial[b][i,j] = initial[b][j,i] = val
places = [(b,i,j) for b,base in enumerate(BASES)
          for i,j in combinations_with_replacement(range(len(base)),2)]


def key(b,i,j):
    return ''.join(sorted(BASES[b][i] + BASES[b][j]))


def unpack(x):
    out = [np.zeros_like(M) for M in initial]
    for v,(b,i,j) in zip(x,places):
        out[b][i,j] = out[b][j,i] = v
    return out


# C maps independent Gram entries to coefficients. All nonconstant
# coefficients are held fixed, leaving the constant as the objective.
keys = sorted(set(key(*p) for p in places))
C = np.zeros((len(keys), len(places)))
for n,p in enumerate(places):
    C[keys.index(key(*p)),n] = 1 + (p[1] != p[2])
x0 = np.array([initial[b][i,j] for b,i,j in places])
M = null_space(C[1:])
D = np.array([np.hstack([A.ravel() for A in unpack(v)]) for v in M.T])


def evaluate(x,mu,hessian=True):
    mats = unpack(x)
    try:
        chols = [np.linalg.cholesky(A) for A in mats]
    except np.linalg.LinAlgError:
        return np.inf,None,None
    f = C[0]@x - 2*mu*sum(np.log(np.diag(L)).sum() for L in chols)
    if not hessian:
        return f,None,None
    invs = [np.linalg.inv(A) for A in mats]
    g = M.T@C[0] - mu*D@np.hstack([a.ravel() for a in invs])
    H = mu*D@block_diag(*[np.kron(a,a) for a in invs])@D.T
    return f,g,H


def rational_projection(x):
    d = 10**16
    z = [round(float(t)*d) for t in x]
    for k in keys:
        indices = [i for i,p in enumerate(places) if key(*p)==k]
        weight = {i:(1 if places[i][1]==places[i][2] else 2) for i in indices}
        rem = int(d*POLY.get(k,0)) - sum(weight[i]*z[i] for i in indices)
        i = min(indices,key=weight.get)
        if rem % weight[i]:
            raise ValueError('Entry grid incompatible with coefficient')
        z[i] += rem//weight[i]
    m = [[[0]*len(b) for _ in b] for b in BASES]
    for (b,i,j),c in zip(places,z):
        m[b][i][j] = m[b][j][i] = c
    # Decimal rational coordinates from the independently solved two-site case.
    return dict(numerators=m, denominator=d,
                point=['0.048554689610823175','0.9982326152650297',
                       '1.695414502291573','0.20690863404853715'])


def search():
    v = np.zeros(M.shape[1])
    for k in range(31):
        mu = 5./3**k
        for _ in range(80):
            x = x0+M@v
            f,g,H = evaluate(x,mu)
            step = np.linalg.solve(H,-g)
            if -g@step < mu*1.e-10:
                break
            scale = 1
            while evaluate(x0+M@(v+scale*step),mu,False)[0] > f+.1*scale*(g@step):
                scale /= 2
                if scale < 1.e-11:
                    break
            if scale < 1.e-11:
                break
            v += scale*step
        print('Stage', k, 'constant', C[0]@x)
        if C[0]@x < 7.4150721243219:
            doc = rational_projection(x)
            try:
                lo,hi = verify(doc)
            except ValueError:
                continue
            print('PASS. Verified gap', float(hi-lo))
            return doc
    raise ArithmeticError('No valid rational witness recovered. Run verify.py on the archived certificate.')


if __name__ == '__main__':
    data = search()
    Path(__file__).with_name('regenerated.json').write_text(json.dumps(data,indent=2)+'\n')
