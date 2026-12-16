"""Generate and solve synthetic graph cases. Run verify_network.py for audits."""
import os
for key in ('OPENBLAS_NUM_THREADS', 'OMP_NUM_THREADS', 'MKL_NUM_THREADS'):
    os.environ[key]='1'

import gzip
import json
from pathlib import Path
import math
import numpy as np
from scipy.sparse import csr_matrix, diags
from scipy.sparse.linalg import spsolve
from verify_network import ExactGraph, TOL, ensure

ROOT = Path(__file__).resolve().parent
TOPOLOGIES = ('grid', 'star', 'random')
SIZES = (64, 256, 1024)
STRENGTHS = (.05, .10, .15, 1.50)


def geometry(topology, m, rng):
    if topology=='grid':
        r = math.isqrt(m)
        ensure(r*r==m, 'expected a square grid')
        return sorted([(i,i+1) for i in range(m) if (i+1)%r]
                      +[(i,i+r) for i in range(m-r)])
    if topology=='star':
        return [(0,i) for i in range(1,m)]
    if topology=='random':
        # A random recursive tree plus random edges, mean degree six.
        links = {(int(rng.integers(i)),i) for i in range(1,m)}
        while len(links)<3*m:
            i,j = sorted(map(int,rng.integers(m,size=2)))
            if i!=j:
                links.add((i,j))
        return sorted(links)
    raise ValueError('bad topology')


def sparse_edges(m, links, weights):
    i,j = np.array(links).T
    return csr_matrix((np.r_[weights,weights], (np.r_[i,j],np.r_[j,i])),shape=(m,m))


def generate(topology, m, level):
    seed = 848000 + 100000*TOPOLOGIES.index(topology) + 10*m + level
    rng = np.random.default_rng(seed)
    links = geometry(topology, m, rng)
    # Strictly interior dyadic choices prior to final coefficient rounding.
    d = rng.integers(225,288,m)/256
    amp = rng.integers(241,272,m)/256
    a = d/amp**2
    b = d*amp*(rng.integers(465,512,m)/256)
    j = d*(rng.integers(801,856,m)/256)
    e = rng.uniform(.25,1.0,len(links))
    rho = np.max((sparse_edges(m, links, e)@amp)/(d*amp))
    e *= STRENGTHS[level]/rho
    if level in (1,3):
        switches = rng.choice([-1,1],size=m)
        i,k = np.array(links).T
        e *= switches[i]*switches[k]
    return dict(case=f'{topology}_{m:04}_{level}',topology=topology,seed=seed,
                a=a.tolist(), d=d.tolist(), b=b.tolist(), j=j.tolist(),
                edges=[list(x) for x in links], e=e.tolist())


def response(b,a,d):
    scale = np.sqrt(d/(3*a))
    return 2*scale*np.sinh(np.arcsinh(b/(2*a*scale**3))/3)


def orientation(m, links, weights):
    # Recover the signs without using any simulation labels.
    adjacency = [[] for _ in range(m)]
    for (i,k),w in zip(links,weights):
        s = 1 if w>0 else -1
        adjacency[i].append((k,s))
        adjacency[k].append((i,s))
    signs = np.zeros(m)
    signs[0] = 1
    stack = [0]
    while stack:
        i = stack.pop()
        for k,s in adjacency[i]:
            if signs[k]==0:
                signs[k] = signs[i]*s
                stack.append(k)
            ensure(signs[k]==signs[i]*s, 'unbalanced graph')
    ensure(np.all(signs!=0), 'disconnected graph')
    return signs


def solve(doc):
    a,d,b,j,e = (np.array(doc[k]) for k in 'adbje')
    m = len(a)
    signs = orientation(m, doc['edges'], e)
    W = sparse_edges(m, doc['edges'], np.abs(e))
    A = np.sqrt(d/a)
    B = np.sqrt(np.max((j + (W@A)/A)/d)-1)
    h = hd = B*A
    t = td = response(b,a,d+3*a*h*h)
    pn,dc = [],[]
    # Fixed horizon for both methods. Thresholds never enter the update code.
    for k in range(25):
        pn.append([(h*signs).tolist(), t.tolist()])
        dc.append([(hd*signs).tolist(), td.tolist()])
        if k==24:
            break
        p,v = h*h,t*t
        curr = d+a*(p+3*v)-j
        curv = a*(1-18*a*v/(d+3*a*(p+v)))
        residual = curr*h - W@h
        matrix = diags(curr+2*p*curv, format='csc') - W.tocsc()
        h = h-spsolve(matrix, residual, use_umfpack=False)
        t = response(b,a,d+3*a*h*h)
        field = j*hd + W@hd
        xp,xm = response(field+b,a,d), response(field-b,a,d)
        hd,td = (xp+xm)/2, (xp-xm)/2
    # Cut the traces to their common reporting horizon after solving.
    exact = ExactGraph(doc)
    _,lb,_ = exact.evaluate(pn[-1], True)
    horizon = next(i for i,row in enumerate(dc) if exact.evaluate(row)[0]-lb <= TOL)
    doc.update(pn=pn[:horizon+1],dca=dc[:horizon+1])
    return doc


def generate_all():
    (ROOT/'proofs').mkdir(exist_ok=True)
    for topology in TOPOLOGIES:
        for m in SIZES:
            for level in range(len(STRENGTHS)):
                doc = solve(generate(topology,m,level))
                payload = json.dumps(doc, separators=(',',':'), allow_nan=False).encode()
                path = ROOT/'proofs'/(doc['case']+'.json.gz')
                path.write_bytes(gzip.compress(payload,compresslevel=5,mtime=0))
                print(doc['case'],len(doc['pn'])-1,flush=True)


if __name__ == '__main__':
    generate_all()
