"""Reproduce the 40-case angular pilot. Run python -B cone_bench.py."""
import os
for key in ('OPENBLAS_NUM_THREADS', 'OMP_NUM_THREADS', 'MKL_NUM_THREADS'):
    os.environ[key]='1'

import csv
import json
from pathlib import Path
from statistics import median
import time
import numpy as np
from old.c3dc import Problem,solve as box_search
from cones import solve

TARGET=.95e-6
ROOT=Path(__file__).resolve().parent


def cases():
    for path in sorted((ROOT/'old'/'certificates').glob('*.json')):
        if path.stem.startswith(('G2_','G3_','digits_')):
            data=json.loads(path.read_text())
            yield path.stem,Problem(**{k:data[k] for k in ['a','b','d','U']})


def main():
    rows=[]
    for case,(name,P) in enumerate(cases()):
        def run(method):
            # Include tensor formation in every fresh box run.
            P.U3=None
            tic=time.perf_counter_ns()
            if method=='boxes':
                ans=box_search(P,eps=TARGET)
            else:
                ans=solve(P,eps=TARGET,radial=(method=='shell'))
            ms=(time.perf_counter_ns()-tic)/1.e6
            assert ans['done']
            return ans,ms

        methods=['boxes','no_inner','shell']
        times={k:[] for k in methods}
        answers={}
        for rep in range(3):
            offset=(case+rep)%3
            for method in methods[offset:]+methods[:offset]:
                ans,ms=run(method)
                times[method].append(ms)
                answers[method]=ans
        b,c,d=[answers[k] for k in methods]
        bm,cm,dm=[median(times[k]) for k in methods]
        assert abs(b['ub']-d['ub'])<1e-6 and abs(b['ub']-c['ub'])<1e-6
        assert d['lb']<=b['ub']+1e-10 and b['lb']<=d['ub']+1e-10
        rows.append(dict(case=name,n=P.n,r=P.r,box_upper=b['ub'],box_lower=b['lb'],
                         shell_upper=d['ub'],shell_lower=d['lb'],boxes=b['nodes'],
                         no_inner_cones=c['cones'],no_inner_anchor_tests=c['anchor_tests'],
                         no_inner_fallback=int(c['fallback']),no_inner_extra_boxes=c['nodes'],
                         shell_cones=d['cones'],shell_anchor_tests=d['anchor_tests'],
                         shell_depth=d['depth'],shell_fallback=int(d['fallback']),
                         shell_extra_boxes=d['nodes'],box_ms=bm,no_inner_ms=cm,shell_ms=dm,
                         paired_speedup=bm/dm,**{f'{k}_ms{j+1}':v for k in methods
                           for j,v in enumerate(times[k])}))
    assert len(rows)==40
    with open(ROOT/'results'/'cones.csv','w',newline='') as fp:
        out=csv.DictWriter(fp,fieldnames=rows[0].keys())
        out.writeheader()
        out.writerows(rows)
    for group in ('G2','G3','digits',''):
        sample=[row for row in rows if row['case'].startswith(group)]
        print(group or 'all',len(sample),'cases')
        for key in ('boxes','shell_cones','no_inner_cones','shell_anchor_tests',
                    'no_inner_fallback','shell_fallback','box_ms','no_inner_ms',
                    'shell_ms','paired_speedup'):
            vals=[v[key] for v in sample]
            print(key,'sum',round(sum(vals),3),'median',round(median(vals),3),
                  'min',round(min(vals),3),'max',round(max(vals),3))


if __name__=='__main__': main()
