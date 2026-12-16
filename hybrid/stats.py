"""Recompute paired medians, case wins and runtime ranges."""
from pathlib import Path
import csv
from statistics import median
from fractions import Fraction
from collections import Counter
with (Path(__file__).parent/'timings.csv').open() as fp:
    data=list(csv.DictReader(fp))
assert len(data)==900
times={}
counts={}
methods=['Block','DCA-Full','DCA-PN','DCA-Block','Cycle-Full','Cycle-PN','Cycle-Block','PN-DCA','DCA']
for row in data:
    key=(row['group'],int(row['n']),int(row['k']))
    t=float(row['ms'])
    assert t==median(float(row['ms'+str(i)]) for i in range(1,19))
    times.setdefault(key,{})[row['method']]=t
    counts.setdefault(key,{})[row['method']]=int(row['updates'])
    assert 0<=Fraction(row['gap_upper'])<=Fraction(1,10**6)
print("Maximum certified gap",max(float(row['gap_upper']) for row in data))
print("group n_cases method wins_for_Block median_ratio min_ratio max_ratio median_ms")
for group in ['all','original','fresh','corners','cluster']:
    cases=[x for x in times if group=='all' or x[0]==group]
    for name in methods:
        v=[times[x][name]/times[x]['Block'] for x in cases]
        print(group,len(v),name,sum(x>1 for x in v),median(v),min(v),max(v),median(times[x][name] for x in cases))
print("Median time per size, over all groups")
for n in [32,128,512,2048,8192]:
    print(n,*[round(median(times[x][name] for x in times if x[1]==n),7) for name in methods])
print("Min/Median/Max number of updates")
for name in methods:
    u=[c[name] for c in counts.values()]
    print(name,min(u),median(u),max(u),sorted(Counter(u).items()))
