"""Reproduce the 40 certificate checks, independently of numerical timings."""
from verify_cones import verify
from pathlib import Path
from fractions import Fraction
import json
from csv import DictReader
from statistics import median
base=Path(__file__).parent
files=sorted((base/'cone_proofs').glob('*.json'))
assert len(files)==40
for f in files:
    d=json.loads(f.read_text())
    original=json.loads((base/'old'/'certificates'/f.name).read_text())
    assert all(d[k]==original[k] for k in ('U','a','d','b'))
    l,u=verify(d)
    assert 0<=u-l<=Fraction(1,10**6)
with (base/'results'/'cones.csv').open() as f:
    data=list(DictReader(f))
with (base/'results'/'local40.csv').open() as f:
    newton=[x for x in DictReader(f) if x['method']=='Newton' and x['starts']=='8']
assert len(data)==len(newton)==40 and all(int(x['success']) for x in newton)
print('40 angular proofs passed. Median times in ms',median(float(x['shell_ms']) for x in data),median(float(x['ms']) for x in newton))
