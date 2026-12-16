"""Generate margin-bearing angular proof candidates independently of timing."""
from cone_bench import cases,ROOT,TARGET
from cones import solve
import json

if __name__=='__main__':
    dst=ROOT/'cone_proofs'
    dst.mkdir(exist_ok=True)
    total=0
    for name,P in cases():
        result=solve(P,TARGET,trace=True)
        if result['fallback'] or not result['done']:
            raise RuntimeError('No angular proof for '+name)
        obj=result['proof']
        obj['eps']=1e-6
        (dst/(name+'.json')).write_text(json.dumps(obj,separators=(',',':'))+'\n')
        total+=result['cones']
        print(name,result['cones'],result['depth'])
    print('Total cones',total)
