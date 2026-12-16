"""Orthant dynamic program for a weighted path. Standard-library exact arithmetic."""
from fractions import Fraction as F
from itertools import product
from verify_blocks import TOL, endpoint, box_lower, unpack, need, display, number, ROOT
import json
import csv


def signed_infimum(site,price,sign,budget):
    """Minimum of a scalar relaxed function on one half-line, within budget."""
    amin=min(a for a,d,b,v,x in site)
    bmax=max(abs(b) for a,d,b,v,x in site)
    R=F(1)
    while amin*R**3<=bmax+price*R:
        R*=2
    l,r=sorted((F(0),sign*R))
    cl,ul=endpoint(site,price,l)
    cr,ur=endpoint(site,price,r)
    upper=min(price*l*l+ul,price*r*r+ur)
    stack=[(l,r,cl,cr,0)]
    lower=None
    splits=depth=0
    while stack:
        l,r,cl,cr,level=stack.pop()
        depth=max(depth,level)
        bound=box_lower(price,l,r,cl,cr)
        if bound>=upper-budget:
            lower=bound if lower is None else min(lower,bound)
            continue
        need(splits<2000,'sign factor split limit')
        z=(l+r)/2
        ql,qu=endpoint(site,price,z)
        upper=min(upper,price*z*z+qu)
        splits+=1
        stack.extend([(z,r,ql,cr,level+1),(l,z,cl,ql,level+1)])
    need(lower is not None and 0<=upper-lower<=budget, 'unsound signed bounds')
    return lower,splits,depth


def path_factors(doc):
    # Recover original fields from the sites shifted by the incumbent signs.
    shifted,price,parts,constants=unpack(doc)
    m=len(shifted)
    h=[sum(v*x for a,d,b,v,x in site) for site in shifted]
    u=list(map(abs,h))
    links={(i,k):number(w) for i,k,w in doc['edges']}
    need(set(links)=={(i,i+1) for i in range(m-1)},'expected a path')
    signs=(-1,1)
    factors=[]
    count=splits=depth=0
    for i,site in enumerate(shifted):
        factor={}
        for left,s,right in product(signs if i else (0,),signs,signs if i<m-1 else (0,)):
            # g_i=(Jy)_i-price_i*y_i with y_i=s_i*u_i.
            g=F(0)
            if i:
                g+=links[i-1,i]*u[i-1]*(left-s)
            if i<m-1:
                g+=links[i,i+1]*u[i+1]*(right-s)
            corr=g-constants[i]/h[i]
            target=[(a,d,b+corr,v,x) for a,d,b,v,x in site]
            value,t,level=signed_infimum(target,price[i],s,TOL/(2*m))
            factor[left,s,right]=value+g*s*u[i]
            count+=1
            splits+=t
            depth=max(depth,level)
        factors.append(factor)
    return factors,sum(parts),count,splits,depth


def dp(factors):
    """Minimize the sum of consecutive triple factors by retaining two signs."""
    state={(0,s):F(0) for s in (-1,1)}
    for factor in factors:
        new={}
        for (l,s,r),cost in factor.items():
            value=state[l,s]+cost
            if (s,r) not in new or value<new[s,r]:
                new[s,r]=value
        state=new
    return min(state.values())


def verify_path(doc):
    if 'x_signed' in doc:
        doc=dict(doc,x=doc['x_signed'])
    factors,upper,count,splits,depth=path_factors(doc)
    lower=dp(factors)
    need(lower<=upper,'lower bound exceeds primal')
    return dict(case=doc['case'],factors=count,splits=splits,max_depth=depth,
                lower=display(lower,False),upper=display(upper),gap_upper=display(upper-lower),
                status='certified' if upper-lower<=TOL else 'inconclusive')


def main():
    rows=[]
    for path in sorted((ROOT/'proofs').glob('*.json')):
        doc=json.loads(path.read_text())
        if 'x_signed' in doc:
            row=verify_path(doc)
            print(row,flush=True)
            rows.append(row)
    need(len(rows)==3,'expected three signed controls')
    with (ROOT/'signed.csv').open('w',newline='') as fp:
        out=csv.DictWriter(fp,fieldnames=rows[0].keys())
        out.writeheader()
        out.writerows(rows)


if __name__=='__main__':
    main()
