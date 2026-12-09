"""Weighted binary receiver bounds from preparation-resolved attempted counts.
CSV columns: site,depth,preparation,plus,minus,reject (Z=+1,-1,unobserved).
The fixed encoder weights are the exact rational entries of encoder-weights.csv.
Independent attempts within and across preparation strata at each site/depth;
shared shots across sites are allowed by the simultaneous union bound.
"""
import argparse, csv, hashlib, json, math
from collections import defaultdict
from fractions import Fraction
from pathlib import Path
from first_passage import first_passage,describe


def weights(rows):
    result=defaultdict(dict)
    for r in rows:
        j,i=int(r['site']),int(r['preparation'])
        if i in result[j]: raise ValueError('Duplicate encoder entry')
        result[j][i]=Fraction(int(r['numerator']),int(r['denominator']))
    if not result: raise ValueError('Empty encoder')
    for j,w in result.items():
        if sum(w.values())!=0 or sum(map(abs,w.values()))!=1:
            raise ValueError(f'Invalid encoder normalization at site {j}')
    return {j:{i:q for i,q in w.items() if q} for j,w in result.items()}


def evaluate(rows, encoder, depths, alpha=.05, bias=0., plan=None):
    if not 0<alpha<1 or not 0<=bias<=1: raise ValueError('Invalid confidence parameters')
    depths=list(depths)
    if not depths or depths!=sorted(set(depths)) or depths[0]<0: raise ValueError('Invalid depth grid')
    expected={(j,t,i) for j,w in encoder.items() for t in depths for i in w}
    data={}
    for r in rows:
        key=tuple(int(r[x]) for x in ('site','depth','preparation'))
        if key in data: raise ValueError('Duplicate count stratum')
        c=tuple(int(r[x]) for x in ('plus','minus','reject'))
        if min(c)<0 or sum(c)<=0: raise ValueError('Invalid counts')
        if key not in expected: raise ValueError('Unexpected count stratum')
        data[key]=c
    if set(data)!=expected: raise ValueError('Incomplete encoder/depth grid')
    if plan is not None:
        frozen={tuple(int(r[x]) for x in ('site','depth','preparation')):int(r['attempts']) for r in plan}
        if len(frozen)!=len(plan) or frozen!={k:sum(v) for k,v in data.items()}: raise ValueError('Attempt counts differ from committed plan')
    M=len(encoder)*len(depths); result=[]
    for t in depths:
        for j,w in sorted(encoder.items()):
            center=Fraction(0); missing=Fraction(0); variance=Fraction(0)
            for i,q in w.items():
                a,b,r=data[j,t,i]; n=a+b+r
                center+=q*Fraction(a-b,n); missing+=abs(q)*Fraction(r,n); variance+=q*q/n
            # Two one-sided errors, jointly for every site and depth.
            e=math.sqrt(2*float(variance)*math.log(2*M/alpha))+bias
            l=max(-1.,float(center-missing)-e); u=min(1.,float(center+missing)+e)
            result.append(dict(site=j,depth=t,accepted_signed=float(center),missing_radius=float(missing),confidence_radius=e,signed_lower=l,signed_upper=u,tv_lower=max(0.,l,-u),tv_upper=max(abs(l),abs(u))))
    aggregate=[]
    for t in depths:
        s=[r for r in result if r['depth']==t]; n=len(s)
        aggregate.append(dict(depth=t,tv_lower=sum(r['tv_lower'] for r in s)/n,tv_upper=sum(r['tv_upper'] for r in s)/n))
    return result,aggregate


def main():
    p=argparse.ArgumentParser(description=__doc__); p.add_argument('counts');p.add_argument('plan');p.add_argument('--plan-sha256',required=True);p.add_argument('--weights',default=str(Path(__file__).with_name('encoder-weights.csv')));p.add_argument('--output',required=True)
    a=p.parse_args(); payload=Path(a.plan).read_bytes()
    if hashlib.sha256(payload).hexdigest()!=a.plan_sha256: raise ValueError('Plan digest mismatch')
    plan=json.loads(payload); wp=Path(a.weights)
    if hashlib.sha256(wp.read_bytes()).hexdigest()!=plan['weights_sha256']: raise ValueError('Encoder digest mismatch')
    threshold=float(plan['threshold'])
    if not 0<threshold<1: raise ValueError('Invalid threshold')
    with wp.open(newline='') as f: enc=weights(csv.DictReader(f))
    with open(a.counts,newline='') as f: rows,agg=evaluate(csv.DictReader(f),enc,plan['depths'],float(plan['alpha']),float(plan['bias']),plan['groups'])
    for file,rr in [(Path(a.output),rows),(Path(a.output+'.aggregate.csv'),agg)]:
        with file.open('w',newline='') as f: w=csv.DictWriter(f,fieldnames=list(rr[0]));w.writeheader();w.writerows(rr)
    interval=first_passage([r['depth'] for r in agg],[r['tv_lower'] for r in agg],[r['tv_upper'] for r in agg],threshold)
    print(describe(interval))

if __name__=='__main__': main()
