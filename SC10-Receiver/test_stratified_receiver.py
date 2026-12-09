"""Exact completion and acquisition checks for weighted binary receivers."""
from fractions import Fraction as F
from itertools import product
from stratified_receiver import evaluate,weights
q=weights([dict(site=4,preparation=i,numerator=n,denominator=4) for i,n in enumerate([1,1,-1,-1])])
rows=[dict(site=4,depth=t,preparation=i,plus=a,minus=b,reject=r) for t in (0,1) for i,(a,b,r) in enumerate([(49000,49000,2000)]*4 if t==0 else [(75000,20000,5000)]*2+[(20000,75000,5000)]*2)]
plan=[dict(site=r['site'],depth=r['depth'],preparation=r['preparation'],attempts=100000) for r in rows]
out,agg=evaluate(rows,q,[0,1],plan=plan)
assert agg[0]['tv_upper']<.05 and agg[1]['tv_lower']>.05
for t in (0,1):
    r=out[t]; xs=[x for x in rows if x['depth']==t]
    vals=[sum(q[4][i]*F(x['plus']-x['minus']+s*x['reject'],100000) for i,(x,s) in enumerate(zip(xs,signs))) for signs in product((-1,1),repeat=4)]
    assert abs(float(min(vals))-(r['accepted_signed']-r['missing_radius']))<1e-14
    assert abs(float(max(vals))-(r['accepted_signed']+r['missing_radius']))<1e-14
for bad in (rows[:-1],rows+[rows[0]], [dict(r,plus=-1) if i==0 else r for i,r in enumerate(rows)]):
    try: evaluate(bad,q,[0,1],plan=plan)
    except ValueError: pass
    else: raise AssertionError('Invalid acquisition accepted')
try: evaluate(rows,q,[0,1],plan=[dict(r,attempts=99999) for r in plan])
except ValueError: pass
else: raise AssertionError('Count mismatch accepted')
print('Stratified receiver: exact completion endpoints, simultaneous grid crossing and four invalid-input tests passed.')
