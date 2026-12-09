"""Synthetic fixtures for mathematical and software validation only."""
import numpy as np
from scipy.optimize import linprog
from shot_bounds import bounds,analyze,check_plan
rng=np.random.default_rng(42)
# Verify the sharp lower identification bound against an independent LP.
for k in (2,3,5,8):
 for _ in range(25):
  u=rng.dirichlet(np.ones(k))*rng.random();v=rng.dirichlet(np.ones(k))*rng.random()
  I=np.eye(k); O=np.zeros((k,k));
  eq=np.array([np.r_[np.ones(k),np.zeros(2*k)],np.r_[np.zeros(k),np.ones(k),np.zeros(k)]])
  lp=linprog(np.r_[np.zeros(2*k),np.ones(k)/2],A_ub=np.block([[I,-I,-I],[-I,I,-I]]),b_ub=np.zeros(2*k),A_eq=eq,b_eq=[1,1],bounds=[(x,None) for x in u]+[(x,None) for x in v]+[(0,None)]*k,method='highs')
  assert lp.success and abs(lp.fun-bounds(u,v)[0])<1e-10
  # Convex TV maximum over the two completion simplices occurs at vertices.
  ref=max(.5*np.abs(u+(1-u.sum())*I[a]-v-(1-v.sum())*I[b]).sum() for a in range(k) for b in range(k))
  assert abs(ref-bounds(u,v)[1])<1e-10
rows=[dict(depth=0,message=m,outcome=o,count=c) for m,cs in [('+',[50000,50000]),('-',[50000,50000])] for o,c in zip(('0','1'),cs)]
rows += [dict(depth=1,message=m,outcome=o,count=c) for m,cs in [('+',[75000,20000,5000]),('-',[20000,75000,5000])] for o,c in zip(('0','1','reject'),cs)]
r=analyze(rows,['0','1'],.05,0.01);assert r[0]['confidence_upper']<.05 and r[1]['confidence_lower']>.05
print('100 independent LP comparisons and synthetic first-crossing test passed')

# Missing depths, incomplete attempts and mismatched groups cannot certify a crossing.
plan={'groups':[{'depth':t,'message':m,'attempts':100000} for t in (0,1) for m in ('+','-')]}
check_plan(rows,plan)
for invalid in ([x for x in rows if x['depth']==0],rows[:-1]):
    try: check_plan(invalid,plan)
    except ValueError: pass
    else: raise AssertionError('Incomplete acquisition accepted')
assert abs(bounds([.1,.2],[.3,.4])[1]-.5)<1e-12
print('100 sharp upper-bound vertex tests and incomplete-plan checks passed')
