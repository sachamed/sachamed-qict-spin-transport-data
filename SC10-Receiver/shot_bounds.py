"""Simultaneous receiver-TV intervals with a recorded rejection outcome.
Input CSV: depth,message,outcome,count. Message is + or -; outcome is an
observed receiver bitstring or 'reject' (unobserved receiver). Counts must
cover all attempted shots, and groups must be independent multinomial samples.
Calibration budgets are TV bounds for each complete distribution, not fitted
visibilities. Raw per-shot data can be aggregated only after checking metadata.
"""
import argparse,csv,math
from collections import defaultdict
import numpy as np
from first_passage import first_passage,describe

def bounds(u,v):
    # u,v are accepted subprobabilities on a common finite alphabet.
    u,v=np.asarray(u,dtype=float),np.asarray(v,dtype=float)
    if u.ndim!=1 or u.shape!=v.shape or not len(u) or not np.all(np.isfinite([u,v])) or np.any(u<0) or np.any(v<0) or max(u.sum(),v.sum())>1+1e-12:
        raise ValueError('Invalid accepted subprobabilities')
    if len(u)==1: return 0.,0.
    # Optimize over nonempty proper subsets: residual mass can be placed
    # entirely inside S for P and outside S for Q.
    d=v-u
    cost=float(np.minimum(u,v).sum())
    if np.all(d>0): cost+=float(d.min())
    elif np.all(d<0): cost+=float((-d).min())
    return max(0.,float(np.maximum(u,v).sum()-1)),max(0.,min(1.,1-cost))

def check_plan(rows,plan):
    """Check a previously frozen grid and attempted counts; no stopping rule inference."""
    expected={(int(x['depth']),x['message']):int(x['attempts']) for x in plan['groups']}
    if len(expected)!=len(plan['groups']) or any(k[0]<0 or k[1] not in ('+','-') or n<=0 for k,n in expected.items()):
        raise ValueError('Invalid acquisition plan')
    actual=defaultdict(int)
    for r in rows: actual[int(r['depth']),r['message']]+=int(r['count'])
    if dict(actual)!=expected: raise ValueError('Attempt counts or depth grid differ from the frozen plan')

def analyze(rows,alphabet,alpha=0.05,cal=0.):
    assert 0<alpha<1 and 0<=cal<=1
    g=defaultdict(lambda:defaultdict(int))
    for r in rows:
        t=int(r['depth']); m=r['message']; o=r['outcome']; n=int(r['count']); assert t>=0 and m in ('+','-') and (o in alphabet or o=='reject') and n>=0
        g[t,m][o]+=n
    depths=sorted({t for t,m in g}); assert depths and len(g)==2*len(depths)
    ans=[]; K=len(alphabet)+1
    for t in depths:
        p=[]; eps=[]; nums=[]
        for m in ('+','-'):
            N=sum(g[t,m].values()); assert N>0; nums.append(N)
            p.append(np.array([g[t,m][o]/N for o in alphabet]))
            # Union bound over subsets of the extended alphabet and both messages/depths.
            eps.append(min(1.,math.sqrt((K*math.log(2)+math.log(2*len(depths)/alpha))/(2*N))))
        lo,hi=bounds(*p); rad=sum(eps)+2*cal
        ans.append(dict(depth=t,n_plus=nums[0],n_minus=nums[1],acceptance_plus=float(p[0].sum()),acceptance_minus=float(p[1].sum()),identified_lower=lo,identified_upper=hi,confidence_lower=max(0,lo-rad),confidence_upper=min(1,hi+rad),sampling_radius=sum(eps),calibration_radius=2*cal))
    return ans

def main():
    ap=argparse.ArgumentParser(description=__doc__);ap.add_argument('counts');ap.add_argument('--width',type=int,required=True);ap.add_argument('--alpha',type=float,default=.05);ap.add_argument('--calibration-tv',type=float,default=0.);ap.add_argument('--threshold',type=float,default=.05);ap.add_argument('--plan');ap.add_argument('--plan-sha256');a=ap.parse_args();assert 1<=a.width<=16 and 0<a.threshold<1
    alphabet=[format(i,f'0{a.width}b') for i in range(2**a.width)]
    raw=list(csv.DictReader(open(a.counts)))
    if a.plan:
        import json,hashlib
        from pathlib import Path
        content=Path(a.plan).read_bytes()
        if not a.plan_sha256 or hashlib.sha256(content).hexdigest()!=a.plan_sha256: raise ValueError('Frozen plan hash mismatch')
        plan=json.loads(content)
        if (plan['width'],plan['alpha'],plan['calibration_tv'],plan['threshold'])!=(a.width,a.alpha,a.calibration_tv,a.threshold): raise ValueError('Analysis parameters differ from frozen plan')
        check_plan(raw,plan)
    rows=analyze(raw,alphabet,a.alpha,a.calibration_tv)
    w=csv.DictWriter(__import__('sys').stdout,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
    # This certifies first crossing only on the declared, completely sampled grid.
    if not a.plan:
        print('Exploratory intervals: supply a frozen plan and its hash for first-crossing certification.',file=__import__('sys').stderr); return
    interval=first_passage([r['depth'] for r in rows],[r['confidence_lower'] for r in rows],[r['confidence_upper'] for r in rows],a.threshold)
    print(describe(interval),file=__import__('sys').stderr)

if __name__=='__main__':main()
