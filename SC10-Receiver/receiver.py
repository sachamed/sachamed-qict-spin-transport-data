"""Balanced ensembles from published conditional single-spin means. No shot reconstruction."""
from pathlib import Path
import csv, pickle, sys, itertools, hashlib
from fractions import Fraction
import numpy as np
from scipy.optimize import linprog
from sympy import Matrix
ROOT=Path(__file__).resolve().parent

def save(name, rows):
    with (ROOT/name).open('w',newline='') as out:
        w=csv.DictWriter(out,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)

def main(data, design):
    path=Path(data)/'Delta=1_mu=0.0.pickle'
    d=pickle.load(path.open('rb')); z=np.asarray(d['Z']); x=z[:,0,:].astype(int); n=len(x)
    assert z.shape==(218,41,46) and np.all(abs(x)==1)
    f=np.array([float(r['ideal_response']) for r in csv.DictReader(open(Path(design)/'witness-design.csv'))]); assert len(f)==256
    # Match all first moments, all pairs in the two-cycle causal cone, and total-charge distribution.
    charge=x.sum(axis=1); C=np.c_[np.ones(n,dtype=int), x, *[(charge==q).astype(int) for q in sorted(set(charge))]]
    weights=[]; results=[]; traj=[]; constraints=[]
    for j in range(4,44,2):
        B=x[:,j-4:j+4]; A=np.c_[C,*[B[:,i]*B[:,k] for i,k in itertools.combinations(range(8),2)]]; AT=A.T
        # Remove dependent constraints for the LP and exact solve.
        ind=list(Matrix(AT.T.tolist()).rref()[1]); D=AT[ind]; rank=len(ind)
        ideal=f[((1-B)//2)@(1<<np.arange(8))]
        fit=linprog(-ideal,A_eq=D,b_eq=np.zeros(rank),bounds=(-1,1),method='highs'); assert fit.success
        # Rationalize the free variables of the LP vertex; bound-active coordinates are integers.
        free=np.flatnonzero(np.abs(fit.x)<1-1e-7); fixed=np.flatnonzero(np.abs(fit.x)>=1-1e-7)
        h=np.empty(n,dtype=object); h[fixed]=np.sign(fit.x[fixed]).astype(int).astype(object)
        if len(free):
            sol=Matrix(D[:,free].tolist()).gauss_jordan_solve(Matrix((-D[:,fixed]@np.asarray(h[fixed],dtype=int)).tolist()))[0]
            assert not any(v.free_symbols for v in sol)
            h[free]=[Fraction(int(v.p),int(v.q)) for v in sol]
        assert all(abs(v)<=1 for v in h) and all(v==0 for v in AT.astype(object)@h)
        norm=sum(abs(v) for v in h); assert norm>0
        q=[Fraction(v)/norm for v in h]; assert sum(q)==0 and sum(abs(v) for v in q)==1
        qn=np.array([float(v) for v in q]); pos=2*np.maximum(qn,0); neg=2*np.maximum(-qn,0)
        assert np.isclose(pos.sum(),1) and np.isclose(neg.sum(),1)
        pred=float(qn@ideal); assert abs(float(np.array(h,dtype=float)@ideal)+fit.fun)<1e-6
        for i,v in enumerate(q): weights.append(dict(site=j,preparation=i,numerator=v.numerator,denominator=v.denominator))
        constraints.append(dict(site=j,rank=rank,constraints=len(AT),exact_max_residual=0,positive_support=sum(v>0 for v in q),negative_support=sum(v<0 for v in q),ideal_cycle2=pred))
        for t in range(z.shape[1]):
            y=z[:,t,j]; mask=qn!=0
            if not np.all(np.isfinite(y[mask])): continue
            assert np.max(abs(y[mask]))<=1+1e-12
            m1=float(pos[mask]@y[mask]); m0=float(neg[mask]@y[mask]); w=(m1-m0)/2
            traj.append(dict(site=j,cycle=t,p_plus_up=(1+m1)/2,p_minus_up=(1+m0)/2,signed_contrast=w,TV=abs(w)))
            if t==2: results.append(dict(site=j,ideal=pred,observed=w,TV=abs(w),max_mean_error_for_sign=abs(w),max_uniform_rejection_for_sign=abs(w)/2))
    save('encoder-weights.csv',weights);save('encoder-constraints.csv',constraints);save('cycle2-results.csv',results);save('receiver-trajectories.csv',traj)
    agg=[]
    for t in sorted({r['cycle'] for r in traj}):
        rr=[r for r in traj if r['cycle']==t]
        if len(rr)!=20: continue
        vals=np.array([r['signed_contrast'] for r in rr]); agg.append(dict(cycle=t,mean_signed=float(vals.mean()),mean_TV=float(abs(vals).mean()),positive_sites=int(sum(vals>1e-12)),min_signed=float(vals.min()),max_signed=float(vals.max())))
    save('aggregate-trajectories.csv',agg)
    print('sha256',hashlib.sha256(path.read_bytes()).hexdigest()); print('cycle2',np.mean([r['ideal'] for r in results]),np.mean([r['observed'] for r in results]),sum(r['observed']>0 for r in results));print('trajectory',agg[:7])
if __name__=='__main__': main(*sys.argv[1:])
