"""Independent dense-circuit and exact ensemble-balance verification."""
from pathlib import Path
from fractions import Fraction
from collections import defaultdict
import csv,itertools,pickle,sys
import numpy as np
R=Path(__file__).resolve().parent

def main(data):
 d=pickle.load(open(Path(data)/'Delta=1_mu=0.0.pickle','rb')); z=np.asarray(d['Z']); x=z[:,0,:].astype(int); n=len(x)
 # Dense propagation of all 256 computational-basis states with bit 0 at the left.
 theta=d['theta']; phi=d['phi']; G=np.array([[1,0,0,0],[0,np.cos(theta),-1j*np.sin(theta),0],[0,-1j*np.sin(theta),np.cos(theta),0],[0,0,0,np.exp(-1j*phi)]])
 U=np.eye(256,dtype=complex); states=np.arange(256); spin=1-2*((states>>4)&1); f=[spin.astype(float)]
 for layer in range(4):
  for a in range(layer%2,7,2):
   base=states[(states & ((1<<a)|(1<<(a+1))))==0]
   ids=base[:,None]+np.array([0,1<<a,1<<(a+1),(1<<a)+(1<<(a+1))]); U[ids,:]=np.einsum('ij,bjk->bik',G,U[ids,:])
  if layer%2: f.append(spin@abs(U)**2)
 assert np.max(abs(U.conj().T@U-np.eye(256)))<1e-12
 groups=defaultdict(dict)
 for row in csv.DictReader(open(R/'encoder-weights.csv')): groups[int(row['site'])][int(row['preparation'])]=Fraction(int(row['numerator']),int(row['denominator']))
 rr={int(row['site']):row for row in csv.DictReader(open(R/'cycle2-results.csv'))}; tr={(int(row['site']),int(row['cycle'])):row for row in csv.DictReader(open(R/'receiver-trajectories.csv'))}; err=0.; balance=0; preds=[]
 for j,rows in groups.items():
  q=[rows[i] for i in range(n)]; assert sum(q)==0 and sum(abs(v) for v in q)==1
  B=x[:,j-4:j+4]; ch=x.sum(1)
  # Check every equality directly, without using the LP matrix or rank reduction.
  for v in [np.ones(n,dtype=int),*x.T,*[(ch==v).astype(int) for v in sorted(set(ch))],*[B[:,a]*B[:,b] for a,b in itertools.combinations(range(8),2)]]:
   assert sum(w*int(vv) for w,vv in zip(q,v))==0; balance+=1
  q=np.array(list(map(float,q))); ii=((1-B)//2)@(1<<np.arange(8)); pred=[float(q@g[ii]) for g in f]; preds.append(pred)
  assert abs(pred[0])<1e-13 and abs(pred[1])<1e-13
  err=max(err,abs(pred[2]-float(rr[j]['ideal'])))
  for t in range(z.shape[1]):
   if (j,t) not in tr: continue
   mask=q!=0; y=z[mask,t,j]; a=np.maximum(q[mask],0); b=np.maximum(-q[mask],0)
   p=.5+a@y; m=.5+b@y
   assert abs(p-float(tr[j,t]['p_plus_up']))<1e-12 and abs(m-float(tr[j,t]['p_minus_up']))<1e-12
 assert len(groups)==20 and err<1e-12
 print('Exact balanced constraints',balance,'dense-circuit error',err,'ideal mean contrasts',np.mean(preds,axis=0),'verified receiver cells',len(tr))
if __name__=='__main__': main(sys.argv[1])
