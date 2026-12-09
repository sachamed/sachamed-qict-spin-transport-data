"""OpenQASM circuit generation and independent gate-level validation."""
import csv,math,hashlib,re
from pathlib import Path
from fractions import Fraction as F
import numpy as np
from exchange_circuit import circuit
R=Path(__file__).parent;N=256;st=np.arange(N)
def sim(qasm):
 v=np.zeros(N,complex);v[0]=1
 for l in qasm.splitlines():
  if l.startswith(('OPENQASM','include','qreg','creg','barrier','measure')):continue
  qs=list(map(int,re.findall(r'q\[(\d+)\]',l)));name=l.split()[0];i=qs[0];sw=st^(1<<i)
  if name=='x':v=v[sw]
  elif name=='h':v=(v[st&~(1<<i)]+(1-2*((st>>i)&1))*v[st|(1<<i)])/np.sqrt(2)
  elif name=='s':v=v*(1j)**((st>>i)&1)
  elif name=='sdg':v=v*(-1j)**((st>>i)&1)
  elif name.startswith('rz('):v=v*np.exp(-.5j*float(name[3:-1])*(1-2*((st>>i)&1)))
  elif name=='cx':v=v[st^(((st>>i)&1)<<qs[1])]
  else:raise ValueError(l)
 return v

if __name__=='__main__':
    out=R/'circuits';out.mkdir(exist_ok=True)
    preps=list(csv.DictReader((R/'fixed-charge-preparations.csv').open()))
    refs={int(r['layer']):r for r in csv.DictReader((R/'sector-minima.csv').open()) if r['charge']=='4'}
    rows=[]; err=0.
    for k in (0,8,9,10):
        i,j=(2,4) if k==0 else (int(refs[k]['receiver']),int(refs[k]['input']))
        scores=[]
        for n,r in enumerate(preps):
            s=r['bits_q0_to_q7']; name=f'p{n:02d}-layer{k:02d}.qasm';txt=circuit(s,math.pi/3,k);(out/name).write_text(txt);v=sim(txt);p=abs(v)**2
            assert abs(p.sum()-1)<1e-12 and sum(p[x] for x in range(256) if x.bit_count()!=4)<1e-12
            z=1-2*((st>>i)&1);mean=float(p@z);initial=1-2*int(s[j]);scores.append(initial*mean)
            if k==9:assert abs(mean-float(F(r['ideal_final_Z2'])))<1e-12
            rows.append([k,n,s,i,j,name,hashlib.sha256(txt.encode()).hexdigest(),mean])
        target=(8*(i==j)-1)/7 if k==0 else float(F(refs[k]['min_C']))
        err=max(err,abs(np.mean(scores)-target))
    assert err<1e-12
    with (R/'circuit-register.csv').open('w',newline='') as f:
        w=csv.writer(f);w.writerow(['depth','preparation','bits_q0_to_q7','receiver','input','circuit','sha256','ideal_receiver_mean']);w.writerows(rows)
    print(len(rows),'circuits independently simulated, maximum sector-correlation discrepancy',err)
