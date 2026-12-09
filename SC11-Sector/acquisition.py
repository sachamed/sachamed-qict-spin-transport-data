"""Precommitted fixed-charge correlation test; all attempted shots enter the analysis."""
import argparse,csv,hashlib,json,math,random
from pathlib import Path
R=Path(__file__).parent

def digest(path):return hashlib.sha256(Path(path).read_bytes()).hexdigest()
def load_register():
    reg={(int(x['depth']),int(x['preparation'])):x for x in csv.DictReader((R/'circuit-register.csv').open())}
    if len(reg)!=280:raise ValueError('Incomplete circuit register')
    for r in reg.values():
        if digest(R/'circuits'/r['circuit'])!=r['sha256']:raise ValueError('Circuit digest mismatch')
    return reg

def plan(n,seed,bias,alpha):
    if n<=0 or not 0<=bias<1 or not 0<alpha<1:raise ValueError('Invalid design')
    return dict(attempts=n,seed=seed,depth=9,receiver=2,input=4,bias=bias,alpha=alpha,register_sha256=digest(R/'circuit-register.csv'))

def assignments(p):
    rng=random.Random(p['seed']);return (rng.randrange(70) for _ in range(p['attempts']))

def analyze(p,rows,reg):
    if p['register_sha256']!=digest(R/'circuit-register.csv') or (p['depth'],p['receiver'],p['input'])!=(9,2,4):raise ValueError('Invalid frozen design')
    if p['attempts']<=0 or not 0<=p['bias']<1 or not 0<p['alpha']<1:raise ValueError('Invalid confidence parameters')
    low=high=rejects=0;it=iter(rows)
    for k,n in enumerate(assignments(p)):
        r=next(it,None);z=reg[9,n]
        if r is None or int(r['attempt'])!=k or int(r['preparation'])!=n or r['circuit_sha256']!=z['sha256']:raise ValueError('Missing or mismatched attempted shot')
        if r['accepted'] not in ('0','1'):raise ValueError('Invalid acceptance flag')
        bits=r['bits_q0_to_q7']
        if r['accepted']=='0':
            # Worst-case completion for an unobserved receiver outcome.
            rejects+=1;low-=1;high+=1
        else:
            if len(bits)!=8 or set(bits)-set('01'):raise ValueError('Invalid bitstring')
            val=(1-2*int(z['bits_q0_to_q7'][4]))*(1-2*int(bits[2]));low+=val;high+=val
    if next(it,None) is not None:raise ValueError('Extra attempt')
    N=p['attempts'];rad=math.sqrt(2*math.log(1/p['alpha'])/N)+p['bias'];upper=min(1.,high/N+rad)
    return dict(attempts=N,rejects=rejects,completion_lower=low/N,completion_upper=high/N,one_sided_upper=upper,classical_floor=-1/7,reject_permutation_null=upper<-1/7)

def main():
    a=argparse.ArgumentParser(description=__doc__);sp=a.add_subparsers(dest='command',required=True)
    c=sp.add_parser('plan');c.add_argument('output');c.add_argument('--attempts',type=int,required=True);c.add_argument('--seed',type=int,required=True);c.add_argument('--bias',type=float,required=True);c.add_argument('--alpha',type=float,default=2.87e-7)
    c=sp.add_parser('analyze');c.add_argument('plan');c.add_argument('counts');c.add_argument('--plan-sha256',required=True)
    c=sp.add_parser('schedule');c.add_argument('plan');c.add_argument('--plan-sha256',required=True)
    opt=a.parse_args();reg=load_register()
    if opt.command=='plan':
        p=plan(opt.attempts,opt.seed,opt.bias,opt.alpha);Path(opt.output).write_text(json.dumps(p,indent=2)+'\n');print(digest(opt.output));return
    if digest(opt.plan)!=opt.plan_sha256:raise ValueError('Frozen plan digest mismatch')
    p=json.loads(Path(opt.plan).read_text())
    if opt.command=='schedule':
        import sys
        w=csv.writer(sys.stdout);w.writerow(['attempt','preparation','circuit','circuit_sha256'])
        for k,n in enumerate(assignments(p)):w.writerow([k,n,reg[9,n]['circuit'],reg[9,n]['sha256']])
    else:
        with open(opt.counts,newline='') as f:print(json.dumps(analyze(p,csv.DictReader(f),reg),indent=2))
if __name__=='__main__':main()
