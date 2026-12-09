"""Independent randomized acquisition and exact one-sided binomial test."""
import argparse,csv,json,secrets
from pathlib import Path
from acquisition import digest,load_register
from design_max import IDS,certificate,power_certificate,binomial_cdf

def freeze(schedule,plan_path):
    certificate();n,k,p0,p1,_,_=power_certificate();reg=load_register()
    # Draw each preparation independently with OS-provided randomness. Keep
    # future assignments inaccessible to the apparatus until each trial.
    with open(schedule,'x',newline='') as f:
        w=csv.writer(f);w.writerow(['attempt','preparation','circuit','circuit_sha256'])
        for a in range(n):
            i=IDS[secrets.randbelow(4)];r=reg[9,i];w.writerow([a,i,r['circuit'],r['sha256']])
    p={'attempts':n,'maximum_positive_scores':k,'null_probability_lower':str(p0),'alternative_probability_upper':str(p1),'schedule_sha256':digest(schedule)}
    with open(plan_path,'x') as f:json.dump(p,f,indent=2)
    return digest(plan_path)

def analyze(p,schedule,shots):
    certificate();n,k,p0,p1,_,_=power_certificate();reg=load_register()
    if p!={'attempts':n,'maximum_positive_scores':k,'null_probability_lower':str(p0),'alternative_probability_upper':str(p1),'schedule_sha256':digest(schedule)}:raise ValueError('Frozen plan mismatch')
    positive=rejected=0;it=iter(shots)
    with open(schedule,newline='') as f:
        assignments=list(csv.DictReader(f))
    if len(assignments)!=n:raise ValueError('Incorrect schedule length')
    for a,z in enumerate(assignments):
        i=int(z['preparation']);r=next(it,None)
        if i not in IDS or int(z['attempt'])!=a or z['circuit']!=reg[9,i]['circuit'] or z['circuit_sha256']!=reg[9,i]['sha256']:raise ValueError('Invalid assignment')
        if r is None or int(r['attempt'])!=a or int(r['preparation'])!=i or r['circuit_sha256']!=z['circuit_sha256']:raise ValueError('Missing or mismatched attempt')
        if r['accepted']=='0':positive+=1;rejected+=1
        elif r['accepted']=='1':
            bits=r['bits_q0_to_q7']
            if len(bits)!=8 or set(bits)-set('01'):raise ValueError('Invalid bitstring')
            positive+=int(bits[2]=='0')
        else:raise ValueError('Invalid acceptance flag')
    if next(it,None) is not None:raise ValueError('Extra attempt')
    return {'attempts':n,'positive_upper_completed':positive,'rejected':rejected,'p_value_upper':float(binomial_cdf(n,positive,p0)),'reject_permutation_null':positive<=k}

def main():
    a=argparse.ArgumentParser(description=__doc__);s=a.add_subparsers(dest='command',required=True)
    f=s.add_parser('freeze');f.add_argument('schedule');f.add_argument('plan')
    z=s.add_parser('analyze');z.add_argument('schedule');z.add_argument('plan');z.add_argument('counts');z.add_argument('--plan-sha256',required=True)
    o=a.parse_args()
    if o.command=='freeze':print(freeze(o.schedule,o.plan));return
    if digest(o.plan)!=o.plan_sha256:raise ValueError('Plan digest mismatch')
    with open(o.counts,newline='') as f:print(json.dumps(analyze(json.loads(Path(o.plan).read_text()),o.schedule,csv.DictReader(f)),indent=2))
if __name__=='__main__':main()
