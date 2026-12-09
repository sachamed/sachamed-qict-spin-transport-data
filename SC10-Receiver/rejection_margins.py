"""Uniform rejection sensitivity of the fixed site-labelled binary receiver."""
import csv
from pathlib import Path
import numpy as np
from scipy.optimize import brentq
R=Path(__file__).resolve().parent
rows=list(csv.DictReader((R/'receiver-trajectories.csv').open()))
threshold=.01
result=[]
for t in range(4):
    a=np.array([float(x['TV']) for x in rows if int(x['cycle'])==t])
    assert len(a)==20
    A=float(a.mean())
    if t==2:
        delta=brentq(lambda d:np.maximum(0,(1-d)*a-d).mean()-threshold,0,1)
        relation='above'
    else:
        delta=(threshold-A)/(1-A)
        relation='below'
    result.append(dict(cycle=t,conditional_TV=A,target=relation,limiting_rejection=delta))
with (R/'rejection-margins.csv').open('w',newline='') as f:
    w=csv.DictWriter(f,fieldnames=result[0]);w.writeheader();w.writerows(result)
assert min(x['limiting_rejection'] for x in result)>.0062799
print('Uniform rejection tolerance for first crossing and loss:',min(x['limiting_rejection'] for x in result))
