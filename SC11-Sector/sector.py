"""Exact charge-resolved transport and experimental design for the eight-spin exchange circuit."""
from pathlib import Path
from fractions import Fraction as F
import csv, math
import numpy as np
R=Path(__file__).parent
N=8; K=12

def write(name,fields,rows):
    with (R/name).open('w',newline='') as f:
        w=csv.writer(f);w.writerow(fields);w.writerows(rows)

def exact():
    allrows=[]; summaries=[]; eff={}; cond=[]
    for q in range(1,N):
        st=np.array([v for v in range(2**N) if v.bit_count()==q]); idx={v:i for i,v in enumerate(st)}; Z=1-2*((st[:,None]>>np.arange(N))&1)
        A=np.eye(len(st),dtype=object);B=np.zeros_like(A);g=0
        a=1-F(4*q*(N-q),N*(N-1));m=1-F(2*q,N)
        for k in range(1,K+1):
            for i in range((k-1)%2,N-1,2):
                j=i+1;sw=np.array([idx[v^((((v>>i)^(v>>j))&1)*((1<<i)|(1<<j)))] for v in st]);A,B=A+3*B[sw],B-A[sw];g+=1
            prob=A*A+3*B*B; den=4**g
            assert all(v==den for v in prob.sum(axis=0)) and all(v==den for v in prob.sum(axis=1))
            mat=Z.T@prob@Z; C=[[F(int(mat[i,j]),len(st)*den) for j in range(N)] for i in range(N)]; P=[[(x-a)/(1-a) for x in row] for row in C]
            assert all(sum(row)==1 for row in P) and all(sum(P[i][j] for i in range(N))==1 for j in range(N))
            best=min((P[i][j],i,j) for i in range(N) for j in range(N)); p,i,j=best; neg=sum(x<0 for row in P for x in row); gap=max(F(0),a-C[i][j]); rowmass=max(sum(max(F(0),-x) for x in row) for row in P)
            summaries.append([q,k,a,i,j,C[i][j],p,neg,gap,rowmass,float(gap)])
            for i in range(N):
                for j in range(N):
                    eff[q,k,i,j]=P[i][j];allrows.append([q,k,i,j,C[i][j],P[i][j]])
            if q==4 and k==9:
                # Fixed observable pair, zero-based site indices.
                f=Z.T@prob
                for l,v in enumerate(st):cond.append([format(int(v),'08b')[::-1],int(Z[l,4]),F(int(f[2,l]),den)])
    # Product-ensemble covariance decomposes with binomial(N-2,q-1) weights.
    for k in range(1,K+1):
        for i in range(N):
            for j in range(N):
                full=sum(F(math.comb(N-2,q-1),2**(N-2))*eff[q,k,i,j] for q in range(1,N))
                # independently generated archived full-space certificate
                assert full==G[k,i,j]
    write('sector-correlations.csv',['charge','layer','receiver','input','C','effective_P'],allrows)
    write('sector-minima.csv',['charge','layer','classical_floor','receiver','input','min_C','min_effective_P','negative_entries','gap','max_negative_row_mass','gap_decimal'],summaries)
    write('fixed-charge-preparations.csv',['bits_q0_to_q7','initial_Z4','ideal_final_Z2'],cond)
    target=eff[4,9,2,4];assert target==F(-7848764847,343597383680)
    C=F(8,7)*target-F(1,7);gap=-F(1,7)-C
    print('exact sector witness',C,float(C),'effective',target,float(target),'gap',float(gap))
    print('maximum gap over all sectors and layers',max(summaries,key=lambda r:r[-1]))
    return gap

def design(gap):
    alpha=2.87e-7; beta=.05; rows=[]
    # Independent uniform charge-four preparation per attempt; X=Z4(initial)*Z2(final).
    # The physical gap is conservatively shrunk by visibility; b bounds additional systematic bias.
    # A single precommitted one-sided witness: reject if sample_mean + b + sqrt(2 log(1/alpha)/n) < -1/7.
    for v in (1,.9,.8,.7):
        for b in (0,.002,.005):
            for reject in (0,.001,.005):
                # Bias may shift the physical mean and also enters the upper confidence endpoint.
                # Worst-case completion adds at most twice the missing fraction.
                margin=v*float(gap)-2*b-2*reject
                n=math.ceil((math.sqrt(2*math.log(1/alpha))+math.sqrt(2*math.log(1/beta)))**2/margin**2) if margin>0 else 'unresolved'
                rows.append([v,b,reject,margin,n,alpha,1-beta])
    write('witness-power.csv',['gap_retention','absolute_bias_bound','rejection_probability_upper','decision_margin','attempts','alpha','power_at_least'],rows)

if __name__=='__main__':
    G={(int(r['layer']),int(r['row']),int(r['column'])):F(r['G']) for r in csv.DictReader((R/'transport-exact.csv').open())}
    design(exact())
