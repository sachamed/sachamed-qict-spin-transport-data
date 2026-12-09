"""Exact optimal preparation law for the depth-nine binary receiver.
The primal and four-point dual certificate need only rational arithmetic.
"""
import csv, math
from fractions import Fraction as F
from pathlib import Path
R=Path(__file__).resolve().parent
IDS=(1,32,50,58)
P=tuple(F(x,2199023255552) for x in (266259706722,196404452862,245202894092,218953592052,27143002251,263810825244,729140995386,252107786943))
D=F(198490028967,1099511627776)
def certificate():
    rows=list(csv.DictReader((R/'fixed-charge-preparations.csv').open()))
    assert len(rows)==70 and len({r['bits_q0_to_q7'] for r in rows})==70
    s=[tuple(1-2*int(c) for c in r['bits_q0_to_q7']) for r in rows]
    f=[F(r['ideal_final_Z2']) for r in rows]
    assert all(len(x)==8 and sum(x)==0 for x in s)
    assert min(P)>=0 and sum(P)==1
    assert max(abs(sum(a*b for a,b in zip(P,x))-y) for x,y in zip(s,f))==D
    assert all(sum(s[i][j] for i in IDS)==0 for j in range(8))
    assert -sum(f[i] for i in IDS)/4==D
    return rows

def binomial_cdf(n,k,p):
    """Exact binomial CDF for rational p, using integer numerators."""
    if k<0:return F(0)
    if k>=n:return F(1)
    a,b=p.numerator,p.denominator;c=b-a
    if a==0:return F(1)
    if c==0:return F(0)
    term=c**n;total=term
    for j in range(k):
        term,rem=divmod(term*(n-j)*a,(j+1)*c)
        assert rem==0
        total+=term
    return F(total,b**n)

def power_certificate():
    n,k=1805,794
    p0=F(499,1000);p1=F(421,1000)
    v,b,delta=F(9,10),F(2,1000),F(1,1000)
    assert (1-v*D+b+2*delta)/2<=p1
    alpha=binomial_cdf(n,k,p0);power=binomial_cdf(n,k,p1)
    assert alpha<=F(287,10**9) and power>=F(95,100)
    return n,k,p0,p1,alpha,power

def ensemble_check():
    # KL chain-rule upper bound, tested by exact squared TV comparisons.
    from math import comb
    checks=0
    for N in range(2,25):
        for q in range(1,N):
            p=F(q,N)
            for l in range(1,N+1):
                # Hypergeometric and binomial count laws; conditional sequences uniform.
                tv=sum(abs((F(comb(q,k)*comb(N-q,l-k),comb(N,l)) if k<=q and l-k<=N-q else F(0))-comb(l,k)*p**k*(1-p)**(l-k)) for k in range(l+1))/2
                bound=sum(F(j,(N-1)*(N-j)) for j in range(l))
                assert 2*tv*tv<=bound
                checks+=1
    return checks

def main():
    rows=certificate();n,k,p0,p1,a,power=power_certificate()
    with (R/'four-preparation-design.csv').open('w',newline='') as out:
        w=csv.writer(out);w.writerow(['preparation','bits_q0_to_q7','probability','ideal_final_Z2']);w.writerows((i,rows[i]['bits_q0_to_q7'],'1/4',rows[i]['ideal_final_Z2']) for i in IDS)
    with (R/'four-preparation-primal.csv').open('w',newline='') as out:
        w=csv.writer(out);w.writerow(['input','permutation_marginal']);w.writerows(enumerate(P))
    with (R/'four-preparation-power.csv').open('w',newline='') as out:
        w=csv.writer(out);w.writerow(['attempts','maximum_positive_scores','null_probability_lower','alternative_probability_upper','type_I_upper','power_lower']);w.writerow([n,k,p0,p1,float(a),float(power)])
    print('Exact design gap',D,float(D),'binomial',n,k,float(a),float(power),'finite ensemble tests',ensemble_check())
if __name__=='__main__':main()
