"""Refined exact rational threshold choices using the mean translation length."""
import csv,math
from fractions import Fraction as F
from pathlib import Path
import sympy as s
R=Path(__file__).resolve().parent
x,d=s.symbols('x d',real=True);phi=1-10*x**3+15*x**4-6*x**5
f=(x+1)**2*(1-phi);g=(x+d)**2*phi
I=[s.integrate(s.diff(f,x,k)**2,(x,0,1))+s.integrate(s.diff(x*x,x,k)**2,(x,2,d))+s.integrate(s.diff(g,x,k)**2,(x,0,1)) for k in range(3)]
Mf=F(2644,1000)
def ceil_sqrt(q):
    n=math.isqrt(q.numerator//q.denominator);return n if n*n==q else n+1
rows=[]
for p in map(F,('1/10','1/5','3/10','2/5')):
    chi=p*(1-p);mz=F(1,2)-p;ds=8*mz*mz*chi/(8*mz*mz+3);cx=1/chi
    best=None
    for U in range(1,61):
        D=34*U+2;m=(ds*U*U-chi*Mf)/(4*chi)
        if m<=0:continue
        I2,Ip,Ipp=[F(v.subs(d,D)) for v in I]
        Q=F(101,100)*I2;M=ceil_sqrt((Ip+Ipp)/2)
        for a in range(1,10):
            eps=min(F(1),F(a,10)*2*m/M);loss=eps*M/2
            for b in range(1,10):
                target=F(b,10)*(m-loss)
                h=1
                while cx*Q/eps*F(3,8)**(2*h)>=target**2:h+=1
                A=ceil_sqrt(Q*h);kappa=(m-loss-target)/(4*A)
                assert A*A>=Q*h and cx*Q/eps*F(3,8)**(2*h)<target**2
                row=[p,U,D,m,Q,M,eps,loss,target,h,A,kappa]
                if best is None or kappa>best[-1]:best=row
    rows.append(best)
fields=['p','U','D','m','Q','Mprime_upper','epsilon','translation_loss','clipping_error_upper','h','A','kappa_choice']
with (R/'thermal-refined-rational.csv').open('w',newline='') as f:
    w=csv.writer(f);w.writerow(fields);w.writerows(rows)
with (R/'thermal-refined.csv').open('w',newline='') as f:
    w=csv.writer(f);w.writerow(fields);w.writerows([[float(v) if isinstance(v,F) else v for v in row] for row in rows])
print('Refined thermal thresholds:',[(float(r[0]),float(r[-1])) for r in rows])
