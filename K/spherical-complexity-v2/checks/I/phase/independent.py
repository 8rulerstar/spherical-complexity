"""Direct stationarity and Parisi integrals, independent of interval cover/threshold proof."""
import csv, math
from pathlib import Path
from scipy.integrate import quad
from scipy.optimize import brentq
from mpmath import mp
root=Path(__file__).parent
mp.dps=44

def parisi_contact(p,c):
    # Recover the ground from the scalar Parisi Euler conditions. All integrals in
    # the final energy evaluation use the original primal functional.
    c=mp.mpf(c); d=1-c; A=2*c+p*d
    v=lambda x:2*c+p*(p-1)*d*x**(p-2)
    du=lambda x:2*c*x+p*d*x**(p-1)
    ef=lambda x:c*x*x+d*x**p
    def bis(f,a,b):
        a,b=mp.mpf(a),mp.mpf(b); fa=f(a)
        assert fa*f(b)<0
        for _ in range(109):
            m=(a+b)/2
            if f(m)*fa>0:a=m
            else:b=m
        return (a+b)/2
    z=bis(lambda z:((1+z)*mp.log1p(z)-z)/z**2-1/A,'1e-10',20*p*p)
    if z<=p*d/(2*c) or p==3:
        dd=1/mp.sqrt(A*(1+z))
        phi=lambda t:dd*(1+z*(1-t))
        breaks=[0,1]; phase='1RSB'
    elif c>=mp.mpf(p*p*(p-1))/((p-2)*(p*p+p+6)):
        phi=lambda t:1/mp.sqrt(v(t))
        breaks=[0,1]; phase='FRSB'
    else:
        def line(q):
            h=1/mp.sqrt(v(q))
            D=(1-q)/((A-du(q))*h)
            a=(h-D)/(1-q)
            return h,D,a
        def eq(q):
            h,D,a=line(q)
            return 1-ef(q)-(1-q)*du(q)-(mp.log(h/D)+D/h-1)/a**2
        # Endpoints chosen in strictly interior branches. Interior root is unique.
        q=bis(eq,'1e-12','.99999')
        h,D,a=line(q)
        phi=lambda t:1/mp.sqrt(v(t)) if t<=q else D+a*(1-t)
        breaks=[0,q,1];phase='1-FRSB'
    return phase,mp.quad(lambda t:(v(t)*phi(t)+1/phi(t))/2,breaks)

def et_stationary(p,c):
    A=2*c+p*(1-c); B=2*c+p*(p-1)*(1-c); h=(p-2)*math.sqrt(c/2); s=p*(1-c)/A
    ac=2-s
    def score(E,a):
        x=(p*E-h*a)/math.sqrt(B)
        m=x/2 if abs(x)<=2 else math.copysign(2/(abs(x)+math.sqrt(x*x-4)),x)
        return math.sqrt(c/2)*(E-math.sqrt(c/2)*a)/(1-c)-a/2-h*m/math.sqrt(B)
    E=brentq(lambda e:score(e,ac),0,100*p)
    extra=brentq(lambda a:score(E+1e-7,a),ac,ac+1)
    return E,((extra-ac)/1e-7/s)**3/6

def closed_et(p,c):
    u=p*(1-c)/(2*c)
    if u<p-3:
        f=(2+u)*(1+(p+2)*u/2+2*(p-1)*u*u/p)/((1+u)*(2+p*u))
    else:
        f=(1+1.5*u+u*u/p)/(1+u)
    return math.sqrt(2*c)*f

def independent_boundary(p):
    def transition(u):
        # Solve the linear-profile CS stationarity with a numerical integral,
        # enforcing that the optimal line has the continuous-contact slope.
        c=p/(p+2*u); A=2*c+p*(1-c)
        return quad(lambda y:(1-y)/(1+u*y),0,1,epsabs=2e-14)[0]-1/A
    return brentq(transition,p-3,50*p*p)
def main():
    for row in csv.DictReader((root/'boundaries.tsv').read_text().splitlines(),delimiter='\t'):
        p=int(row['p']); W=independent_boundary(p)
        mid=float(row['critical_c_arb'].split()[0][1:])
        assert abs(mid-p/(p+2*W))<1e-12
        for u in [(p-3)*.65,(p-3)*1.2,W,1.1*W]:
            c=p/(p+2*u)
            e,_=et_stationary(p,c)
            assert abs(e-closed_et(p,c))<2e-11*(1+e)
    print('96 phase roots and 384 stationarity values agree with the explicit formulas.')
    rows=[]
    for p,c in [(3,'.7'),(4,'.55'),(4,'.58'),(4,'.99'),(5,'.415'),(5,'.417'),(6,'.343'),(6,'.344'),(6,'.5'),(6,'.7'),(20,'.16'),(20,'.17'),(100,'.09'),(100,'.10')]:
        phase,P=parisi_contact(p,c)
        E,coeff=et_stationary(p,float(c))
        yes=p!=3 and (p*(1-float(c))/(2*float(c)) < independent_boundary(p))
        assert (P>E)==yes
        A=2*float(c)+p*(1-float(c));s=p*(1-float(c))/A;g=math.sqrt(float(c)/2);h=(p-2)*g
        B=2*float(c)+p*(p-1)*(1-float(c));u=p*(1-float(c))/(2*float(c))
        if u<p-3:
            D=(g/(1-float(c))-h*p/(2*B))/(1/(2*(1-float(c)))-h*h/(2*B))
        else:
            m=math.sqrt(1+(p-1)*u)/(1+u)
            J=2*(1-float(c))*h*h/B
            D=2*g-2*(1-float(c))*h*A/(B*(1-J-1/m**2))
        expected=(D/s)**3/6
        assert abs(coeff/expected-1)<.002,(p,c,coeff,expected)
        rows.append([p,c,phase,mp.nstr(P,20),format(E,'.15g'),format(float(P)-E,'.10g'),format(expected,'.13g')])
        print(p,c,phase,'P-Et',rows[-1][-2])
    with (root/'parisi-check.tsv').open('w') as f:
        w=csv.writer(f,delimiter='\t');w.writerow(['p','c','phase','P','E_t','P_minus_E_t','cubic']);w.writerows(rows)
if __name__=='__main__': main()
