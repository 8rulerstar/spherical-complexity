"""High precision finite-displacement check of the positive-side coefficients."""
from mpmath import mp
from pathlib import Path
import csv
mp.dps=85
M=mp.mpf

def rate(p,c0,kind):
    c=M(c0);b=1-c;g=mp.sqrt(c/2);h=(p-2)*g
    A=2*c+p*b;B=2*c+p*(p-1)*b;rb=mp.sqrt(B);s=p*b/A;ac=2-s
    H=1/(2*b)-h*h/(2*B); slope=(2*g*B-p*b*h)/(B-b*h*h)
    if kind=='max':
        edge=(2*rb+h*ac)/p; right=p/h
    elif p==6 and c==M('.5'):
        edge=M(7)/4;right=p/h
    else:
        edge=ac/slope;right=slope
    def omega(x):
        if abs(x)<=2: return x*x/4-M('.5')
        m=2/(abs(x)+mp.sqrt(x*x-4))
        return m*m/2-mp.log(m)
    def op(x):
        if abs(x)<=2: return x/2
        return mp.sign(x)*2/(abs(x)+mp.sqrt(x*x-4))
    def C(a):
        z=(a-ac)/s
        return -(mp.log1p(-z)+z+z*z/2)/2 if z>0 else M(0)
    def Cp(a):
        z=(a-ac)/s
        return z*z/(2*s*(1-z)) if z>0 else M(0)
    def calc(delta):
        e=edge+delta
        f=lambda a:omega((p*e-h*a)/rb)-a*a/4-(e-g*a)**2/(2*b)
        fp=lambda a:g*e/b-a/(2*b)-h*op((p*e-h*a)/rb)/rb
        def maxat(tilted):
            amax=(p*e-2*rb)/h if kind=='max' else 2-M('1e-25')
            df=lambda a:fp(a)-(Cp(a) if tilted else 0)
            if df(amax)>=0:return amax
            lo=M(0);hi=amax
            for j in range(246):
                mid=(lo+hi)/2
                if df(mid)>0:lo=mid
                else:hi=mid
            return (hi+lo)/2
        a=maxat(False);d=maxat(True)
        return (f(a)-f(d)+C(d))/delta**3
    expected=right**3/(6*s**3)
    ratios=[calc(M(z)) for z in ['1e-3','1e-5','1e-7','1e-9']]
    assert abs(ratios[-1]-expected)<M('1e-4')
    assert abs(ratios[-1]-expected)<abs(ratios[0]-expected)
    if p==6 and c==M('.5') and kind=='all':
        bulk=slope**3/(6*s**3)
        assert abs(ratios[-1]-bulk)>1
    return (p,c,kind,edge,expected,*ratios)
rows=[rate(*args) for args in [(6,'.7','all'),(6,'.7','max'),(6,'.5','all'),(4,'.7','all')]]
fmt=lambda x:mp.nstr(x,29) if isinstance(x,mp.mpf) else x
with Path(__file__).with_name('limits.csv').open('w') as f:
    w=csv.writer(f);w.writerow(['p','c','type','onset','coefficient','quotient_1e-3','quotient_1e-5','quotient_1e-7','quotient_1e-9'])
    for row in rows:
        w.writerow([fmt(x) for x in row]); print(*[fmt(x) for x in row[:5]],'last',fmt(row[-1]))
