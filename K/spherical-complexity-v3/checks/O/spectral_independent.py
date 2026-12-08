"""Separate mode elimination and Dirichlet angular entropy check of the released grid."""
import csv
from pathlib import Path
from mpmath import mp as m

m.dps=52
root=Path(__file__).resolve().parent
b=m.mpf(3)/10
c=1-b
p=6
g=m.sqrt(c/2)
h=(p-2)*g
A=2*c+p*b
B=2*c+p*(p-1)*b
s=p*b/A
contact=2-s


def best_mark_from_linear(target,coeff,gate):
    if not gate or target<=coeff*contact:
        return target/coeff
    # Solve Y = coeff*s*z + z^2/[2*s*(1-z)] for z in (0,1).
    Y=target-coeff*contact
    L=coeff*s
    z=2*Y/(Y+L+m.sqrt((Y-L)**2+2*Y/s))
    assert 0<z<1
    return contact+s*z


def optimizer(E,gate):
    target=(g/b-h*p/(2*B))*E
    slope=1/(2*b)-h*h/(2*B)
    a=best_mark_from_linear(target,slope,gate)
    if p*E-h*a<=2*m.sqrt(B):
        return a
    # At an outside saddle t is the semicircle transform of the scaled radial.
    def at_transform(t):
        return best_mark_from_linear(g*E/b-h*t/m.sqrt(B),1/(2*b),gate)
    def residual(t):
        return p*E-h*at_transform(t)-m.sqrt(B)*(t+1/t)
    lo=m.mpf(1)/3
    hi=m.mpf(1)
    assert residual(lo)<0<residual(hi)
    for _ in range(100):
        mid=(lo+hi)/2
        if residual(mid)>0:
            hi=mid
        else:
            lo=mid
    return at_transform((lo+hi)/2)


def omega(x):
    base=x*x/4-m.mpf(1)/2
    if abs(x)<=2:
        return base
    y=m.acosh(abs(x)/2)
    return base+y-m.sinh(2*y)/2


def measure(a):
    d=(2-a)/s
    if a<=contact:
        return s,m.mpf(0), -(a*a/4+(s-1-m.log(s))/2)
    k=(1-s)*d
    alpha=(1-d)/(1-k)
    var=s*(1-(1-d)**2)
    rev_entropy=m.log(2-a)/2-(1+k*k)/4
    return var,alpha,rev_entropy


def angular_rate(E,a):
    var,amass,log_volume=measure(a)
    x=(p*E-h*a)/m.sqrt(B)
    # Fixed typical quadratic matrix, remaining gradient variance pb;
    # endpoint mass contributes to moments but not directly to the log integral.
    return ((1-m.log(p*b)+m.log(B))/2+omega(x)
            -(E-g*a)**2/(2*b)-c*var/(p*b)+log_volume)


def raw_rate(E,a):
    x=(p*E-h*a)/m.sqrt(B)
    return (1+m.log(B/A))/2+omega(x)-(E-g*a)**2/(2*b)-a*a/4


def main():
    with (root/'spectral-grid.csv').open() as f:
        rows=list(csv.DictReader(f))
    assert len(rows)==1294
    assert [row['tag'] for row in rows].count('grid')==1292
    worst=m.mpf(0)
    selected=[]
    for line in rows:
        E=m.mpf(line['E'])
        aa=optimizer(E,False)
        a=optimizer(E,True)
        x=(p*E-h*a)/m.sqrt(B)
        boundary=(p*E-2*m.sqrt(B))/h
        v,alpha,_=measure(a)
        expected={'Sigma_all':raw_rate(E,aa),'U_all':angular_rate(E,a),
                  'a_U':a,'v_U':v,'edge_atom_U':alpha,
                  'radial_over_sqrtB_U':x,'edge_mark_factor':E+g*a-4*g,
                  'Sigma_max':raw_rate(E,min(aa,boundary)),
                  'U_max':angular_rate(E,min(a,boundary))}
        err=max(abs(value-m.mpf(line[k])) for k,value in expected.items())
        worst=max(worst,err)
        if line['tag'] in ('Et','P') or E in (m.mpf('1.60'),m.mpf('1.63'),m.mpf('1.66')):
            selected.append((E,expected['U_all'],expected['a_U']))
    assert worst<m.mpf('3e-19')
    print('Checked',len(rows),'energies and nine observables. Maximum difference',m.nstr(worst,5))
    for E,value,a in selected:
        print('E, all-index U, maximizing a',*(m.nstr(v,22) for v in (E,value,a)))
    assert selected[-1][1]<m.mpf('.000108')
    assert angular_rate(selected[-1][0],m.mpf(31)/20)>m.mpf('.0001059')
    print('Strengthened U(P)>=0.000108 excluded; rational trial still exceeds 0.0001059.')


if __name__=='__main__':
    main()
