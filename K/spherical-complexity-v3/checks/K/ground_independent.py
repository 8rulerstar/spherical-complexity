"""Independent multiprecision integral equations and direct dual quadrature."""
import mpmath as mp

mp.mp.dps = 65
real = mp.mpf


def xi(x):
    return real(".7")*x*x + real(".3")*x**6


def profile(q, d):
    value = 1/mp.sqrt(mp.diff(xi, q, 2))
    return lambda t: value+(d-value)*(t-q)/(1-q)


def moments(q, d):
    phi = profile(q, d)
    def residual(t):
        return mp.diff(xi,t,2)-1/phi(t)**2
    return (mp.quad(residual,[q,1]),mp.quad(lambda t:(t-q)*residual(t),[q,1]))


q, d = mp.findroot(moments,(real(".38"),real(".29")),tol=real("1e-60"))
assert abs(q-real(".379909502626379881846811908034613125")) < real("2e-37")
phi = profile(q, d)
def residual(t):
    return mp.diff(xi,t,2)-1/phi(t)**2

def quotient(y):
    x = q+y*(1-q)
    if y == 0:
        return mp.diff(residual,q)/(6*(1-q)**2)
    if y == 1:
        return residual(1)/(2*(1-q)**3)
    return mp.quad(lambda t:(t-x)*residual(t),[x,1])/((x-q)**3*(1-x)**2)

values = [quotient(real(i)/40) for i in range(41)]
assert max(values)<real("-.4") and quotient(real(1)/8)>real("-.65")
ground = (mp.quad(lambda t:mp.sqrt(mp.diff(xi,t,2)),[0,q])
          +mp.quad(lambda t:(mp.diff(xi,t,2)*phi(t)+1/phi(t))/2,[q,1]))
assert abs(ground-real("1.687151134834022924888964632020140052848")) < real("1e-39")
print("Integral equations:",mp.nstr(q,38),mp.nstr(d,37))
print("Endpoint ratios:",*(mp.nstr(v,18) for v in (values[0],values[-1])))
print("Maximum over 41 numerical probes:",mp.nstr(max(values),18))
print("Ground depth",mp.nstr(ground,38))
