"""Floating point threshold E_F of the free energy criterion (Section 7, "From above"), with the bound b^2 xi(1)/2 for the unplanted model.
In the bulk range E_F = min over b,q of [b^2 xi(1)/2 - log(1-q^2)/2 - P(zeta_q,b)] / (b m_1(q))."""
import numpy as np
def P(co, q, k=0):
    q = np.asarray(q, float); return sum(a*np.prod([n-j for j in range(k)])*q**(n-k) for n, a in co.items())
def closed(co):
    x0, a, x2 = float(P(co, 1)), float(P(co, 1, 1)), float(P(co, 1, 2)); bh = 1/(x0+a*a/(x2-a)); dh = bh*a/(x2-a); c = co[2]
    Eb = 2*np.sqrt(x2)/(bh*a+(a+x2)*dh); El = (a+2*c)/(np.sqrt(2*c)*a)/(bh+2*dh); return x0, a, x2, bh, dh, Eb, El
def scan(co, bs, qs, n=1500):
    x0, a, x2, bh, dh, Eb, El = closed(co); t = 1-(1-np.linspace(0, 1, n))**1.5*1.; t = t[:-1]; best = (9, 0, 0, 0)
    for q in qs:
        r = 1-q*q; w = float(P(co, q, 1))**2*r/a; z = P(co, q*q+r*t)-w*t; z1 = x0-w; zp = r*P(co, q*q+r*t, 1)-w; mh = bh*float(P(co, q))+dh*q*float(P(co, q, 1))
        for b in bs:
            h = b*b*zp*(1-t)**2-t; i = np.where((h[:-1] > 0) & (h[1:] <= 0))[0]
            if not len(i): continue
            v = .5*(b*b*(z1-z[i])+t[i]/(1-t[i])+np.log(1-t[i])); j = i[np.argmin(v)]; q0 = t[j]+(t[j+1]-t[j])*h[j]/(h[j]-h[j+1]); C = q0/(1-q0)**2-1/(1-q0)
            zz = np.interp(q0, t, z); g = -b*b*z+np.where(t < q0, t*t/2/(1-q0)**2, q0*q0/2/(1-q0)**2+C*(t-q0)-np.log1p(-t)+np.log(1-q0)); g0 = -b*b*zz+q0*q0/2/(1-q0)**2
            val = v.min()+.5*min(0, (g-g0).min()); E = (b*b*x0/2-.5*np.log(r)-val)/(b*mh)
            if E < best[0]: best = (E, b, q, q0)
    return best
def job(co):
    x = closed(co); s = np.sqrt(1/x[0]); B = scan(co, np.arange(.7, 2.6, .1)*s, np.arange(.06, .99, .03)); 
    for h in (.02, .004): B = scan(co, B[1]+h*np.arange(-5, 6), np.clip(B[2]+h*np.arange(-5, 6), .01, .995))
    return B, x[5], x[6]                 # (E_F, b, q, t0), E_b, E_loc
