# intro.tex:44, 51 : asymptotics of the ends of I_b for very large b (data only)
from core import *
mp.mp.dps = 80
for a, rho in [(3, '0.5'), (5, '0.2'), (8, '0.8')]:
    rho = mpf(rho); u_ = ua(a); w = (a-1)*u_; ta = mp.sqrt(u_/(1-rho))
    for bs in ['1e6', '1e12', '1e30', '1e100', '1e300']:
        b = mpf(bs); M = Model(a, rho, b); g = ta*mp.sqrt(rho/b)
        e1 = find_p(M, lambda e: data(M, 1-e).n - mpf('0.9'), g/3, 3*g, 200); e = e1
        while data(M, 1-e).T > 0: e *= mpf('0.9')
        eT = find_p(M, lambda x: data(M, 1-x).T, e, e/mpf('0.9'), 250)
        dT = data(M, 1-eT); d9 = data(M, 1-e1); L = mp.log(b)
        rt = (dT.E-d9.E)/mp.sqrt(rho*L/(2*b))
        print(f"a={a} rho={mp.nstr(rho,2)} b={bs}: [T=0] n={mp.nstr(dT.n,4)} (1/n^2)/(0.5 log b)={mp.nstr(1/dT.n**2/(L/2),5)} R/(t_a sqrt(2 rho b/log b))={mp.nstr(dT.R/(ta*mp.sqrt(2*rho*b/L)),5)} | [n=0.9] R/(0.9 t_a sqrt(rho b))={mp.nstr(d9.R/(mpf('0.9')*ta*mp.sqrt(rho*b)),7)} | dE/sqrt(rho log b/(2b))={mp.nstr(rt,5)}, (ratio-1)*sqrt(log b)={mp.nstr((rt-1)*mp.sqrt(L),4)}")
