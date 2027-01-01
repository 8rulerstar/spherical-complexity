# 공통 계산 (mpmath). 원고 33-family/paper 의 식을 그대로 옮김.
# data: intro.tex (1.1),(1.2), data.tex (2.2)~(2.4).  dual: c3.tex eq:c3-dualdef, eq:c3-Psiex, eq:c3-Delta.
from mpmath import mp, mpf, log, sqrt, exp, findroot, matrix, eigsy, cholesky, lu_solve, inverse
mp.dps = 40

def Ustar(theta):
    f = lambda u: -log(u) - (1-u) - theta*(1-u)**2/u
    # 근은 (0, theta/(1-theta)) 안 (lem:A-u)
    lo, hi = mpf(10)**-12, theta/(1-theta)*(1-mpf(10)**-12)
    for _ in range(200):
        mid = (lo+hi)/2
        if f(mid) < 0: lo = mid
        else: hi = mid
    return (lo+hi)/2

def limits(a, rho):
    ua = Ustar(mpf(1)/a); w = (a-1)*ua; ta = sqrt(ua/(1-rho))
    return dict(ua=ua, w=w, ta=ta, va=(1-rho)*(a-1), ha=(1+w)/(a*ta))

def data(a, rho, b, p):
    a = mpf(a); rho = mpf(rho); b = mpf(b); p = mpf(p)
    xi = lambda q: (1-rho)/a*q**a + rho/b*q**b
    xi1 = lambda q: (1-rho)*q**(a-1) + rho*q**(b-1)
    xi2 = lambda q: (1-rho)*(a-1)*q**(a-2) + rho*(b-1)*q**(b-2)
    B = xi2(1); al = xi1(p); v = xi2(p)
    theta = xi(p)/(p*al)
    u = Ustar(theta)
    t = sqrt(p*u/al); m = (1-p)/((1-al)*t); beta = (t-m)/(1-p); b0 = (1-u)/(al*t)
    E = b0*xi(p) + beta*(xi(1)-xi(p)) + m
    T = log(t/m)/2 - beta/2*(beta*(xi(1)-xi(p)) + m - al*t)
    h = b0*xi(p) + al*t; lam = 1/t + v*t; y = 1/m + B*m; n = m*sqrt(B)
    eps = 1-p
    return dict(a=a, rho=rho, b=b, p=p, eps=eps, R=b*eps, B=B, al=al, v=v, u=u, t=t, m=m, beta=beta,
                b0=b0, E=E, T=T, h=h, lam=lam, y=y, n=n, xi=xi, xi1=xi1, xi2=xi2)

def sigma_tau(d):
    # data.tex eq:A-stau2
    p, eps, v, t, m, b0, al = d['p'], d['eps'], d['v'], d['t'], d['m'], d['b0'], d['al']
    return v*p*(t+m+eps*b0+2*t*eps/p) - 1/m - m*v*v*p*eps/(al*(1-al))

def pair_mats(d, kappa):
    # P_red (c3 eq:c3-Pa), Delta (eq:c3-Delta), eps_v
    a, rho, b, p, eps = d['a'], d['rho'], d['b'], d['p'], d['eps']
    al = (1-rho)/a
    k = p + kappa*eps; rk = sqrt(p-k*k); sp = sqrt(p)
    P = matrix(5, 5)
    def S(i, j, x): P[i-1, j-1] = x; P[j-1, i-1] = x
    S(1,1, al + rho/b); S(1,2, al*a + rho); S(2,2, al*a*a + rho*b); S(3,3, al*a + rho)
    S(4,4, al*p**a); S(5,5, al*a*p**(a-1))
    S(1,4, al*k**a); S(2,4, al*a*k**a); S(3,4, al*a*k**(a-1)*rk); S(1,5, al*a*k**(a-1)*rk/sp)
    S(2,5, al*a*a*k**(a-1)*rk/sp); S(3,5, al*a*k**(a-2)*((a-1)*rk*rk-k*k)/sp)
    chi2 = (k*k/p)**b
    D = matrix(5, 5)
    def SD(i, j, x): D[i-1, j-1] = x; D[j-1, i-1] = x
    SD(1,1, -rho/b*chi2); SD(1,2, -rho*chi2); SD(2,2, -rho*b*chi2)
    SD(1,3, -rho*chi2*rk/k); SD(2,3, -rho*b*chi2*rk/k); SD(3,3, -rho*b*chi2*rk*rk/k/k)
    SD(1,5, rho*k**(b-1)*rk/sp); SD(2,5, rho*b*k**(b-1)*rk/sp)
    SD(3,5, rho*k**(b-2)*((b-1)*rk*rk-k*k)/sp); SD(5,5, rho*p**(b-1))
    vs = sqrt(rho*p**b/b)
    ev = vs*(k/p)**b*matrix([1, b, b*rk/k, 0, 0])
    return P, D, ev

def varpi(d, kappa):
    # c3 lem:c3-mult: varpi = sqrt(ev^T P^-1 ev) + ||P^-1/2 Delta P^-1/2||
    P, D, ev = pair_mats(d, kappa)
    L = cholesky(P); Li = inverse(L)
    Mx = Li*D*Li.T
    Mx = (Mx+Mx.T)/2
    ee = eigsy(Mx, eigvals_only=True)
    w2 = max(abs(x) for x in ee)
    z = Li*ev
    w1 = sqrt(sum(x*x for x in z))
    return w1 + w2, w1, w2

def dual(d, kappa, vp=None):
    # Psi_ex + c_g^2/(2 varpi')  (c3 eq:c3-Psiex, lem:c3-dual). vp=None 이면 varpi 를 계산.
    a, rho, b, p, eps = d['a'], d['rho'], d['b'], d['p'], d['eps']
    al = (1-rho)/a
    if vp is None: vp = varpi(d, kappa)[0]
    vq = 1 - vp
    E, y, h, lam, t, m, v, B, n, T = d['E'], d['y'], d['h'], d['lam'], d['t'], d['m'], d['v'], d['B'], d['n'], d['T']
    k = p + kappa*eps; s = (p-k*k)/p; rk = sqrt(p-k*k)
    G0 = (y-a*E)/(b-a)
    Hg = rho*p**b*(d["b0"]/b + t/p); Ha = h-Hg;   # c3 lem:c3-data(i), 상쇄 없는 꼴
    vs = sqrt(rho*p**b/b); gh = Hg/vs
    ch = (k/p)**a; cr = (k/p)**(a-1)*sqrt(s); cmu = k/(sqrt(p)*rk)
    Ly = m - vq*b*G0/(rho*(b-a)); gam = -(b-a)*Ly; v10 = E-G0-ch*Ha
    LH = t*a/p - vq*Ha/(al*p**a); CH = LH + gam*ch; Cr = -t*cmu + gam*cr
    cg = t*b*vs/p - vq*gh - CH*vs; omy = vq*b/(rho*(b-a)**2) - 1/(2*B)
    S11 = al*(1-(1-s)**a - a*s*(1-s)**(a-1))
    ThB = n*n/2 - log(n) + log(B)/2            # Theta_B(y), n<=1
    Thv = t*t*v/2 - log(t)                     # Theta_v(lam), t sqrt v<1
    vol = log((p-k*k)/(d['xi1'](p)-d['xi1'](k)**2))/2
    Psi = 1 + ThB + Thv + vol - T - vq/2*(G0*G0*b/rho + gh*gh + Ha*Ha/(al*p**a)) - gam*v10 + gam*gam*S11/(2*vq)
    return dict(val=Psi + cg*cg/(2*vq), Psi=Psi, cg2=cg*cg/(2*vq), CH=CH, Cr=Cr, omy=omy, vp=vp)

def psi(kappa, w):
    return log(1-2*kappa)/2 + kappa + w*kappa**2

def ends(a, rho, b, delta):
    # 가까운 가지에서 T=0 (eps_T) 과 n=1-delta (eps_d). 큰 b 근사로 초기값.
    L = limits(a, rho); ta = L['ta']
    b = mpf(b)
    fT = lambda e: data(a, rho, b, 1-e)['T']
    fn = lambda e: data(a, rho, b, 1-e)['n'] - (1-delta)
    e_d0 = (1-delta)*ta*sqrt(mpf(rho)/b)
    e_d = findroot(fn, (e_d0*0.8, e_d0*1.2), solver='secant', tol=1e-25)
    # T=0: e_d 에서 아래로 이분
    hi = e_d; lo = hi
    while fT(lo) > 0: lo = lo*0.8
    for _ in range(90):
        mid = (lo+hi)/2
        if fT(mid) > 0: hi = mid
        else: lo = mid
    return (lo+hi)/2, e_d
