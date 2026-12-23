# modelB/mk.py 가 ../certup.py 에서 만든 사본. 직접 고치지 말 것
"""위쪽: 심은 고정점(q0 = q*(E)) 아래 이웃 쌍의 지수 Q(t) < 0 (t in [-1,1], t != 0), Q''(0) < 0 의 인증. v = m+w e, v' = m+w e', e.e' = t.
임의의 승수 th = (a_2,a_3,a_8, n in R^3, al, be), s = n + al e + be e', s' = n + al e' + be e 에 대해
 Q(t) <= Qh(t) = .5 log(1-t^2) - .5 log(1-(C/V)^2) + [Var(L|D) + Cov(L,L'|D) + 2(E[L|D] - 목표)](th) - [Var(L|D) + 2(E[L|D] - 목표)](th*),
 V = A - xi'(r), C = xi'(r+w^2 t) - xi'(r), th* = (lam, nu, psi, 0) 는 한 점의 정확한 최적 승수.
|t| <= tau: th = th* + t b1 + t^2 b2 이면 Qh(0) = Qh'(0) = 0 이 정확하므로 Qh'' < 0 이면 된다. 바깥: th 는 조각마다 t 의 일차식(부동소수 계수).
사용: certup.py E0분자 분모 d분자 분모"""
import sys, time, numpy as np
import certpl_near as cn
from certpl_near import PM, J3, lift, jlog, IX, O0, NC, ks, TM, hi, lo, mid, rg
for _nm in ('__add__', '__sub__', '__mul__'):   # PM (연산) J3 은 J3 쪽 연산으로
    setattr(PM, _nm, (lambda old: lambda s, o: NotImplemented if isinstance(o, J3) else old(s, o))(getattr(PM, _nm)))
def forms(S, th, t):
    """th 의 원소와 t 는 같은 수 체계(부동소수, 또는 J3). 돌려줌: (Var, Cov, 2(E-목표))."""
    a, n, al, be = th[:3], th[3:6], th[6], th[7]; m, nu, w = S['m'], S['nu'], S['w']; dt = lambda p, x: sum((x[i]*p[i] for i in (1, 2)), x[0]*p[0]); r = S['r']; X, N, U = r, dt(nu, m), m[0]; Us, Ms, Ns = n[0], dt(m, n), dt(nu, n); mn = Ms
    pw = lambda x, e: 1. if e == 0 else x if e == 1 else pw(x, e-1)*x
    p1, p2, x, p3, p4 = mn+(al+be*t)*w, dt(n, n)+al*al+be*be+al*be*t*2., t*(w*w)+r, mn+(al*t+be)*w, dt(n, n)+(al*al+be*be)*t+al*be*2.; var = cov = 0.
    for i, k in enumerate(ks):
        c = S['c'][k]; var = (a[i]*a[i]+a[i]*p1*(2.*k)+p1*p1*(k*(k-1.))+p2*float(k))*c+var
        cov = (a[i]*a[i]*pw(x, k)+a[i]*p3*pw(x, k-1)*(2.*k)+p3*p3*pw(x, k-2)*(k*(k-1.))+p4*pw(x, k-1)*float(k))*c+cov
    f, g = {}, {}
    for k in ks: f[k] = [pw(U, k-1), pw(X, k-1), pw(X, k-2)*N]; g[k] = [Us*(pw(U, k-2)*(k-1.)), Ms*(pw(X, k-2)*(k-1.)), Ns*pw(X, k-2)+((Ms*(pw(X, k-3)*N*(k-2.))) if k > 2 else 0.)]
    ai = {k: a[i] for i, k in enumerate(ks)}
    comb = lambda row: sum((((ai[k]*f[k][q]+g[k][q])*m[i]+n[i]*f[k][q])*c for k, q, i, c in row), 0.)
    for row in S['W'][:-3]: h = comb(row); h = h*h; var = var-h; cov = cov-h
    for row in S['W'][-3:]:
        P = sum((c*f[k][q] for k, q, i, c in row), 0.); Aj = sum(((ai[k]*f[k][q]+g[k][q])*c for k, q, i, c in row), 0.); X_, Y_ = Aj*w+al*P, be*P
        var = var-(X_*X_+Y_*Y_+X_*Y_*t*2.); cov = cov-((X_*X_+Y_*Y_)*t+X_*Y_*2.)
    lin = comb(S['M'])-p1*S['mu']-sum((a[i]*S['y'][i] for i in range(3)), 0.); return var, cov, lin*2.
def forms2(S, th, t):
    """forms 의 Var+Cov+2(E-목표) 를 (a, n, sg, B), sg = al+be, B = be (1-t) 로. t -> 1 의 발산이 약분된다:
    p1 = m.n+w(sg-B), p3 = m.n+w(sg t+B), p2 = |n|^2+sg^2-2 sg B+2B^2/(1-t), p4 = |n|^2+sg^2 t+2 sg B-2B^2/(1-t), A-xi'(x) = w^2 (1-t) Dq, e 방향 자료의 몫은 (1+t)(A_j w+P sg)^2."""
    a, n, sg, B = th[:3], th[3:6], th[6], th[7]; m, nu, w = S['m'], S['nu'], S['w']; dt = lambda p, x: sum((x[i]*p[i] for i in (1, 2)), x[0]*p[0]); r = S['r']; X, N, U = r, dt(nu, m), m[0]; Us, Ms, Ns = n[0], dt(m, n), dt(nu, n)
    pw = lambda x, e: 1. if e == 0 else x if e == 1 else pw(x, e-1)*x
    x = t*(w*w)+r; p1, p3 = Ms+(sg-B)*w, Ms+(sg*t+B)*w; nn = dt(n, n); P2, P4 = nn+sg*sg-sg*B*2., nn+sg*sg*t+sg*B*2.; Dw = logs(S, t)[2]; o = B*B*Dw*2.
    for i, k in enumerate(ks):
        c = S['c'][k]; o = o+(a[i]*a[i]*(pw(x, k)+1.)+a[i]*(p1+p3*pw(x, k-1))*(2.*k)+(p1*p1+p3*p3*pw(x, k-2))*(k*(k-1.))+(P2+P4*pw(x, k-1))*float(k))*c
    f, g = {}, {}
    for k in ks: f[k] = [pw(U, k-1), pw(X, k-1), pw(X, k-2)*N]; g[k] = [Us*(pw(U, k-2)*(k-1.)), Ms*(pw(X, k-2)*(k-1.)), Ns*pw(X, k-2)+((Ms*(pw(X, k-3)*N*(k-2.))) if k > 2 else 0.)]
    ai = {k: a[i] for i, k in enumerate(ks)}; comb = lambda row: sum((((ai[k]*f[k][q]+g[k][q])*m[i]+n[i]*f[k][q])*c for k, q, i, c in row), 0.)
    for row in S['W'][:-3]: h = comb(row); o = o-h*h*2.
    for row in S['W'][-3:]: P = sum((c*f[k][q] for k, q, i, c in row), 0.); h = sum(((ai[k]*f[k][q]+g[k][q])*c for k, q, i, c in row), 0.)*w+sg*P; o = o-h*h*(t+1.)
    return o+(comb(S['M'])-p1*S['mu']-sum((a[i]*S['y'][i] for i in range(3)), 0.))*2.
def logs(S, t):   # .5 log(1-t^2) - .5 log(1-(C/V)^2) = .5 log(1+t) + log V - .5 log(V+C) - .5 log(w^2 Dq), V-C = w^2 (1-t) Dq 로 1-t 를 약분
    r, w2 = S['r'], S['w']*S['w']; x = t*w2+r; pw = lambda x, e: 1. if e == 0 else x if e == 1 else pw(x, e-1)*x; x1 = lambda z: sum((pw(z, k-1)*S['c'][k]*float(k) for k in ks), 0.)
    V = S['A']-x1(r); C = x1(x)-x1(r); Dq = sum((sum((pw(x, j) for j in range(1, k-1)), 1.)*S['c'][k]*float(k) for k in ks if k > 2), S['c'][2]*2.); return V, V+C, Dq*w2
def fsys(S):   # 가운데 E 의 부동소수판
    f = lambda v: float(v.c[O0]); S1 = {k: ([f(x) for x in v] if isinstance(v, list) and isinstance(v[0], PM) else v) for k, v in S.items()}; S1['c'] = {k: f(v) for k, v in S['c'].items()}; S1.update({k: f(S[k]) for k in ('A', 'mu', 'psi', 'w', 'r')}); S1['W'] = [[(k, q, i, f(c)) for k, q, i, c in row] for row in S['W']]; S1['M'] = [(k, q, i, f(c)) for k, q, i, c in S['M']]; return S1
def twin(F):   # forms 와 forms2 의 대조: 임의의 승수와 t 에서 (둘은 따로 쓴 식이라 한쪽의 실수를 잡는다). 비엄밀
    R = np.random.default_rng(1); e = 0.
    for _ in range(60): x = R.normal(size=8); t = R.uniform(-.9, .9); y = x.copy(); y[6], y[7] = x[6]+x[7], x[7]*(1-t); a, b = sum(forms(F, list(x), t)), forms2(F, list(y), t); e = max(e, abs(a-b)/(1+abs(a))); V, VC, Dw = logs(F, t); xi1 = lambda z: sum(F['c'][k]*k*z**(k-1) for k in ks); e = max(e, abs(V-F['A']+xi1(F['r'])), abs(VC-F['A']+2*xi1(F['r'])-xi1(F['r']+F['w']**2*t)), abs(2*V-VC-(1-t)*Dw))   # logs 는 정의와 대조
    return e
RC = 1e-9   # t -> 1 에서 al, be 는 합만 정해지므로 작은 특이값을 버림
def best(F, t, fm=None):   # 최적 승수 (a_2 고정, 7변수 이차형식의 최소). 비엄밀
    ts = np.r_[F['l'], F['nu'], F['psi'], 0.]; g = lambda d: fm(F, list(ts+np.r_[0., d]), t) if fm else sum(forms(F, list(ts+np.r_[0., d]), t)); I = np.eye(7); f0 = g(np.zeros(7)); G = np.array([(g(e)-g(-e))/2 for e in I]); H = np.array([[(g(I[i]+I[j])-g(I[i]-I[j])-g(I[j]-I[i])+g(-I[i]-I[j]))/4 for j in range(7)] for i in range(7)]); return ts+np.r_[0., np.linalg.lstsq(H, -G, rcond=RC)[0]]
def single(S): z = [S['l'][0], S['l'][1], S['l'][2], *S['nu'], S['psi'], S['A']*0.]; v, c, l = forms(S, z, S['A']*0.); return v+l
def tvar(c, h): x = lift(c); x.v.c[IX[1, 0, 0, 0]] = h; x.v.R = 1e-16; x.g[0] = PM.k(1.); return x
def qpoly(p):   # PM 의 위쪽 상계 (|단항식| <= 1): 상수항 + 나머지 절댓값 합
    return p.c[O0]+(np.abs(p.c).sum()-abs(p.c[O0]))*(1+1e-13)+p.R+1e-15
def cell(S, F, s1, c, h, inner):
    t = tvar(c, h); ts = [lift(v) for v in (*S['l'], *S['nu'], S['psi'], S['A']*0.)]
    if inner:
        q = .02; bp, bm, b0 = best(F, q), best(F, -q), np.r_[F['l'], F['nu'], F['psi'], 0.]; b1, b2 = (bp-bm)/2/q, (bp+bm-2*b0)/2/q/q; th = [ts[i]+t*float(b1[i])+t*t*float(b2[i]) for i in range(8)]
    else: fm = forms2 if c > 0 else None; k = max(h, 1e-3); a, b = max(c-k, -.9999), min(c+k, 1. if fm else .9999); b0, b1 = best(F, a, fm), best(F, b, fm); sl = (b1-b0)/(b-a); th = [t*float(sl[i])+float(b0[i]-sl[i]*a) for i in range(8)]
    V, VC, Dw = logs(S, t); F_ = forms2(S, th, t) if not inner and c > 0 else sum(forms(S, th, t), 0.)
    sg = J3(s1*(-1.), [cn.Z() for _ in range(3)], [cn.Z() for _ in range(6)]); F_ = F_+sg; Vl = V.log(); o = F_+J3(Vl, [cn.Z() for _ in range(3)], [cn.Z() for _ in range(6)])-jlog(VC)*.5-jlog(Dw)*.5
    if c-h <= -1: o = o+.5*np.log((c+h+1)*(1+1e-12))+1e-14; return o
    return o+jlog(t+1.)*.5
if __name__ == '__main__':
    t0 = time.time(); e0, d = [list(map(int, sys.argv[i:i+2])) for i in (1, 3)]; S0, o = cn.setup_(e0, d); ct = lambda v: cn.pm(cn.cut(v, 2)); S = cn.topm(S0); S['w'] = ct(o['w']); S['r'] = ct(o['X9'][7]); F = fsys(S); s1 = single(S)
    print('E 조각 [%.10f, %.10f], q* %s | s <= %s, (H3) %s, (H6) %s | G* 아래 끝쪽 %.3e' % (e0[0]/e0[1]-d[0]/d[1], e0[0]/e0[1]+d[0]/d[1], cn.PK.f_(o['q'], 9), cn.mp.nstr(o['info']['s'], 6), cn.PK.f_(o['info']['H3'], 5), cn.mp.nstr(o['info']['k8'], 3), float(lo(rg(o['info']['Gs'])))), flush=True)
    dG = o['info']['dG']; x2 = sum((S['c'][k]*(k*(k-1.)) for k in ks), 0.); gs = S['mu']*S['mu']-x2*4.; tw = twin(F); g_ = qpoly(gs) < 0   # g* = mu^2/(8 xi''(1)) < 1/2
    ge = []   # 조각 양 끝의 G*
    for sg in (-1, 1):
        v = cn.iv.mpf(0)
        for x in o['info']['Gs'].c[::-1]: v = v*(cn.iv.mpf(d[0])/d[1]*sg)+x
        ge.append(v+o['info']['Gs'].R)
    A_, B_ = [sum(cn.iv.mpf(o['c'][k])*(k if j == 0 else k*(k-1)) for k in ks) for j in (0, 1)]; Eh = cn.iv.mpf(e0[0])/e0[1]+cn.iv.mpf(d[0])/d[1]; sig = lo(cn.iv.log(B_/A_)-Eh*Eh/(sum(cn.iv.mpf(o['c'][k]) for k in ks)+A_*A_/(B_-A_))) > 0   # Sigma(E) > 0 (위 끝에서면 충분)
    pre = sig and lo(rg(dG)) > 0 and lo(rg(ge[1])) > 0 and g_ and tw < 1e-11; print('Sigma > 0: %s |' % sig, 'G* 아래 끝 %s, 위 끝 %s: %s' % (cn.PK.f_(ge[0], 5), cn.PK.f_(ge[1], 5), '조각 전체에서 G* > 0' if lo(rg(ge[0])) > 0 else 'E_c 가 조각 안, 결론은 E > E_c 에서만' if lo(rg(ge[1])) > 0 and hi(rg(ge[0])) < 0 else 'G* > 0 이 아님: 실패')); print("dG*/dE %s 양수 %s | g* = mu^2/(8 xi''(1)) = %.6f, < 1/2: %s | forms 와 forms2 의 차 %.1e" % (cn.PK.f_(dG, 6), lo(rg(dG)) > 0, F['mu']**2/8/sum(F['c'][k]*k*(k-1) for k in ks), g_, tw), flush=True)
    tau, m = .06, 12; ok = pre; wq = -9; g0 = g1 = 0.
    for i in range(m):   # 안쪽: 2차 도함수
        h = tau/m; c = -tau+h*(2*i+1); J = cell(S, F, s1, c, h*(1+1e-12), True); q = qpoly(J.h[0]); wq = max(wq, q); ok &= q < 0
    J = cell(S, F, s1, 0., 1e-9, True); g0, g1 = J.v, J.g[0]; cons = abs(g0.c[O0]) < 1e-11 and abs(g1.c[O0]) < 1e-9; print('안쪽 |t| <= %.2f: Qh\'\' <= %.5f %s | 대조 Qh(0) = %.1e +- %.0e, Qh\'(0) = %.1e +- %.0e, Qh\'\'(0) = %.6f' % (tau, wq, '통과' if ok else '실패', g0.c[O0], g0.R, g1.c[O0], g1.R, J.h[0].c[O0]), flush=True)
    st = [(-1., -tau), (tau, 1.)]; n = 0; wo = -9.; bad = []
    while st:
        a, b = st.pop(); c, h = (a+b)/2, (b-a)/2*(1+1e-12)+1e-15; n += 1; q = 1.
        if h <= .06:
            try: q = qpoly(cell(S, F, s1, c, h, False).v)
            except AssertionError: q = 1.
        if q < 0: wo = max(wo, q); continue
        if h < 1e-5: bad.append((c, q)); break
        st += [(a, c), (c, b)]
    ok &= not bad and cons; print('바깥: 조각 %d, 최대 상계 %.2e %s' % (n, wo, '통과' if not bad else '실패 %s' % bad)); print('전체', '통과' if ok else '실패', '%.0fs' % (time.time()-t0))
