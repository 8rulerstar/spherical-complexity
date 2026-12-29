"""Second implementation of the branch of Section 2 (quadrature and bisection, no closed form for the annealed exponent).

Usage: python3 branch_scan.py [--full]   (50 random mixtures, or 140 with --full)
Recomputes the four columns of Table 1, lambda_1 and lambda_*, and samples monotonicity,
S = Sigma on the RS branch and S < Sigma on the FRSB branch for random three-term mixtures.
Floating point, not certified. Exits nonzero if a sampled point violates a statement.
"""
import sys
from mpmath import mp,mpf,quad,findroot,sqrt,log,diff,nstr
mp.dps=30
class Mix:
    def __init__(s,c):  # c: dict p->weight of xi'(t) term t^(p-1)
        tot=sum(map(mpf,c.values())); s.c={p:mpf(v)/tot for p,v in c.items() if v}
        s.X=s.xi(1); s.B=s.x2(1); s.cs=s.x2(0)
    def xi(s,t): return sum(v*mpf(t)**p/p for p,v in s.c.items())
    def x1(s,t): return sum(v*mpf(t)**(p-1) for p,v in s.c.items())
    def x2(s,t): return sum(v*(p-1)*mpf(t)**(p-2) for p,v in s.c.items())
    def phi(s,t): return 1/sqrt(s.x2(t))
    def dphi(s,t):
        x3=sum(v*(p-1)*(p-2)*mpf(t)**(p-3) for p,v in s.c.items() if p>2); return -x3/2*s.x2(t)**mpf(-1.5)
    def d2sign(s,t):
        x3=sum(v*(p-1)*(p-2)*mpf(t)**(p-3) for p,v in s.c.items() if p>2)
        x4=sum(v*(p-1)*(p-2)*(p-3)*mpf(t)**(p-4) for p,v in s.c.items() if p>3)
        return 3*x3**2-2*s.x2(t)*x4
    def RS(s,L):
        L=mpf(L);b=1/L-L;return dict(tc=mpf(0),L=L,b=b,E=L+b*s.X,S=(-2*log(L)-1+L*L-b*b*s.X)/2)
    def FR(s,t):
        t=mpf(t);F=s.phi(t);d=1-t;g=1-s.x1(t);L=d/(g*F);b=(F-L)/d
        # E and S from integrals (Lemma SQ), not from closed formulas
        G=lambda u:s.phi(u) if u<t else L+b*(1-u)
        E=quad(lambda u:sqrt(s.x2(u)),[0,t])+quad(lambda u:s.x2(u)*(L+b*(1-u)),[t,1])
        Q=quad(lambda u:sqrt(s.x2(u)),[0,t])+quad(lambda u:(s.x2(u)*(L+b*(1-u))+1/(L+b*(1-u)))/2,[t,1])
        A=s.xi(1)-s.xi(t)-d*s.x1(t); S2=(log(F/L)-1+L/F-b*b*A)/2
        S=b*(Q-E); assert abs(S-S2)<mpf(10)**-18,(S,S2)
        return dict(tc=t,L=L,b=b,E=E,S=S,u=b+s.dphi(t))
    def Sigma(s,E):
        Eb=(1+s.X*(s.B-1))/sqrt(s.B)
        # direct sup over y, no closed form
        C=[[s.X,1],[1,1+s.B]];D=s.X*(1+s.B)-1
        def Th(y):
            if y<=2*sqrt(s.B): return y*y/(4*s.B)-mpf(1)/2+log(s.B)/2
            m=(y-sqrt(y*y-4*s.B))/(2*s.B); return y*m-1-log(m)-s.B*m*m/2
        f=lambda y:mpf(1)/2+Th(y)-((1+s.B)*E*E-2*E*y+s.X*y*y)/(2*D)
        lo,hi=mpf(0),mpf(40)
        for _ in range(170):
            a=lo+(hi-lo)*mpf('0.381966');b=lo+(hi-lo)*mpf('0.618034')
            if f(a)<f(b): lo=a
            else: hi=b
        return f((lo+hi)/2),Eb
def bis(f,a,b):
    fa=f(a)>0; assert fa!=(f(b)>0)
    for _ in range(90):
        m=(a+b)/2
        if (f(m)>0)==fa:a=m
        else:b=m
    return (a+b)/2
def branch(m):
    grid=[mpf(i)/2000 for i in range(1,2001)]
    sg=[m.d2sign(t)>0 for t in grid]; ch=[i for i in range(1,2000) if sg[i]!=sg[i-1]]
    if len(ch)==0 and sg[0]: tb=mpf(0)
    elif len(ch)==1 and not sg[0]: tb=bis(m.d2sign,grid[ch[0]-1],grid[ch[0]])
    else: return None
    L0=1/sqrt(m.B);J=sqrt(m.cs)
    out=dict(tb=tb)
    if J*J*m.B<1:
        out['th']=m.RS(L0)
        if J==0 or m.RS(J)['S']<=0:
            lz=bis(lambda L:m.RS(L)['S'],max(J,mpf(10)**-3),L0); out['end']=m.RS(lz); out['kind']='RS'
            out['pt']=lambda s:m.RS(L0+(lz-L0)*s); return out
        out['kind']='RS+F';out['J']=m.RS(J);tth=mpf(0)
    else:
        out['kind']='F'
        tth=bis(lambda t:m.FR(t)['L']**2*m.B-1,mpf(0),tb*(1-mpf(10)**-6)) if J*J*m.B>1 else mpf(0)
        out['th']=m.FR(tth)
    ts=bis(lambda t:m.FR(t)['S'],tth,tb*(1-mpf(10)**-6)); out['end']=m.FR(ts); out['pt']=lambda s:m.FR(tth+(ts-tth)*s); out['tr']=(tth,ts)
    return out
if __name__=='__main__':
    bad=0
    TAB=[('0.80195414','0.80195414','0.84433427','0.0486099461','0.0486099461'),('0.96522920','0.96522920','0.97088254','0.0012254549','0.0012257716'),('0.99121773','0.99216462','0.99141111','0.0000482516','0.0000924250'),('0.93764429','0.94472377','0.94314616','0.0038570698','0.0051742071')]
    tab=iter(TAB)
    for p,l in [(6,'0.1'),(4,'0.45'),(4,'0.7'),(6,'0.4375')]:
        m=Mix({2:mpf(l),p:1-mpf(l)}); b=branch(m)
        Ea=b['J']['E'] if 'J' in b else b['th']['E']; E=(Ea+b['end']['E'])/2
        s=bis(lambda s:b['pt'](s)['E']-E,mpf(0),mpf(1)); q=b['pt'](s); Sg,Eb=m.Sigma(E)
        print(p,l,b['kind'],*[mp.nstr(x,12) for x in (b['th']['E'],Eb,b.get('J',{'E':mpf(0)})['E'],b['end']['E'],E,q['tc'],q['b'],q['L'],q['S'],Sg)])
        for v,w in zip((b['th']['E'],Eb,b['end']['E'],q['S'],Sg),next(tab)): assert abs(v-mpf(w))<=mpf(10)**-(len(w)-2)*mpf('0.51'),(p,l,v,w)
    for p in (4,6):
        print('lam1',p,mp.nstr(bis(lambda l:Mix({2:l,p:1-l}).RS(sqrt(l))['S'],mpf('.01'),mpf(1)/(p-2)),10))
    for p in (3,4,5,6,8,12):
        ls=mpf(p*(p-1))/(p*(p-1)+2*(p-3))
        print('lam*',p,mp.nstr(ls,8),[bool(Mix({2:l,p:1-l}).d2sign(1)>0) if l<1 else None for l in (ls-mpf('1e-9'),ls+mpf('1e-9'))])
    m=Mix({3:1}); b=branch(m); print('p3 E0*sqrt3',mp.nstr(b['end']['E']*sqrt(3),10),'(known 1.65699)')
    import random; random.seed(5); cnt={};mn={}
    tests=[{3:1},{4:1},{7:1},{2:.3,3:.7},{2:.9,3:.1},{3:.5,7:.5},{3:.2,30:.8},{2:.2,3:.1,9:.7},{2:.25,5:.75}]
    for _ in range(140 if '--full' in sys.argv else 50):
        ps=random.sample([3,4,5,6,7,8,9,12,16,24],2); w=[random.random()**2 for _ in range(3)]
        tests.append({2:w[0],ps[0]:w[1],ps[1]:w[2]})
    for c in tests:
        m=Mix(c); b=branch(m)
        if b is None: cnt['notI']=cnt.get('notI',0)+1; continue
        cnt[b['kind']]=cnt.get(b['kind'],0)+1; prev=None
        for k in range(1,10):
            q=b['pt'](mpf(k)/10)
            if not (q['S']>0 and q['L']**2*m.B<=1 and q.get('u',1)>0): bad+=1;print('BAD',c,k)
            if prev is not None and not(q['E']>prev['E'] and q['S']<prev['S'] ): bad+=1;print('BADmono',c,k)
            if len(m.c)>1 and k%4==1:
                sg=m.Sigma(q['E'])[0]-q['S']
                if q['tc']==0: assert abs(sg)<mpf(10)**-14,sg
                else:
                    if sg<=0: bad+=1;print('BAD ann',c,k,sg)
                    mn['gap']=min(mn.get('gap',1),sg)
            prev=q
    print(cnt,'min FRSB gap',mn)
    assert not bad and cnt['F']+cnt['RS+F']>15
    for p, l, want in ((4, mpf(7)/10, 1.9e-4), (4, mpf(84)/100, 1.0e-8)):   # lengths of (E_th, E_0) quoted after Table 1
        r = lambda t: sqrt(l + (1-l)*(p-1)*t**(p-2)); x1 = lambda t: l*t + (1-l)*t**(p-1); x = lambda t: l*t*t/2 + (1-l)*t**p/p
        def pt(tc):
            Fc = 1/r(tc); d = 1-tc; g = 1-x1(tc); A = x(1)-x(tc)-d*x1(tc); L = d/(g*Fc); b = (Fc-L)/d
            return L*L*r(1)**2-1, quad(r, [0, tc])+b*A+L*g, log(Fc/L)-1+L/Fc-b*b*A
        def zero(i, a, b):
            assert pt(a)[i] > 0 > pt(b)[i]
            for _ in range(120):
                c = (a+b)/2; a, b = (c, b) if pt(c)[i] > 0 else (a, c)
            return pt(a)[1]
        tb = (2*(p-3)*l/(p*(p-1)*(1-l)))**(mpf(1)/(p-2)); lo, hi = mpf(0), tb*mpf('0.99999')
        eth, e0 = zero(0, lo, hi), zero(2, lo, hi); alg = quad(r, [0, 1])
        print('interval', p, nstr(l, 4), nstr(e0-eth, 6), 'algorithmic value strictly inside', eth < alg < e0)
        assert abs((e0-eth)/want-1) < 0.05 and eth < alg < e0
    print('OK')
