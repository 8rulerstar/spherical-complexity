"""Table 1: exact E(p), T(p) by interval arithmetic (python-flint). Prints the table and checks the signs of T at the ends."""
import math
from flint import arb, fmpq, ctx
ctx.prec=200
ROWS=[(3,20,'1/5','790350000/10^9','823354962/10^9','823355466/10^9'),(3,30,'3/20','826283332/10^9','855292915/10^9','855293800/10^9'),(3,40,'3/20','832237500/10^9','866364270/10^9','866364791/10^9'),(3,60,'1/10','869275831/10^9','898463763/10^9','898464654/10^9'),(3,100,'3/100','930473000/10^9','943873453/10^9','943874271/10^9'),(4,40,'1/10','915295000/10^9','926423882/10^9','926424562/10^9'),(4,40,'3/20','891345000/10^9','909814361/10^9','909814925/10^9'),(4,40,'1/5','871147500/10^9','896589223/10^9','896590000/10^9'),(4,50,'3/20','891542000/10^9','912331748/10^9','912332383/10^9'),(4,60,'3/25','904909164/10^9','923174981/10^9','923175539/10^9'),(4,100,'3/50','935884000/10^9','948582244/10^9','948583019/10^9')]
def Q(s): a,b=s.replace('10^9','1000000000').split('/'); return fmpq(int(a),int(b))
def mix(a,b,c): n=a+b*c; return [(a,1/n),(b,c/n)]
def xi(M,j,q):
    r=arb(0)
    for k,w in M:
        w=arb(w)
        for i in range(j): w=w*(k-i)
        r+=w*q**(k-j)
    return r
def values(M,p):
    p=arb(p);a,X,X1=xi(M,1,p),xi(M,0,p),xi(M,0,arb(1));th=X/(p*a)
    F=lambda u:-u.log()-(1-u)-th*(1-u)**2/u
    lo,hi=fmpq(1,10**9),fmpq(int(float((th/(1-th)).lower())*10**9),10**9)   # F<0 at lo; F increases on (0, th/(1-th))
    assert F(arb(lo))<0 and F(arb(hi))>0
    for _ in range(130):
        c=(lo+hi)/2;f=F(arb(c))
        if f<0: lo=c
        elif f>0: hi=c
        else: break
    u=arb(lo).union(arb(hi));t=(p*u/a).sqrt();m=(1-p)/((1-a)*t);be=(t-m)/(1-p);b0=(1-u)/(a*t)
    B=xi(M,2,arb(1));assert m*B.sqrt()<1 and t*xi(M,2,p).sqrt()<1 and 0<b0<be
    return b0*X+be*(X1-X)+m,(t/m).log()/2-be*(be*(X1-X)+m-a*t)/2
def Sigma(M,E):   # annealed exponent, floating point, displayed only
    X,B=float(xi(M,0,arb(1)).mid()),float(xi(M,2,arb(1)).mid());best=-9;D=X*(1+B)-1
    y=0.
    while y<6*math.sqrt(B):
        th=y*y/4/B-.5+.5*math.log(B) if y<=2*math.sqrt(B) else (lambda t:B*t*t/2-math.log(t))((y-math.sqrt(y*y-4*B))/2/B)
        best=max(best,.5+th-((1+B)*E*E-2*E*y+X*y*y)/D/2);y+=.0005*math.sqrt(B)
    return best
def dn(x,k): return math.floor(float(x.lower())*10**k)/10**k
def up(x,k): return math.ceil(float(x.upper())*10**k)/10**k
if __name__=='__main__':
    for a,b,c,p1,pl,pu in ROWS:
        M=mix(a,b,Q(c));E1,T1=values(M,Q(p1));El,Tl=values(M,Q(pl));Eu,Tu=values(M,Q(pu));assert T1>0 and Tl>0 and Tu<0 and E1<El<Eu
        dec='%g'%(float(Q(c).p)/float(Q(c).q))
        print(r'\(t^{%d}+%s\,t^{%d}\) & %.9f & %.7f & %.4f & %.4f & \((%.7f,\,%.7f)\) \\'%(a,dec,b,float(Q(p1).p)/float(Q(p1).q),up(E1,7),float(T1.mid()),Sigma(M,float(E1.mid())),dn(El,7),up(Eu,7)))
