"""Outward conditional angular cost of an explicit joint field/residual monitor."""
from pathlib import Path
import sys
P=Path(__file__).parent;sys.path.insert(0,str(P.parent/'e758-middle'))
import audit as A
from flint import arb as I
def run():
    q=I(sys.argv[1]);t=I('.99') if sys.argv[1]=='.69' else I('.98');a=I('-.12');e=A.e;m=2*e;eps=A.delta
    assert sys.argv[1] in ('.69','.72')
    A.n=256
    lo=A.c0-I('5e-15');hi=A.c0+I('5e-15')
    assert sum(p*z for p,z,_ in A.fields(lo))<0<sum(p*z for p,z,_ in A.fields(hi))
    vals=A.fields(lo.union(hi));w0=sum(w for w,z,v in vals)
    p=[w/w0 for w,_,_ in vals];v=sum(w*z for w,(_,_,z) in zip(p,vals));rv=v.sqrt()
    u=[z/rv for _,z,_ in vals]
    d,g,*h=map(I,(P/f'potential-0{sys.argv[1]}-256.txt').read_text().splitlines())
    test=list(map(I,(P/f'monitor-0{sys.argv[1]}-256.txt').read_text().splitlines()))
    n=len(p);assert len(test)==n==256
    ss=[1,-1];f=[(1+s*q)/2 for s in ss]
    # Fold both signs' conditional bin sums simultaneously.
    row=[[I(0)]*n for s in ss];Su=[[I(0)]*n for s in ss];Sg=[[I(0)]*n for s in ss]
    def add(i,j,b):
        for k,w in enumerate(b):
            pw=p[j]*w;row[k][i]+=pw;Su[k][i]+=pw*u[j];Sg[k][i]+=pw*test[j]
    for i in range(n):
        for j in range(i+1):
            mix=d*(u[i]+u[j])/2+g*u[i]*u[j];ell=h[i]+h[j]
            b=[(ell+s*mix).exp() for s in ss]
            add(i,j,b)
            if i!=j:add(j,i,b)
    Z=[sum(w*x for w,x in zip(p,k)) for k in row]
    corr=[(1-(1-eps)*sum(f[k]*row[k][i]/Z[k] for k in (0,1)))/eps for i in range(n)]
    assert min(x.lower() for x in corr)>0
    nu=sum(pi*x*y for pi,x,y in zip(p,corr,u));nf=sum(pi*x*y for pi,x,y in zip(p,corr,test))
    for k in range(2):
        for i in range(n):
            row[k][i]=(1-eps)*row[k][i]/Z[k]+eps*corr[i]
            Su[k][i]=(1-eps)*Su[k][i]/Z[k]+eps*corr[i]*nu
            Sg[k][i]=(1-eps)*Sg[k][i]/Z[k]+eps*corr[i]*nf
    sd=[sum(ss[k]*f[k]*row[k][i] for k in range(2)) for i in range(n)]
    sc=[sum(ss[k]*f[k]*Su[k][i] for k in range(2)) for i in range(n)]
    A0=sum(p[i]*u[i]*sd[i] for i in range(n))
    C=sum(p[i]*u[i]*sc[i] for i in range(n))
    gmean=2*[None];alpha=[];R=[];D=[];B=[];Diag=[];uu=[]
    for s in ss:
        rt=(1+s*q).sqrt();al=s*A0/rt;bt=rv/rt;rr=1+s*C-al**2;M=m+al*bt
        alpha.append(al);R.append(rr);D.append(al*bt);B.append(al*M+bt*rr)
        Diag.append(al**2*M+2*al*bt*rr);uu.append(rt)
    lm,vm=(I('-.05254'),I('1')) if sys.argv[1]=='.69' else (I('-.04265'),I('.99736'))
    ell=[(2*a-sum(Diag)-R[1]*lm)/R[0],lm]
    L=[x+y for x,y in zip(D,ell)]
    V=[(2*(v+a*a+t)-sum(z*z for z in B)-sum(rr*l*l for rr,l in zip(R,L))-R[1]*vm)/R[0],vm]
    g0=[((bi-al*z)/rt-rv)/t.sqrt() for bi,al,z,rt in zip(B,alpha,L,uu)]
    g1=(sum(L)/2-a)/t.sqrt();g2=(L[0]-L[1])/(2*t.sqrt())
    hmean=[sum(f[k]*row[k][i]*g0[k] for k in range(2))+g1*u[i]+g2*sc[i] for i in range(n)]
    sig=2*sum(pi*hh*ff for pi,hh,ff in zip(p,hmean,test))
    F2=sum(pi*z*z for pi,z in zip(p,test));FF=sum(p[i]*test[i]*sum(ss[k]*f[k]*Sg[k][i] for k in range(2)) for i in range(n))
    rad=I(0)
    for j,tg in enumerate(ss):
        norm=2*(F2+tg*FF)
        ctu=[(1+tg*s)/(I(2)*(1+tg*q)).sqrt() for s in ss]
        ku=2*sum(test[i]*p[i]*sum(f[k]*ctu[k]*row[k][i] for k in range(2)) for i in range(n))
        kw=I(2).sqrt()*sum(test[i]*p[i]*(u[i]+tg*sc[i]) for i in range(n))
        kz=(kw-alpha[j]*ku)/R[j].sqrt()
        rad+=V[j]*R[j]/(2*t)*(norm-ku**2-kz**2)
    assert rad>0
    val=sig**2/(2*rad);one=sum(pi*h*h for pi,h in zip(p,hmean))
    print('conditional mean L2 lower',one,'sum signal',sig,'projected angular variance upper',rad,'angular cost lower',val)
    def proves(k):return val>I(k)
    assert proves('.00045') and val<I('.00060') and not proves('.00060')
    print('same monitor at .00045, .00060:',proves('.00045'),proves('.00060'))
if __name__=='__main__':run()
