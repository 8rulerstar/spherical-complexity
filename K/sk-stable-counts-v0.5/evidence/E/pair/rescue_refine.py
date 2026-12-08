"""[수치만] Locate the competing fixed-overlap peak at e=.75."""
from rescue import P,one,solve
from choices import quad_mom
import numpy as np
import csv,math
from scipy.optimize import brentq,minimize_scalar,root
from scipy.special import xlogy
def value(b,sl,q):
    e=.75;l,g,S,M=one(e,b,sl);x=np.array([e,e,l,g])
    for z in np.linspace(0.,q,max(3,int(q*8))):x,R,err=solve(e,b,M,z,x)
    return R-2*S
def middle(b,sl):
    f=lambda q:-value(b,sl,q)
    m=minimize_scalar(f,bounds=(.66,.88),method='bounded',options={'xatol':1e-8})
    return m.x,-m.fun
def direct(e,b,l,g,q,M,initial):
    w=(1+q)/2;v=1-w
    def block(z,r,l,g):
        J,m,s=quad_mom(z-b,r,l+2*b*g,g)
        return J+2*(l*b+g*b*b),m+b,s+2*b*m+b*b
    def row(x):
        a,c,l,g=x;jp,mp,sp=block(a,q,l,g);jm,mm,sm=block(c,-q,l,g)
        eq=[mp-2*a,mm-2*c,w*mp+v*mm-2*e,w*sp+v*sm-M]
        R=math.log(2)-xlogy(w,w)-xlogy(v,v)-(a*a+c*c)/2+w*jp+v*jm-2*l*2*e-2*g*M
        return eq,R
    y=root(lambda x:row(x)[0],initial+np.array([.0001,-.00015,.00007,-.00005]),tol=2e-11)
    return row(y.x)[1]
def run():
    with (P/'rescue-contact.csv').open('w') as fo:
        wr=csv.writer(fo);wr.writerow(['level','variance_slack','margin_at_competing_contact','q_competing','one_rate','excess'])
        for sl in (0,.0001,.00025,.0005,.001,.0015,.0025,.004,.005):
            b=brentq(lambda z:middle(z,sl)[1],.075,.109,xtol=2e-9);q,f=middle(b,sl);S=one(.75,b,sl)[2]
            wr.writerow(['[수치만]',sl,b,q,S,f])
    sel=[(.093,.0001),(.095,.0005),(.0975,.001),(.1,.001),(.1,.0025),(.101,.0025),(.105,.0015)]
    grid=sorted(set([float(round(q,8)) for q in np.arange(0,.99801,.002)]+[.0002,.0005,.001,.997,.9985,.999,.9995]))
    with (P/'rescue-selected.csv').open('w') as ff,(P/'rescue-selected-curves.csv').open('w') as fo:
        wrc=csv.writer(fo);wrc.writerow(['level','b','V','q','hard_excess','residual'])
        wr=csv.writer(ff);wr.writerow(['level','e','b','V','one_rate','max_over_positive_q','positive_q_count','peak_q_66_to_88','peak_excess_66_to_88','independent_peak_excess','tail_cutoff_q','analytic_curvature','max_residual'])
        e=.75
        for b,sl in sel:
            l,g,S,M=one(e,b,sl);x=np.array([e,e,l,g]);rr=[];errs=[]
            for q in grid:
                x,R,er=solve(e,b,M,q,x);rr.append((q,R-2*S));errs.append(er);wrc.writerow(['[수치만]',b,.5-sl,q,R-2*S,er])
            qm,pk=middle(b,sl);xx=np.array([e,e,l,g])
            for z in np.linspace(0,qm,8):xx,R,er=solve(e,b,M,z,xx)
            R2=direct(e,b,l,g,qm,M,xx)-2*S
            dq=brentq(lambda d:-xlogy(d,d)-xlogy(1-d,1-d)-S,1e-10,.3)
            V=.5-sl;curve=V*((2*e)**2-(2-V)**2)/(2-V)
            wr.writerow(['[수치만]',e,b,V,S,max(x[1] for x in rr[1:]),len(grid)-1,qm,pk,R2,1-2*dq,curve,max(errs)])
if __name__=='__main__':run()
