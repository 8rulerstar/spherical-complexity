"""Energy-overlap scan with batched KKT solves and separate finite-overlap optimization."""
from pathlib import Path
from fractions import Fraction
import csv,math,sys
import numpy as np
from scipy.special import ndtr,owens_t
from scipy.optimize import minimize_scalar
here=Path(__file__).absolute().parent
sys.path.insert(0,str(here.parents[1]/'pair'))
from pair import one, solve, evaluate

def block(z,r,l,g):
    vp=(1+r)/(1-2*g*(1+r));vm=(1-r)/(1-2*g*(1-r))
    sig=np.sqrt((vp+vm)/2);rho=(vp-vm)/(vp+vm)
    h=z/(1+r)+l;mu=h*vp;t=mu/sig
    factor=np.sqrt((1-rho)/(1+rho))
    p=ndtr(t)-2*owens_t(t,factor)
    assert np.all(p>0)
    pt=np.sqrt(2/np.pi)*np.exp(-t*t/2)*ndtr(t*factor)/p
    pr=np.exp(-t*t/(1+rho))/(2*np.pi*np.sqrt(1-rho*rho)*p)
    mean=mu+vp*pt/(2*sig)
    dt=2*mu*vp/sig-t*(vp*vp+vm*vm)/(2*sig*sig)
    dr=2*(vp*vp-vm*vm-rho*(vp*vp+vm*vm))/(vp+vm)
    second=mu*mu+sig*sig+(pt*dt+pr*dr)/2
    logp=-z*z/(1+r)-np.log((1-2*g*(1+r))*(1-2*g*(1-r)))/2+h*h*vp+np.log(p)
    return logp,mean,second

def system(q,e,M,X):
    a,b,l,g=X.T;w=(1+q)/2
    jp,mp,sp=block(a,q,l,g);jm,mm,sm=block(b,-q,l,g)
    G=np.column_stack([mp-2*a,mm-2*b,w*mp+(1-w)*mm-2*e,w*sp+(1-w)*sm-M])
    H=math.log(2)-w*math.log(w)-(1-w)*math.log(1-w)
    R=H-(a*a+b*b)/2+w*jp+(1-w)*jm-4*l*e-2*g*M
    return G,R

def batched(q,e,M,X):
    # All rows on this particular energy/overlap mesh have an active upper variance gate.
    for _ in range(14):
        G,R=system(q,e,M,X)
        if abs(G).max()<3e-11:break
        deriv=[]
        for i in range(4):
            h=2e-6*(1+abs(X[:,i]))
            pert=X.copy();pert[:,i]+=h
            deriv.append((system(q,e,M,pert)[0]-G)/h[:,None])
        mat=np.stack(deriv,axis=2)
        step=np.linalg.solve(mat,G[:,:,None])[:,:,0]
        X=X-step
    assert abs(G).max()<3e-10 and np.all(X[:,-1]<0)
    return X,R

def refine(e,q0):
    l,g,J,_,_,M=one(e)
    last=np.array([e*(1+.3*q0),e*(1-.3*q0),l,g])
    def loss(q):
        nonlocal last
        last=solve(q,e,M,last)
        grad,_,R,_,_=evaluate(last,q,e,M)
        assert max(abs(grad))<3e-8 and last[-1]<0
        return 2*J-R
    opt=minimize_scalar(loss,bounds=(q0-.002,q0+.002),method='bounded',options={'xatol':1e-10})
    return opt.x,-opt.fun

def main():
    grid={Fraction(i,20000) for i in range(14000,15001)}
    extra={Fraction(745644590+j,10**9) for j in range(181)}
    energies=sorted(grid|extra)
    assert len(grid)==1001 and len(extra)==181 and len(energies)==1182
    e=np.array(list(map(float,energies)))
    args=np.array([one(val) for val in e]);l,g,J,M=[args[:,i] for i in (0,1,2,5)]
    X=np.column_stack([e,e,l,g]);qs=np.r_[np.arange(500)/500,.9998,1.]
    records=np.empty((len(e),len(qs)));records[:,0]=0.
    for i,q in enumerate(qs[1:-1],1):
        X,R=batched(q,e,M,X);records[:,i]=R-2*J
    records[:,-1]=-J # ± spin reversal leaves the same single-state event
    cols=['e','J','curvature_at_zero','sampled_punctured_q','sampled_punctured_delta','compact_q','compact_delta','compact_gap','interior_peak_q','interior_peak_delta','punctured_sup_with_limit','delta_at_q_0.8']
    def write_row(w,j):
        D=records[j];e0=e[j]
        peaks=[]
        for i in range(51,len(qs)-3):
            if D[i-1]<D[i] and D[i]>=D[i+1]:peaks.append(refine(e0,qs[i]))
        candidates=[(.1,D[50]),(.9998,D[-2]),(1.,D[-1]),*peaks]
        hot=max(candidates,key=lambda pair:pair[1])
        pk=max(peaks,key=lambda pair:pair[1]) if peaks else ('','')
        ix=1+np.argmax(D[1:])
        w.writerow([format(e0,'.11f'),J[j],0,qs[ix],D[ix],*hot,-hot[1],*pk,max(0,hot[1]),D[400]])
    with (here/'energy-scan.csv').open('w') as f,(here/'contact-scan.csv').open('w') as z:
        w,wc=csv.writer(f),csv.writer(z);w.writerow(cols);wc.writerow(cols)
        for j,val in enumerate(energies):write_row(w if val in grid else wc,j)
    # On the dense energy mesh, retain the full q curve at the endpoint of specific interest.
    with (here/'e070-overlap.csv').open('w') as f:
        w=csv.writer(f);w.writerow(['e','q','R_minus_2J'])
        w.writerows([.70,q,d] for q,d in zip(qs,records[0]))
    assert (records[0,1:]<0).all()
    assert -.040138<records[0,400]<-.040137
    assert -1.9e-5<records[0,50]<-1.7e-5
    print('base energies',len(grid),'superposed contact energies',len(extra),'q nodes',len(qs),'all three lists include endpoints')
    print('e=.70 strictly negative sampled positive overlaps',int(np.sum(records[0,1:]<0)),'delta(.8)',records[0,400])
    for x in [Fraction('.745644677'),Fraction('.745644678')]:
        a=min(csv.DictReader((here/'contact-scan.csv').open()),key=lambda r:abs(float(r['e'])-float(x)))
        assert (float(a['interior_peak_delta'])>0)==(x>Fraction('.7456446775'))
        print('contact mesh',a['e'],a['interior_peak_q'],a['interior_peak_delta'])
if __name__=='__main__':main()
