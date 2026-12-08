from pathlib import Path
from scipy.special import roots_legendre
import sys,numpy as np,json
P=Path(__file__).parent;sys.path.insert(0,str(P.parent.parent/'e758-middle'))
import full
cfg=json.loads((P/'law.json').read_text());full.a=float(cfg['a']);full.t=float(cfg['tau']);full.v=float(cfg['variance']);full.r=np.sqrt(full.v)
b=float(cfg['b']);L=float(cfg['L']);n=512;z,w=roots_legendre(12)
cuts=np.linspace(b,L,n+1);x=cuts[:-1,None]+np.diff(cuts)[:,None]*(z+1)/2
T=(x-full.m)/.7;coef=[float(cfg['lcenter']),*map(float,cfg['coeffs'])]
p=w*np.diff(cuts)[:,None]/2*np.exp(-(x-full.e)**2/2+np.polynomial.polynomial.polyval(T,[0,*coef]))
mass=p.sum(1);u=(p*(x-full.m)/full.r).sum(1)/mass;mass/=mass.sum()
full.law=lambda n,binned=False:(mass,u)
q=.9425;prev=np.loadtxt(P.parent/'shape-robust-96.txt');start=prev[np.abs(prev[:,0]-q).argmin(),2:4]
r=full.fit(q,start,n,True,True);i=1-q;A=r[1];C=r[2];R=1-C-A*A/i;D=-full.r*A/i;eta=r[3];lam=r[4]
ell=2*R*(lam+2*eta*D)/(1-4*eta*R);V=1/(1-2*eta*R)
print(r[:7],'negative ell,V',ell,V)
np.savetxt(P/'mutant-potential.txt',np.r_[r[-1],r[-2]],fmt='%.16g')
