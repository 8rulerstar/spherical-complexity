"""Interval check of the local-maximum example: p=5, beta=1, S=(29/20)m^5, m=31/50, E=1.795 and 1.801."""
from mpmath import iv
iv.dps=40
q=lambda a,b=1: iv.mpf(a)/iv.mpf(b)
p=5; r=q(29,20); m=q(31,50)
for E in (q(359,200),q(1801,1000)):
    t2=1-m*m; B=q(20); S=r*m**5; dS=5*r*m**4; ddS=20*r*m**3; x=5*E/iv.sqrt(B); s=(x-iv.sqrt(x*x-4))/2
    Phi=s*s/2-iv.log(s); A=(1+iv.log(4*t2))/2+Phi-dS**2*t2/10-(E-S)**2/2
    V=1-m**10-5*m**8*t2; Es=S+t2*dS/m; g=m**10*(E-Es)**2/(2*V)
    for n,v in (('x',x),('S t2 s/sqrtB (needs <1)',ddS*t2*s/iv.sqrt(B)),('E*',Es),('annealed maxima',A),('typical bound',A-g)): print(n,iv.nstr(v,12))
