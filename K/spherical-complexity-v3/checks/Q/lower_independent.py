"""Independent angular quadrature, original symmetric jet covariance and interval obstruction audit."""
import json
from pathlib import Path
import mpmath as mp

mp.mp.dps=54
root=Path(__file__).resolve().parent
rows=json.loads((root/'lower_trials.json').read_text())
references=['.06083513805905926079517404','.060835217058539831251048635',
            '.04062632738097540021693437','.040628003401767447314899191',
            '.019572844199736576205227291','.01957565125181155822820651']

def independent(row,reference):
    energy,k,alpha,radii,weights,bridge=row
    E,k,alpha,r=map(mp.mpf,[energy,k,alpha,bridge])
    rr=list(map(mp.mpf,radii)); ww=list(map(mp.mpf,weights))
    cuts=[0]+[2*mp.asin(x/2) for x in rr]+[mp.pi]
    def measure(t):return 2*mp.sin(t)**2/mp.pi
    caps=[mp.quad(measure,[0,u]) for u in cuts[1:-1]]
    moments=[mp.mpf(0)]*3;entropy=mp.mpf(0)
    for j,(left,right) in enumerate(zip(cuts,cuts[1:])):
        added=sum(alpha*w/v for v,w in zip(caps[j:],ww[j:]))
        def density(t):
            y=4*mp.sin(t/2)**2
            bulk=(1-alpha)*(1-k)*2/mp.pi*mp.cos(t/2)**2/((1-k)**2+k*y)
            return bulk+added*measure(t)
        for p in range(3):
            moments[p]+=mp.quad(lambda t:density(t)*(2*mp.cos(t))**p,[left,right])
        entropy+=mp.quad(lambda t:measure(t)*mp.log(density(t)/measure(t)) if measure(t)>0 else 0,[left,right])
    assert abs(moments[0]-1)<mp.mpf('1e-50')
    a=moments[1];v=moments[2]-a*a
    g=mp.sqrt(mp.mpf('.35')); b=mp.mpf('.30');A=mp.mpf('3.2');B=mp.mpf('10.4')
    shift=6*E-4*g*a
    angle=mp.acos(shift/(2*mp.sqrt(B)))
    om=mp.quad(lambda t:measure(t)*mp.log(t0) if (t0:=abs(2*mp.sqrt(B)*mp.cos(t)-shift)) else 0,[0,angle,mp.pi])
    J=(1-mp.log(6*b))/2+om-(E-g*a)**2/(2*b)-mp.mpf('.7')*v/(6*b)+entropy/2
    assert abs(mp.mpf(reference)-J)<mp.mpf('7e-26'),(reference,J)
    f=(1-mp.log(A))/2+om-(E-g*a)**2/(2*b)-a*a/4
    q=r;z=mp.sqrt(1-q*q)
    # Component values and the gradient toward the other point, conditioned to zero.
    A0=mp.diag([mp.mpf('.7'),b,A])
    grad=mp.mpf('1.4')*q+6*b*q**5
    cross=mp.matrix([[mp.mpf('.7')*q**2,0,mp.mpf('1.4')*q*z],[0,b*q**6,6*b*q**5*z],
         [mp.mpf('1.4')*q*z,6*b*q**5*z,(mp.mpf('1.4')+30*b*q**4)*z**2-q*grad]])
    target=mp.matrix([g*a,E-g*a,0])
    ex=mp.log((1-q*q)/(1-(grad/A)**2))/2+(target.T*(A0**-1-(A0+cross)**-1)*target)[0]+2*(f-J)
    assert -mp.mpf('.002')<ex<-mp.mpf('.000001')
    print(energy,len(rr)+1,'J',mp.nstr(J,30),'independent raw margin at bridge',mp.nstr(ex,15))
def audit_obstruction():
    I=mp.iv;I.dps=44
    def z(t):return I.mpf(t)
    q=z('.08');ell=z('.000009');lam=z('.49')*ell;g=I.sqrt(z('.35'));b=z('.3')
    a=z(['1.47327','1.47377'])
    d=2-a;beta=z(7)/9
    alpha=1-d/(1-beta*d)
    floor=(1-beta*d)**2/d
    assert alpha>z('.1074') and floor>z('.65')
    m=z('.1074')-2*z('.00000004')/lam-lam/((1-lam/(z('.65')*ell))*I.pi*z('.65')**2*I.sqrt(ell))
    entropy=-ell*I.sqrt(ell)*I.log(1-(q/m)**2)/(3*I.pi)
    y=2*g*(2-a)*q/(I.sqrt(1-q*q)*I.sqrt(6*b)); e=(z('1.6')-g*a)/I.sqrt(b)
    # Direct symmetric 2x2 block remainder, also bounding dispersal of the two plane targets.
    cov=I.matrix([[q**6,I.sqrt(z(6))*q**5],[I.sqrt(z(6))*q**5,5*q**4]])
    vec=cov*I.matrix([e,y]); err=(vec[0]**2+vec[1]**2+q**10*4*g*g*4/(6*b))/(1-z('.001'))
    net=(z('1.6')+g*a-4*g)**2*q**6/b-err-entropy
    assert net>z('2e-9') and net<z('5e-9')
    print('Independent interval raw lower estimator at q=.08 lies strictly between 2e-9 and 5e-9.')
if __name__=='__main__':
    for a,b in zip(rows,references,strict=True):independent(a,b)
    audit_obstruction()
