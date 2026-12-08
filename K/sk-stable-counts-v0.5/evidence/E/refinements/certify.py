"""Outward certificate for two individual moment-refined energy slices."""
import csv,sys
from pathlib import Path
D=Path(__file__).absolute().parent
sys.path.insert(0,str(D.parent/'lower/exact'))
from cap_verify import central,upper,params,A,S,ctx,entropy,log2
from verify import normal,cdf,orth,altered_pair_control
ctx.prec=125
ctx.cap=6
d,h,k=map(A,['2.3','1.82','.00144'])

def normal_integrals(mu,sd,d,p):
    mass=cdf(mu/sd);edge=sd*normal(mu/sd); vals=[mass]
    for j in range(1,p+1):
        prev=sd**2*(j-1)*vals[-2] if j>=2 else 0
        vals.append((mu-d)*vals[-1]+prev+(-d)**(j-1)*edge)
    return vals

def tilted(z,r,l,g,order,margin=0):
    u,w=1+r,1-r
    vp,vm=u/(1-2*g*u),w/(1-2*g*w)
    sig=((vp+vm)/2).sqrt();rho=(vp-vm)/(vp+vm)
    shift=(z-margin)/u+l+2*margin*g;mu=shift*vp;t=mu/sig
    pr=orth(t,rho,order)
    sd=sig*(1-rho*rho).sqrt()
    cond=normal_integrals(mu*(1-rho),sd,d,7)
    edge=sig*normal(t)
    vals=[pr]
    for j in range(1,9):
        prev=sig**2*(j-1)*vals[-2] if j>=2 else 0
        vals.append((mu-d)*vals[-1]+prev+edge*((-d)**(j-1)*cond[0]+rho*cond[j-1]))
    m=[a/pr for a in vals]
    V=m[2]-m[1]**2
    Y=m[4]-2*h*m[2]+h*h
    Y2=m[8]-4*h*m[6]+6*h*h*m[4]-4*h**3*m[2]+h**4
    J=-(z-margin)**2/u+2*(l*margin+g*margin**2)-((1-2*g*u)*(1-2*g*w)).log()/2+shift**2*vp+pr.log()
    denom=1-2*k*Y
    assert denom[0]>0 and 2*g+4*k*h < 0
    penalty= -2*k*Y+2*k*k*Y2
    residual=(m[1]+d+margin-2*z)**2 + 4*k*k*V*Y2/denom**2
    return -z*z/2+u*(J+penalty)/2+residual

def full(q,prm,trial,Y0,order,margin=0):
    m,v,M,l0,g0,s=prm
    ap,am,l,g=trial
    qq=S([q,1] if order>1 else [q],prec=order)
    return log2+entropy((1+qq)/2)+tilted(ap,qq,l,g,order,margin)+tilted(am,-qq,l,g,order,margin)-2*l*m-2*g*M+2*k*Y0-2*s

def certify(e):
    rows=[r for r in csv.DictReader((D/'trials.csv').open()) if r['e']==e]
    assert len(rows)==500
    prm=params(e,0,rows[0]['t']); m,v,M,l,g,s=prm
    A1=(1-2*g);mu=(l+m/2)/A1
    base=normal_integrals(mu,1/A1.sqrt(),d,4)
    Y0=(base[4]-2*h*base[2]+h*h*base[0])/base[0]
    coeff=[A(rows[2][k]) for k in ('z2','l2','g2')]
    at0=central(A(0),prm,coeff)
    assert all(at0[j].contains(0) for j in range(4)) and at0[4]<0
    panels=[]
    def split(i,a,b,depth=0):
        lo,hi=A(a)/1000,A(b)/1000;mid=(lo+hi)/2;q=lo.union(hi)
        try:
            if i is None:
                val=central(q,prm,coeff)[4];kind='central'
            else:
                tr=tuple(A(rows[i][k]) for k in ('a','b','l','g'))
                def fun(o,center,reinforced):
                    return full(center,prm,tr,Y0,o) if reinforced else upper(center,prm,tr,False,o)
                def bound(reinforced):
                    return fun(1,mid,reinforced)[0]+fun(2,q,reinforced)[1]*(q-mid)
                val=bound(False);kind='base'
                if not (val<0) and .60<float(mid)<.88:
                    val=bound(True);kind='four'
            good=val.is_finite() and val<0
        except (ArithmeticError,ValueError,ZeroDivisionError):
            good=False
        if good:
            panels.append((kind,a,b,float(val.upper())))
        elif depth>=20:raise ValueError((e,i,a,b,val))
        else:
            split(i,a,(a+b)/2,depth+1);split(i,(a+b)/2,b,depth+1)
    split(None,0,100)
    for j in range(50,499):split(j,2*j,2*j+2)
    assert panels[0][1]==0 and panels[-1][2]==998 and all(x[2]==y[1] for x,y in zip(panels,panels[1:]))
    # Hamming entropy below single rate suffices with a small fixed window.
    assert entropy(A('.001')) < s
    path=D/('panels-'+e+'.csv')
    with path.open('w') as f:
        w=csv.writer(f);w.writerow(['method','1000q_lo','1000q_hi','upper_display']);w.writerows(panels)
    for kind in ['central','base','four']:
        vals=[p[3] for p in panels if p[0]==kind]
        print(e,kind,len(vals),max(vals),flush=True)
    # Changing the claimed sign at an actual hard-positive window probes whether the
    # higher moments are doing work. The exact primal witness is checked separately.
    q=A('.749');r=rows[374];tr=[A(r[n]) for n in ('a','b','l','g')]
    val=full(q,prm,tr,Y0,1)[0]; without=upper(q,prm,tr,False,1)[0]
    assert val<0 and without>0
    shifted=tr.copy();shifted[0]+=A('.1')
    altered=full(q,prm,shifted,Y0,1)[0]
    assert altered>0
    print(e,'J',s,'q=.749 upper',val,'unrefined trial',without,'FAIL displaced upper',altered,flush=True)
if __name__=='__main__':
    if not __debug__:raise RuntimeError('Enable assertions.')
    for e in sys.argv[1:] or ['0.74565','0.7457','0.74574']:certify(e)
