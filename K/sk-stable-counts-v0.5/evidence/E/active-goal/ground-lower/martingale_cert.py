"""Nested Gaussian quadrature with Arb Cauchy remainders for a martingale lower."""
import math
import sys
from flint import arb as A,acb as Z,ctx
ctx.prec=85
C=A('.85'); invsq=(A(2)).rsqrt(); phi0=(2*A.pi()).rsqrt()
Z0=(C*C/2).exp()*(-C*invsq).erfc()
def pars(v):
    u=1-v*v; den=1+u*u; r=2*u/den; sd=v*v*(2-v*v)/den
    multiplier=8*v*v*r*((2-v*v)/den).sqrt(analytic=True)/den
    return r,sd,multiplier
def core(y,r,sd):
    A1=C*r*sd*y
    shift=(C*sd)**2/2
    a=(A1+shift).exp()*(-invsq*(r*y+C*sd)).erfc()/2
    d=(-A1+shift).exp()*(-invsq*(-r*y+C*sd)).erfc()/2
    z=a+d
    b=4*C*sd*a*d/z**2+2*phi0*(-(r*y)**2/2).exp()/z
    base=2*phi0*(-(sd*y)**2/2).exp()*z*b/Z0
    return base,base*b
def node_ball(mid,width,radius):
    return Z(mid+A(0,(width/2+radius).upper()),A(0,radius.upper()))
def gauss(n):
    return [A.legendre_p_root(n,j,weight=True) for j in range(n)]
def rule_error(w,r,n):
    return w*(w/r)**(2*n)/((2*n+1)*math.comb(2*n,n)**2)

def run(outer,ys,order,parts=1,part=0):
    y_max=A(7)
    dv=A(1)/outer;dy=y_max/ys
    vy_nodes=gauss(order)
    outer_rule=[((A(i)+A('.5'))*dv,i) for i in range(outer) if i%parts==part]
    rates=[]
    ei=rule_error(dy,dy,order)
    eo=rule_error(dv,dv,order)
    y_cells=[((A(j)+A('.5'))*dy,[(Z((A(j)+A('.5'))*dy+dy*p/2),w*dy/2) for p,w in vy_nodes]) for j in range(ys)]
    todo=[(center,oi,dv,0) for center,oi in reversed(outer_rule)]
    while todo:
        center,oi,width,depth=todo.pop()
        vb=node_ball(center,width,width)
        r,sd,f=pars(vb)
        integ=(Z(0),Z(0))
        for yc,_ in y_cells:
            yy=Z(yc+A(0,(dy/2).upper()))
            u1,u2=core(yy,r,sd)
            integ=(integ[0]+dy*u1,integ[1]+dy*u2)
        bound=f*integ[0]*integ[1].sqrt(analytic=True)
        if not bound.is_finite() or abs(bound).upper()>1000:
            assert depth<18,(oi,center,integ)
            todo.extend([(center+width/4,oi,width/2,depth+1),(center-width/4,oi,width/2,depth+1)])
            continue
        err=rule_error(width,width,order)*abs(bound).upper()
        local=A(0)
        for q,wt in vy_nodes:
            vv=center+width*q/2;r,sd,f=pars(Z(vv))
            isum=[A(0),A(0)];error=[A(0),A(0)]
            for yc,nodes in y_cells:
                z=core(node_ball(yc,dy,dy),r,sd)
                assert all(j.is_finite() for j in z),('inner box',vv,yc)
                for j in range(2): error[j]+=ei*abs(z[j]).upper()
                for y,w in nodes:
                    val=core(y,r,sd)
                    for j in range(2):isum[j]+=w*val[j].real
            omg=[x+A(0,e.upper()) for x,e in zip(isum,error)]
            assert omg[1]>0 and f.real>=0
            local+=width*wt/2*f.real*omg[0]*omg[1].sqrt()
        rates.append(local+A(0,err.upper()))
        if (len(rates) % 25)==0: print('panels',len(rates),'last',rates[-1],flush=True)
    answer=sum(rates,A(0))
    if parts==1:
        assert A('.76305')<answer<A('.76308'),answer
        assert not (answer>A('.76308'))
        print('computed .76308 lower on truncated estimator rejected',flush=True)
    print('enclosed contribution',part,parts,answer,flush=True)
if __name__=='__main__': run(*map(int,sys.argv[1:]))
