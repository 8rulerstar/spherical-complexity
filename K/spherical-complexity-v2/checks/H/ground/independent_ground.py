"""High-precision independent solution of the top-line variational equations."""
import mpmath as mp
mp.mp.dps=55
def solve(p,c0,start_q,delta):
    c=mp.mpf(c0)
    xi=lambda x:c*x**2+(1-c)*x**p
    a2=lambda x:mp.diff(xi,x,2)
    def get_phi(q,d):
        slope=(1/mp.sqrt(a2(q))-d)/(1-q)
        return lambda t: d+slope*(1-t)
    def stationary(q,d):
        h=get_phi(q,d)
        curv=lambda t:a2(t)-h(t)**(-2)
        return (mp.quad(curv,[q,1]),mp.quad(lambda t:(1-t)*curv(t),[q,1]))
    q,d=mp.findroot(stationary,(mp.mpf(start_q),mp.mpf(delta)),tol=mp.mpf('1e-47'))
    h=get_phi(q,d)
    lo=mp.quad(lambda t:mp.sqrt(a2(t)),[0,q])
    hi=mp.quad(lambda t:(a2(t)*h(t)+1/h(t))/2,[q,1])
    alg=mp.quad(lambda t:mp.sqrt(a2(t)),[0,1])
    def single(s,d):
        h=lambda t: d+s*(1-t)
        return (mp.quad(lambda t:a2(t)-1/h(t)**2,[0,1]), mp.quad(lambda t:(1-t)*(a2(t)-1/h(t)**2),[0,1]))
    s,d1=mp.findroot(single,(mp.mpf('.7'),mp.mpf('.3')))
    trial=mp.quad(lambda t:(a2(t)*(d1+s*(1-t))+1/(d1+s*(1-t)))/2,[0,1])
    assert alg<lo+hi<trial and max(map(abs,stationary(q,d)))<mp.mpf('1e-45')
    return q,lo+hi,alg,trial
if __name__=='__main__':
    for p,c,q,d,pstar in [(6,'.7','.38','.29','1.68715113483402292488896463202014005284847216'),
                            (6,'.5','.17','.23','1.793630864343628256622229532343821480507'),
                            (4,'.7','.14','.44','1.57961185805936349973449557746391621628')]:
        result=solve(p,c,q,d)
        print(p,c,*(mp.nstr(r,40) for r in result))
        assert abs(result[1]-mp.mpf(pstar))<mp.mpf('1e-38')
