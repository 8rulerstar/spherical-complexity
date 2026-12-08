"""Independent numerical endpoint evaluations via angular Hessians and direct semicircle."""
from independent import M,mp,weights,g,B,A,independent_rate
if __name__=='__main__':
    def depth(a):return (4*g*a+2*mp.sqrt(B))/6
    def j(e,a):
        shift=6*e-4*g*a
        def integrand(t):
            # For shift=2*sqrt(B) factor 1−cos(t) to avoid edge cancellation.
            x=abs(shift-2*mp.sqrt(B)+4*mp.sqrt(B)*mp.sin(t/2)**2)
            return 0 if x==0 else (2/mp.pi)*mp.sin(t)**2*mp.log(x)
        return (1-mp.log(A))/2-a*a/4-(e-g*a)**2/(2*weights[1])+mp.quad(integrand,[0,mp.pi/2,mp.pi])
    low=mp.findroot(lambda a:j(depth(a),a),(.65,.7));ac=M(23)/16
    upper=mp.findroot(lambda e:j(e,ac),(1.666,1.67))
    print('independent E-,E*,E1',*(mp.nstr(x,32) for x in [depth(low),depth(ac),upper]))
    assert abs(depth(low)-M('1.34553919872064134086648'))<M('6e-23')
    assert abs(upper-M('1.66853514848300932384313'))<M('6e-23')
    for e,a in [(depth(low),low),(depth(ac),ac),(upper,ac)]:
        for q in [M(i)/40 for i in range(1,40)]:
            assert independent_rate(q,e,a)<0
    print('39 angular covariance calculations at each endpoint are negative')
