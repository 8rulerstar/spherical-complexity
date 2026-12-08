"""High precision check from a Cartesian frame; no even/odd-channel split."""
import mpmath as mp
mp.mp.dps=55
M=mp.matrix;diag=mp.diag
mm=mp.mpf('1.516');v=mp.mpf('.55005');aa=mp.mpf('-.098')
r=mp.sqrt(v)
def trace(M):return sum(M[i,i] for i in range(M.rows))
def frame(q,A,C,tt):
    m=mm;ss=mp.sqrt(1-q*q)
    U=M([[1,q],[0,ss],[0,0],[0,0]])
    z=mp.sqrt(1-A*A/(1-q*q))
    z12=(C+q*A*A/(1-q*q))/z
    z22=mp.sqrt(1-A*A/(1-q*q)-z12*z12)
    W=M([[0,A],[A/ss,-q*A/ss],[z,z12],[0,z22]])
    V=m*U+r*W
    O=M(4,4);O[:,0]=V[:,0];O[:,1]=(V[:,1]-q*V[:,0])/ss
    O[:2,2:]=O[2:,:2].T
    C0=W[2:,:]*W[2:,:].T
    D=[M(4,4) for j in range(3)]
    D[0][2,2]=mp.sqrt(2);D[1][3,3]=mp.sqrt(2)
    D[2][2,3]=1;D[2][3,2]=1
    B=O*W
    J=[d*W for d in D]
    gram=M([[trace(x.T*y) for y in J] for x in J])
    nu=(1-1/tt)/2;lam=aa*(1-4*nu)/2
    pin=M([lam*trace(W.T*x)+2*nu*trace(B.T*x) for x in J])
    kin=lam*trace(W.T*B)+nu*trace(B.T*B)+(pin.T*mp.lu_solve(mp.eye(3)-2*nu*gram,pin))[0]/2-mp.log(mp.det(mp.eye(2)-2*nu*C0))/2
    return kin-2*lam*aa-2*nu*(v+aa**2+tt)+aa**2/2+tt-1-mp.log(tt)
def eval_quad(tau):
    t=mp.mpf(tau)
    def direction(z,x,y):
        rr=mp.diff(lambda h:frame(h*z,h*x,h*y,t),0,2)/2
        return rr-v*z*z+mm*r*z*x+v*z*y+(v/2-1)*x*x-y*y/2
    c=direction(1,0,0);k=-direction(0,1,0);h=-direction(0,0,1)
    b=-(direction(0,1,1)+k+h)/2;d=direction(1,1,0)-c+k;e=direction(1,0,1)-c+h
    G=M([[c,d/2,e/2],[d/2,-k,-b],[e/2,-b,-h]])
    answer=mp.det(G)/(k*h-b*b)
    other=t*v*(v-(2-mm)*(2-aa-t))*((2+mm)*(2+aa-t)-v)/(8*(2-t)*(k*h-b*b))
    assert abs(answer-other)<mp.mpf('1e-44')
    assert abs(frame(0,0,0,t))<mp.mpf('1e-48')
    return answer
if __name__=='__main__':
    for t in ['.95853305785124','1','1.015']:
        c=eval_quad(t);print(t,mp.nstr(c,40))
        assert (c<0) == (t=='.95853305785124')
