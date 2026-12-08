"""Separate numerical check of total and maximum contacts via the unreduced six-coordinate jet."""
from mpmath import mp
mp.dps=80

def pair(p,u,q,maximum):
    c,b=mp.mpf('.5'),u/p
    y=(2+u)/(2*(1+u))
    if maximum:
        z=(2*mp.sqrt(1+(p-1)*u)-2*y)/p
    else:
        z=u*(u+2)*(2*p*u+p-2*u)/(p*(u+1)*(p*u+2))
    A=1+u
    d1=q+u*q**(p-1);d2=1+(p-1)*u*q**(p-2)
    M=mp.matrix(6,6)
    for k in range(2):
        for i,v in enumerate((c,b)):
            M[2*k+i,2*k+i]=v
            M[2*k+i,2*(1-k)+i]=v*q**((2,p)[i])
            h=(2,p)[i]*v*q**((2,p)[i]-1)*mp.sqrt(1-q*q)
            M[2*k+i,4+1-k]=M[4+1-k,2*k+i]=h
        M[4+k,4+k]=A
    M[4,5]=M[5,4]=(1-q*q)*d2-q*d1
    values=mp.matrix([y,z,y,z,0,0])
    return mp.log((1-q*q)/(1-(d1/A)**2))/2+y*y/c+z*z/b-(values.T*mp.lu_solve(M,values))[0]/2

if __name__=='__main__':
    assert __debug__
    for maximum in [False,True]:
        e=pair(12,mp.mpf('.004'),mp.mpf('.75'),maximum)
        assert mp.mpf('5.4903478101e-9')<e<mp.mpf('5.4903478103e-9') if not maximum else mp.mpf('-1.25550253791e-7')<e<mp.mpf('-1.25550253788e-7')
        print('p=12,u=.004,q=.75,'+('max' if maximum else 'all'),mp.nstr(e,47))
    for p in (11,12,100,1001):
        q=1-mp.mpf(3)/p
        alpha=mp.mpf('1e-10')
        scaled=pair(p,alpha/p,q,False)/(alpha**3)
        finer=pair(p,alpha/(10*p),q,False)/((alpha/10)**3)
        assert abs(scaled-finer)<mp.mpf('1e-10')
        assert (finer>0) == (p>=12)
        print('small admixture',p,mp.nstr(finer,25))
