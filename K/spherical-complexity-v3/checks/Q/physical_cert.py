"""Local root inclusions for the finite KDK equations, using ball Taylor jets."""
import csv
from pathlib import Path
from flint import arb as R, arb_series as S, arb_mat, ctx

ctx.prec=640
ctx.cap=3
A,B,d,b=R(16)/5,R(52)/5,R(7)/5,R(3)/10
base=Path(__file__).resolve().parent

def along(E,z,direction):
    k=len(z)//2; n=k+2
    t=[S([a,v],prec=3) for a,v in zip(z,direction)]
    zero=S([0],prec=3); one=zero+1
    q=[zero]+t[:k]; m=t[k:]
    f=[d*x+6*b*x**5 for x in q]
    mass=[v-u for u,v in zip([zero]+m,m+[one])]
    K=[[zero for j in range(n)] for i in range(n)]
    K[0][0]=1-sum(w*(d*x*x/2+b*x**6) for w,x in zip(mass,q))
    K[0][1]=K[1][0]=zero+A; K[1][1]=zero-B
    for j in range(1,k+1):
        K[0][j+1]=K[j+1][0]=-mass[j]*f[j]
        K[j+1][j+1]=-mass[j]*(d+30*b*q[j]**4)
    c,fp=1-q[-1],A-f[-1]
    vr=[zero,one]+[zero]*(k-1)+[-one]
    jump=[1/x for x in m]+[one]
    wts=[jump[0]]+[jump[i]-jump[i-1] for i in range(1,k+1)]
    ld=zero
    for j in reversed(range(k+1)):
        w=wts[j]
        ld+=w*(c/fp).log()
        for i in range(1,n):
            for l in range(1,i+1):
                val=w*(fp/c)*vr[i]*vr[l]
                K[i][l]+=val
                if i!=l: K[l][i]+=val
        if j:
            arg=m[j-1]; c+=arg*(q[j]-q[j-1]); fp+=arg*(f[j]-f[j-1])
            vr[j+1]+=arg
            if j>1: vr[j]-=arg
    matrices=[arb_mat([[K[i][j][o] for j in range(n)] for i in range(n)]) for o in range(3)]
    target=arb_mat(n,1,[E]+[R(0)]*(n-1))
    inv=matrices[0].inv()
    v0=inv*target
    v1=-inv*matrices[1]*v0
    v2=-inv*(matrices[2]*v0+matrices[1]*v1)
    mu=2*B*v0[1,0]
    assert mu>0 and mu<2*B.sqrt()
    return [(B.log()+ld[0]-E*v0[0,0])/2,(ld[1]-E*v1[0,0])/2,(ld[2]-E*v2[0,0])/2]

def jets(E,z):
    n=len(z)
    vec=[[int(i==j) for j in range(n)] for i in range(n)]
    t=[along(E,z,v) for v in vec]
    H=arb_mat(n,n)
    for i in range(n):
        H[i,i]=2*t[i][2]
        for j in range(i):
            mix=[a+b for a,b in zip(vec[i],vec[j])]
            H[i,j]=H[j,i]=along(E,z,mix)[2]-t[i][2]-t[j][2]
    return t[0][0],arb_mat(n,1,[v[1] for v in t]),H

def main():
    rows=list(csv.DictReader((base/'physical.csv').open()))
    assert len(rows)==12
    vals={}
    for row in rows:
        k=int(row['steps'])
        if k<3: continue
        n=2*k
        z=list(map(R,(row['overlap_knots']+' '+row['breakpoints']).split()))
        E=R(row['E'])
        for _ in range(4):
            _,g,h=jets(E,z); corr=h.solve(g)
            z=[(a-corr[i,0]).mid() for i,a in enumerate(z)]
        value,g,h=jets(E,z)
        inv=h.inv()
        Y=arb_mat([[inv[i,j].mid() for j in range(n)] for i in range(n)])
        rad=R('1e-65')
        box=[a+R(0,rad) for a in z]
        for v in (box[:k],box[k:]):
            assert all(i<j for i,j in zip([0]+v,v+[1]))
        aval,_,HH=jets(E,box)
        D=Y*HH
        contraction=max(sum(abs(int(i==j)-D[i,j]) for j in range(n)) for i in range(n))
        shift=max(abs(c) for c in (Y*g).entries())
        assert contraction<R('.001') and shift+rad*contraction<rad
        for size in range(1,n+1):
            assert arb_mat([[HH[i,j] for j in range(size)] for i in range(size)]).det()>0
        def within(tol):
            return abs(aval-R(row['stationary_action_numeric']))<tol
        assert within(R('1e-20'))
        vals[row['E'],k]=aval
        wrong_box=box.copy()
        wrong_box[0]+=R('.0001')
        mutated_score=along(E,wrong_box,[1]+[0]*(n-1))[1]
        assert not mutated_score.contains(0)
        print(row['E'],k,'stationary value',aval.str(26),'contraction <',contraction.upper().str(3),'shift <',shift.upper().str(3))
    for E in ('1.60','1.63','1.66'):
        gap=vals[E,3]-vals[E,4]
        assert gap>R('1e-13')
        print(E,'3-step minus 4-step:',gap.str(18),'; 1e-13 equality tolerance rejected.')
if __name__=='__main__': main()
