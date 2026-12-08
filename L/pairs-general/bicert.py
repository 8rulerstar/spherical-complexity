"""Rational bivariate Bernstein test for the entire p=4 contact parameter range."""
from fractions import Fraction as F
from math import comb
from pathlib import Path
from time import perf_counter
import json
from obstruction import I, log_pos, UNIT

class BPoly(dict):
    def __add__(self,other):
        out=self.copy()
        for ij,b in poly(other).items(): out[ij]=out.get(ij,0)+b
        return clean(out)
    __radd__=__add__
    def __neg__(self): return BPoly((ij,-v) for ij,v in self.items())
    def __sub__(self,other): return self + (-poly(other))
    def __rsub__(self,other): return poly(other) + (-self)
    def __mul__(self,other):
        out={}
        for (i,j),a in self.items():
            for (k,l),b in poly(other).items():
                m=(i+k,j+l);out[m]=out.get(m,0)+a*b
        return clean(out)
    __rmul__=__mul__
    def __pow__(self,n):
        assert type(n)==int and n>=0
        if n==0: return poly(1)
        if n==1: return self
        h=self**(n//2)
        return h*h*(self if n%2 else 1)

def poly(v):return v if isinstance(v,BPoly) else BPoly({(0,0):F(v)})
def clean(d):return BPoly((ij,v) for ij,v in d.items() if v)
X=BPoly({(1,0):1}); S=BPoly({(0,1):1})

def numerator(branch,s0,s1,terms,p=4,sign=1):
    # Local x,zeta belong to [0,1]. Form in unshifted S to remove its cubic zeros.
    assert p>=4 and sign in (-1,1)
    if p%2==0:
        assert sign==1
        x=X; t=x**((p-2)//2)
        R=sum(x**k for k in range((p-2)//2));Rden=poly(1)
    else:
        q=sign*X;x=q*q;t=q**(p-2)
        R=sum(q**k for k in range(p-2));Rden=1+q
    if branch=='max':
        u=S*(2+S)*F(1,p-1)
        g=(2+S)*(1+u)*p
        y=F(1,2)*(2+u)*(2+S)*p
        z=2*(p-1)*(1+u)+(2+S)
    elif branch=='all':
        u=S
        g=(1+u)*(2+p*u)
        y=F(1,2)*(2+u)*(2+p*u)
        z=(2+u)*(1+(2-F(2,p))*u)
    elif branch=='outer':
        u=S; g=1+u; y=(2+u)*F(1,2); z=1+F(1,p)*u
    else: raise ValueError(branch)
    den0=(1+x)*(1+x*t)
    den=den0*Rden;w=2*(1+x*t)*Rden;h=p*u*t*(1+x)*Rden;b=u*R*den0
    pre=w*b*y*y+w*h*(y-z)**2+h*b*z*z
    den0=(w+b+h)*den*g*g
    n=x*u*R*(2+u+u*t);d=2*(1+u)**2*Rden+n
    common=d**(2*terms-1)
    cost=sum(F(1,2*k+1)*(n**(2*k+1))*(d**(2*(terms-1-k))) for k in range(terms))
    num=x*pre*common-den0*cost
    m=4 if p%2 else 2
    assert min(i for i,j in num)>=m and min(j for i,j in num)>=3
    reduced=BPoly(((i-m,j-3),v) for (i,j),v in num.items())
    # Remove factors 1-|q| introduced by positive common denominators on the odd negative branch.
    if p%2 and sign<0:
        J=max(j for i,j in reduced); M=max(i for i,j in reduced)
        while all(sum(reduced.get((i,j),0) for i in range(M+1))==0 for j in range(J+1)):
            out={}
            for j in range(J+1):
                partial=F(0)
                for i in range(M):
                    partial+=reduced.get((i,j),0)
                    if partial:out[i,j]=partial
            reduced=BPoly(out);M-=1
    # Coefficients of the transformed polynomial with S=s0+(s1-s0)y.
    sub={}
    for (i,j),v in reduced.items():
        for k in range(j+1):
            ij=(i,k)
            sub[ij]=sub.get(ij,0)+v*comb(j,k)*(s1-s0)**k*s0**(j-k)
    return clean(sub)

def controls(P):
    # In each coordinate convert exact monomial coefficients to the Bernstein basis.
    M=max(i for i,j in P);N=max(j for i,j in P)
    temp={}
    for (i,j),v in P.items():
        for k in range(i,M+1):
            h=(k,j);temp[h]=temp.get(h,0)+F(comb(k,i),comb(M,i))*v
    grid=[[F(0)]*(N+1) for _ in range(M+1)]
    for (k,j),v in temp.items():
        for l in range(j,N+1):grid[k][l]+=v*F(comb(l,j),comb(N,j))
    return grid

def split(seq):
    l,r=[seq[0]],[seq[-1]]
    while len(seq)>1:
        seq=[(s+t)/2 for s,t in zip(seq,seq[1:])];l.append(seq[0]);r.append(seq[-1])
    return l,list(reversed(r))

class Failed(Exception): pass

def cover(P):
    G=controls(P)
    todo=[(G,F(0),F(1),F(0),F(1),0)]
    cells=[]
    while todo:
        grid,a,b,c,d,k=todo.pop()
        top=max(map(max,grid))
        if top<=0:
            # A zero control at the single corner (|q|,u)=(1,0) is admissible.
            # Every other corner of each leaf is strictly negative, hence so are all edges
            # except the isolated corner itself, by positivity of the Bernstein basis.
            all_corners=[(X,Y,grid[i][j]) for X,i in ((a,0),(b,-1)) for Y,j in ((c,0),(d,-1))]
            if all(z<0 or (X==1 and Y==0) for X,Y,z in all_corners):
                cells.append((a,b,c,d,top));continue
        for xi,i in [(a,0),(b,-1)]:
            for sj,j in [(c,0),(d,-1)]:
                if grid[i][j]>0:raise Failed(xi,sj,grid[i][j])
        assert k<30
        if k%2:
            rows=[split(row) for row in grid]
            m=(c+d)/2
            sub=[([row[0] for row in rows],a,b,c,m,k+1),([row[1] for row in rows],a,b,m,d,k+1)]
        else:
            cols=[split(list(col)) for col in zip(*grid)]
            m=(a+b)/2
            sub=[(list(zip(*(z[0] for z in cols))),a,m,c,d,k+1),(list(zip(*(z[1] for z in cols))),m,b,c,d,k+1)]
        todo.extend(sub)
    assert sum((b-a)*(d-c) for a,b,c,d,t in cells)==1
    return cells

if __name__=='__main__':
    assert __debug__
    start=perf_counter()
    tasks=[('all',0,1,4),('max',0,1,4),('outer',1,F('1.57'),4)]
    records={}
    for label,s0,s1,n in tasks:
        print('building', label,s0,s1,n,flush=True)
        P=numerator(label,F(s0),F(s1),n)
        cells=cover(P)
        print('passed',label,len(cells),flush=True)
        records[label]=[[str(v) for v in row] for row in cells]
    w=F('1.57');T=log_pos(I(1+w))/2-(2*w+3*w*w+2*w**3/4)/(4*(1+w)**2)
    assert T.hi<0
    try:cover(numerator('outer',F(1),F(2),4))
    except Failed as e: print('changed interval rejected, x and normalized position:',e.args[:2])
    else:raise AssertionError
    Path(__file__).with_name('p4-ledger.json').write_text(json.dumps(records,indent=1)+"\n")
    print('Elapsed',perf_counter()-start)
