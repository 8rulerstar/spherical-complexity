"""Numerical samples and trial parameters. No sample certifies a sign."""
import csv,gzip,math,sys
from pathlib import Path
P=Path(__file__).absolute().parent
sys.path.insert(0,str(P.parent/'pair'))
from pair import one,solve,evaluate,np
from choices import quad_solve,quad_mom
from scipy.optimize import root
from scipy.optimize import minimize_scalar,brentq

ec=.672132975880878
def probe(e,q,x=None):
    l,g,J,_,t,M=one(e)
    if x is None:x=np.array([e,e,l,g])
    x=solve(q,e,M,x)
    residual,primal,dual,_,_=evaluate(x,q,e,M)
    assert x[-1]<1e-10
    assert max(abs(residual[:3]))<2.e-7 and max(residual[3],0)<2e-7
    return x,dual-2*J

def main():
    E=sorted(set([ec,.74564,.745644,.7456446,.74564467,.74564468,.74565,
                  *[v/100000 for v in range(67220,75001,20)]]))
    layers=[]
    with gzip.open(P/'pair-grid.csv.gz','wt') as off,(P/'energy-map.csv').open('w') as small:
        wr,ws=csv.writer(off),csv.writer(small)
        wr.writerow(['e','q','Delta','z_plus','z_minus','linear','quadratic'])
        ws.writerow(['e','J','compact_worst_q','compact_excess','compact_gap','interior_peak_q','interior_peak_excess','punctured_sup','worst_attained'])
        for e in E:
            l,g,J,_,t,M=one(e);x=np.array([e,e,l,min(0,g)])
            grid=[]
            for i in range(501):
                q=i*.002 if i<500 else .9998
                if q==0:d=0.
                else:
                    x=solve(q,e,M,x);res,R,U,_,_=evaluate(x,q,e,M)
                    assert np.max(np.abs(res[:3]))<3.e-7
                    assert x[-1]<1.e-10 and (abs(res[3])<3.e-7 or (x[-1]==0 and res[3]<=0))
                    d=U-2*J
                wr.writerow((f'{e:.16g}',f'{q:.4f}',f'{d:.12g}',*[f'{v:.14g}' for v in x]))
                grid.append((q,d,x.copy()))
            peaks=[]
            for i in range(51,len(grid)-1):
                if grid[i-1][1]<grid[i][1]>=grid[i+1][1]:
                    x0=grid[i][2]
                    res=minimize_scalar(lambda z:-probe(e,z,x0)[1],bounds=(grid[i-1][0],grid[i+1][0]),method='bounded',options={'xatol':2e-10})
                    peaks.append((res.x,-res.fun))
            peak=max(peaks,key=lambda a:a[1]) if peaks else ('','')
            compact=max([(grid[50][0],grid[50][1]),(grid[-1][0],grid[-1][1]),*peaks],key=lambda a:a[1])
            ws.writerow([f'{e:.16g}',J,*compact,-compact[1],*peak,max(0.,compact[1]),int(compact[1]>0)])
    validate(len(E))

def validate(count=397):
    def top(e):
        res=minimize_scalar(lambda z:-probe(e,z)[1],bounds=(.71,.79),method='bounded',options={'xatol':3e-10})
        return res.x,-res.fun
    newton=brentq(lambda e:top(e)[1],.74564,.74565,xtol=8e-15)
    q,d=top(newton)
    print('finite-overlap contact',newton,q,d,'rows',count,flush=True)
    with (P/'independent.csv').open('w') as f:
        w=csv.writer(f);w.writerow(('e','q','cdf_minus_product','rotated_integral_minus_product','residual'))
        for e in [ec,.69,.72,.74,.74564,newton,.74565,.75]:
            for q in [.1,.50,.74755,.90]:
                l,g,J,_,t,M=one(e);x,d=probe(e,q)
                if x[3]<-1e-9:
                    y,r,err=quad_solve(e,q,M,x+np.array([.0001,-.0001,.0002,-.0001]))
                else:
                    w0=(1+q)/2; w1=1-w0
                    def eq(v,rate=False):
                        a,b,k=v
                        j0,m0,h0=quad_mom(a,q,k,0);j1,m1,h1=quad_mom(b,-q,k,0)
                        if rate:
                            assert w0*h0+w1*h1<M+1e-9
                            return math.log(2)-w0*math.log(w0)-w1*math.log(w1)-(a*a+b*b)/2+w0*j0+w1*j1-4*k*e
                        return [m0/2-a,m1/2-b,w0*m0+w1*m1-2*e]
                    z=root(eq,x[:3],tol=1e-11).x;r=eq(z,True);err=max(abs(v) for v in eq(z))
                assert abs(r-2*J-d)<3e-8 and err<3e-8
                w.writerow([e,q,d,r-2*J,err])
    print('independent integrator: 32/32')
if __name__=='__main__':main()
