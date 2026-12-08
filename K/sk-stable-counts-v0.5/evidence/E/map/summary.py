"""Select requested levels and locate a local saddle-node for the sampled crest."""
import csv
from scipy.optimize import root
from fractions import Fraction
import contact
import alternate
from contact import A,fr,proposal,Hess,P

def stationary(e,q):
    x=list(map(A,proposal(fr(e),fr(q))))
    H,h,d2,d1=Hess(x,A(q),A(e))
    return [float(d1.mid()),float((d2-(h.transpose()*H.solve(h))[0,0]).mid())]
def main():
    rows=list(csv.DictReader((P/'energy-map.csv').open()))
    assert len(rows)==397
    fold=[]
    for changed in (False,True):
        if changed: contact.block=alternate.block
        start=[.74415,.658] if not changed else [.7444,.634]
        sol=root(lambda eq:stationary(*eq),start,tol=1e-12)
        assert sol.success and max(map(abs,sol.fun))<1e-11
        e,q=sol.x
        x=list(map(A,proposal(fr(e),fr(q))))
        val=contact.rates(x,A(q),A(e))[0][0]-2*contact.single(fr(e),fr(e))[2]
        change_e=(stationary(e+1e-5,q)[0]-stationary(e-1e-5,q)[0])/(2e-5)
        change_q=(stationary(e,q+1e-5)[1]-stationary(e,q-1e-5)[1])/(2e-5)
        assert change_e>0 and change_q<0 and val<0
        print('local saddle-node numerical',changed,e,q,val,'mixed e-q',change_e,'third q',change_q)
        fold.append(sol.x)
    assert max(abs(fold[0]-fold[1]))<1e-9
    target=[float(rows[0]['e']),.68,.69,.70,.71,.72,.73,.74,.744,.7442,.745,.74564,.74564467,.74564468,.74565,.746,.747,.748,.75]
    with (P/'representative.csv').open('w') as fp:
        out=csv.DictWriter(fp,fieldnames=['e','J','compact_worst_q','compact_gap','interior_peak_q','interior_peak_excess','punctured_sup','worst_attained'],extrasaction='ignore')
        out.writeheader()
        for e in target:
            a=min(rows,key=lambda row:abs(float(row['e'])-e))
            assert abs(float(a['e'])-e)<2e-15
            out.writerow(a)
    print('representative',len(target),'energies; full map',len(rows))
if __name__=='__main__': main()
