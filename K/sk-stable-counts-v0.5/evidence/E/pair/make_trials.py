"""[수치만] Serialize finite decimal trial parameters for separate interval checking."""
import csv
from choices import get
from pair import P,one,soft
def go():
    with (P/'witness-spec.csv').open('w') as fo:
        wr=csv.writer(fo);wr.writerow(['level','e','q','mode','a','b','l','g','one_l','one_g','one_lower_l','one_lower_g','one_t'])
        cases=[(e,.5,'weighted') for e in (.69,.7,.72,.74)]
        cases += [(e,.5,'hard-negative') for e in (.69,.7,.72,.74)]
        cases += [(.74564,.74755,'hard-negative'),(.74565,.74755,'hard'),(.7457,.75,'hard'),(.747,.81,'hard'),(.75,.83,'hard')]
        for e,q,mode in cases:
            l,g,_,_,t,_=one(e);lt,gt,*_=one(e,1e-8)
            if mode=='weighted':
                a,b=soft(q,e,l,g)[1];x=[a,b,l,g]
            else:
                x,ex=get(e,q,1e-7 if e in (.74564,.74565) else 1e-6)
            wr.writerow(['[수치만]',e,q,mode,*[format(float(t),'.16g') for t in (*x,l,g,lt,gt,t)]])
if __name__=='__main__':go()
