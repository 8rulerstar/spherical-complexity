"""Two integer-rounded quadrature certificates for the thermal upper at fixed depths."""
import csv,sys,importlib.util
from math import nextafter,inf
from pathlib import Path
from flint import arb as A
sys.dont_write_bytecode=True
P=Path(__file__).absolute().parent
spec=importlib.util.spec_from_file_location('base_parisi',P.parent/'endpoint/shell_trial.py')
base=importlib.util.module_from_spec(spec);spec.loader.exec_module(base)
cases=[
 ('.760','5.24','.4124','.7530','.9345','.2703','.7974','1.6115'),
 ('.762','7.12','.4478','.7980','.9615','.2934','.8763','1.8941')]
def check(case,mesh,order):
 e,b,s,t,q,u,v,w=map(A,case)
 base.S,base.T,base.A0,base.B0,base.C0=s,t,u,v,w
 base.WIDTH=q-t
 base.DEN=mesh;base.STEP=A(1)/mesh;base.OUT=6*mesh;base.MID=5*mesh;base.weights.cache_clear()
 lo,hi=base.compute(b,order)
 # compute() uses terminal interval [T,1] in its action. Our interval ends at q.
 delta=b*w*(1-q*q)/4 + b*b*(1-q)**2/4
 lo,hi=lo+delta-b*e,hi+delta-b*e
 for z in (lo,hi):assert z>0
 assert hi< (A('.0257') if case[0]=='.760' else A('.0138'))
 assert lo> (A('.024') if case[0]=='.760' else A('.012')),(lo,hi)
 return lo,hi
if __name__=='__main__':
 if not __debug__:raise RuntimeError('Assertions required')
 rows=[]
 for case in cases:
  for den,ordr in ((220,12),(350,18)):
   lo,hi=check(case,den,ordr)
   if den==350:
    # A false cutoff below the enclosed trial must fail on the same interval.
    true_limit, false_limit = (('.025540003434','.0254') if case[0]=='.760'
                              else ('.013549071800','.0134'))
    def certificate(upper): return hi<A(upper)
    assert certificate(true_limit)
    assert not certificate(false_limit) and lo>A(false_limit)
    print('computed false upper excluded',case[0],false_limit,flush=True)
   row=[*case,den,ordr,nextafter(float(lo.lower()),-inf), nextafter(float(hi.upper()),inf)]
   rows.append(row);print(row,flush=True)
 with (P/'point-bounds.csv').open('w') as f:
  w=csv.writer(f);w.writerow(['e','beta','q1','q2','q3','mass1_scaled','mass2_scaled','mass3_scaled','mesh','series_order','trial_lo','trial_hi']);w.writerows(rows)
