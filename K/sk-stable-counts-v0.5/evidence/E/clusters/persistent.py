"""Replay a prescribed-marginal witness after moving its support off zero."""
from one import P,I,D,PTH,entropy
import sys,importlib.util
src=PTH.parent/'pair-law'/'certify.py'
sp=importlib.util.spec_from_file_location('marginal_witness',src)
w=importlib.util.module_from_spec(sp);sp.loader.exec_module(w)
def run():
    c=w.load_cells();rs=w.check_marginals(c)
    loc,sq,J=w.quantile_moments();base=w.rate_gap(c,rs,loc,sq)
    m=P('1.5');G=P('0')
    for r,R,rows,z in zip(w.R,c,rs,w.SHIFT):
        y=[x-z for x in loc]
        diag=sum((a*(v-2*z*x+z.square()) for a,v,x in zip(rows,sq,loc)),P('0'))/w.DEN
        corr=sum((R[i][j]*y[i]*y[j] for i in range(w.N) for j in range(w.N)),P('0'))/w.DEN
        G+=(diag-r*corr)/(1-r.square())
    def score(b):
        k=1-P(b)/m
        return base+2*k.ln()+(1-k.square())*G-sum(((k*z+(1-k)*m).square()-z.square() for z in w.SHIFT),P(0))/2
    for b in ('.0001','.001','.002','.003','.004','.005','.01','.02','.10'):
        print('contracted cutoff',b,'pair excess over ORIGINAL 2J',score(b))
    b=P('.001');delta=P('5e-11')
    # ||Cov|| <= 2 sqrt(2) k sqrt(k)/n, ||Y|| <= sqrt(2*3*n).
    # lambda_min^+ >= 1-.831-4/n > .16 for large n.
    shift=4*P(3).sqrt()/P('.16')*delta.sqrt()
    def gap(r):
        h=b/2-4*P(3).sqrt()/P('.16')*r.sqrt()
        if h.upper<=0:return -entropy(r)
        assert h.lower>0
        return h.square()/4-entropy(r)
    assert gap(delta).lower>0 and gap(P('1e-7')).upper<0
    assert score('.001').lower>D('.00050') and score('.10').upper<0
    print('regression mean per spin <=',shift,'vs b/2',b/2,'tail slack',gap(delta),'enlarged-radius FAIL',gap(P('1e-7')))
if __name__=='__main__':
    if not __debug__:raise RuntimeError('Enable assertions')
    run()
