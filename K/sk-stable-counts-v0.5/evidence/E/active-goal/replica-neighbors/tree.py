"""Decode the reference of a vector-pressure tree and control all three seed classes."""
from certify import *
from math import comb
import importlib.util
sp=importlib.util.spec_from_file_location('decoder_cert',D/'energy-neighbors'/'certify.py')
decoder=importlib.util.module_from_spec(sp);sp.loader.exec_module(decoder)
k=7;e='.760';B,qs,cs=path(e);b=A('.13')*B;b0=B-k*b
f=A('.0001622714');L=A('.200643');z=A('.0005667622');K=A('2.001')
theta=A('.03621');p0=A('.000340615')
g=2*(f-f*f/L);Q=qs[-1]
assert k*f<1-Q and 2*f<(1-Q)/2 and f<L and b0>0
tgt=rec(e,True,710,z,b,k)-k*f*z.log()-2*k*f*b0*b*(1-f-Q)-2*comb(k,2)*g*b*b*(1-g-Q)
tgt+=k*(f*(f/L).log()-f+(2*b*K+1/(2*(1-f/L)))*f*f/L)
lap=poor(e,b,L,A('-.142374'),A('.649489'))
weak=decoder.compute(['.760','5.30544','.351002','.537821','.03621','.000340615','.50509','2.095','.35869255451929','1.67567610569261'],A('.025280199257'))
cross=4*K*k*b*theta*p0*f/L
rich=tgt-weak['credit']+cross
print('joint rich',rich.lower(),rich.upper(),'Laplace deficient',lap.upper(),'interval deficient',weak['rare'].upper(),
      'decoder credit',weak['credit'].lower(),'cross cost',cross.upper(),flush=True)
U=max(rich.upper(),lap.upper(),weak['rare'].upper())
print('stable upper',U,flush=True)
assert U<A('.025246') and rich.lower()>A('.025245')
assert max(lap.upper(),weak['rare'].upper())<rich.lower()
print('same triple class estimator rejects lower cap .025245')
