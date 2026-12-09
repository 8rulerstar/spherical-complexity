"""Check the signed Cameron-Martin translation used on the .758 bond-gated terminal."""
from flint import arb as A
m=A('1.516');t=A('.95853305785124');v=A('.55005');a=A('-.098');f=A('.005');r=A('1.373')
epsilon=A('.0004');Q=4*f*(1-f);al=2*f*r/v.sqrt();D=Q-(1-t)*al*al
k2=1+(1-t)**2/t;h=-f*f.log()-(1-f)*(1-f).log()
assert (2*k2*h).sqrt()<A('.252') and (m+A('1.5156'))/4>A('.7578')
for s in (-1,1):
    T=A('.114');x=A('.09312');q=1-2*f
    def M(h,bar,T0):return s*(q*h+2*f*r*(1+(a-(1-t)*T0)*(h-bar)/v))+(1-s*q)*T0
    site=s*2*f*r*(1-t)*epsilon*(x-m)/v
    true=M(x-epsilon,m-epsilon,T)+epsilon
    assert abs(true-M(x,m,T+epsilon)-site)<A('1e-14')
    assert abs(true-M(x,m,T+epsilon))>A('1e-7')
assert (1-t)**2*al*al/D<(1-t)**2/t
print('Cameron-Martin gain slope upper',(2*k2*h).sqrt(),'single gain slope lower',(m+A('1.5156'))/4)
print('omitting the row-coordinate translation failed on both signs')
eps=A('.00010');eo=A('.758');em=eo+eps/2
linear=(2*k2*h).sqrt()
translated_single=A('.00260388860')-(em**2-eo**2)
translated_cap=A('.002500')+eps*linear
assert translated_single>A('.00252808609') and translated_cap<A('.00252520') and translated_single>translated_cap
assert A('.0025310')+eps*linear>translated_single
print('upper shift to .75805, single lower',translated_single,'conditional upper',translated_cap,'shifted .0025310 base cap fails the strict comparison')
