from iv import *
t=IV(2.5);m=phi(t)/Phi(t);r=m*(t+m)
# R>=1/4, j=t+m-4(1-R)m>=t-2m
D=(t-2*m)/2-1-r
print('critical upper endpoint D lower',D.lo)
assert D.lo>0
print('PASS')
