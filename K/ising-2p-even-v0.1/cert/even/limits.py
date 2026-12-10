from iv import *
t=IV(.46875)
assert (t+phi(t)/Phi(t)).hi<1
t=IV(1);m=phi(t)/Phi(t);u=t+m
assert u.hi<(1+u*m).lo
t=IV(2.5);m=phi(t)/Phi(t);u=t+m
assert (u*m).hi<.05 and u.hi<sqrt(IV(6.5)).lo
assert (1/(u*sqrt(IV(2)))).lo>.25
t=IV(4.625);u=t+phi(t)/Phi(t)
assert (1/(u*sqrt(IV(2)))).lo>.125
assert (1/sqrt(IV(2))).lo>.707
assert 2*(log(IV(2))-const('.085')).hi<1.21875
assert (IV(31/32)*257/256).hi<1
assert (2.5*IV(.125)**4+16*IV(.125).sqr()*IV(.3125).sqr()).hi<1/32
print('PASS')
