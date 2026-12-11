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
t=IV(2.625);u=t+phi(t)/Phi(t)
assert (1/(u*sqrt(IV(2)))).lo>.25
assert (IV(31/32)*258/257).hi<1
assert sqrt(IV(2)/9).lo>.4375
t=IV(.48);m=phi(t)/Phi(t)
assert (t+m).hi<1 and (log(2*Phi(t))+const('.51').sqr()/2-.25).lo>.18
t=IV(.49);assert (t+phi(t)/Phi(t)).lo>1
t=IV(8);M=exp(-t.sqr()/2)
assert (2000*(t+1)*M*t**4).hi<1/32
assert (1152*(t+1)*t**4*M).hi<1
print('PASS')
