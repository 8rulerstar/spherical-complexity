import sys; sys.path.insert(0,'.')
from mixspec import *
for (c,p) in [(0.9,3),(0.8,4),(0.8,6)]:
    m=Mix(c,p)
    for e in (0.6,0.7,0.75):
        S,hb=m.ann(e); r=m.r_of(e,hb); S2,r2=survey_Sigma(e,c,p)
        print(c,p,e,'Sigma(mine)=%.10f survey=%.10f  r=%.8f r_survey=%.8f'%(S,S2,r,r2))
