from shape_scout import *
from scipy.interpolate import PchipInterpolator
p=np.loadtxt(P/'shape-candidate.txt' if len(sys.argv)<2 else P/sys.argv[1])
name=sys.argv[2] if len(sys.argv)>2 else 'selected'
qs=np.unique(np.r_[.006,.012,.025,.05,.075,.10,.15,.20,.25,.30,.35,.40,.45,.50,np.arange(.52,.90,.01),np.arange(.90,.9801,.0025),np.arange(.981,.9955,.001)])
print('p',list(p))
for n in [67,96,128]:
    j,t,z=init(p,n);arr=[];trail=[]
    for q in qs:
        starts=[]
        if len(trail)>=2:
            q1,z1=trail[-2];q2,z2=trail[-1];starts.append(z2+(q-q2)/(q2-q1)*(z2-z1))
        starts+=[at(q),q*np.array([.78,.48])]
        for st in starts:
            try:
                out=full.fit(q,st,n,False)
                arr.append([q,*out[:5]]);trail.append((q,np.array(out[1:3])));break
            except Exception:pass
        else:arr.append([q,*([np.nan]*5)])
    tarr=np.array(arr);np.savetxt(P/f'shape-{name}-{n}.txt',tarr)
    high=tarr[tarr[:,0]>.35];i=np.nanargmax(high[:,1]);j2=np.nanargmax(tarr[:,1])
    print('mesh',n,'J',j,'tau',t,'l,k2',z,'top',tarr[j2,:2],'max .35-.996',high[i,:2],'missing',list(tarr[np.isnan(tarr[:,1]),0]),flush=True)
