from screen import signal,full,P,np
for a,t,q in [(-.12,.99,.69),(-.12,.98,.72),(-.12,1.,.10),(-.118,.99,.675),(-.125739,.99,.97)]:
    full.a=a;full.t=t
    s=np.loadtxt(P/f'branch-{a}-{t}-67.txt') if a!=-.125739 else np.array([[.97,.0002617,.05,.8614]])
    i=np.abs(s[:,0]-q).argmin()
    ex,A,C,eta,lam,_,_,p,pp,u,_,_=full.fit(q,s[i,2:],96,False,True)
    print('parameters',a,t,q,'raw excess',ex)
    signal(q,u,p,pp,A,C,'optimized',a,t)
