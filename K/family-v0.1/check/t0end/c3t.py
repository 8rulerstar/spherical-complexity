"""(C3) 시험: lim.py 방식 (mp 이차형식, zeta 좌표) + (y', mu) 격자 위 내부 오목 QP 의 닫힌 해 + SLSQP 다중 시작 + mp 재평가.
인자: a b rho,.. 점,.. [kap0 기본 .2]  (hunt33/c3.py 를 고친 것: 점은 T<값> 또는 n<값>, 자료는 정밀한 u)"""
import sys,os,time,numpy as np
from tc import *
from scipy.optimize import minimize
a_=int(sys.argv[1]);b=int(sys.argv[2]);RHO=sys.argv[3].split(',');NS=sys.argv[4].split(',');K0=sys.argv[5] if len(sys.argv)>5 else '.2'
def cov(xi,x,i,y,j):
    q=x[0]*y[0]+x[1]*y[1]
    if i<0 and j<0:return xi(0,q)
    if i<0:return xi(1,q)*x[j]
    if j<0:return xi(1,q)*y[i]
    return xi(1,q)*(1 if i==j else 0)+xi(2,q)*y[i]*x[j]
def Th(V,x):
    x=np.abs(x);ins=x<=2*np.sqrt(V);xs=np.where(ins,2*np.sqrt(V),x)
    t=2/(xs+np.sqrt(np.maximum(xs*xs-4*V,0)));return np.where(ins,x*x/(4*V)-0.5+np.log(V)/2,V*t*t/2-np.log(t))
import os
TOL=float(os.environ.get('TOL','1e-9'))
def fl(t):
    return float(t)
F=lambda v:np.array([fl(t) for t in v])
def run(X,tag,eps):
    setdps(b,eps,100,1);p=1-eps;d=data(X,p);E,T,h0,y0,la0=d['E'],d['T'],d['h'],d['y'],d['la'];l0=sqrt(p)*la0
    B,V,ap=X(2,mpf(1)),X(2,p),X(1,p);Bf,Vf,pf=float(B),float(V),float(p);n=d['m']*sqrt(B)
    head='a %d rho %s b %d %s n %s eps %s T %s R %s'%(a_,rho,b,tag,mp.nstr(n,5),mp.nstr(eps,5),mp.nstr(T,5),mp.nstr(b*eps,5))
    if (p+mpf(K0)*eps)**2>=p or (p-mpf(K0)*eps)**2>=p:
        print(head,'| FAIL-KBAND (k1,k2 = p -+ %s eps 가 (-sqrt p, sqrt p) 밖)'%K0,flush=True);return
    eu=a_/sqrt(p);euf=float(eu)
    J=matrix([[1,0],[a_,sqrt(p)]]);N1=J.T*inverse(matrix([[X(0,p),p*ap],[p*ap,p*ap+p*p*V]]))*J;apf=float(ap)
    n0=matrix([h0,l0-eu*h0]);q10=float((n0.T*N1*n0)[0]);g1=F(N1*n0);N1f=np.array([[float(N1[i,j]) for j in(0,1)] for i in(0,1)]);n0f=F(n0)
    def c1(h,zeta):
        dn=np.array([h,zeta])-n0f;la=(euf*h+zeta)/pf**.5;return float(.5+Th(Vf,la)+.5*np.log(pf/apf)-(q10+2*g1@dn+dn@N1f@dn)/2)
    worst={}
    kl=[mpf(K0)*mpf(s) for s in '-1 -.75 -.5 -.25 -.1 -.03 -.005 .005 .03 .1 .25 .5 .75 1'.split()]
    for kap in kl:
        k=p+kap*eps;r=sqrt(p-k*k);z=(k,r);pts=[(mpf(1),mpf(0)),z];L=[(q,i) for q in pts for i in(-1,0,1)]
        Si=inverse(matrix([[cov(X,q,i,w,j) for w,j in L] for q,i in L]))
        zh=(z[0]/sqrt(p),z[1]/sqrt(p));xh=(r/sqrt(p),-k/sqrt(p))
        D=matrix([[0,0,0,0],[1,0,0,0],[0,0,0,0],[0,1,0,0],[0,eu*zh[0],zh[0],xh[0]],[0,eu*zh[1],zh[1],xh[1]]]);e0=matrix([E,0,0,0,0,0])
        w0=matrix([y0,h0,l0-eu*h0,0]);dd0=e0+D*w0;Q0=(dd0.T*Si*dd0)[0];g=D.T*Si*dd0;M=D.T*Si*D
        bs=1+log((p-k*k)/(X(1,mpf(1))*ap-X(1,k)**2))/2
        base=float(bs+theta(B,y0)+theta(V,la0)-Q0/2-T)
        gf=F(g);Mf=np.array([[fl(M[i,j]) for j in range(4)] for i in range(4)]);w0f=F(w0);kf,rf=float(k),float(r);sp=pf**.5
        t0B=float(theta(B,y0));t0V=float(theta(V,la0));h0f=float(h0)
        mu_of=lambda w:(rf*(euf*w[1]+w[2])-kf*w[3])/sp/rf
        def val(w):
            dw=w-w0f;return float(base+Th(Bf,w[0])-t0B+Th(Vf,mu_of(w))-t0V-gf@dw-dw@Mf@dw/2)
        def valmp(w):
            w=matrix([mpf(float(t)) for t in w]);dd=e0+D*w;mu=(r*(eu*w[1]+w[2])-k*w[3])/sqrt(p)/r
            return bs+theta(B,w[0])+theta(V,mu)-(dd.T*Si*dd)[0]/2-T
        # 격자
        sB=2*Bf**.5;sV=2*Vf**.5;y0f=w0f[0];la0f=float(la0)
        ys=np.unique(np.concatenate([np.linspace(-4,4,161)*y0f,y0f*(1+np.linspace(-.15,.15,61)),sB*np.linspace(-1.5,1.5,61),-y0f*(1+np.linspace(-.15,.15,31))]))
        mus=np.unique(np.concatenate([sV*(1+np.logspace(-6,1.5,60)),[sV],la0f*(1+np.linspace(-.2,.2,41))]));mus=mus[mus>=sV]
        Y,MU=np.meshgrid(ys,mus,indexing='ij');Y=Y.ravel();MU=MU.ravel();G=len(Y)
        A=np.stack([Y,sp*MU/euf,np.zeros(G),np.zeros(G)],1)-w0f
        fix=base+Th(Bf,Y)-t0B+Th(Vf,MU)-t0V-A@gf-np.einsum('gi,ij,gj->g',A,Mf,A)/2
        cA=gf+A@Mf   # G x 4
        res=[]
        # ---- U0: rho=0, 자유 zeta, h = (sp mu - zeta)/eu, 제약 c1>=0
        ez=np.array([0,-1/euf,1,0]);Hz=ez@Mf@ez;cz=cA@ez
        d0=np.stack([sp*MU/euf-n0f[0],np.full(G,-n0f[1])],1);e2=np.array([-1/euf,1.])
        al=e2@N1f@e2;be_=2*g1@e2+2*d0@N1f@e2;ga=q10+2*d0@g1+np.einsum('gi,ij,gj->g',d0,N1f,d0)-2*(.5+Th(Vf,MU)+.5*np.log(pf/apf))
        disc=be_**2-4*al*ga;ok=disc>=0;sq=np.sqrt(np.maximum(disc,0));zlo=(-be_-sq)/(2*al);zhi=(-be_+sq)/(2*al)
        zs=np.clip(-cz/Hz,zlo,zhi);v0=np.where(ok,fix-cz*zs-Hz*zs*zs/2,-np.inf);i0=np.argsort(-v0)[:6]
        st0=[np.array([Y[i],(sp*MU[i]-zs[i])/euf,zs[i],0.]) for i in i0 if np.isfinite(v0[i])]
        # ---- U12: 자유 (zeta, rho), h = (sp mu + k rho/r - zeta)/eu <= h0, sg rho >= 0
        sg=-1 if kap<0 else 1
        Em=np.array([[0,-1/euf,1,0],[0,kf/(rf*euf),0,1]]).T;H=Em.T@Mf@Em;c=cA@Em;Hi=np.linalg.inv(H)
        hfix=sp*MU/euf
        def hval(u):return hfix+u[:,0]*(-1/euf)+u[:,1]*kf/(rf*euf)
        def qv(u):return fix-np.einsum('gi,gi->g',c,u)-np.einsum('gi,ij,gj->g',u,H,u)/2
        cand=[];u=-c@Hi;feas=(hval(u)<=h0f+1e-12)&(sg*u[:,1]>=-1e-12);vb=np.where(feas,qv(u),-np.inf);ub=u.copy()
        # 변 rho=0
        zmax=sp*MU-euf*h0f   # h<=h0 <=> zeta >= sp mu - eu h0 (rho=0)
        z1=np.maximum(-c[:,0]/H[0,0],zmax);u1=np.stack([z1,np.zeros(G)],1);v1=qv(u1)
        # 변 h=h0: zeta = sp mu + k rho/r - eu h0, 자유 rho (sg rho>=0)
        dz=kf/rf;dirv=np.array([dz,1.]);Hd=dirv@H@dirv;ub0=np.stack([zmax,np.zeros(G)],1)
        tt=-(c@dirv+ub0@H@dirv)/Hd;tt=np.where(sg*tt>=0,tt,0.);u2=ub0+tt[:,None]*dirv;v2=qv(u2)
        for vv,uu in((v1,u1),(v2,u2)):
            m_=vv>vb;vb=np.where(m_,vv,vb);ub[m_]=uu[m_]
        i1=np.argsort(-vb)[:6];st1=[np.array([Y[i],hval(ub)[i],ub[i,0],ub[i,1]]) for i in i1]
        gbest=(float(v0[i0[0]]),float(vb[i1[0]]))
        msk=np.abs(Y/y0f-1)>.03;sec=(float(np.max(np.where(msk,v0,-np.inf))),float(np.max(np.where(msk,vb,-np.inf))))
        # ---- SLSQP 다듬기 (축척 좌표)
        sc=1/np.sqrt(np.diag(Mf));rng=np.random.default_rng(7);out=[]
        for mode in(0,1):
            if mode==0:con=[lambda w:c1(w[1],w[2]),lambda w:(euf*w[1]+w[2])/sp-sV];proj=lambda w:np.array([w[0],w[1],w[2],0.]);starts=list(st0)
            else:con=[lambda w:h0f-w[1],lambda w:sg*w[3],lambda w:mu_of(w)-sV];proj=lambda w:w;starts=list(st1)
            starts.append(w0f.copy())
            for i in range(14):
                s=rng.normal(size=4)*rng.choice([.3,2,10]);w=w0f+s*sc
                if mode:w[3]=sg*abs(w[3])*(30 if i%5==4 else 1)
                if i%3==1:w[0]=-w[0]
                if i%7==2:w[0]=rng.uniform(-1,1)*sB
                if mode and i%4==3:w[1]=h0f*rng.uniform(-1,.5)
                starts.append(w)
            best=-np.inf;arg=None
            for w in starts:
                s0=(proj(w)-w0f)/sc
                try:q=minimize(lambda s:-val(proj(w0f+s*sc)),s0,method='SLSQP',constraints=[dict(type='ineq',fun=(lambda s,cf=cf:cf(proj(w0f+s*sc)))) for cf in con],options=dict(maxiter=300,ftol=1e-15))
                except Exception:continue
                for cand_w in (proj(w0f+q.x*sc),proj(w)):
                    if all(cf(cand_w)>=-TOL for cf in con):
                        v_=val(cand_w)
                        if np.isfinite(v_) and v_>best:best=v_;arg=cand_w
            vm=float(valmp(arg)) if arg is not None else float('nan');out.append((best,vm,arg))
        (u0,u0m,a0),(u1_,u1m,a1)=out
        if os.environ.get('CHK'):   # identities.K 로 독립 대조 (점 tau=(1,0), z=(k,r), 기울기 직접 지정)
            for nm,aw in(('U0',a0),('U12',a1)):
                w=[mpf(float(t)) for t in aw];l_=eu*w[1]+w[2];mu=(r*l_-k*w[3])/sqrt(p)/r
                gz=[l_*k/sqrt(p)+w[3]*r/sqrt(p),l_*r/sqrt(p)-w[3]*k/sqrt(p)]
                kk=K(X,[[mpf(1),mpf(0)],[k,r]],[E,w[1]],[w[0],mu],grads=[[w[0],mpf(0)],gz])-T
                print('    CHK %s K-T %s  valmp %s'%(nm,mp.nstr(kk,10),mp.nstr(valmp(aw),10)),flush=True)
        name='U1' if kap<0 else 'U2';isend=abs(kap)==mpf(K0)
        flag=''
        if u0m>1e-12:flag+=' FAIL-U0'
        if isend and u1m>1e-12:flag+=' FAIL-'+name
        fmt=lambda w:'[y/y0 %+.4f dh/eps %+.3g zeta %+.1e rho %+.3g mu/2sV %.4f]'%(w[0]/y0f,(w[1]-h0f)/float(eps),w[2],w[3],mu_of(w)/sV)
        print('  kap %+.3f base %+.3e | U0 %+.4e (mp %+.4e, grid %+.3e) %s | %s %+.4e (mp %+.4e, grid %+.3e) %s%s%s'%(float(kap),base,u0,u0m,gbest[0],fmt(a0),name,u1_,u1m,gbest[1],fmt(a1),'' if isend else ' (끝점 아님)',flag)+(' SEC(|y/y0-1|>.03) U0 %+.3e U12 %+.3e'%sec if os.environ.get('SEC') else ''),flush=True)
        worst['U0']=max(worst.get('U0',-9),u0m)
        if isend:worst[name]=u1m
    print(head,'| U0max %+.3e U1 %+.3e U2 %+.3e | %s'%(worst['U0'],worst['U1'],worst['U2'],'FAIL' if max(worst.values())>1e-12 else 'ok'),flush=True)
t0=time.time()
for rho in RHO:
    X=mix(a_,rho,b)
    for tag in NS:
        e=near_eps(X,b,'T' if tag[0]=='T' else 'n',tag[1:])
        if e is None:print('a %d rho %s b %d %s: 점 없음'%(a_,rho,b,tag));continue
        run(X,tag,e)
print('time %.0f'%(time.time()-t0))
