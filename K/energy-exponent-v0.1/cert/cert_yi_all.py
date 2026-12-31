"""정리 Y 전체 구간 인증 실행. p in [PA,PB] 를 반경 r0 의 공으로 덮고, 실패한 공은 반으로 쪼갠다 (최소 r0/16).
출력: cert_yi_<혼합>.jsonl (공마다 한 줄, 이어서 실행 가능), 마지막에 덮음과 가지 연결 점검. 단위 1e-9 의 정수로 끝점을 적는다."""
import sys,json,os,hashlib;from concurrent.futures import ProcessPoolExecutor,as_completed
from cert_yi import *
U=10**9;VER=hashlib.sha256(b''.join(open(f,'rb').read() for f in('cert_yi_all.py','cert_yi.py','cert_y.py','cert_x3.py','cert_x2.py','cert_x.py'))).hexdigest()[:12];NAME=os.environ.get('YMIX','4+40_.15');OUT='cert_yi_%s.jsonl'%NAME;_k,_c=NAME.split('_');_a,_b=_k.split('+');C={int(_a):A(1),int(_b):num(_c)}
def job(ab):
    a,b=ab;p=A(a+b)/(2*U);r=A(b-a)/(2*U)*(1+A(10)**-9)   # 끝점이 겹치게
    try:ok,rec=check(C,A(p.mid()),A(r.upper()))
    except Exception as e:ok,rec=False,{'error':repr(e)[:200]}
    return a,b,bool(ok),rec
def link(iv):   # 이웃한 공의 t 근이 같은 가지인가: 공통 끝점의 근 (작은 공) 이 양쪽 유일성 구간에 든다
    ctx.cap=3;pre=None;bad=0
    for a,b in iv:
        p=A((A(a+b)/(2*U)).mid());r=A((A(b-a)/(2*U)*(1+A(10)**-9)).upper());y=Y(C,p);T=tnewton(C,p,r,y.t)
        def at(q):   # 끝점 q 의 근: 구간 [T] 안 부호 변화로 좁힌다
            lo,hi=A(T.lower()),A(T.upper());f=lambda t:cfun(C,q,t)[0];s0=f(lo)>0;assert (f(lo)>0 and f(hi)<0) or (f(lo)<0 and f(hi)>0)
            for _ in range(60):
                m=A(((lo+hi)/2).mid())
                if (f(m)>0)==s0:lo=m
                else:hi=m
            return lo,hi
        L,R=at(A(a)/U),at(A(b)/U)
        if pre is not None and not(pre[0]<=L[1] and L[0]<=pre[1] and pre[2].contains(L[0]) and T.contains(pre[0]) and T.contains(pre[1])):bad+=1;print('연결 실패',a,b)
        pre=(R[0],R[1],T)
    return bad
if __name__=='__main__':
    nw=int(sys.argv[1]);t0=time.time();done={};ctx.cap=3
    def at(z):   # 점 p=z/U 에서 가지가 있으면 T
        try:return Y(C,A((A(z)/U).mid())).T
        except Exception:return None
    st=2*10**6;g=[z for z in range(700*10**6,998*10**6,st) if (lambda t:t is not None and t>0)(at(z))];assert g,'가지 없음'
    g=[z for i,z in enumerate(g) if z-g[0]==i*st]   # 첫 연속 구간만
    lo,hi=g[0]-st,g[0]   # 왼쪽 끝: 가지가 시작하는 p (y=2 sqrt B) 를 이분법으로
    while hi-lo>2000:
        m=(lo+hi)//2
        if at(m) is not None:hi=m
        else:lo=m
    r0=int(20000*40/max(C));PA=(hi//10000+1)*10000;l,h=g[-1],g[-1]+st
    while h-l>1000:
        m=(l+h)//2;z=at(m)
        if z is not None and z>0:l=m
        else:h=m
    PB=(h//10000+1)*10000;print(NAME,'가지 시작 p',hi/U,'T=0',l/U,'실행 구간',PA/U,PB/U,'반경',r0/U,flush=True)
    if os.path.exists(OUT):
        for l in open(OUT):z=json.loads(l);done.update({(z['a'],z['b'])  :z['ok']} if z.get('ver')==VER else {})
    todo=[(a,min(a+2*r0,PB)) for a in range(PA,PB,2*r0)];good=[];dead=[];fo=open(OUT,'a')
    with ProcessPoolExecutor(nw) as ex:
        fs=set()
        def put(ab):
            if ab in done:handle(ab,done[ab])
            else:fs.add(ex.submit(job,ab))
        def handle(ab,ok):
            if ok:good.append(ab)
            elif ab[1]-ab[0]<=r0//8:dead.append(ab)
            else:m=(ab[0]+ab[1])//2;put((ab[0],m));put((m,ab[1]))
        for ab in todo:put(ab)
        while fs:
            f=next(as_completed(fs));fs.remove(f);a,b,ok,rec=f.result();fo.write(json.dumps(dict(ver=VER,a=a,b=b,ok=ok,rec=rec),ensure_ascii=False)+'\n');fo.flush();handle((a,b),ok)
    good.sort();cut=max([b for a,b in dead],default=PA);good=[x for x in good if x[0]>=cut];PA=cut   # 왼쪽 끝의 실패는 잘라내고 남은 구간만 주장한다
    cov=bool(good) and good[0][0]==PA and good[-1][1]==PB and all(x[1]==y[0] for x,y in zip(good,good[1:]))
    print('코드판',VER,'공',len(good),'잘라낸 조각',len(dead),'인증 구간',PA/U,PB/U,'덮음',cov,'%.0fs'%(time.time()-t0),flush=True)
    if cov:
        ctx.cap=3;lo,hi=PA,PB;sg=lambda z:Y(C,A((A(z)/U).mid())).T
        if sg(lo)>0 and sg(hi)<0:
            while hi-lo>1000:   # T=0 을 1e-6 안에 가둔다 (끝 부호는 구간으로 확인)
                m=(lo+hi)//2;z=sg(m)
                if z>0:lo=m
                elif z<0:hi=m
                else:break
        q=[Y(C,A((A(z)/U).mid())) for z in(PA,lo,hi)];print(NAME,'끝점: T(%d)>0 %s, T(%d)>0 %s, T(%d)<0 %s, E/Eb %s ~ %s ~ %s'%(PA,bool(q[0].T>0),lo,bool(q[1].T>0),hi,bool(q[2].T<0),*((z.E/z.s.Eb).str(10) for z in q)))
        print('가지 연결 실패 수',link(good),'%.0fs'%(time.time()-t0))
