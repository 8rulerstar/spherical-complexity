"""On an undecided macro box add a separating entropy plane at that box's center."""
import sys,os
import numpy as np
from decimal import Decimal as D
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor
from functools import lru_cache
import global_box as gb
from planes import plane,data,F
import plane_integrals as pi
from flint import arb as A
base=Path(__file__).parent

def cert(t):
    s=pi.moments(pi.l,16,48);T=[x/s[0] for x in s]
    v=pi.scale**2*T[2];alpha=pi.scale/v.sqrt();norm=s[0]/pi.scale
    tt=list(map(A,t));center=2*sum((tt[i]*T[i+1] for i in range(4)),A(0))
    result=[]
    for sg in (1,-1):
        cp=[-(pi.m-pi.e)**2/2,pi.orig[0]+tt[0]-(pi.m-pi.e)*pi.scale+sg*tt[4]*alpha/2,
            pi.orig[1]+tt[1]-pi.scale**2/2,pi.orig[2]+tt[2],pi.orig[3]+tt[3]]
        for k,n in [(23,19),(31,23),(40,27),(65,30),(84,35)]:
            try:
                z=pi.enclose(cp,sg*tt[5]*alpha**2,k,n)
                lg=z.log()-2*norm.log()-center
                if lg.rad()<A('1e-8'):break
            except AssertionError: continue
        else:raise ArithmeticError('integral')
        result.extend([D(int((lg.lower()*10**13).floor().unique_fmpz())).scaleb(-13),D(int((lg.upper()*10**13).ceil().unique_fmpz())).scaleb(-13)])
    return result

def go(bounds):
    l,h=bounds;mid=(l+h)/2;env=data(82)
    key=f't{l}_{h}';log=base/f'tile-{l}-{h}.log';pp=base/f'planes-{key}.txt';iv=base/f'integrals-{key}.txt'
    if log.exists():return
    # A finished earlier slab containing the whole requested interval can be replayed on this subset.
    for file in base.glob('slab-*.log'):
        s=file.read_text().split()
        if D(s[1])<=l<h<=D(s[2]):ks=s[6:];break
    else:
        anchors=[]
        for f in base.glob('integrals-*.txt'):
            k=f.name.removeprefix('integrals-').removesuffix('.txt')
            try:dist=abs(float(k)-float(mid))
            except ValueError:continue
            p=base/f'planes-{k}.txt'
            if p.exists() and p.stat().st_size and len(p.read_text().splitlines())==len(f.read_text().splitlines()):anchors.append((dist,k))
        ks=[k for _,k in sorted(anchors)[:8]]
    for i in range(100):
        keys=ks+([key] if pp.exists() else [])
        result=gb.check(str(l),str(h),keys,A('-1e-10'),900000)
        if result[0]:
            log.write_text('PASS '+' '.join(map(str,[l,h,*result[1:],*keys]))+'\n')
            print('proved',l,h,i,result[2],flush=True);return
        q,A0,C=gb.witness
        t,vv=plane(q,A0,C,np.zeros(6),env)
        txt=[f'{x:.14g}' for x in t]
        zz=cert(txt);vp,vm=float(zz[1]),float(zz[3])
        upper=F(q,A0,C)-A0*t[4]-C*t[5]+(1+q)*vp/2+(1-q)*vm/2
        if upper>=-1e-10:
            print('no separation',l,h,q,A0,C,upper,flush=True);return
        old=len(pp.read_text().splitlines()) if pp.exists() else 0
        with pp.open('a') as f:f.write(' '.join(map(str,[A0,C,*txt,*vv]))+'\n')
        with iv.open('a') as f:f.write(' '.join(map(str,[old,*zz]))+'\n')
    raise RuntimeError((l,h))

if __name__=='__main__':
    if sys.argv[1]=='low':g=['.01','.012','.014','.016','.018','.02','.024','.028','.032','.036','.04','.045','.05','.055','.06','.07','.08','.09','.10','.11','.12','.14','.16','.18','.20']
    elif sys.argv[1]=='middle':g=[str(D(i)/100) for i in range(20,99)]
    else:g=sys.argv[1:]
    g=list(map(D,g))
    with ProcessPoolExecutor(4) as pool:
        list(pool.map(go,zip(g,g[1:])))
