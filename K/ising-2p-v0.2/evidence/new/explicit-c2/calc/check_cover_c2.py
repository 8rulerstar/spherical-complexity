"""[explicit-c2] Coverage check (adapted copy of explicit-c/calc/check_far_cover.py).
usage: python check_cover_c2.py P C_LO C_HI [SIGNS]     e.g.  check_cover_c2.py 4 143/256 9/16   |  check_cover_c2.py 5 1/2 1 +1,-1
Reads ../logs/p{P}_near*.log and ../logs/p{P}_far*.log. Only completed cbox lines count (near: worst/q^4<0, far: min_lb>0).
Checks, for each sign: (1) near cboxes cover [C_LO,C_HI]; (2) far cboxes cover [C_LO,C_HI];
(3) every far cbox has QA < QN of every near cbox overlapping it (q-ranges overlap); (4) E1=1/2 in every header; (5) one header per log."""
import glob, os, re, sys
from fractions import Fraction as F
HERE=os.path.dirname(os.path.abspath(__file__))
P=int(sys.argv[1]); CLO=F(sys.argv[2]); CHI=F(sys.argv[3]); SIGNS=[int(s) for s in (sys.argv[4].split(',') if len(sys.argv)>4 else ['1'])]
num=r'([0-9.e+-]+)'
hn=re.compile(r'# certnear_c p=(\d+) b=0(?: sign=([+-]\d))?: c in \['+num+','+num+r'\] (\d+) boxes, q in \(0,'+num+r'\], e>= '+num)
hf=re.compile(r'# certfar_c p=(\d+) b=0(?: sign=([+-]\d))?: c in \['+num+','+num+r'\] (\d+) boxes, q from '+num+', e from '+num)
cn=re.compile(r'^cbox \d+ c=\['+num+','+num+r'\].*worst/q\^4=([+-][0-9.e+-]+)')
cf=re.compile(r'^cbox \d+ c=\['+num+','+num+r'\].*min_lb=([0-9.e+-]+)')
bad=[]
def read(kind):
    out=[]
    for f in sorted(glob.glob(os.path.join(HERE,f'../logs/p{P}_{kind}*.log'))):
        b=os.path.basename(f); txt=open(f).read().splitlines()
        H=[m for m in ((hn if kind=='near' else hf).search(l) for l in txt) if m]
        if not H: print(b,'NO HEADER (skipped)'); continue
        if len(set(m.groups() for m in H))>1: bad.append((b,'several headers'))
        p,sg,clo,chi,nc,qv,e1=H[0].groups(); sg=int(sg) if sg else 1
        if int(p)!=P: bad.append((b,'p',p)); continue
        if F(float(e1))!=F(1,2): bad.append((b,'E1',e1))
        rows=[m for m in ((cn if kind=='near' else cf).match(l) for l in txt) if m]
        ok=[r for r in rows if (float(r.group(3))<0 if kind=='near' else float(r.group(3))>0)]
        if len(ok)!=len(rows): bad.append((b,'cbox with bad bound'))
        print(f'{b}: sign={sg:+d} c=[{clo},{chi}] NC={nc} {"QN" if kind=="near" else "QA"}={qv} done={len(ok)}/{nc}'+('' if len(ok)==int(nc) else '  INCOMPLETE'))
        for r in ok:
            lo,hi=F(float(r.group(1))),F(float(r.group(2)))
            if not (F(float(clo))<=lo<hi<=F(float(chi))): bad.append((b,'cbox outside header',lo,hi))
            out.append((lo,hi,sg,F(float(qv)),b,float(r.group(3))))
    return out
def gaps(iv):
    cur=CLO; g=[]
    for lo,hi in sorted(iv):
        if hi<=CLO or lo>=CHI: continue
        if lo>cur: g.append((cur,lo))
        cur=max(cur,hi)
    if cur<CHI: g.append((cur,CHI))
    return g
NR=read('near'); FR=read('far')
for s in SIGNS:
    n=[x for x in NR if x[2]==s]; f=[x for x in FR if x[2]==s]
    print(f'sign {s:+d}: near GAPS',gaps([(x[0],x[1]) for x in n]) or 'none', '| far GAPS',gaps([(x[0],x[1]) for x in f]) or 'none')
    for lo,hi,_,qa,b,_ in f:
        if hi<=CLO or lo>=CHI: continue
        for nlo,nhi,_,qn,nb,_ in n:
            if nlo<hi and lo<nhi and not qa<qn: bad.append((b,'QA>=QN of',nb,str(lo),str(hi)))
    if n: print(f'  near worst/q^4 max {max(x[5] for x in n if x[1]>CLO and x[0]<CHI):+.3e}')
    if f: print(f'  far min_lb min {min(x[5] for x in f if x[1]>CLO and x[0]<CHI):.3e}')
print('BAD',bad or 'none')
