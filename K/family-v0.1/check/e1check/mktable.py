"""t1_*, t3_*, r3_* 출력을 모아 tables.txt 를 만든다."""
import glob,re
out=[];bs=[2560,40960,655360,10485760]
out.append('표 1. 정확한 L2 - G(c) (G 의 n, w 는 유한 b 의 값 n = m sqrt(B), w = t^2 xi\'\'(p)). 열: b 마다 L2-G, 괄호는 (L2-G)/eps.\n주의: (8,.8,.5) 는 b >= 10240 에서 n > 1 이라 전제 밖 (L2(p) != 0). 대신 (8,.8,.4) 를 추가.\n')
for key,name in(('4','a=4 rho=.6 x=.45'),('3','a=3 rho=.3 x=.35'),('8b','a=8 rho=.8 x=.4'),('8','a=8 rho=.8 x=.5 (n>1, 전제 밖)')):
    rows={};hdr=[]
    for b in bs:
        for l in open('t1_%s_%d.txt'%(key,b)):
            t=l.split()
            if t[0]=='#':hdr.append('b=%d: eps=%s R=%s n=%s w=%s T=%s'%(b,t[10],t[12],t[14],t[16],t[18]));continue
            k=(t[4],t[5]);rows.setdefault(k,{})[b]=(t[11],t[15],t[17],t[7])
    out.append('## '+name);out+=hdr
    out.append('%-10s'%'점'+''.join('%-30s'%('b=%d'%b) for b in bs))
    for k,v in rows.items():
        out.append('%-10s'%(k[0]+'='+k[1])+''.join('%-30s'%('%s (%s)'%(v[b][1],v[b][2]) if b in v else '-') for b in bs))
    out.append('')
out.append('표 2. 끝과 c=0 근처 (t3.py). END-1: c -> -1, END+1: r -> 0, ZERO: L2/c^2.\n')
for f in sorted(glob.glob('t3_*.txt')):out.append(open(f).read())
out.append('표 3. 삼중점 축소식 L2_red (red3.py) 과 정확한 L2. 16개 점 (c = -.999 ... .99, r = 30 ... .01) 의 최대 차이.\n')
for f in sorted(glob.glob('r3_*.txt')):
    L=open(f).read().split('\n');h=L[0].split();d=[abs(float(l.split()[-1])) for l in L[1:] if l.strip()];pb=float(h[h.index('p^b')+1])
    out.append('%s b=%s n=%s p^b=%.2e max|L2-L2red|=%.2e 비=%.3g'%(' '.join(h[1:7]),h[8],h[h.index('n')+1],pb,max(d),max(d)/pb))
open('tables.txt','w').write('\n'.join(out)+'\n')
