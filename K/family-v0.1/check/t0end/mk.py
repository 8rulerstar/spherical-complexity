"""out/c12_*, out/c3_* 를 읽어 표 (마크다운) 를 만든다."""
import re,glob
c3={}
for f in sorted(glob.glob('out/c3_*.txt'))+sorted(glob.glob('out/c3tol_*.txt')):
    for l in open(f):
        m=re.match(r'a (\d+) rho (\S+) b (\d+) (\S+) n .*U0max (\S+) U1 (\S+) U2 (\S+) \| (\w+)',l)
        if m:
            key=m.group(1,2,3,4)
            if key in c3 and m.group(8)!='ok':continue
            c3[key]=(float(m.group(5))/1e-6,float(m.group(6)),float(m.group(7)))
rows=[]
for f in glob.glob('out/c12_*.txt'):
    for l in open(f):
        m=re.match(r'a (\d+) rho (\S+) b (\d+) (\S+) \| n (\S+) T (\S+) eps (\S+) x (\S+) R (\S+) w (\S+) \| C0: b0 (\S+) sig\*eps (\S+) t sqrt v (\S+) \| L1/q\^2 max (\S+) \(q/p (\S+)\) \| L2/c\^2 max (\S+) \(c (\S+), r (\S+)\) \| c>=.5 L2 max (\S+) \(c (\S+), r (\S+)\) \| L2/c\^2 at c=\+-.001: (\S+) (\S+), -\(1-w\)/2 = (\S+) \| max\|L2-G\| \(\|c\|>=.3\) (\S+) \(c (\S+), r (\S+)\), x R = (\S+)',l)
        if not m:continue
        g=m.groups();key=g[:4];u=c3.get(key)
        rows.append((int(g[0]),g[1],int(g[2]),['T0','T.01','T.1','n.8','n.95'].index(g[3]),
          '| %s, %s | %s | %s | %.3f | %.3g | %.4g | %.2e | %s | %.4f (c %.3g, r %.3g) | %.5f / %.5f | %.2f | %s | %s | %s | %.3f |'%(g[0],g[1],g[2],g[3],float(g[4]),float(g[5]),float(g[8]),float(g[6]),g[13],float(g[15]),float(g[16]),float(g[17]),float(g[21]),float(g[23]),float(g[27]),
           ('%.3f'%u[0]) if u else '실패',('%.5f'%u[1]) if u else '실패',('%.5f'%u[2]) if u else '실패',float(g[11]))))
print('| a, rho | b | 점 | n | T | R | eps | max L1/q^2 | max L2/c^2 (위치) | L2/c^2 (c=.001) / -(1-w)/2 | R max\\|L2-G\\| | U0/kappa^2 (kappa=+-.001 중 큰 값) | U1 - T | U2 - T | sigma_tau eps |')
print('|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|')
for r in sorted(rows):print(r[4])
