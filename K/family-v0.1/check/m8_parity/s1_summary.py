"""s1_out_*.txt 요약. 인자 없음."""
import re, glob
rows = []
for fn in sorted(glob.glob('s1_out_*.txt')):
    for ln in open(fn):
        m = re.match(r'(\d+) (\d+) (\S+) f (\S+) \| n (\S+) T (\S+) R (\S+) t2v (\S+) P (\S+) \| pts (\d+) POS (\d+) \| band max (\S+) x b\^2 (\S+) at tt (\S+) \(tt_\* (\S+) \) pred (\S+) ratio (\S+) \| outside.*max (\S+) at sg (\S+) \| max L1/q\^2 \(-p/2<=q<0\) (\S+) \| max q>0 (\S+)', ln)
        if m: rows.append(m.groups())
print('a b rho | 점(n) 수 | I_b 안 (T>=0, n<1) 수 | 계산점 | 양수 | band max*b^2 범위 | max/pred 범위 | 띠 밖 x>=1/2 최댓값 | max L1/q^2 | max q>0')
tot = 0; totpos = 0; totin = 0
from collections import OrderedDict
G = OrderedDict()
for r in rows: G.setdefault(r[:3], []).append(r)
for k, rs in G.items():
    ins = [r for r in rs if float(r[5]) > -1e-12 and float(r[4]) <= 1.0000001]
    if not ins: print(*k, '| I_b 안의 점 없음 (', len(rs), '점 모두 T<0 또는 n>1 )'); continue
    pts = sum(int(r[9]) for r in ins); pos = sum(int(r[10]) for r in ins); tot += pts; totpos += pos; totin += len(ins)
    xb = [float(r[12]) for r in ins]; ra = [float(r[16]) for r in ins]
    print(*k, '|', len(rs), '|', len(ins), '|', pts, '|', pos, '| %.5g ~ %.5g' % (min(xb), max(xb)), '| %.4f ~ %.4f' % (min(ra), max(ra)),
          '| %.3g' % max(float(r[17]) for r in ins), '| %.4g' % max(float(r[19]) for r in ins), '| %.3g' % max(float(r[20]) for r in ins),
          '| R %.3g ~ %.3g' % (min(float(r[6]) for r in ins), max(float(r[6]) for r in ins)))
print('합계: I_b 안의 자료점', totin, ', L1 계산점', tot, ', 양수', totpos)
