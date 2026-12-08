from pathlib import Path
from decimal import Decimal as D
p=Path(__file__).parent
z=sorted((D(t[1]),D(t[2])) for f in p.glob('tile-*.log') if (t:=f.read_text().split())[0]=='PASS')
end=D('.01');out=[]
for l,h in z:
    if l>end:out.append((end,l))
    end=max(end,h)
if end<D('.990'):out.append((end,D('.990')))
print('accepted',len(z),'pending gaps',out)
