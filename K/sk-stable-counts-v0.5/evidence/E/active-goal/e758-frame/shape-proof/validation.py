from pathlib import Path
from decimal import Decimal as D
import sys
P=Path(__file__).parent
def audit(prefix):
    files=(P/'selected.txt').read_text().splitlines()
    nodes=0;previous=D('.01');missing=[]
    for name in files:
        t=(P/name).read_text().split()
        assert t[0]=='PASS' and D(t[1])==previous and D(t[2])>previous
        previous=D(t[2])
        proof=P/f'{prefix}-{name}'
        if not proof.exists():missing.append(name);continue
        s=proof.read_text().split();assert len(s)==3 and tuple(map(D,s[:2]))==tuple(map(D,t[1:3]))
        assert int(s[2])>0;nodes+=int(s[2])
    assert previous==D('.99')
    print(prefix,len(files),'slabs',nodes,'nodes','pending',missing)
    assert not missing
if __name__=='__main__':audit(sys.argv[1])
