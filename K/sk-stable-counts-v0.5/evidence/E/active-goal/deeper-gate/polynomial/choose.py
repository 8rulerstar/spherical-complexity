from pathlib import Path
from decimal import Decimal as D
base=Path(__file__).parent
def chosen():
    start,end=D('.01'),D('.994')
    states={end:(0,[])}
    available=[]
    for f in base.glob('tile-*.log'):
        t=f.read_text().split()
        if t[0]=='PASS':
            l,r=D(t[1]),D(t[2]);assert int(t[4])==2*int(t[3])-1 and r>l
            available.append((l,r,int(t[4]),f.name))
    for l,r,n,fn in sorted(available,reverse=True):
        if r in states and (l not in states or n+states[r][0]<states[l][0]):
            states[l]=(n+states[r][0],[fn]+states[r][1])
    assert start in states
    names=states[start][1]
    data=[(base/n).read_text().split() for n in names]
    assert D(data[0][1])==start and D(data[-1][2])==end and all(D(s[2])==D(t[1]) for s,t in zip(data,data[1:]))
    return names
if __name__=='__main__':
    n=chosen();(base/'selected.txt').write_text('\n'.join(n)+'\n')
    tt=[(base/s).read_text().split() for s in n]
    keys=set(k for t in tt for k in t[6:])
    print(len(n),'slabs,',sum(int(t[3]) for t in tt),'leaves,',sum(int(t[4]) for t in tt),'nodes,',len(keys),'banks,',2*sum(len((base/f'integrals-{k}.txt').read_text().splitlines()) for k in keys),'scalar normalizers')
