from pathlib import Path
from concurrent.futures import ProcessPoolExecutor
import sys
from decimal import Decimal as D
from choose import base
def replay(arg):
    f,mode=arg
    t=(base/f).read_text().split();l,h=map(D,t[1:3])
    if mode=='polynomial' or mode=='poly-translation':
        from recheck import bank,certify,R
        k=certify(l,h,bank(t[6:]),R('.0016') if mode=='poly-translation' else R(0))
        return l,h,k
    if mode=='direct':
        from global_box import check,A
    else:
        from translated import check,A
    r=check(str(l),str(h),t[6:],A('-1e-10'),2000000)
    assert r[0],(l,h,r)
    return l,h,r[2]
if __name__=='__main__':
    mode=sys.argv[1];out=base/f'selected-{mode}.log'
    names=(base/'selected.txt').read_text().splitlines()
    oldname={'polynomial':'independent.log','translation':'translated.log'}.get(mode)
    old={}
    assert mode in ('direct','polynomial','translation','poly-translation')
    if '--fresh' not in sys.argv and oldname and (base/oldname).exists():
        for row in (base/oldname).read_text().splitlines():
            t=row.split()
            if len(t)==(3 if mode=='polynomial' else 5):old[D(t[0]),D(t[1])]=int(t[2 if mode=='polynomial' else 3])
    todo=[]
    for f in names:
        t=(base/f).read_text().split();key=(D(t[1]),D(t[2]))
        if key not in old:todo.append((f,mode))
    with ProcessPoolExecutor(max_workers=4) as pool:
        for l,h,n in pool.map(replay,todo):old[l,h]=n
    lines=[]
    for f in names:
        t=(base/f).read_text().split();n=old[D(t[1]),D(t[2])];assert n>0
        lines.append(f'{t[1]} {t[2]} {n}')
    out.write_text('\n'.join(lines)+'\n')
    print(mode,len(lines),sum(int(t.split()[2]) for t in lines),'nodes')
