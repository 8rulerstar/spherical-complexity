from run import *
def attempt():
    en='.75805';name='part-0.9225-0.9250.log';f=P/name;row=f.read_text().split();lo,hi=row[1:3]
    added=[];sus=[f'up{en}_0.92_0.93',f'up{en}_0.9200_0.9225',f'up{en}_0.9250_0.9275',f'up{en}_0.93_0.94']
    for j,key in enumerate(sus):
        if not (P/f'integrals-{key}.txt').exists():continue
        xp=(P/f'planes-{key}.txt').read_text().splitlines();ix=(P/f'integrals-{key}.txt').read_text().splitlines();n=min(len(xp),len(ix))
        nm=f'bridge{j}';added.append(nm)
        for lab,data in [('planes',xp),('integrals',ix)]: (P/f'{lab}-{nm}.txt').write_text('\n'.join(data[:n])+'\n')
    s=upper.check(lo,hi,row[6:]+added,upper.A('-1e-10'),1500000,upper.A('.00010'))
    print('bridge',s,flush=True)
    if s[0]:
        (P/f'extra-{en}-{lo}-{hi}.txt').write_text(' '.join(added)+'\n')
        (P/f'primary-{en}-{name}').write_text(f'{lo} {hi} {s[2]}\n')
if __name__=='__main__':attempt()
