from repair import *
import repair
P=Path(__file__).parent
def seeds():
    en='.75805';jobs=[]
    for i in [92,93,94]:
        l,h=D(i)/100,D(i+1)/100;nm=f'tile-{l}-{h}.log'
        if (P/f'primary-{en}-{nm}').exists():continue
        bro=(src/nm).read_text().split();key=f'up{en}_{l}_{h}';freeze=f'frozen{key}'
        ss=(P/f'integrals-{key}.txt').read_text().splitlines();kk=(P/f'planes-{key}.txt').read_text().splitlines()
        n=min(len(ss),len(kk));assert n>0
        for role,arr in [('integrals',ss),('planes',kk)]: (P/f'{role}-{freeze}.txt').write_text('\n'.join(arr[:n])+'\n')
        for j in range(4):
            a=l+j*D('.0025');b=a+D('.0025')
            sg=f'part-{a}-{b}.log'
            (P/sg).write_text(' '.join(['PASS',str(a),str(b),'0','0','0',*bro[6:],freeze])+'\n')
            jobs.append((sg,en))
    return jobs
def work(arg):
    repair.src=P
    return repair.run(arg)
if __name__=='__main__':
    jobs=seeds()
    with ProcessPoolExecutor(5) as pool:
        for x,z in pool.map(work,jobs):print(x,z,flush=True)
