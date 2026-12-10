# Summaries of ../logs/*.tsv: per (tag,c,p,kind,d,N,mode) mean stopping energy with SE over disorder samples
# (starts averaged within a sample first), flips/N, fraction of small fields; then N->inf fits e(N)=e_inf+C N^-a
# for a=1/3, a=2/3 fixed and a free (only when >=4 sizes). Output is [numerics only].
import sys, glob, numpy as np
from collections import defaultdict
from scipy.optimize import curve_fit
MN={0:'greedy',1:'random',2:'glauber',3:'reluctant'}
rows=[]
for f in sorted(glob.glob(sys.argv[1] if len(sys.argv)>1 else '../logs/*.tsv')):
    seed0='?'
    for L in open(f):
        if L.startswith('# tag='): seed0=L.split('seed0=')[1].strip(); continue
        if L.startswith('#') or not L.strip(): continue
        a=L.rstrip('\n').split('\t')
        if len(a)<20: continue
        a[6]=seed0+':'+a[6]   # sample id = (seed0, sample)
        rows.append(a)
G=defaultdict(lambda: defaultdict(list))
for a in rows:
    key=(a[0],float(a[1]),int(a[2]),a[3],float(a[4]),int(a[5]),int(a[8]))
    G[key][a[6]].append((float(a[9]),int(a[12])/int(a[5]),float(a[14]),float(a[15]),float(a[13]),float(a[17]),float(a[18])))
summ={}
print("tag\tc\tp\tkind\td\tN\tmode\truns\tsamples\te_mean\tSE\tsd_run\tflips/N\tfrac_h<.05\tfrac_h<.2\tybar\tVy\tD_emp")
for key in sorted(G):
    per=G[key]; sm=np.array([np.mean([r[0] for r in v]) for v in per.values()])
    allr=np.array([r for v in per.values() for r in v])
    se=sm.std(ddof=1)/np.sqrt(len(sm)) if len(sm)>1 else float('nan')
    yb,vy=allr[:,5].mean(),allr[:,6].mean()
    summ[key]=(sm.mean(),se)
    print(f"{key[0]}\t{key[1]}\t{key[2]}\t{key[3]}\t{key[4]:g}\t{key[5]}\t{MN[key[6]]}\t{len(allr)}\t{len(sm)}\t{sm.mean():.5f}\t{se:.5f}\t{allr[:,0].std():.4f}\t{allr[:,1].mean():.3f}\t{allr[:,2].mean():.5f}\t{allr[:,3].mean():.4f}\t{yb:.4f}\t{vy:.4f}\t{yb+vy-2:+.4f}")
print("\n# extrapolation e(N)=e_inf+C*N^-a, weights 1/SE^2")
fam=defaultdict(list)
for k,v in summ.items(): fam[(k[0],k[1],k[2],k[3],k[4],k[6])].append((k[5],v[0],v[1]))
for k in sorted(fam):
    d=sorted(fam[k]); 
    if len(d)<3: continue
    N=np.array([x[0] for x in d],float); e=np.array([x[1] for x in d]); s=np.array([x[2] for x in d])
    out=[]
    for a in (1/3,2/3):
        X=np.vstack([np.ones_like(N),N**-a]).T; W=1/s**2
        A=X.T@(X*W[:,None]); b=X.T@(W*e); th=np.linalg.solve(A,b); cov=np.linalg.inv(A)
        out.append(f"a={a:.2f}: e_inf={th[0]:.4f}+-{np.sqrt(cov[0,0]):.4f}")
    if len(d)>=4:
        try:
            p,cv=curve_fit(lambda n,e0,C,a:e0+C*n**-a,N,e,p0=[e[-1],0.2,0.5],sigma=s,absolute_sigma=True,bounds=([0,-50,0.05],[1.5,50,2]),maxfev=20000)
            out.append(f"free: e_inf={p[0]:.4f}+-{np.sqrt(cv[0,0]):.4f} a={p[2]:.2f}")
        except Exception as ex: out.append(f"free: fail")
    print(f"{k[0]} c={k[1]} p={k[2]} {k[3]} d={k[4]:g} {MN[k[5]]} N={[int(x) for x in N]} | "+" | ".join(out))
