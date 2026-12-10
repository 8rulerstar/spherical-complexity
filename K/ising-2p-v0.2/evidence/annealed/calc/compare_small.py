# Compare brute-force enumeration (logs/brute*_c*.log) with deterministic Lemma 1 values (logs/exact_small_c*.log).
import re,sys,glob,math
L='../logs/'
for c in ['0.5','0.9']:
    ex={}
    for line in open(L+f'exact_small_c{c}.log'):
        N=int(re.search(r'N=(\d+)',line).group(1))
        for lo,v in re.findall(r'\[([\d.]+),[\d.]+\):([\d.]+)',line): ex[(N,round(float(lo),1))]=float(v)
    for f in [L+f'brute_c{c}.log',L+f'brute16_c{c}.log']:
        N=None; chi=0; k=0; worst=0
        for line in open(f):
            m=re.match(r'# c=\S+ p=3 N=(\d+) samples=(\d+)',line)
            if m:
                if N is not None: print(f"c={c} {f.split('/')[-1]} N={N} S={S}: bins={k} chi2={chi:.1f} max|z|={worst:.2f}")
                N=int(m.group(1)); S=int(m.group(2)); chi=0; k=0; worst=0; continue
            if line.startswith('#') or line.startswith('DONE'): continue
            p=line.split(); lo=round(float(p[0]),1); b=float(p[2]); sd=float(p[3])
            if (N,lo) in ex and sd>0 and b>=0.05:   # bins with enough counts
                z=(b-ex[(N,lo)])/sd; chi+=z*z; k+=1; worst=max(worst,abs(z))
        print(f"c={c} {f.split('/')[-1]} N={N} S={S}: bins={k} chi2={chi:.1f} max|z|={worst:.2f}")
