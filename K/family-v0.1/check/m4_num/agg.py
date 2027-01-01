# aggregate runs/s_*.txt into one table (and print extremes)
import re, glob, sys
pat = sys.argv[1] if len(sys.argv) > 1 else 'runs/s_*.txt'
rows = []
for f in sorted(glob.glob(pat)):
    t = open(f).read()
    if 'VERDICT' not in t: rows.append((f, None)); continue
    g = lambda rx: (lambda m: float(m.group(1)) if m else float('nan'))(re.search(rx, t))
    r = dict(f=f.split('/')[-1][2:-4], n=g(r'n=([\d.e+-]+) T='), R=g(r' R=([\d.e+-]+) n='), T=g(r'^C0: T=([\d.e+-]+)') if False else g(r'C0: T=([\d.e+-]+)'),
             es=g(r'eps\*sigma_tau=([\d.e+-]+)'), eslim=g(r'limit -rho t_a=([\d.e+-]+)'), t2v=g(r't2v=([\d.e+-]+)'), TR=g(r'\(T-T_inf\)R=([\d.e+-]+)'),
             l1=g(r'max L1/q\^2 = ([\d.e+-]+)'), q1=g(r'Q_a\^E0\(1\)=([\d.e+-]+)'),
             l2=g(r'max L2/c\^2 = ([\d.e+-]+)'), l2max=g(r'max L2=([\d.e+-]+)'), l2end=g(r'L2\(c->1\)=([\d.e+-]+)'), l2endlim=g(r'-omega\(n\)-T=([\d.e+-]+)'),
             l20=g(r'L2/c\^2\(c->0\)=([\d.e+-]+)'), l20lim=g(r'-\(1-w\)/2=([\d.e+-]+)'), dev=g(r'R\*sup\|L2-G\|=([\d.e+-]+)'), devp=g(r'R\*sup\(L2-G\)=([\d.e+-]+)'),
             u1=g(r'U1-T=([\d.e+-]+)'), psi1=g(r'psi\(-kappa_a\)=([\d.e+-]+)'), u2=g(r'U2-T=([\d.e+-]+)'), psi2=g(r'psi\(1/5\)=([\d.e+-]+)'),
             cert=g(r'global on mu>=2sqrt v\): ([\d.e+-]+)'), u0=g(r'\(sup-T\)/kappa\^2 = ([\d.e+-]+)'),
             ok=re.search(r'C0=(\w+) C1=(\w+) C2=(\w+) C3=(\w+)', t).groups())
    rows.append((f, r))
print(f"{'a_rho_b_pt':28s} {'n':>6s} {'R':>7s} {'T':>9s} {'epsSig':>8s} {'lim':>8s} {'L1/q2':>9s} {'Qlim':>9s} {'L2/c2':>8s} {'L2end-lim':>9s} {'L2c0':>8s} {'lim':>8s} {'R|dev|':>6s} {'R dev+':>6s} {'U1-T':>10s} {'psi1':>10s} {'U2-T':>9s} {'psi2':>9s} {'U0/k2':>8s} {'cert':>8s} ok")
for f, r in rows:
    if r is None: print(f"{f.split('/')[-1][2:-4]:28s} UNMEASURED (timeout/overflow)"); continue
    print(f"{r['f']:28s} {r['n']:6.4f} {r['R']:7.1f} {r['T']:9.2e} {r['es']:8.4f} {r['eslim']:8.4f} {r['l1']:9.5f} {r['q1']:9.5f} {r['l2']:8.4f} {r['l2end']-r['l2endlim']:9.1e} {r['l20']:8.4f} {r['l20lim']:8.4f} {r['dev']:6.3f} {r['devp']:6.3f} {r['u1']:10.6f} {r['psi1']:10.6f} {r['u2']:9.5f} {r['psi2']:9.5f} {r['u0']:8.4f} {r['cert']:8.1e} {''.join('Y' if x=='True' else 'N' for x in r['ok'])}")
