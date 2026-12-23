"""Floating point check that E1 is below the ground state energy. The free energy F(b) is convex with slope at most the ground state energy,
so a difference quotient larger than E1 suffices. One mixture has too small a margin for this check (see README)."""
import re, numpy as np
from multiprocessing import Pool
from planted_free_energy import CS, poly, T
def job(m):
    co = {int(k): eval(v) for v, k in re.findall(r'(\S+) q\^(\d+)', m[0])}; E1 = eval(m[1]); g = np.append(T, 1.); F = {b: CS(poly(co, g)[0], b) for b in (60., 150., 400.)}; v = max((F[150.]-F[60.])/90, (F[400.]-F[150.])/250); return v-E1, m[0], E1
if __name__ == '__main__':
    M_ = re.findall(r'^xi: (.*?) \| E1 b q q0 = (\S+)', open('selection.out').read(), re.M)
    with Pool() as P: R = sorted(P.map(job, M_, 1))
    print(len(R), 'mixtures with slope > E1', sum(r[0] > 0 for r in R)); print(*R[:5], sep='\n')
