"""B 모형: xi = q^2/2 + 9 q^3/20 + q^12/20. 모형과 분할의 유일한 출처."""
from fractions import Fraction as Fr
import json, os
K3 = 12; CO = {2: (1, 2), 3: (9, 20), 12: (1, 20)}; XI = {k: Fr(*v) for k, v in CO.items()}; _d = json.load(open(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'start.json'))); QS = _d['q']
def first(): import torch; return {k: v[0]/v[1] for k, v in CO.items()}, _d['E'], _d['q'], torch.tensor(_d['t'], dtype=torch.float64)
ECA = (159633838829, 10**11, 1, 10**9); LO, HI = Fr('1.5963'), Fr('1.5963384'); PHI0 = ([1.1, .43], [1.2, .45], [1., .4]); AN = Fr(1, 250)
QA, Q1, Q2, QB = Fr(1, 10), Fr(448, 1000), Fr(460, 1000), Fr(68, 100); Q0F = Fr(45, 100); FAR = [LO+(HI-LO)*i/4 for i in range(5)]; SLAB = [LO, Fr('1.59632'), Fr('1.596332'), HI]
