"""자동 생성(general/auto.py). 모형과 분할의 출처."""
from fractions import Fraction as Fr
import json, os
K3 = 16; CO = {2: (39, 100), 3: (11, 20), K3: (3, 50)}; XI = {k: Fr(*v) for k, v in CO.items()}; _d = json.load(open(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'start.json'))); QS = _d['q']
def first(): import torch; return {k: v[0]/v[1] for k, v in CO.items()}, _d['E'], _d['q'], torch.tensor(_d['t'], dtype=torch.float64)
PHI0 = [[b, q*QS] for b in (1., 1.3, 1.7) for q in (.88, .95)]

ECA = (8072367539, 5000000000, 1, 10**9); LO, HI = Fr('3228867/2000000'), Fr('20180919/12500000'); AN = Fr(1, 250)
QA, Q1, Q2, QB = Fr('9/50'), Fr('531/1000'), Fr('543/1000'), Fr('37/50'); Q0F = Fr('533/1000'); FAR = [LO+(HI-LO)*i/4 for i in range(5)]; SLAB = [HI-(HI-LO)/2**i for i in range(9)]+[HI]
