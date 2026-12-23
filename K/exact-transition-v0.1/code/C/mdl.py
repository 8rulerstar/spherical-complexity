"""자동 생성(general/auto.py). 모형과 분할의 출처."""
from fractions import Fraction as Fr
import json, os
K3 = 20; CO = {2: (3, 10), 3: (14, 25), K3: (7, 50)}; XI = {k: Fr(*v) for k, v in CO.items()}; _d = json.load(open(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'start.json'))); QS = _d['q']
def first(): import torch; return {k: v[0]/v[1] for k, v in CO.items()}, _d['E'], _d['q'], torch.tensor(_d['t'], dtype=torch.float64)
PHI0 = [[b, q*QS] for b in (1., 1.3, 1.7) for q in (.88, .95)]

ECA = (16463183969, 10000000000, 1, 10**9); LO, HI = Fr('16462783/10000000'), Fr('164631841/100000000'); AN = Fr(1, 250)
QA, Q1, Q2, QB = Fr('19/100'), Fr('63/125'), Fr('129/250'), Fr('73/100'); Q0F = Fr('253/500'); FAR = [LO+(HI-LO)*i/4 for i in range(5)]; SLAB = [HI-(HI-LO)/2**i for i in range(9)]+[HI]
