# v3 4절: 접하는 쌍대 l 의 eps_l = 0 조건 수치 대조 (증명은 v3 본문, 이 파일은 [수치만]).
# F(r)=f(clip(r-1,0,1)), f(u)=(log(1+u)-u+u^2/2)/2. r*=1+u*, tau*k*^2=u*^2.
# 확인: min_{r in [0,9/2]} [B(r) - F'(r*)^2 (r-r*)^2/(4 u*^2)] >= 0, B = Bregman(F; r, r*).
import os
os.environ["OMP_NUM_THREADS"]="1"
import numpy as np
def f(u): return 0.5*(np.log1p(u)-u+u*u/2)
def fp(u): return 0.5*u*u/(1+u)
def F(r): return f(np.clip(r-1,0,1))
r=np.linspace(0,4.5,450001)
worst_ok=None
for us in [1e-3,1e-2,0.05,0.1,0.15,0.2,0.25,0.3]:
    rs=1+us
    B=F(r)-F(rs)-fp(us)*(r-rs)
    need=fp(us)**2*(r-rs)**2/(4*us*us)
    m=np.min(B-need); i=np.argmin(B-need)
    print(f"u*={us:.3f} min(B-need)={m:+.3e} at r={r[i]:.4f}  min B={B.min():+.2e}")
