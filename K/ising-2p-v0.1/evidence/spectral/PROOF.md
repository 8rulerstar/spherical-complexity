# Ising 2+p 혼합: 고정 에너지 1-flip 안정 상태 개수의 스펙트럼 상계 (초안, 2026-12-09)

표시: [증명] 논증 완료(초안 수준, 독립 검토 전), [증명 스케치] 구조는 맞고 세부 균일성은 SK 논증 재사용,
[계산] 형식 계산(가정 명시), [수치만] 부동소수 수치(구간 인증 아님), [추정] 판단, [가정 A] annealed 공식(다른 에이전트 담당).
SK 원본: `S=<sk-package-copy>/K/sk-stable-counts-v0.5/evidence/E/active-goal/spectral/PROOF.md`.
조사 메모: `R=../survey/REPORT.md`.

## 0. 모형과 기호

- [정의] \(x\in\{\pm1\}^n\), \(H(x)=\sqrt c\,x^{\mathsf T}Ax/2+H_p(x)\), \(0<c<1\), \(p\ge3\).
  \(A\): GOE (\(A_{ij}\sim N(0,1/n)\), \(i<j\); \(A_{ii}\sim N(0,2/n)\)).
  \(H_p(x)=\sum_{|S|=p}J_Sx_S\), \(J_S\) iid \(N(0,\sigma_n^2)\), \(\sigma_n^2=(1-c)n/(2\binom np)\), \(A\)와 독립.
  **[가정 M] \(H_p\)는 다중선형(서로 다른 첨자)**. 이때 \(\mathrm{Cov}(H_p(x),H_p(x'))=n\xi_p(R)+O(1)\), \(\xi_p(q)=(1-c)q^p/2\),
  \(\xi(q)=(cq^2+(1-c)q^p)/2\). 쓰는 값: \(\xi'=\xi'(1)=c+(1-c)p/2\), \(\xi''=\xi''(1)=c+(1-c)p(p-1)/2\).
- 안정(국소 최대): 모든 \(i\)에서 \(H(x)\ge H(x^{(i)})\). 깊이 \(H(x)/n\in[e-\delta,e+\delta]\). 개수 \(Z_\delta(e)\).
  \(\overline s(e)\): \(n^{-1}\mathbb E\log(1+Z_\delta)\)의 상극한, \(n\to\infty\) 뒤 \(\delta\downarrow0\) (S:3과 같은 정의).
- 게이지 [증명]: \(A\mapsto D_xAD_x\), \(J_S\mapsto J_Sx_S\)는 법칙을 보존하므로 모든 \(x\)에서 확률이 \(x=\mathbf 1\)과 같다.

## 1. 고정점에서의 행 분해 (할 일 1)

### 1.1 장(field)과 Euler 항등식 [증명]
\(x=\mathbf1\)에서 \(h=A\mathbf1\), \(z_i=\partial_iH_p(\mathbf1)=\sum_{S\ni i}J_S\). 뒤집기 차이는
\[
 H(\mathbf1)-H(\mathbf1^{(i)})=2\big[\sqrt c(h_i-A_{ii})+z_i\big].
\]
(2체: \(x^{\mathsf T}Ax\)에서 \(i\)를 한 번만 포함하는 항만 부호가 바뀜. \(p\)체: 다중선형이라 정확히 \(2z_i\).)
\(y_i:=\sqrt c\,h_i+z_i\)로 두면, 사건 \(E_a=\{\max_i|A_{ii}|\le a\}\) 위에서 안정이면 \(y_i\ge-\sqrt c\,a\) (모든 \(i\)). \(\mathbb P(E_a)\to1\).
Euler 항등식: \(\sum_ih_i=\mathbf1^{\mathsf T}A\mathbf1\), \(\sum_iz_i=pH_p(\mathbf1)\). 따라서 \(\bar h=n^{-1}\sum h_i\), \(\bar y=n^{-1}\sum y_i\)에 대해
\[
 e:=H(\mathbf1)/n=\sqrt c\,\bar h\Big(\frac12-\frac1p\Big)+\frac{\bar y}{p},\qquad
 \bar h=\frac{2e_2}{\sqrt c},\ e_2=\frac{pe-\bar y}{p-2}.
\]
즉 \(e\)와 평균장 \(r=\bar y\)가 2체 몫 \(e_2\)를 결정론적으로 정한다. R:22의 \(\bar y=2e_2/\sqrt c\)(거기 기호로 \(\bar h\))는 조건부 기댓값이 아니라 항등식이다.
수치 확인: \((c/2,c)M^{-1}=(p,-1)/(p-2)\) (손계산), `mixspec.py:21`.

### 1.2 \(2n\)차원 가우스 벡터의 정확한 교환가능 구조 [증명]
\(w_i=(h_i,y_i)\). 직접 계산: \(\mathrm{Var}\,z_i=\xi_p'(1)\), \(\mathrm{Cov}(z_i,z_j)=\xi_p''(1)/(n-1)\) (\(\binom{n-1}{p-1}/\binom np=p/n\) 등).
\(\mathrm{Cov}(h_i,h_j)=\delta_{ij}+1/n\), \(\mathrm{Cov}(h_i,y_j)=\sqrt c(\delta_{ij}+1/n)\). 따라서
\[
 \mathrm{Cov}(w)=I_n\otimes C_n+\tfrac1n\mathbf1\mathbf1^{\mathsf T}\otimes B_n,\quad
 C_n=\begin{pmatrix}1&\sqrt c\\\sqrt c&c+\alpha_n\end{pmatrix},\ 
 B_n=\begin{pmatrix}1&\sqrt c\\\sqrt c&c+n\beta_n\end{pmatrix},
\]
\(\beta_n=\xi_p''/(n-1)\), \(\alpha_n=\xi_p'-\beta_n\). 극한 \(C=\begin{pmatrix}1&\sqrt c\\\sqrt c&\xi'\end{pmatrix}\), \(B=\begin{pmatrix}1&\sqrt c\\\sqrt c&\xi''\end{pmatrix}\).
\(\det C=\xi'-c>0\), \(\det(C+B)=(1-c)p^2>0\) (\(c<1\)). 역행렬은 \(I\otimes C_n^{-1}+P\otimes((C_n+B_n)^{-1}-C_n^{-1})\), \(P=\mathbf1\mathbf1^{\mathsf T}/n\). 그러므로 \(w\)의 밀도는 iid \(N(0,C_n)^{\otimes n}\)에 대해
\[
 \Big(\tfrac{\det C_n}{\det(C_n+B_n)}\Big)^{1/2}\exp\Big\{\tfrac n2\,\bar w^{\mathsf T}\big(C_n^{-1}-(C_n+B_n)^{-1}\big)\bar w\Big\},\qquad \bar w=(\bar h,\bar y).
\]
이것이 S:47의 밀도비(1차원, \(I+\mathbf1\mathbf1^{\mathsf T}/n\))의 2차원판이다. 1/n 보정은 \(C_n,B_n\)에만 들어가고 \(C,B\)로 연속 수렴한다.
에너지는 \(\bar w\)의 함수이므로 거시 변수는 \(\bar w\) 하나뿐이다.

### 1.3 GOE 블록과 각도 비용 [증명 스케치, S:21-43 재사용]
기저 \((n^{-1/2}\mathbf1,Q)\)에서 \(A=\begin{pmatrix}\bar h&w^{\mathsf T}\\w&G\end{pmatrix}\), \(\|w\|^2=v:=n^{-1}\sum(h_i-\bar h)^2\).
\(G\)는 \(h\)와 독립인 GOE이고, \(H_p\)는 \(A\) 전체와 독립이므로 \(G\)는 \((h,z)\)와 독립, 고유벡터는 Haar.
사건 \(T\)(지지 \([-2-\eta,2+\eta]\), 반원 근접)에서 \(L=2+2\eta\)의 Schur 보수 조건과 각도 확률 상계는 S:26-43과 글자 그대로 같고,
\(m\) 자리에 변수 \(\bar h\)가 들어간다: 조건부 비용 \(\ge f(u_c(v,2-\bar h))-o(1)\),
\[
 f(u)=\tfrac12(\log(1+u)-u+u^2/2),\quad u_c(v,k)=\max(0,\min(1,v/k-1)),
\]
\(v>0\)이고 \(v\ge2k\) (또는 \(k\le0<v\))이면 \(u_c:=1\) (S:43의 단조성), \(v=0\)이면 \(u_c:=0\) (S:28, 비용 0; 보조정리 1.5(iii)에서 \(v=0\)은 \(\Phi_e=-\infty\)라 \(U\)에 영향 없음).
이 규약에서 \(\varphi(\bar h,v):=f(u_c(v,2-\bar h))\)는 \(\{\bar h\le2,v\ge0\}\)에서 하반연속이다 [증명]: \(k>0\)에서 연속, \((2,v>0)\)에 다가가면 \(v/k\to\infty\)라 \(\varphi\to f(1)=\varphi(2,v)\), \(v=0\)에서는 \(\varphi=0\)이 최소값.
또 \(T\)에서 \(\bar h=u_1^{\mathsf T}Au_1\in[-2-\eta,2+\eta]\)라 \(\bar h\)가 콤팩트에 갇힌다.
새로 필요한 것: S는 \(\bar h\to m\) 근방에서만 균일성을 썼다. 여기서는 \((\bar h,v)\)의 콤팩트 집합 위 국소 균일성이 필요하다.
고정 시험 \(y\ge0\)에서 \(z=y/(1+yb_\eta)\)의 인자 \(1+z((L-\xi_i)^{-1}-b_\eta)=(1+y/(L-\xi_i))/(1+yb_\eta)\)는 \(\bar h<L\)인 한 항상 양수이고,
하계
\[
 G_\eta(y;\bar h,v)=\tfrac12\!\int\!\log\big(1+\tfrac{y}{L-x}\big)\rho_{\rm sc}(dx)-\tfrac12\log\big(1+y\tfrac{L-\bar h}{v}\big)
\]
(\(T\) 위에서 경험 측도 대 반원의 오차 \(o(1)\), 고정 \(\eta,y\)에서 균일)는 \(\{\bar h\le 2,\ v\ge v_0\}\) (\(v_0>0\)) 위에서 \((\bar h,v)\)에 연속이고,
\(|G_\eta-G_0|\le \tfrac12|\!\int\!\log(1+\tfrac{y}{L-x})-\log(1+\tfrac{y}{2-x})\,\rho_{\rm sc}|+\eta y/v_0\to0\) (단조 수렴, \(\log(1+y/(2-x))\)는 \(\rho_{\rm sc}\)-적분 가능)이 그 집합에서 균일하다 [증명].
\(\psi(\bar h,v):=\sup_{y\ge0}G_0(y;\bar h,v)\)는 연속 함수들의 sup이라 하반연속이고 \(\psi\ge\varphi\) [증명]: \(0<v<2k\)에서 S:43의 계산으로 \(\psi=f(u_c)\) (\(v\le k\)면 \(y=0\)으로 \(\psi\ge0\));
\(v\ge2k>0\)이면 \(G_0\)가 \(v\)에 대해 증가하므로 \(\psi(\bar h,v)\ge\lim_{v'\uparrow2k}f(v'/k-1)=f(1)\); \(k=0\)이면 \(G_0(y)=\frac12\int\log(1+y/(2-x))\rho_{\rm sc}\to\infty\) (\(y\to\infty\)).
이것으로 S:43, S:52의 유한 덮개 논증이 \(\{-2-\eta\le\bar h\le2,\ v\in[v_0,V]\}\) 위에서 그대로 된다 [증명 스케치, 덮개 세부는 S 재사용]. \(\bar h>2\)와 작은 \(v\)는 보조정리 1.5, 1.6으로 따로 처리한다.

### 1.4 \(H_p\) 부분은 조건부 annealed [증명 스케치]
각도 상계는 \((h,z)\) 조건부이므로 비용이 더해진다(S:52와 같은 이유). \(w\)에 대한 기댓값은 1.2의 밀도비와 iid Chernoff로 계산.
iid 기준 \(\rho=N(0,C)\), 좌표 \((g,y)\). 기울기 함수
\[
 \Lambda(\alpha,\lambda,\gamma)=\log\mathbb E_\rho[\mathbf 1\{y\ge0\}e^{\alpha g+\lambda y+\gamma g^2}],\quad \gamma<1/2,
\]
(적분 가능 조건 \(1-2\gamma\,C_{11}>0\)). 닫힌 꼴: \(\rho_c=\sqrt c/\xi'\), \(\tau^2=1-c/\xi'\), \(D=1-2\gamma\tau^2\), \(A_2=\gamma\rho_c^2/D\), \(A_1=\lambda+\alpha\rho_c/D\), \(P=1/\xi'-2A_2\),
\(\Lambda=-\tfrac12\log D+\alpha^2\tau^2/(2D)-\tfrac12\log(\xi'P)+A_1^2/(2P)+\log\Phi(A_1/\sqrt P)\) (`mixspec.py:23-25`).
\[
 K(\bar h,r,v)=\sup_{\alpha,\lambda,\gamma<1/2}\{\alpha\bar h+\lambda r+\gamma(\bar h^2+v)-\Lambda\},\quad
 Q(\bar h,r)=\tfrac12(\bar h,r)\big(C^{-1}-(C+B)^{-1}\big)(\bar h,r)^{\mathsf T},
\]
\(r_e(\bar h)=pe-\sqrt c\,\bar h(p-2)/2\), \(\Phi_e(\bar h,v)=Q(\bar h,r_e(\bar h))-K(\bar h,r_e(\bar h),v)\).
\[
 \Sigma(e):=\log2+\sup_{\bar h,v}\Phi_e,\qquad
 U(e):=\log2+\sup_{\bar h\le2,\,v\ge0}\big\{\Phi_e(\bar h,v)-f(u_c(v,2-\bar h))\big\}.
\]

### 1.5 \(K\)의 하계와 \(\Phi_e\)의 강제성 [증명]
\(\bar w=(\bar h,r)\). 모든 \(\bar h,r\in\mathbb R\), \(v\ge0\)에서
1. \(K\ge\frac12\bar w^{\mathsf T}C^{-1}\bar w\). (\(\gamma=0\): \(\Lambda(\alpha,\lambda,0)\le\log\mathbb E_\rho e^{\alpha g+\lambda y}=\frac12\theta^{\mathsf T}C\theta\), \(\theta=(\alpha,\lambda)\); \(\theta\)에 대해 sup.)
2. \(K\ge v/4+\bar h^2/4-\frac12\log2\). (\(\alpha=\lambda=0,\gamma=\frac14\): \(\Lambda\le\log\mathbb E e^{g^2/4}=\frac12\log2\), \(g\sim N(0,C_{11})=N(0,1)\).)
3. \(K\ge\frac12\log(1+2s)-sv\) (모든 \(s>0\)), 따라서 \(v>0\)이면 \(K\ge\frac12\log(1/v)-\frac12\) (\(s=1/(2v)\)), \(v=0\)이면 \(K=+\infty\).
   (\(\gamma=-s,\ \alpha=2s\bar h,\ \lambda=0\): \(\alpha\bar h+\gamma(\bar h^2+v)=s\bar h^2-sv\), \(\Lambda=s\bar h^2+\log\mathbb E_\rho[\mathbf1\{y\ge0\}e^{-s(g-\bar h)^2}]\le s\bar h^2-\frac12\log(1+2s)\),
   \(\mathbb E e^{-s(g-t)^2}=(1+2s)^{-1/2}e^{-st^2/(1+2s)}\).)

따름: \(\Phi_e=Q-K\le-\frac12\bar w^{\mathsf T}(C+B)^{-1}\bar w\le-\bar h^2/(2\lambda_{\max}(C+B))\) (1에서), \(C+B\succ0\) (\(\det=(1-c)p^2\), 대각 양수).
\(|\bar h|\le R\)이면 \(r=r_e(\bar h)\)도 유계라 \(Q\le C_R\), 2와 3에서 \(\Phi_e\le C_R+\frac12\log2-v/4\), \(\Phi_e\le C_R+\frac12-\frac12\log(1/v)\).
\(K\)는 \((\bar h,r,v)\)에 대해 연속인 아핀 함수들의 sup (\(\gamma<1/2\)에서 \(\Lambda\) 유한)이라 하반연속, \(\Phi_e\)는 상반연속.
그러므로 모든 \(t\in\mathbb R\)에서 초위집합 \(\{\Phi_e\ge t\}\)는 어떤 \(\{|\bar h|\le R_t,\ v_t\le v\le V_t\}\) (\(v_t>0\)) 안의 닫힌 집합, 즉 콤팩트이다.
\(\sup\Phi_e\)는 유한 (\(\Sigma\)가 유한; 위로는 \(-\frac12\bar w^{\mathsf T}(C+B)^{-1}\bar w\le0\))이고 달성된다.
수치 대조 [수치만]: 세 \((c,p)\)에서 임의 30점씩 1-3의 여유가 모두 양수 (`boundary_check.log`; \(K\)는 BFGS 값과 \(K_0\)의 큰 쪽, BFGS 단독은 한 점에서 수렴 실패).

### 1.6 사건 \(T\) 위의 결정론적 제약 [증명]
\(T\) 위에서 \(L=2+2\eta\)이면 \(v<(L-\bar h)(L+2+\eta)\).
(Schur: \(L-A\succ0\)이므로 \(w^{\mathsf T}(L-G)^{-1}w<L-\bar h\). 끼움으로 \(G\)의 고유값 \(\ge-2-\eta\), 그래서 좌변 \(\ge v/(L+2+\eta)\).)
결과: (i) \(v< V_\eta:=(4+4\eta)(4+3\eta)\) (\(\bar h\ge-2-\eta\)). (ii) \(\bar h\in(2,2+\eta]\)이면 \(v<v_\eta:=2\eta(4+3\eta)\).
즉 \(\bar h>2\) 조각은 확률적 각도 비용 없이 \(v\to0\) 영역으로 몰리고, 그 영역은 1.5의 3으로 지수적으로 작다 (정리 1 증명).

## 2. 정리

**정리 1 (상계).** \(0<c<1\), \(p\ge3\), [가정 M]. 모든 \(e\)에서 \(\overline s(e)\le\max\{0,U(e)\}\) (확률 수렴판도). [증명 스케치]
  (2026-12-09 수정: \(\bar h\in(2,2+\eta]\) 조각과 작은 \(v\) 조각은 [증명]으로 메움. 스케치로 남은 것은 1.3, 1.4의 S 재사용 부분(덮개 세부, 조건부 결합)뿐.)
- \(\mathbb E[Z_\delta 1_T1_{E_a}]\le2^n\,\mathbb E[\mathbf1\{y_i\ge-\sqrt ca\ \forall i,\ e(\bar w)\in[e\pm\delta]\}\,\mathbb P(\text{Schur}\mid h,z)]\) (게이지, 1.1, 1.3).
- 1.2의 밀도비로 iid \(N(0,C_n)\)로 옮긴다. \(T\)에서 \(\bar h\in[-2-\eta,2+\eta]\), 에너지 창이 \(\bar y\)를 묶으므로 \(\bar w\)는 콤팩트, 밀도비 지수는 그 위에서 연속.
  \(T\) 위에서 \(v<V_\eta\) (1.6(i))라 큰 \(v\)는 처음부터 없다. (S:52의 고정 이차 기울기 논증도 쓸 수 있다.)
- 작은 \(v\) 버리기 [증명]: \(W\)를 위 콤팩트 \(\bar w\) 범위, \(C_W:=\sup_n\sup_{W}\frac12\bar w^{\mathsf T}(C_n^{-1}-(C_n+B_n)^{-1})\bar w<\infty\)라 하자.
  \(\bar h\)의 범위를 폭 \(\epsilon\)인 칸 \([t,t+\epsilon]\)으로 나누면 \(\sum_i(g_i-t)^2=n(v+(\bar h-t)^2)\)이고, iid \(N(0,C_n)\)에서 \(g_i\sim N(0,1)\)이므로
  \(\mathbb P_{\rm iid}(\sum_i(g_i-t)^2\le n\epsilon')\le\exp\{n(s\epsilon'-\frac12\log(1+2s))\}\), \(\epsilon'=v_0+\epsilon^2\).
  밀도비 \(\le O(1)e^{nC_W}\)와 \(2^n\)을 곱하고 \(s=1/(2\epsilon')\)로 두면 \(\{v\le v_0\}\)의 기여 지수는 \(\le\log2+C_W+\frac12-\frac12\log(1+1/\epsilon')\).
  \(v_0,\epsilon\)을 충분히 작게 (\(\eta\le1,\delta\le1\)에 균일) 잡아 이것을 \(U(e)-1\) 아래로 만든다.
- \(\bar h\in(2,2+\eta]\) 조각 [증명]: 1.6(ii)로 \(T\) 위에서 \(v<v_\eta\). \(\eta\)를 \(v_\eta\le v_0\)이 되게 작게 잡으면 이 조각은 전부 앞 항목의 \(\{v\le v_0\}\)에 들어가 이미 버려졌다.
  (이전 판의 "\(\Phi_e\) 상반연속성으로 사라진다"는 \(\sup_v\Phi_e(2,v)\)까지만 막아 부족했다. 수치상으로는 \(\sup_v\Phi_e(2,v)\)가 \(U-\log2\)보다 0.7 이상 작다: \(-1.81\) 대 \(-0.58\) (c=.9,p=3,e=.7), \(-1.48\) 대 \(-0.56\) (.8,4,.7), \(-1.27\) 대 \(-0.56\) (.6,6,.73), `boundary_check.log` [수치만]. 증명에는 쓰지 않는다.)
- 남는 영역 \(\{-2-\eta\le\bar h\le2,\ v_0\le v\le V_\eta\}\times\)(\(\bar y\) 범위)는 콤팩트. 유한 덮개로 나누고 각 칸에 고정 기울기 \((\alpha,\lambda,\gamma)\)와 고정 각도 시험 \(y\)를 쓴다 (Chernoff, 지시함수 \(\mathbf1\{y\ge-\sqrt ca\}\)는 \(\Lambda_a\)에 포함, \(\Lambda_a\to\Lambda\) as \(a\to0\)).
  각 점 \(x\)에서 \(K\)의 하반연속성과 \(G_0(y;\cdot)\)의 연속성(1.3)으로 근방에서 비용 \(\ge\min(K(x),M)+\min(\psi(x),M)-3\epsilon\), \(\eta\)가 작으면 \(G_\eta\)와 \(G_0\)의 차이 \(\le\epsilon\).
  \(\psi\ge\varphi\)이고 \(\bar h\le2\)이므로 칸의 지수 \(\le\max\{U(e),\ \log2+\sup Q-M\}+5\epsilon\). \(M\to\infty\). (\(\bar h\in[-2-\eta,-2)\)도 \(U\)의 정의역 \(\bar h\le2\) 안이고 \(k>0\)이라 같은 식이 그대로 적용된다.)
- \(n\to\infty\), 그 뒤 \(\delta,a,\eta\to0\) (\(v_0,\epsilon\)은 \(\eta\)보다 먼저 고정). Markov와 \(\mathbb P(T),\mathbb P(E_a)\to1\)로 확률판, \(n^{-1}\log(1+Z)\le\log2\)로 기댓값판 (S:19).
같은 논증을 \(f\equiv0\)로 돌리면 \(\limsup n^{-1}\log\mathbb E Z_\delta\le\Sigma(e)\) [증명 스케치].
**[가정 A]** 하계 쪽, 즉 \(\Sigma(e)\)가 실제 annealed 지수라는 것은 annealed 에이전트 결과를 가정한다.
근거: \(\Sigma\)는 R:19의 공식과 10자리 일치 (`check1.log` 9행, [수치만]); R:20-21에 따르면 그 공식은 McKenna-Wu 총 개수와 8자리 일치.

**보조정리 2 (안쪽 최소점).** 고정 \(\bar h,r\)에서 \(v\mapsto K(\bar h,r,v)\)는 볼록, 최소는 유일하게
\[
 v=V_y(r)=1-\tfrac{c}{\xi'}(1-V_g),\quad V_g=1-s(t)(t+s(t)),\quad t+s(t)=r/\sqrt{\xi'},\ s=\phi/\Phi .
\]
[증명] \(\gamma=0\) 최적 기울기 법칙은 \(\rho\)를 \(\{y\ge0\}\)로 자르고 \(e^{\alpha g+\lambda y}\)로 기울인 것. 그 아래 \(y\)는 \(N(\mu,\xi')\)의 \([0,\infty)\) 절단, 평균 \(r\)에서 \(t=\mu/\sqrt{\xi'}\), \(\mathrm{Var}\,y=\xi'V_g\);
\(g\mid y\sim N(\text{상수}+\rho_cy,\tau^2)\)이므로 \(\mathrm{Var}\,g=\rho_c^2\xi'V_g+\tau^2\). \(K\ge K_0:=\inf_vK\), 등호는 I-투영의 유일성으로 이 분산에서만.
\(V_y\)는 \(\bar h\)에 의존하지 않는다. 수치 확인: \(K(V_y)=K_0\) 10자리 (`cubic.log:2`).
R:23의 \(V_y\) 식은 이로써 [추정]에서 [증명]으로 옮겨진다.

**정리 3 (엄격성 판정).** \(\Phi_e\)는 \(\mathbb R\times[0,\infty)\)에서 상반연속이고 모든 초위집합이 콤팩트하다 (보조정리 1.5: \(\bar h\)에 대해 \(-\bar h^2\)급 감소, \(v\to\infty\)와 \(v\to0\)에서 \(-\infty\)).
최대점 집합 \(\mathcal M_e\neq\emptyset\), 그 원소는 \((\bar h^*,V_y(r_e(\bar h^*)))\) 꼴 (보조정리 2). \(D:=\bar h^*+V_y-2\)라 두면
\[
 U(e)<\Sigma(e)\iff \text{모든 최대점에서 } D>0 .
\]
[증명] (\(\Leftarrow\)) \(\varphi\ge0\)는 하반연속이고(1.3), \(v>0\)에서 \(\varphi=0\iff v\le2-\bar h\).
\(\sup_{\bar h\le2}(\Phi_e-\varphi)=\sup\Phi_e\)라 하자. 최대화 수열 \(x_j\) (\(\bar h_j\le2\))에서 \(\Phi_e(x_j)\to\sup\Phi_e\), \(\varphi(x_j)\to0\).
\(x_j\)는 결국 콤팩트 초위집합 \(\{\Phi_e\ge\sup\Phi_e-1\}\) (그 안에서 \(v\ge v_t>0\)) 안에 있으므로 극한점 \(x_\infty\)가 있고, \(\bar h_\infty\le2\), \(v_\infty>0\).
상반연속성으로 \(x_\infty\in\mathcal M_e\), 하반연속성으로 \(\varphi(x_\infty)=0\), 즉 \(v_\infty=V_y\le2-\bar h_\infty\), \(D\le0\). 가정과 모순.
(\(\Rightarrow\)) \(D\le0\)인 최대점은 \(\bar h^*\le2-V_y<2\)라 \(U\)의 정의역 안이고 \(\varphi=0\)이므로 \(U\ge\Sigma\), 또 \(U\le\Sigma\)는 \(\varphi\ge0\)과 정의역 포함으로 자명.
\(\bar h^*>2\)인 최대점은 \(D>0\)을 자동으로 만족하고 위 논증에 영향이 없다 (극한점은 \(\bar h\le2\) 쪽에서만 잡는다). 이전 판의 "\(\bar h\in[-2,2]\)에서만 콤팩트, 이차 증가"는 1.5로 대체되어 \(\bar h\le2\) 전체에서 성립한다.
수치상 \(\bar h^*\)는 1.04~1.46 (`u_table.log`, [수치만]). `ucalc.py`의 \(U\)는 \(\bar h^*\pm0.3\)에서만 찾는다; \(\bar h\in[-3,1.999]\) 격자 251점(간격 0.02)의 최대가 국소 최적점과 한 격자 간격 안에 있고 값은 \(2.2\times10^{-4}\) 이내로 낮다 (격자가 거칠어서) (세 \((c,p)\), `boundary_check.log`, [수치만]).
**따름정리.** [가정 A] 아래 \(\Sigma(e)>0\)이고 \(D(e)>0\)이면 \(\overline s(e)\le\max(0,U(e))<\Sigma(e)\): 전형 상지수가 annealed보다 엄밀히 작다.
annealed 최대점의 유일성은 증명하지 않았다. 격자에서 \(\bar h\mapsto\sup_v\Phi_e\)는 단봉 (`scan.log`, 6개 \((c,p)\)×3 에너지, [수치만]).

**\(c=1\) 환원 [증명].** \(c=1\)이면 \(z\equiv0\), \(y=h\), \(C\)가 퇴화하여 1.2 대신 S:47의 1차원 밀도비를 쓴다. \(e=\bar h/2\)이므로 \(\bar h=m=2e\), \(k=2-2e\), \(V_y=V\)(\(\tau=0\)),
\(K\)는 S:7의 \(K_e\)와 상수(\(\nu_t\) 기준 대 \(N(0,1)\) 기준의 엔트로피 차, \(\Sigma\)에 흡수)만 다르다. \(U\)와 \(D=2e+V-2\)가 S:13, S:3과 일치.
\(c\uparrow1\) 연속성은 증명하지 않았다 [추정]; 수치상 \(c=0.999\)에서 \(e_t=0.67220\) (SK \(0.67213\)), 3차 계수 14.33 (SK 14.406, `cubic.log`).

## 3. 국소 전개 (할 일 3)

[계산] 가정: 유일하고 비퇴화(\(\partial_{\bar h}^2\sup_v\Phi_e<0\))인 annealed 최대점, \(K\)가 \(V_y\) 근방에서 해석적(S:56-62와 같은 이유: \((g,y,g^2)\) 공분산 양정치).
1. 고정 \(\bar h\): S:56-68과 같다. \(K(V_y+d)=d^2/(2\kappa)+O(d^3)\), \(\kappa\)=최적 법칙 아래 \(g^2\)의 \((g,y)\)에 대한 Schur 보수.
   \(f(u)=u^3/6-u^4/8+\dots\)이므로 \(\inf_v[K+\varphi]-K_0=D^3/(6k^3)+O(D^4)\), \(k=2-\bar h\). 3차 항은 \(\kappa\)와 무관.
2. 바깥 \(\bar h\): 벌점의 \(\bar h\)-기울기가 \(O(D^2)\), \(\Phi_e\) 곡률이 \(O(1)\)이므로 최적점 이동 \(O(D^2)\), 이득 \(O(D^4)\).
   따라서 \(\Sigma-U=D^3/(6k^3)+O(D^4)\), \(D,k\)는 annealed 최대점 값.
3. \(D(e_t)=0\)에서 \(k_t=V_y(e_t)\). \(d=e-e_t\downarrow0\)에서 \(\Sigma-U=\dfrac{D'(e_t)^3}{6V_y(e_t)^3}d^3+O(d^4)\) (S:77의 혼합판, \(D'\)는 \(r^*(e)\)의 \(e\)-의존 포함).

[수치만] (`cubic.log`, \(D'\)는 중심차분 \(h=10^{-4}\))

| c | p | e_t | Σ(e_t) | k_t=V_y | D'(e_t) | 3차 계수 |
|---|---|---|---|---|---|---|
| 1 (SK) | - | 0.6721329759 | 0.125375 | 0.655734 | 2.899303 | 14.40609703 |
| 0.999 | 3 | 0.67220326 | 0.125419 | 0.656521 | 2.897562 | 14.3285 |
| 0.99 | 3 | 0.67285508 | 0.125786 | 0.663546 | 2.881780 | 13.6527 |
| 0.95 | 3 | 0.67617801 | 0.126814 | 0.693467 | 2.811097 | 11.1019 |
| 0.9 | 3 | 0.68134373 | 0.126669 | 0.728127 | 2.720139 | 8.6896 |
| 0.8 | 3 | 0.69539412 | 0.121120 | 0.789549 | 2.527960 | 5.4704 |
| 0.9 | 4 | 0.67541089 | 0.141920 | 0.755734 | 2.708589 | 7.6731 |
| 0.8 | 4 | 0.68648460 | 0.144858 | 0.826774 | 2.520626 | 4.7230 (검토 Richardson; 초판 4.7237은 중앙차분 오차) |
| 0.9 | 6 | 0.66054665 | 0.174954 | 0.804910 | 2.628185 | 5.8020 |
| 0.8 | 6 | 0.66767735 | 0.187967 | 0.880389 | 2.447249 | 3.5798 |
| 0.6 | 6 | 0.71243110 | 0.157374 | 0.956769 | 2.045276 | 1.6281 (검토 Richardson; 초판 1.6278은 중앙차분 오차) |

SK 행은 S:73의 14.40609703을 재현. \(e_t\)는 R의 표(`../survey/calc/ising_mix.out`)와 일치.
[수치만] 직접 계산한 \(U\)와의 대조 (`u_table.log`): \(d=0.0025\)에서 \((\Sigma-U)/(\text{계수}\cdot d^3)\)가 0.999 (c=.999,p=3), 0.997 (.9,3), 0.996 (.8,3), 0.998 (.9,4), 0.999 (.8,6), 0.997 (.6,6).
\(d=0.06\)에서도 \(U<\Sigma\) (예 c=.9,p=3, e=0.7413: Σ=0.065857, U=0.064103). 모든 표 지점에서 \(D>0\), \(U<\Sigma\).
\(D\)는 격자 \(e\in[0.45,0.85]\)에서 증가, 부호 변화 1회 (`scan.log`). 즉 수치상 \(D>0\iff e>e_t\) [수치만].

**3차 하계(이번 범위 밖) 메모** [추정]: S:71-77처럼 상하를 맞추려면 (i) [가정 A]의 annealed 하계,
(ii) \(\{\lambda_{\max}(A)\le L\}\) 위 절단 2차 모멘트(쌍 겹침에 \(H_p\) 공분산 \(\xi_p(q)\)이 들어감; 순수 SK 쌍 부록에 \(p\)체 항 추가 필요),
(iii) 기울어진 행 프로파일이 전형 \(A\)에서 실현됨을 보이는 SK 원고 정리 th:sk-strict-U(cubic.tex:494-)의 띠 논증의 2차원판, (iv) \(\kappa\) (4차 항, 미계산).

## 4. 혼합이 만드는 새 어려움 (할 일 4)

1. 행 장 분포가 합성곱: 각도 비용은 GOE 부분 \(h\)의 분산만 읽고, 안정 조건은 \(y=\sqrt ch+z\)에 걸린다. 그래서 \(K\)가 3모수 Legendre 변환(S의 2모수 대신)이고,
   절단이 \(h\)의 조건부 분산 \(\tau^2=1-c/\xi'\)는 줄이지 못해 \(V_y>V_g\). 이것이 \(D\)를 키우는 쪽과 \(\bar h\)를 줄이는 쪽의 경쟁을 만든다. [증명 1.4, 보조정리 2]
2. \(\bar h\)가 \(e\)로 고정되지 않음: \(r\)(또는 \(\bar h\))에 대한 바깥 최적화가 스펙트럼 벌점과 결합. (a) 각도 하계의 \(\bar h\) 국소 균일성, (b) annealed 최대점 유일성(미증명, 수치만), (c) 전개의 envelope 단계가 필요.
3. 1/n 보정: \(\mathrm{Cov}(z_i,z_j)=\xi_p''/(n-1)\)이 \(\bar w\) 방향에서 \(O(1)\) 효과. 정확한 교환가능 꼴(1.2)로 처리되며, \(\det(C+B)=(1-c)p^2\)라 \(c\to1\)에서 퇴화. \(c\uparrow1\) 균일성 미증명.
4. [가정 M] 반복 첨자 \(p\)-spin: \(x_i^2=1\)로 낮은 차수 항이 생겨 Euler 항등식과 "뒤집기 차이=2∂_i"가 깨진다. 그 항의 장은 \(x\)에 대해 균일하게 작지 않다(예 \(p=4\): 계수 분산 \(n^{-2}\)인 2체 항, 행 \(\ell^1\) 노름 \(O(1)\)). 가우스 구조에 넣어 다시 계산해야 함 [추정].
5. GOE 대각: 뒤집기 장에만 들어가고 \(E_a\) 여유로 처리(SK S:19와 같음). hollow \(A\)로 정의하면 S:19의 결합을 그대로 쓴다.
6. \(H_p\) 자신의 스펙트럼 정보는 버린다(\(A\)만 조건화). 따라서 \(U\)는 최적이 아닐 수 있다. 작은 \(c\)에서는 \(e_t\)가 커지고 \(\Sigma(e_t)\)가 음수가 되어 창이 사라진다(R:24-33).
7. 의미 있는 범위: \(e_t<e\le\)바닥 에너지, \(\Sigma(e)>0\). 혼합의 바닥 에너지 엄밀 하계로 \(e_t\)보다 큼을 보이는 것은 별도(R:33: c≥0.9 (p=3,4), c≥0.8 (p=6)에서 수치 P_SK 기준).
8. 구간 인증 없음(S:88에 해당하는 것 미작성). 모든 수치는 SciPy 부동소수.

## 5. 파일

- `mixspec.py`: \(\Lambda,K,K_0,Q,\Sigma,U,D,V_y\) 구현과 조사 메모 공식(`survey_Sigma`).
- `check1.py`/`check1.log`: \(\Sigma\) 대 R:19 공식 대조. `cubic.py`/`cubic.log`: \(e_t\), \(D'\), 3차 계수, SK 재현, \(K(V_y)=K_0\).
- `ucalc.py`/`u_table.log`, `u_test.log`: \(U\) 대 \(\Sigma\), 3차 예측 대조. `scan.py`/`scan.log`: \(D\) 단조성, annealed 단봉성.
- `boundary_check.py`/`boundary_check.log`: 1.5의 \(K\) 하계 1-3 여유, \(\bar h\le2\) 전역 격자 대 국소 \(U\), \(\sup_v\Phi_e(2,v)\) 대 \(U-\log2\) (정리 1, 3의 [수치만] 대조).
- 실행: `python3 -B cubic.py` (시스템 python3에는 numpy 없음). 각 1초~수십 초, BLAS 1스레드.
