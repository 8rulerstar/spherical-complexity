# Ising 2+p 스펙트럼 상계 v2: 덮개·결합을 증명으로, 가정 A 제거, Sp 따름정리 (2026-12-09)

표시: [증명] 이 문서 안에서 논증 완료(초안. 독립 AI 검토 1회, 맨 끝 메모), [증명 스케치] 세부 생략, [수치만] 부동소수, [인용] 표준 사실.
기호. `P1=PROOF.md`(이 폴더, v1, 수정하지 않음), `A=../annealed/PROOF.md`, `S`=SK 스펙트럼 증명
(`<sk-package-copy>/K/sk-stable-counts-v0.5/evidence/E/active-goal/spectral/PROOF.md`),
`SKt`=같은 폴더의 `sk-stable-counts.tex`, `T=../theorem-T/THEOREM-T.md`, `N2=../c-near-1/C-NEAR-1-v2.md`.

## 0. v1 대비 바뀐 것

| 항목 | v1 | v2 |
|---|---|---|
| 각도 하계의 \((\bar h,v)\) 국소 균일성, 유한 덮개, 극한 순서 (P1 1.3, P1:52-73, P1:128-131) | [증명 스케치] | [증명] 3절, 5절 |
| 조건부 결합 (P1 1.4, P1:75-76) | [증명 스케치] | [증명] 4절 |
| 가정 A (P1:133-134) | 가정 | **제거.** \(\Sigma\)가 A 정리 A의 \(\Sigma_b\)와 같은 함수임을 닫힌 꼴로 [증명] (2절) |
| annealed 최대점 유일성 (P1:158) | 미증명 | [증명] (2.3, A의 순오목성으로) |
| 정리 1 진술 | 국소 상지수 \(\overline s(e)\) | 고정 창 꼴 추가, 여유 \(b\ge0\), hollow/GOE 둘 다 (5절) |
| 정리 3 (P1:145-158) | [증명] | 그대로, 유일성으로 진술 단순화 (6절) |
| Sp 따름정리 (N2:119 가 쓰는 P1:157) | [가정 A] + [증명 스케치] | [증명] (7절), 가정은 [가정 M] 하나 |

## 1. 모형

- P1:8-17 그대로. \(x\in\{\pm1\}^n\), \(H=H_2+H_p\), \(H_2=\sqrt c\,x^{\mathsf T}Ax/2\), \(0<c<1\), \(p\ge3\), [가정 M] \(H_p\) 다중선형.
  두 판: **hollow** (\(A_{ii}=0\), A:36) 과 **GOE** (\(\tilde A=A+\Delta\), \(\Delta_{ii}\) iid \(N(0,2/n)\), T:38).
- \(H_p\) 규격: P1:12 (\(\sigma_n^2=(1-c)n/(2\binom np)\)) 와 A:34 (\(\beta_p^2N^{-(p-1)}\)) 는 \(O(1/n)\) 상대 차이로 다르다.
  아래 논증이 쓰는 것은 \((h,z)\) 공분산이 P1 1.2 꼴이고 \(C_n\to C\), \(B_n\to B\)인 것뿐이며 (P1:36-49), 두 규격 모두 이를 만족한다 (A:47-49의 \(a_N\to\xi'\), \(Nb_N\to\xi''\)). 따라서 아래 결과는 두 규격 모두에 대해 성립 [증명].
- 여유 \(b\ge0\): \(X_n(b,I)=\#\{x:\ \tfrac12(H(x)-H(x^{(i)}))\ge b\ \forall i,\ H(x)/n\in I\}\) (A:42와 같음, \(b=0\)이 국소 최대).
  \(Y_{n,\eta}:=n^{-1}\log(1+X_n(b,(e-\eta,e+\eta)))\) (SKt:83-84와 같은 꼴).
- hollow 와 GOE 의 관계 [증명]: \(\tilde A_{ii}x_i^2\)는 \(x\)와 무관하므로 뒤집기 차이가 같고, 안정 집합이 **같다**. 에너지만 \(\Delta_T:=\sqrt c\,\mathrm{tr}\Delta/(2n)\)만큼 함께 이동한다. 그러므로
  \(\{|\Delta_T|\le a'\}\) 위에서 \(X^{\rm hol}_n(b,(e-\eta,e+\eta))\le X^{\rm GOE}_n(b,(e-\eta-a',e+\eta+a'))\), \(\mathbb P(|\Delta_T|>a')\to0\).
  이하 5절까지 GOE 판(P1의 \(A\))으로 쓰고 7절에서 hollow 로 옮긴다.
- 여유 \(b\)의 반영: P1:27의 사건 \(E_a=\{\max_i|A_{ii}|\le a\}\) 위에서 안정이면 \(y_i=\sqrt c\,h_i+z_i\ge b-\sqrt c\,a\) (P1:24의 뒤집기 차이 \(2[\sqrt c(h_i-A_{ii})+z_i]\)).
  P1 1.4-1.6 의 정의에서 \(\mathbf 1\{y\ge0\}\)를 \(\mathbf 1\{y\ge b\}\)로 바꾼 것을 \(\Lambda_b,K_b,\Phi_{e,b},\Sigma^{\rm sp}_b,U_b\)라 쓴다 (\(b=0\)이 P1). P1 1.5 의 세 하계와 보조정리 2 (P1:136-143, 절단점 \(b\), \(t+s(t)=(r-b)/\sqrt{\xi'}\)) 는 증명이 글자 그대로 옮겨진다 [증명]: 1.5 는 \(\mathbf 1\le1\)만 쓰고, 보조정리 2는 절단 위치에 의존하지 않는다.

## 2. \(\Sigma^{\rm sp}_b=\Sigma_b\) (가정 A 제거) [증명]

**보조정리 2.1 (\(K_0\)의 닫힌 꼴).** \(K_{0,b}(\bar h,r):=\sup_{\alpha,\lambda}\{\alpha\bar h+\lambda r-\Lambda_b(\alpha,\lambda,0)\}\)라 하면, \(\rho_c=\sqrt c/\xi'\), \(\tau^2=1-c/\xi'>0\)에서
\[
 K_{0,b}(\bar h,r)=\frac{(\bar h-\rho_cr)^2}{2\tau^2}+\frac{r^2}{2\xi'}-J\Big(\frac{r-b}{\sqrt{\xi'}}\Big),
\]
\(J\)는 A:75 의 함수 (\(u\le0\)이면 \(J=-\infty\), 즉 \(K_{0,b}=+\infty\)).
*증명.* \(\rho=N(0,C)\) 아래 \(y\sim N(0,\xi')\), \(g=\rho_cy+\tau\zeta\), \(\zeta\) 독립 표준정규. 그러므로
\(\Lambda_b(\alpha,\lambda,0)=\alpha^2\tau^2/2+\Lambda_y(\lambda+\alpha\rho_c)\), \(\Lambda_y(\mu)=\log\mathbb E[\mathbf1\{y\ge b\}e^{\mu y}]=\mu^2\xi'/2+\log\Phi(\nu-\beta)\), \(\nu=\mu\sqrt{\xi'}\), \(\beta=b/\sqrt{\xi'}\).
\(\mu=\lambda+\alpha\rho_c\)로 바꾸면 sup 가 \(\sup_\alpha\{\alpha(\bar h-\rho_cr)-\alpha^2\tau^2/2\}+\sup_\mu\{\mu r-\Lambda_y(\mu)\}\)로 갈라진다. 첫째는 \((\bar h-\rho_cr)^2/(2\tau^2)\).
둘째: \(u_0=r/\sqrt{\xi'}\), \(\nu'=\nu-\beta\)로 \(\sup_{\nu'}\{(\nu'+\beta)u_0-(\nu'+\beta)^2/2-\log\Phi(\nu')\}=\beta u_0-\beta^2/2+\sup_{\nu'}\{\nu'(u_0-\beta)-\nu'^2/2-\log\Phi(\nu')\}\).
마지막 sup 는 \(\nu'+s(\nu')=u_0-\beta\), 즉 \(\nu'=t(u_0-\beta)\)에서 달성되고 (2계 도함수 \(-V<0\), A:77-78) 값은 \(t^2/2+ts-\log\Phi(t)=(u_0-\beta)^2/2-J(u_0-\beta)\) (\(J=\log\Phi(t)+s^2/2\), \(t+s=u_0-\beta\)).
합하면 \(u_0^2/2-J(u_0-\beta)=r^2/(2\xi')-J((r-b)/\sqrt{\xi'})\). \(u_0\le\beta\)이면 \(\nu'\to-\infty\)로 sup \(=+\infty\). ∎
[수치만] \(b=0\), 4점에서 BFGS \(K_0\)와 닫힌 꼴 차이 \(\le3\times10^{-14}\) (`ident_check.log`).

**명제 2.2.** \(\Sigma^{\rm sp}_b(e):=\log2+\sup_{\bar h,v}\Phi_{e,b}\)는 A:101-102 의 \(\Sigma_b(e)\)와 모든 \(e\)에서 같다.
*증명.* (i) \(\sup_vK_b\)가 아니라 \(\inf_vK_b(\bar h,r,v)=K_{0,b}(\bar h,r)\): \(\ge\)는 \(\gamma=0\) 선택, \(\le\)는 보조정리 2 (P1:136-141, \(v=V_y\)에서 등호). 그러므로 \(\Sigma^{\rm sp}_b(e)=\log2+\sup_{\bar h}[Q-K_{0,b}](\bar h,r_e(\bar h))\).
(ii) \(\tfrac12\bar w^{\mathsf T}C^{-1}\bar w=(\bar h-\rho_cr)^2/(2\tau^2)+r^2/(2\xi')\) (가우스 밀도의 조건부 분해). 따라서 2.1 로 \(Q-K_{0,b}=J((r-b)/\sqrt{\xi'})-\tfrac12\bar w^{\mathsf T}(C+B)^{-1}\bar w\).
(iii) 고정 \(e\)에서 \(\bar h\mapsto r_e(\bar h)\)는 전단사 (\(e=a\bar h+r/p\), \(a=\sqrt c(p-2)/(2p)>0\), P1:30). \((e,r)=T\bar w\), \(T=\begin{pmatrix}a&1/p\\0&1\end{pmatrix}\).
\(T(C+B)T^{\mathsf T}=M:=\begin{pmatrix}\xi&\xi'\\\xi'&\xi'+\xi''\end{pmatrix}\) (A:68): \(C+B=\begin{pmatrix}2&2\sqrt c\\2\sqrt c&\xi'+\xi''\end{pmatrix}\)이고,
\(\xi'+\xi''=2c+(1-c)p^2/2\)로 \(\mathrm{Cov}(e,r)=2\sqrt c\,a+(\xi'+\xi'')/p=c+(1-c)p/2=\xi'\), \(\mathrm{Var}(e)=2a^2+4\sqrt c\,a/p+(\xi'+\xi'')/p^2=cp^2/(2p^2)+(1-c)/2=\tfrac12=\xi(1)\) (손계산).
그러므로 \(\bar w^{\mathsf T}(C+B)^{-1}\bar w=(e,r)M^{-1}(e,r)^{\mathsf T}\)이고, \(\sup_{\bar h}\)는 A:102 의 \(\sup_{r>b}\)와 같은 식이다. ∎
[수치만] \(b=0\), \((c,p,e)=(.9,3,.7),(.8,4,.7),(.6,6,.73),(.8,6,.6)\)에서 두 식 차이 \(\le3\times10^{-14}\), 최적 \(r\) 8자리 일치 (`ident_check.log`).

**따름 2.3.** (a) A 정리 A (A:108-111, [증명], \(b\ge0\), hollow·GOE 모두 A:37-39) 로 \(\Sigma^{\rm sp}_b(e)\)는 **실제 국소 annealed 지수**다. P1:133 의 [가정 A]는 필요 없다.
(b) \(\Phi_{e,b}\)의 최대점은 유일하다: \(r\mapsto J((r-b)/\sqrt{\xi'})-\tfrac12(e,r)M^{-1}(e,r)^{\mathsf T}\)는 순오목 (A:105-106) 이라 최대 \(r^*(e)\)가 유일, \(\bar h^*=(e-r^*/p)/a\),
그리고 \(v\)에 대한 최소점 \(V_y(r^*)\)가 유일 (보조정리 2). 즉 \(\mathcal M_e=\{(\bar h^*,V_y(r^*))\}\). P1:158 의 "유일성 미증명"이 해소된다.
(c) \(\bar h^*=2(pe-r^*)/((p-2)\sqrt c)\)는 A:181 의 \(\bar y\)와 같고 \(V_y\)는 A:182 와 같은 식이다. 그러므로 \(D_b(e):=\bar h^*+V_y(r^*)-2\)는 A 6절과 N2 가 쓰는 \(D_c\)와 같은 양이다 [증명].

## 3. 각도 비용 (P1 1.3 의 엄밀판) [증명]

기호: \(\vartheta\in(0,1]\) 스펙트럼 여유 (P1의 \(\eta\); \(\eta\)는 이제 에너지 창), \(L=2+2\vartheta\), \(\rho_{\rm sc}\) 반원, \(d_{\rm BL}\) bounded-Lipschitz 거리, \(\mu_X\)는 \(X\)의 경험 스펙트럼 분포.
\(\tau_n\downarrow0\)을 \(\mathbb P(d_{\rm BL}(\mu_A,\rho_{\rm sc})\le\tau_n)\to1\)이 되게 고정 [인용: AGZ Thm 2.1.1 확률 수렴, 대각선 논법]. 
\(T_\vartheta:=\{\mathrm{spec}(A)\subset[-2-\vartheta,2+\vartheta],\ d_{\rm BL}(\mu_A,\rho_{\rm sc})\le\tau_n\}\), \(\mathbb P(T_\vartheta)\to1\) [인용: AGZ Thm 2.1.22].
\(T_\vartheta\)와 \(E_a\)는 게이지 \(A\mapsto D_xAD_x\)에 불변.

**보조정리 3.1 (독립성과 Haar).** \(O_0=(n^{-1/2}\mathbf1,Q)\) 고정 직교행렬, \(A'=O_0^{\mathsf T}AO_0=\begin{pmatrix}\bar h&w^{\mathsf T}\\w&G\end{pmatrix}\).
그러면 \(h=A\mathbf1=\sqrt n\,O_0A'e_1\)는 \(A'\)의 첫 열 \((\bar h,w)\)의 함수이고 \(\|w\|^2=v\). \(A'\)는 GOE (직교 불변) 라 \(G\)는 첫 열과 독립, \(H_p\)(즉 \(J\), \(z\))는 \(A\) 전체와 독립.
따라서 \(G\perp(h,z)\)이고, \(G\)의 고유값 \(\xi\)가 주어지면 고유기저 \(O\)는 Haar 이며 \((h,z,\xi)\)와 독립이다 [증명, GOE 의 고유값·고유벡터 독립은 AGZ Cor 2.5.4 인용]. (T:277-279 의 같은 논증.)

**보조정리 3.2 (유한 \(n\) 각도 상한).** \(T'_\vartheta:=\{\mathrm{spec}(G)\subset[-2-\vartheta,2+\vartheta],\ d_{\rm BL}(\mu_G,\rho_{\rm sc})\le\tau_n+12/n\}\) (\(\xi\)만의 사건),
\(\mathrm{Sch}:=\{w^{\mathsf T}(L-G)^{-1}w<L-\bar h\}\). 그러면
(i) \(T_\vartheta\subset T'_\vartheta\cap\mathrm{Sch}\cap\{\bar h\in[-2-\vartheta,2+\vartheta]\}\cap\{v<(L-\bar h)(4+3\vartheta)\}\).
(ii) \(v>0\), \(\bar h<L\), \(y\ge0\)이면 \(\mathbb P(\mathrm{Sch}\mid h,z,\xi)\le\exp\{-nG^{(n)}_\vartheta(y;\bar h,v,\xi)\}\),
\[
 G^{(n)}_\vartheta(y;\bar h,v,\xi)=\frac1{2n}\sum_{i=1}^{n-1}\log\Big(1+\frac{y}{L-\xi_i}\Big)-\frac{n-1}{2n}\log\Big(1+y\frac{L-\bar h}{v}\Big).
\]
*증명.* (i) \(T_\vartheta\)에서 \(L-A\succ0\)이므로 \(L-G\succ0\)과 Schur 보수 \(L-\bar h-w^{\mathsf T}(L-G)^{-1}w>0\). 끼움으로 \(\mathrm{spec}(G)\subset[-2-\vartheta,2+\vartheta]\), 그리고 끼움에서 경험 분포함수 차이 \(\|F_A-F_G\|_\infty\le2/n\)이므로
\([-3,3]\)에 지지된 두 측도에 대해 \(|\int f\,d\mu_A-\int f\,d\mu_G|=|\int f'(F_A-F_G)|\le12/n\) (\(\|f\|_{\rm BL}\le1\)). \(\bar h=u_1^{\mathsf T}Au_1\) (Rayleigh). \(v\)의 상한은 P1:109-110 (\((L-G)^{-1}\succeq(L+2+\vartheta)^{-1}\), \(L+2+\vartheta=4+3\vartheta\)).
(ii) 3.1 로 \(w/\sqrt v\)의 \(O\)-좌표는 \(\mathfrak g/|\mathfrak g|\), \(\mathfrak g\sim N(0,I_{n-1})\)이고 \((h,z,\xi)\)와 독립. \(\mathrm{Sch}=\{X<0\}\), \(X=\sum_i\mathfrak g_i^2 a_i\), \(a_i=(L-\xi_i)^{-1}-(L-\bar h)/v\).
\(2\zeta=y/(1+y(L-\bar h)/v)\ge0\)로 \(1+2\zeta a_i=(1+y/(L-\xi_i))/(1+y(L-\bar h)/v)>0\) (\(L-\xi_i>0\)은 \(T'\)에서; \(T'\) 밖이면 (i)로 기여 없음). Markov \(\mathbb P(X<0)\le\mathbb E e^{-\zeta X}=\prod_i(1+2\zeta a_i)^{-1/2}\). ∎ (S:35-37 과 같은 식, 상수 2의 위치를 명시.)

**보조정리 3.3 (스펙트럼 균일성).** \(G_\vartheta(y;\bar h,v)\)를 P1:67 (\(L=2+2\vartheta\)), \(G_0\)를 \(L=2\)인 것이라 하자. \(v_0>0\), \(y\ge0\) 고정, \(\mathcal R=\{-3\le\bar h\le2,\ v_0\le v\le49\}\).
(a) \(\sup_{\xi\in T'_\vartheta,\ (\bar h,v)\in\mathcal R}|G^{(n)}_\vartheta-G_\vartheta|\to0\) (\(n\to\infty\), \(\vartheta,y\) 고정).
(b) \(\sup_{\mathcal R}(G_0-G_\vartheta)_+\le\tfrac12\int[\log(1+\tfrac y{2-x})-\log(1+\tfrac y{L-x})]\rho_{\rm sc}(dx)+\vartheta y/v_0\to0\) (\(\vartheta\downarrow0\)).
(c) \(G_0(y;\cdot)\)는 \(\{\bar h\le2,v>0\}\)에서 연속, \(\psi:=\sup_{y\ge0}G_0\)는 하반연속, \(\psi\ge\varphi:=f(u_c(v,2-\bar h))\ge0\).
*증명.* (a) \(f_y(x)=\log(1+y/(L-x))\)는 \([-2-\vartheta,2+\vartheta]\)에서 \(0\le f_y\le\log(1+y/\vartheta)\), \(|f_y'|\le y/\vartheta^2\). 구간 밖으로 상수 연장하면 \(\|f_y\|_{\rm BL}\le\log(1+y/\vartheta)+y/\vartheta^2=:c_{y,\vartheta}\).
\(T'\)에서 \(|\frac1{n-1}\sum f_y(\xi_i)-\int f_y\rho_{\rm sc}|\le c_{y,\vartheta}(\tau_n+12/n)\). 둘째 항은 \(\mathcal R\)에서 \(0\le\log(1+y(L-\bar h)/v)\le\log(1+7y/v_0)\)로 유계라 \((n-1)/n\) 인자 오차 \(O(1/n)\). 둘 다 \((\bar h,v,\xi)\)에 균일.
(b) 첫 항은 \(\vartheta\downarrow0\)에서 단조 수렴으로 0 (\(\log(1+y/(2-x))\)는 \(\rho_{\rm sc}\)-적분 가능, P1:70). 둘째 항: \(|\log(1+yk'/v)-\log(1+yk/v)|\le y|k'-k|/v=2\vartheta y/v\). 
(c) P1:61, P1:71-72 [증명] 그대로 (\(k=2-\bar h\in[0,5]\); \(0<v<2k\)에서 \(\psi=f(u_c)\)는 S:41-43 의 계산, \(v\ge2k\)는 \(v\)-단조성, \(k=0\)은 \(\psi=\infty\)). ∎

## 4. 조건부 결합 (P1 1.4 의 엄밀판) [증명]

**보조정리 4.1.** \(\mathcal B\subset\mathbb R^3\) 보렐, \(y(\cdot)\ge0\) 보렐 함수, \(\delta\le1\)이라 하자. \(x_{\rm m}:=(\bar h,r,v)\), \(r=\bar y\). 그러면
\[
 \mathbb E[Z_\delta(\mathcal B)1_{T_\vartheta}1_{E_a}]\le2^n\,\mathbb E\Big[\prod_i\mathbf1\{y_i\ge b-\sqrt ca\}\ \mathbf1\{x_{\rm m}\in\mathcal B\cap\mathcal K_\delta,\ v>0\}\ \sup_{\xi\in T'_\vartheta}e^{-nG^{(n)}_\vartheta(y(x_{\rm m});\bar h,v,\xi)}\Big],
\]
\(Z_\delta(\mathcal B)\)는 \(x_{\rm m}\in\mathcal B\)인 안정 상태 수, \(\mathcal K_\delta:=\{\bar h\in[-3,3],\ v\le49,\ |e(\bar h,r)-e|\le\delta\}\), \(e(\bar h,r)=a\bar h+r/p\).
\(v=0\)인 부분은 \(\sup\) 대신 1 로 둔다.
*증명.* 게이지 (P1:17) 로 \(2^n\mathbb P(\mathbf1\text{ 안정},\ldots,T_\vartheta,E_a)\). \(E_a\)에서 안정 \(\Rightarrow y_i\ge b-\sqrt ca\) (1절). 3.2(i)로 \(1_{T_\vartheta}\le1_{T'}1_{\rm Sch}1\{\ldots\}\), 뒤 지시함수들은 \(h\)의 함수이고 \(\vartheta\le1\)에서 \(\mathcal K_\delta\) 조건을 준다 (\(v<(4+3\vartheta)^2\le49\)).
\((h,z)\)에 대해 조건부 기댓값을 취하면 \(y_i\), \(x_{\rm m}\), \(e\)는 \((h,z)\)-가측 (\(e\)는 P1:30 의 Euler 항등식으로 \(\bar w\)의 함수), \(T'\)는 \(\xi\)-가측이므로
\(\mathbb E[1_{T'}1_{\rm Sch}\mid h,z]=\mathbb E[1_{T'}\mathbb P(\mathrm{Sch}\mid h,z,\xi)\mid h,z]\le\sup_{\xi\in T'}e^{-nG^{(n)}_\vartheta}\) (3.2(ii); \(\bar h\le2+\vartheta<L\)). ∎

**결합이 맞물리는 이유 (P1:117 의 "조건부 결합").** 각도 확률은 \((h,z)\) 조건부이고 그 상한은 \(h\)의 두 통계량 \((\bar h,v)\)에만 의존한다. \(H_p\)는 \(z\)를 통해서만, 그리고 \(z\)는 \(G\)와 독립이므로 \(H_p\)에 대한 적분은 \(G\)를 건드리지 않는다.
남은 \((h,z)\) 적분은 \(w_i=(h_i,y_i)\)의 정확한 가우스 법칙 (P1 1.2) 에 대한 것이고, 이것이 "\(H_p\) 장의 조건부 annealed 적분"이다. 필요한 독립성은 3.1 의 \(G\perp(h,z)\) 하나, 측도 변환은 P1:45-47 의 정확한 밀도비 하나다.

**보조정리 4.2 (측도 변환과 Chernoff).** \(W:=\{\bar w:\ x_{\rm m}\in\mathcal K_1\}\)의 \(\bar w\) 사영 (콤팩트). \(\rho_n=N(0,C_n)\), \(Q_n(\bar w)=\tfrac12\bar w^{\mathsf T}(C_n^{-1}-(C_n+B_n)^{-1})\bar w\).
(a) \(w\)의 밀도 \(=\kappa_n e^{nQ_n(\bar w)}\times\rho_n^{\otimes n}\)의 밀도, \(\kappa_n\to(\det C/\det(C+B))^{1/2}\); \(Q_n\to Q\) \(W\)에서 균일.
(b) \(\theta=(\alpha,\lambda,\gamma)\), \(\gamma<1/2\), \(\ell_\theta(x_{\rm m}):=\alpha\bar h+\lambda r+\gamma(\bar h^2+v)\)이면 \(\sum_i(\alpha g_i+\lambda y_i+\gamma g_i^2)=n\ell_\theta(x_{\rm m})\) (정확히, \(\sum g_i^2=n(v+\bar h^2)\)).
\(\Lambda^{(n)}_{b,a}(\theta):=\log\mathbb E_{\rho_n}[\mathbf1\{y\ge b-\sqrt ca\}e^{\alpha g+\lambda y+\gamma g^2}]\)는 \(n\to\infty\)에서 \(\Lambda_{b,a}(\theta)\)로, \(a\downarrow0\)에서 \(\Lambda_{b,a}(\theta)\downarrow\Lambda_b(\theta)\)로 수렴 (유한; \(C_{n,11}=1\), 가우스 적분의 연속성과 단조 수렴).
(c) 임의 보렐 \(\mathcal N\)과 상수 \(\kappa\)에 대해 \(\ell_\theta\ge\kappa\)가 \(\mathcal N\)에서 성립하면 \(\mathbb E_{\rho_n^{\otimes n}}[\prod\mathbf1\{y_i\ge b-\sqrt ca\}\mathbf1\{x_{\rm m}\in\mathcal N\}]\le e^{n(\Lambda^{(n)}_{b,a}(\theta)-\kappa)}\).
*증명.* (a) P1:45-47. (b) 직접. (c) \(\mathcal N\)에서 \(1\le e^{n(\ell_\theta-\kappa)}=e^{\sum_i(\cdot)-n\kappa}\), 곱 측도로 인수분해. ∎

## 5. 정리 1 (고정 창 꼴) [증명]

**정리 1'.** \(0<c<1\), \(p\ge3\), \(b\ge0\), [가정 M], GOE 판. 모든 \(e\)와 \(\epsilon>0\)에 대해 \(\delta_0,a_0,\vartheta_0>0\)이 있어 \(\delta\le\delta_0\), \(a\le a_0\), \(\vartheta\le\vartheta_0\)이면
\[
 \limsup_n\tfrac1n\log\mathbb E[Z_\delta1_{T_\vartheta}1_{E_a}]\le U_b(e)+\epsilon,\qquad Z_\delta=X_n(b,[e-\delta,e+\delta]).
\]
특히 \(\overline s(e)\le\max\{0,U_b(e)\}\) (P1:116 의 진술). \(U_b(e)>-\infty\) [증명]: \(\bar h\)를 충분히 음으로 잡으면 \(r_e(\bar h)>b\)이고 \(v\in(0,2-\bar h]\)에서 \(K_b<\infty\), \(\varphi=0\).

*증명.* 극한·선택 순서: \(\epsilon\to M\to(v_0,\epsilon_b)\to\delta_0\to\) 유한 덮개 \(\to(a_0,\vartheta_0)\to n\to\infty\). 모든 선택은 \(e,b,c,p\)와 앞선 선택에만 의존.

1. **\(M\).** \(Q^*:=\sup_WQ<\infty\). \(\log2+Q^*-M\le U_b(e)-1\)이 되게 \(M\).
2. **작은 \(v\) (\(v\le v_0\)).** P1:121-125 [증명] 그대로: 4.1 에서 각도 인자를 1, 안정 지시함수를 1 로 버리고 4.2(a)로 \(\le2^n\kappa_ne^{n(Q^*+o(1))}\mathbb P_{\rm iid}(v\le v_0,\bar h\in[-3,3])\),
   폭 \(\epsilon_b\) 칸과 \(\mathbb E e^{-s(g-t)^2}\le(1+2s)^{-1/2}\)로 지수 \(\le\log2+Q^*+\tfrac12-\tfrac12\log(1+1/\epsilon')\), \(\epsilon'=v_0+\epsilon_b^2\). \(v_0,\epsilon_b\)를 이것이 \(U_b(e)-1\) 이하가 되게 (\(\delta,a,\vartheta\le1\)에 균일).
3. **\(\bar h>2\).** 3.2(i)로 \(T_\vartheta\)에서 \(\bar h\in(2,2+\vartheta]\Rightarrow v<2\vartheta(4+3\vartheta)\le14\vartheta\). \(\vartheta_0\le v_0/14\)이면 2 에 포함 (P1:126).
4. **극한 률과 \(\delta_0\).** \(\mathcal K^\circ_\delta:=\mathcal K_\delta\cap\{\bar h\le2,\ v\ge v_0\}\) (콤팩트). \(F_M(x_{\rm m}):=\log2+Q(\bar h,r)-\min(K_b,M)-\min(\psi,M)\).
   \(Q\) 연속, \(K_b\) 하반연속 (P1:103), \(\psi\) 하반연속 (3.3(c)) 이라 \(F_M\)은 \(\mathcal K^\circ_\delta\)에서 상반연속. \(S_\delta:=\sup_{\mathcal K^\circ_\delta}F_M\)은 \(\delta\downarrow0\)에서 \(S_0:=\sup_{\mathcal K^\circ_0}F_M\)로 내려간다
   (콤팩트 감소열 위 상반연속 함수의 표준 사실: 아니면 최대점 \(x_\delta\)의 극한점 \(x\in\mathcal K^\circ_0\)에서 \(F_M(x)\ge S_0+\epsilon'\)). \(\mathcal K^\circ_0\)에서 \(r=r_e(\bar h)\)이고 (i) \(K_b<M,\psi<M\)이면 \(F_M=\log2+\Phi_{e,b}-\psi\le\log2+\Phi_{e,b}-\varphi\le U_b(e)\) (\(\bar h\le2\), 3.3(c));
   (ii) 아니면 \(K_b\ge0\) (P1:95), \(\psi\ge0\)이라 \(F_M\le\log2+Q^*-M\le U_b(e)-1\). 따라서 \(S_0\le U_b(e)\), \(S_{\delta_0}\le U_b(e)+\epsilon\)인 \(\delta_0\le1\)을 고른다. 창의 단조성으로 \(\delta\le\delta_0\)은 \(\delta_0\)로 충분.
5. **유한 덮개.** 각 \(x_j\in\mathcal K^\circ_{\delta_0}\)에서 \(\theta_j\) (\(\gamma_j<1/2\))를 \(\ell_{\theta_j}(x_j)-\Lambda_b(\theta_j)\ge\min(K_b(x_j),M)-\epsilon\)로, \(y_j\ge0\)을 \(G_0(y_j;x_j)\ge\min(\psi(x_j),M)-\epsilon\)로 고른다 (sup 의 정의; \(\psi=\infty\)이면 \(G_0(y_j)\ge M-\epsilon\)인 \(y_j\)).
   \(\ell_{\theta_j}\), \(G_0(y_j;\cdot)\) (3.3(c)), \(Q\)가 \(x_j\)에서 연속이므로 열린 근방 \(\mathcal N_j\)에서 \(\ell_{\theta_j}-\Lambda_b(\theta_j)\ge\min(K_b(x_j),M)-2\epsilon\), \(G_0(y_j;\cdot)\ge\min(\psi(x_j),M)-2\epsilon\), \(Q\le Q(x_j)+\epsilon\). 유한 부분덮개 \(\mathcal N_1..\mathcal N_m\).
6. **\(a_0,\vartheta_0\).** 유한 개 \(\theta_j\)에 대해 \(\Lambda_{b,a}(\theta_j)\le\Lambda_b(\theta_j)+\epsilon\) (4.2(b)) 인 \(a_0\); 유한 개 \(y_j\)에 대해 3.3(b) 의 오차 \(\le\epsilon\)이고 \(\vartheta_0\le v_0/14\)인 \(\vartheta_0\).
7. **조각 합.** 사건을 \(\{v\le v_0\}\) (2, 3 포함) 와 \(\{x_{\rm m}\in\mathcal N_j\cap\mathcal K^\circ_{\delta_0}\}\), \(j\le m\) 으로 덮는다 (\(T_\vartheta\)에서 \(v>v_0\Rightarrow\bar h\le2\)).
   \(\mathcal N_j\) 조각: 4.1 에 \(y(\cdot)=y_j\), 3.3(a)(b) 로 \(n\) 큰 곳에서 \(G^{(n)}_\vartheta\ge\min(\psi(x_j),M)-4\epsilon\), 4.2(a) 로 밀도비 \(\le\kappa_ne^{n(Q(x_j)+2\epsilon)}\), 4.2(c) 에 \(\kappa=\Lambda_b(\theta_j)+\min(K_b(x_j),M)-2\epsilon\), \(\Lambda^{(n)}_{b,a}\le\Lambda_b+2\epsilon\).
   지수 \(\le\log2+Q(x_j)-\min(K_b(x_j),M)-\min(\psi(x_j),M)+10\epsilon=F_M(x_j)+10\epsilon\le S_{\delta_0}+10\epsilon\le U_b(e)+11\epsilon\).
   조각 수 \(m+O(1/\epsilon_b)\)는 \(n\)에 무관. \(\epsilon\)을 \(\epsilon/11\)로 바꾸면 끝. ∎

**v1 과의 차이 (정직 표시).** v1 P1:128-130 은 같은 구조였으나 (1) \(\delta\)를 \(n\) 뒤에 보내면서 덮개를 \(e\) 고정 단면 위에서 잡아, 창 폭 \(\delta>0\)에서의 덮개가 무엇인지 비어 있었다. 4 단계 (상반연속 + 콤팩트 감소열) 가 이것을 메운다.
(2) 각도 상한이 \(h\)와 \(\xi\)에 대해 어떤 순서로 균일한지 (3.3(a), \(T'\)의 \(\xi\)-가측성, 끼움의 \(12/n\)) 가 없었다. (3) Chernoff 에서 \(C_n\) 대 \(C\), \(\Lambda_a\) 대 \(\Lambda\)의 순서가 없었다 (4.2(b), 6 단계).

## 6. 정리 3 (엄격성) [증명, P1:145-156 그대로]

\(b\ge0\), \(0<c<1\), \(p\ge3\). 2.3(b) 로 최대점이 유일하므로: \(U_b(e)<\Sigma_b(e)\iff D_b(e)>0\).
P1:150-155 의 증명은 \(\Phi\) 상반연속·초위집합 콤팩트 (P1 1.5, \(b\) 에서도 성립, 1절), \(\varphi\) 하반연속, 보조정리 2 만 쓰며 \(b\)에 무관하다.

## 7. Sp 따름정리 (정리 N 이 쓰는 꼴) [증명]

**따름정리 Sp.** \(0<c<1\), \(p\ge3\), \(b\ge0\), [가정 M], hollow 또는 GOE 판. \(\Sigma_b\)는 A 정리 A 의 annealed 지수, \(D_b\)는 2.3(c).
\(\Sigma_b(e)>0\)이고 \(D_b(e)>0\)이면, \(c_*>0\)과 \(\eta_0>0\)이 있어 모든 \(0<\eta\le\eta_0\)에서
\[
 \mathbb P\big(Y_{n,\eta}>\Sigma_b(e)-c_*\big)\to0,\qquad \limsup_n\mathbb E\,Y_{n,\eta}\le\Sigma_b(e)-c_* .
\]
\(c_*\)는 \(0<c_*<\Sigma_b(e)-\max\{0,U_b(e)\}\)인 아무 값이나 된다. (SKt:97-100 th:map(2) 의 둘째 문장과 같은 꼴. 쌍 지수에 대한 첫 문장은 여기서 다루지 않는다.)
*증명.* 6절로 \(\kappa:=\Sigma_b(e)-\max\{0,U_b(e)\}>0\) (\(\Sigma_b>0\) 가정으로 \(\kappa\le\Sigma_b\)). \(c_*<\kappa\), \(\epsilon:=(\kappa-c_*)/3\).
정리 1' 에서 \(\delta_0,a_0,\vartheta_0\)을 이 \(\epsilon\)으로 잡고 \(\eta_0:=\delta_0/2\), 고정 \(a=\min(a_0,1)\), \(\vartheta=\vartheta_0\).
GOE: \(\eta\le\eta_0\), \(t_n:=e^{n(\Sigma_b-c_*)}-1\). Markov 로 \(\mathbb P(Y>\Sigma_b-c_*)\le\mathbb P(T^c_\vartheta)+\mathbb P(E_a^c)+t_n^{-1}\mathbb E[Z_{\eta}1_T1_{E_a}]\),
마지막 항 지수 \(\le U_b+\epsilon-(\Sigma_b-c_*)\le-2\epsilon\) (\(U_b\le\Sigma_b-\kappa\)), 그래서 \(\to0\).
hollow: 1절의 관계로 \(\{|\Delta_T|\le\delta_0/2\}\) 위에서 창 \(\eta+\delta_0/2\le\delta_0\)의 GOE 개수로 덮이고 \(\mathbb P(|\Delta_T|>\delta_0/2)\to0\).
기댓값: \(Y_{n,\eta}\le\log2+1/n\)이므로 \(\mathbb EY\le\Sigma_b-c_*+(\log2+1/n)\mathbb P(Y>\Sigma_b-c_*)\). ∎

**정리 N (N2:119) 과의 맞춤.** N2 4. 는 \(b=0\), \(e\in(E_t(c),E_t(c)+\cdot)\)에서 "전형 상지수 \(<\Sigma_c(e)\)"를 쓴다. 위 따름정리를 쓰려면 그 \(e\)에서
(i) \(D_c(e)>0\): N2 1. 은 유일 영점만 말하지만, N1 의 \(D_c\)가 \([e_c-\delta_e,e_c+\delta_e]\)에서 순증가 (`../c-near-1/C-NEAR-1.md:69`, [증명 개요]) 이므로 \(E_t\) 바로 위에서 \(D_c>0\). 여기 \(D_c\)는 2.3(c) 로 이 문서의 \(D_0\)과 같은 양.
(ii) \(\Sigma_c(e)>0\): \(\Sigma_1(e_c)\approx0.1254>0\) (P1:177, [수치만]) 와 연속성으로 \(c\) 가 1 근처면 성립 (N 쪽 확인 사항, 이 문서에서 증명하지 않음).
N2:119 의 "(Sp:157, 가정 A)" 는 "(Sp-v2 7절, 가정 M)" 으로 바꿀 수 있다 (N2 는 수정하지 않음).

## 8. 남은 공백

1. **[가정 M]** (다중선형 \(H_p\)). A 도 같은 모형이라 정리 N 과는 맞는다. 반복 첨자 모형은 P1:204 그대로 미해결.
2. **인용한 표준 사실**: GOE 반원 법칙의 확률 수렴과 \(\lambda_{\max}\to2\) (AGZ 2.1.1, 2.1.22), GOE 고유벡터 Haar·고유값 독립 (AGZ 2.5.4), 끼움. 증명하지 않고 인용.
3. **검토.** 3-5절은 독립 AI 검토 1회를 거쳤다 (맨 끝 메모, 사람 검토 없음). 작성 때 남긴 확인 요청: 특히 5 의 4 단계 (\(\delta\) 와 덮개 순서) 와 3.2(i) 의 끼움 거리 \(12/n\) 상수를 검토받을 것.
4. 7절 (ii) \(\Sigma_c>0\)은 정리 N 쪽 몫. 정리 3 의 \(D_b>0\) 판정은 수치값 (P1 3절 표) 이 아니라 N 의 \(D_c\) 단조성에 의존한다.
5. 하계 쪽 (전형값이 \(U_b\) 에 도달하는가, P1:194-196) 은 범위 밖, 그대로 미해결.
6. \(c\uparrow1\) 균일성 (P1:162, P1:203) 은 이 따름정리에 필요 없다 (고정 \(c<1\)마다 적용).

## 9. 파일 (이 폴더에 새로 만듦, 기존 파일 수정 없음)

- `PROOF-v2.md` (이 문서).
- `ident_check.py`, `ident_check.log`: 2.1, 2.2 의 수치 대조 (\(b=0\), 4점). 실행 `python3 -B ident_check.py` (수 초, BLAS 1스레드, `mixspec.py` import).

## 독립 검토 (2026-12-09)
필수 수정 없음. 사소 2건 반영: :101 v<49 → v≤49 (콤팩트성), :91 5y/v_0 → 7y/v_0 (=(5+2ϑ)y/v_0, ϑ≤1). 독립 코드(scratchpad rv_spectral_v2/indep.py)로 Σ 동일성 3점 재현(b=0.2 포함, 차 ≤6e-15). AGZ 정리 번호는 미확인, λ_min→−2는 대칭성으로 따름(본문에 명시 안 됨). ψ≥φ는 SK S:41-43 인용.
