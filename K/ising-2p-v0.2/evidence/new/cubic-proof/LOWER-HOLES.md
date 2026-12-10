# LOWER-HOLES: 정리 L 의 다섯 열린 항목 (2026-12-10)

대상: `LOWER.md` 6절 정리 L 의 라벨 이유 (LOWER.md:189-192) 와 `review/RV_LOWER.md`:6 의 다섯 항목.
약칭은 `LOWER.md` 0절과 같다. 추가: `LD=LOWER-DETAILS.md`, `CE=../certify-even/PROOF.md`, `XC=../explicit-c/EXPLICIT-C.md`,
`CF=../explicit-c/calc/certfar_c.py`, `TT=../theorem-T/THEOREM-T.md`. SKc 는 `spherical-complexity-fix/K/sk-stable-counts-v0.5/sections/cubic.tex`.
라벨 뜻은 PROOF.md:3-4 와 같다. 이 문서의 어떤 단계도 독립 검토 전이다. LOWER.md, LD, LOWER-ODD.md, PROOF.md 는 고치지 않았다.

## 0. 결론

| 항목 | 내용 | 라벨 | 절 |
|---|---|---|---|
| 1 | L9 (\(q\sim n^{-1/2}\)) 의 \(H_p\) 전인자, \(\delta\) 적분 | [증명] (SK 스펙트럼 부분 SKc:437-464 는 [인용]) | 1 |
| 2 | 5.2 의 Legendre 역전 (4차 상계) | [증명] | 2 |
| 3 | SKc 만 인용한 단계, 특히 \(W_1\) 붕괴 (SKc:381-404) | 붕괴는 [증명] (식으로 다시 씀). 나머지 인용 단계는 GOE·스펙트럼만 쓰므로 글자 그대로 이전 [인용], 바뀌는 줄은 표 3.3 | 3 |
| 4 | 큰 \(Q\) 꼬리, 공 밖 큰 \(|q|\) 상수 비교 | [증명]: 가중치 지지 위에서 \(Q_a\) 는 게이트 창 안이라 꼬리가 없고, \(|q|\ge q_1\) 에서는 F0 를 쓰지 않는다 | 4 |
| 5 | Mx:59 "as in Theorem C" 의 \(c\) 범위 | [증명 + 인증 인용], 단 SM Prop P2 식과 annealed 식의 일반 \(c\) 판은 [미확인] (5절): 끝점 부등식 CE:136-138 은 \(c\) 를 쓰지 않고, \(q_1\) 은 \(c\)-상자·띠마다 따로 인증됨 (CF:115-126) | 5 |

새로 생긴 사실 [증명]: 가정 M 의 정확한 유한 \(n\) 공분산에서 \(LR_z=e^{O(1)}\exp(n\Gamma_z)\) (공 안 \(s\) 콤팩트, \(|q|\le q_1\) 에 균일). LOWER.md:168 의 "유계 인자" 주장을 메운다 (1.2).
남는 것 (6절): 인용 단계의 출처 상태 (SK 원고, TT), 그리고 이 문서 전체의 독립 검토.

## 1. 항목 1: L9 의 \(H_p\) 전인자와 \(\delta\) 적분 [증명]

### 1.1 무엇이 필요한가
SKc:458-470 은 \(q\sim n^{-1/2}\) 에서 가중 쌍 기대값을 다섯 스펙트럼 특징의 밀도 상계 (SKc:437-456), Wishart 하계 (SKc:458-460), 쌍 행 인자
"\(\Theta(1)\exp[n(J_G-J_T)]\)" (SKc:204-206, \eqref{eq:sk-row}) 의 곱으로 쓴다. 혼합에서 바뀌는 것은 쌍 행 인자 하나다.
필요한 것은 그 혼합판이 **\(\Theta(1)\) 전인자**로 다음을 만족한다는 것이다 (주장 M).

**주장 M.** \(q_1,r_x>0\) 와 \(C\) 가 있어 \(|q|\le q_1\), \(|x|\le r_x\) (\(x=(l_1,l_2,w)\)), 주변 \((m_a,v_a,\mu_a)\) 가 게이트 콤팩트 근방에 있을 때
\[
 \mathcal R(q;x):=\frac{\mathbb E_{\mathsf R}[\mathbf1_{\mathcal C}\mathbf1_{\rm win}LR_z\mid 7\text{ 개 }f\text{ 통계량},\ \bar z^1,\bar z^2]}{p_1^{(1)}p_1^{(2)}}
 \le C\exp\bigl(n[J_G(x)-J_T(x)+C(q^4+q^2|x|^2+|q|^3|x|)]\bigr).
\]
여기서 \(\mathbf1_{\rm win}=\prod_a\mathbf1\{Q_a\in\mathcal W_Q,P_a\in\mathcal W_P\}\) (LD:69-70), \(p_1^{(a)}\) 는 LD 2.1 의 정확한 조건부 확률, \(J_\nu\) 는 2절의 9통계량 비용.

### 1.2 \(LR_z\) 의 전인자 [증명]
(a) **(Z) 의 행렬식 항.** F0 (Z) 는 유한 \(n\) 에서 정확하다 (Woodbury, \(\sum\sigma_i=nq\) 를 정확히 씀; F0:50-64). 마지막 항 \(-\tfrac1{2n}\log\frac{\det(I+G_qM_q)}{\det(I+G_{\rm ref}M_{\rm ref})}\) 은 \(s\) 에 의존하지 않고 \(q\) 만의 연속 함수다.
\(q=0\) 에서 \(\rho=\kappa_q=0\) 이라 \(M_q=M_{\rm ref}\), \(G_q=G_{\rm ref}\) 이므로 비가 1 이고, 양수성 (F0:65-66) 과 연속성으로 \(|q|\le q_1\) 에서 \([e^{-C},e^{C}]\) 안이다.
그러므로 F0:28 공분산 아래 \(LR_z=\Theta(1)\exp(n\Gamma_z(q;s))\), \(\Theta(1)\) 은 \(s\) 에 무관하다.

(b) **가정 M 의 정확 공분산.** \(H_p(x)=\sum_{|S|=p}J_Sx_S\), \(J_S\) iid \(N(0,s_n^2)\), \(s_n^2=n(1-c)/(2\binom np)\) (\(\mathbb EH^2=n\xi_p(1)\)). \(\partial_iH(x)=\sum_{S\ni i}J_Sx_{S\setminus i}\) 이므로 \(z^a_i=x^a_i\partial_iH(x^a)\) 에 대해
\[
 \mathrm{Cov}(z^a_i,z^b_j)=\begin{cases}s_n^2\,\sigma_i\,e_{p-1}(\sigma_{-i}) & i=j\\ s_n^2\,\sigma_i\sigma_j\,e_{p-2}(\sigma_{-ij}) & i\ne j\end{cases}\qquad(\sigma=\sigma^{ab},\ \sigma^{aa}=\mathbf1).
\]
\(e_k(\sigma_{-I})\) 는 \((n_+,n_-)\) 과 \(\sigma_I\) 만의 함수이고 \(\sigma_I\in\{\pm1\}^{|I|}\) 의 다항식이다. 그러므로 정확 공분산도 F0 와 같은 꼴
\(\Sigma^{\rm ex}=\tilde P+n^{-1}U\tilde MU^{\mathsf T}\) (사이트별 \(2\times2\) 블록은 \(\sigma_i\) 의 일차식, \(U\) 는 F0:48 의 네 열) 이다.
\(e_k(\sigma_{-I})/\binom{n-|I|}k\) 는 남은 사이트에서 비복원 추출한 \(k\) 개 곱의 기대값이므로 \(q^k+O(k^2/n)\) (복원 추출과의 총변동 차 \(O(k^2/n)\), \(q_{\rm eff}-q=O(1/n)\)) 이고, 이것은 \(q\in[-1,1]\) 에 균일하다.
따라서 \(\tilde P-P_q\) 의 각 사이트 블록과 \(\tilde M-M_q\) 가 성분별 \(O(1/n)\) 이고, \(\|U\|_{\rm op}^2\le 2n\) 이므로
\(\Delta:=\Sigma^{\rm ex}-\Sigma_q\) 는 \(\|\Delta\|_{\rm op}\le C/n\). \(\Sigma_q\succeq\lambda_0I\) (F0:66) 이라 \(E:=\Sigma_q^{-1/2}\Delta\Sigma_q^{-1/2}\) 은 \(\|E\|_{\rm op}\le C/n\), \(\mathrm{tr}|E|\le 2n\|E\|_{\rm op}\le C\).
- 이차형식: \(|z^{\mathsf T}((\Sigma^{\rm ex})^{-1}-\Sigma_q^{-1})z|\le C\|E\|_{\rm op}\,z^{\mathsf T}\Sigma_q^{-1}z\le (C/n)\cdot n\lambda_0^{-1}(Q_1+Q_2)\).
- 행렬식: \(|\log\det(I+E)|\le2\,\mathrm{tr}|E|\le C\) (\(n\) 이 커서 \(\|E\|\le1/2\)).
- 기준 (두 단일 법칙의 곱) 도 같은 논증 (블록 대각, \(\sigma^{aa}=\mathbf1\)).

그러므로 \(Q_a\) 가 유계인 곳에서 \(LR_z^{\rm ex}=e^{O(1)}\,LR_z^{(Z)}=e^{O(1)}\exp(n\Gamma_z(q;s))\), \(O(1)\) 은 \(n\), \(|q|\le q_1\), 게이트 위 \(s\) 에 균일 [증명].
이로써 LOWER.md:168 의 "전인자에 유계 인자로 들어간다" 와 F0:64 의 \(\Gamma_z^{(n)}\to\Gamma_z\) (가정 M 판) 가 메워진다.
단일 법칙도 정확히 \(z=\zeta\mathbf1+w\), \(w\) iid \(N(0,\xi_1^{(n)})\), \(\xi_1^{(n)}=s_n^2[\binom{n-1}{p-1}-\binom{n-2}{p-2}]=\xi_1+O(1/n)\), \(\zeta\sim N(0,s_n^2\binom{n-2}{p-2})\) 이므로 LD:61, LD 2.2 2단계의 조건화는 \(\xi_1\to\xi_1^{(n)}\) 로 바꿔 그대로 정확하다.
[수치만] `holes/check_multilin_cov.py` (1.6) 로 \(n\|E\|_{\rm op}\) 와 \(\mathrm{tr}|E|\) 의 유계성을 대조.

### 1.3 주장 M 의 증명 [증명]
1. **조건화.** 스펙트럼 좌표와 7 개 \(f\) 통계량이 주어지면 \(f\) 행은 iid \(N(m_a,v_a)\) 행을 그 7 통계량으로 조건화한 것이다 (SKc:196-201 [인용, GOE 만]). \(\bar z^a=\mu_a\) 로 조건화하면 \(z^a\mid\bar z^a=w^a\mid\bar w^a\) (1.2 끝). 실제 쌍 법칙 대 기준 (두 단일 법칙의 곱) 은 \(z\) 에만 \(LR_z\) 를 곱한다 (\(z\perp A\)).
   따라서 \(G_a:=N(m_a,v_a)\otimes N(\mu_a,\xi_1^{(n)})\) 의 곱 행 아래 \(y:=\)(7 개 \(f\) 통계량, \(\bar w^1,\bar w^2\)) 로
   \(\mathbb E_{\rm act}[\cdots]=\mathbb E_{G^{\otimes}}[\mathbf1_{\mathcal C}\mathbf1_{\rm win}LR_z\mid\bar Y=y]\cdot\dfrac{r_{\mathsf R}(\bar z)}{r_{\rm act}(\bar z)}\).
   (검토 반영 2026-12-10: \(r_\bullet\) 는 \((\bar z^1,\bar z^2)\) 의 밀도. \(LR_z\) 는 \(z\) 전체의 가능도비라 \(\bar z\) 주변의 비를 포함하므로, 실제 법칙의 \(\bar z\)-조건부로 쓰면 이 비로 나눠야 한다. 정확한 공분산에서 \(r_{\rm act}/r_{\mathsf R}=e^{O(nq^p)+O(1)}\) (\(\mathrm{Cov}(\bar z^1,\bar z^2)=p^2\xi_p(q)/n\), LOWER.md:160) 이고 \(nq^p\le nq^4\) 는 \(C(q^4)\) 항에 흡수된다.
   실제로는 1.4 처럼 \(\bar z\) 를 **기준 밀도** \(r_{\mathsf R}=N(0,\sigma_{\bar z}^2/n)^{\otimes2}\) 로 적분하고 \(\bar z\) 상관은 \(LR_z\) 안에 두므로 이 비는 나타나지 않는다. 주장 M 의 분자는 이 뜻, 즉 기준 \(\bar z\)-조건부에 \(LR_z\) 를 곱한 것으로 읽는다.)
2. **기울기.** \(T_a\propto G_a\,e^{\theta_a\cdot(f,f^2,w)}\mathbf1\{\sqrt cf+w\ge b\}\) (LD 2.2 4단계, 평균 \((m_a,m_a^2+v_a,\mu_a)\)). \(\mathcal C\) 위에서 \(\log\frac{dT_a}{dG_a}\) 는 행별로 \((f,f^2,w)\) 의 일차식이므로, \(\bar Y=y\) 위에서 \(\frac{dT^{\otimes}}{dG^{\otimes}}=e^{-n(A_1+A_2)}\) (\(A_a=-D(T_a\|G_a)\)) 로 정확히 상수다. 그러므로
   \(\mathbb E_{G^\otimes}[\mathbf1_{\mathcal C}\mathbf1_{\rm win}LR_z\mid\bar Y=y]=e^{n(A_1+A_2)}\,\dfrac{\mathbb E_{T^\otimes}[\mathbf1_{\rm win}LR_z;\bar Y\in dy]}{\mathbb P_{G^\otimes}(\bar Y\in dy)}\).
   (이 단계에는 \(Q,P\) 게이트가 필요 없다. 게이트의 실제 쓰임은 \(s\) 의 콤팩트성, 4절.)
3. **분모.** \(G^\otimes\) 아래 \(\bar Y\) 의 밀도는 \(y\) 에서 LD 1.5 (지지 \(\mathbb R^4\)) 로 \(\ge c\,n^{9/2}e^{-nJ_G(x)}\).
4. **분자.** \(u:=(Q_1,Q_2,P_1,P_2,\check z^1,\check z^2,P_\times)\) (7 개). \((y,u)\) 는 2절 특징 16 개의 평균이다 (LD:20 의 18 개 중 \(\epsilon f_1z_2,\epsilon z_1f_2\) 를 뺀 부분집합). 게이트 위에서 \(|\check z^a|\le\sqrt{Q_a}\), \(|P_\times|\le\sqrt{Q_1Q_2}\), \(|P_a|\le\sqrt{(m_a^2+v_a)Q_a}\) 이므로 \(u\) 는 콤팩트 \(K_u\) 안이다.
   \(\mathbb E_{T^\otimes}[\mathbf1_{\rm win}LR_z;\bar Y\in dy]/dy=\int_{K_u}\mathrm{dens}_T(y,u)\,LR_z(u)\,du\), \(LR_z\le Ce^{n\Gamma_z}\) (1.2).
   - \(T^\otimes\) 아래 \(u\) 의 \(y\)-조건부 중심을 \(u^*(y)\) 라 하자. \(x=0\) 에서 \(u^*\) 의 \(s\) 성분은 Z4 의 \(s_c(q)\) 이고 (\(\mathbb E_\pi\epsilon=q\), 곱 법칙), \(u^*\) 는 \((q,x)\) 에 해석적이므로 \(|u^*_s-s_c(q)|\le C|x|\).
   - **국소부** \(|u-u^*|\le r_u\): 일치 기울기 \(\vartheta(y,u)\in\Theta_0\) 로 \(\mathrm{dens}_T(y,u)=e^{-nI(y,u)}\mathrm{dens}_{\vartheta}(y,u)\le Cn^{8}e^{-nI(y,u)}\) (LD 1.5 다항 상계). \(I(y,u)=J_T(x)+I(u\mid y)\), \(I(u\mid y)\ge c|u-u^*|^2\) (헤시안 \(=\mathrm{Cov}^{-1}\), 콤팩트).
     Z4 와 LOWER.md:114 의 흡수 논증으로 \(\Gamma_z-I(u\mid y)\le C(q^4+q^2|x|^2+|q|^3|x|)-\tfrac c4|u-u^*|^2\) (\(p\ge4\), \(|q|\le q_1\)).
     적분: \(\int e^{-n\frac c4|\eta|^2}d\eta=(4\pi/(cn))^{7/2}\). 국소부 \(\le Cn^{8-7/2}e^{-nJ_T(x)+nC(q^4+q^2|x|^2+|q|^3|x|)}\).
   - **꼬리** \(u\in K_u\), \(|u-u^*|>r_u\): 단위벡터 유한 집합 \(\{e_j\}\) 로 덮고, 반공간마다 기울기 \((\vartheta_y,te_j)\) (\(t\) 작음) 의 Chernoff 로 \(\mathbb P_T(\bar Y\in dy,\ e_j\cdot(\bar u-u^*)\ge r_u/2)/dy\le Cn^{9/2}e^{-n(J_T(x)+c\,r_u^2)}\) (\(\partial_u\Lambda\) 가 \((\vartheta_y,0)\) 에서 \(u^*\), LD 1.5 다항 상계).
     꼬리에서 \(\Gamma_z\le C|q|^{p-2}(1+Q_1+Q_2)\le C'q^2\) (F0 3.2, 게이트로 \(Q\) 유계). \(q_1\) 을 \(C'q_1^2\le cr_u^2/2\) 로 잡으면 꼬리 \(\le Cn^{9/2}e^{-nJ_T(x)}e^{-ncr_u^2/2}\).
5. **합치기.** 2-4 와 \(p_1^{(1)}p_1^{(2)}\ge c\,e^{n(A_1+A_2)}\) (LD 2.2 [증명]) 로 \(n^{8-7/2}/n^{9/2}=1\) 이 되어 주장 M. ∎

\(J_T(x)\) 는 \(y\) 의 \(T^\otimes\) 비용 (\(u\) 를 축약) 이고 축약 원리로 9특징만의 Legendre 변환과 같다. LOWER.md:129 의 \(\sup_{x,\delta}\{[J_G^{(f)}-J_T^{(f)}]+[\Gamma_z-J_T(\delta\mid x)]\}\) 의 전인자판이 주장 M 이다.

### 1.4 L9 의 조립 [증명, 스펙트럼 부분 인용]
SKc:458-470 에 주장 M 을 \eqref{eq:sk-row} 대신 넣는다.
- \(x\) 는 \(z'=(q,W_1,W_2)\) 의 선형식이므로 (\(l_a=W_1-m_aq\), \(w=W_2-(m_1+m_2)W_1+m_1m_2q\)) \(|x|\le C|z'|\)이다. 그러므로 \(C(q^4+q^2|x|^2+|q|^3|x|)\le C''q^2|z'|^2\).
- \(J_G-J_T\le C(|q|+|x|)^4\le C|z'|^4\) (2절).
- 공을 줄여 \(C''q_1^2+C\,r^2\le c_g/4\) 로 하면 추가 지수가 SKc:467 의 \(c_g|z'|^2/2\) 에 흡수되고 \(e^{-c_gn|z'|^2/4}\) 가 남는다.
- \(\bar z^a\) 적분: \(W_z(\mu_a)\,N(0,\sigma_{\bar z}^2/n)(\mu_a)=N(\mu^*,\sigma_{\bar z}^2/n)(\mu_a)\) (LD:70) 의 적분은 \(\le1\) 이고 주장 M 은 \(\mu\) 에 균일하다.
- 이후 \(W_1,W_2\) 적분과 이항 인자는 SKc:468-471 그대로이고, \(C_gn^{-1/2}e^{-c'_gnq^2}\) 의 겹침 격자 합이 유계다.
SKc:437-464 (다섯 특징 밀도, Wishart 하계, 한 열 노름 밀도비) 는 \(A\) 의 스펙트럼 좌표만 쓰고 \(z\) 와 독립이므로 글자 그대로 쓴다 [인용].

### 1.5 LOWER.md:116 의 서술과의 관계
LOWER.md:116 은 \(nCq^4\) 만 흡수했고 \(\delta\) 적분의 전인자를 남겨 두었다. 1.3 의 4단계가 그 적분 (\(n^{-7/2}\) 이 분자 \(n^8\) 과 분모 \(n^{9/2}\) 를 맞춤) 과 꼬리를 적은 것이다.

### 1.6 수치 대조 [수치만]
`holes/check_multilin_cov.py` → `holes/check_multilin_cov.log`. 결과는 7절.

## 2. 항목 2: 5.2 의 Legendre 역전 [증명]

**설정.** 사이트 행 \((f_1,w_1,f_2,w_2)\), 법칙 \(\nu_1\otimes\nu_2\) (\(\nu=G\) 또는 \(T\), 1.3). \(\tilde f_a=f_a-m_a\).
특징: 비부호 \(\phi^u=(\tilde f_a,\tilde f_a^2-v_a,w_a-\mu_a)_{a=1,2}\) (6), 부호 \(\epsilon\phi^s\), \(\phi^s=(\tilde f_1,\tilde f_2,\tilde f_1\tilde f_2)\) (3).
\(\Lambda_\nu^{\pm}(t_u,t_s)=\log\mathbb E_{\nu_1\otimes\nu_2}e^{t_u\cdot\phi^u\pm t_s\cdot\phi^s}\), \(\bar\Lambda_\nu(q;t)=\pi_+\Lambda^+_\nu+\pi_-\Lambda^-_\nu\), \(J_\nu(q,x)=\sup_t[t_s\cdot x-\bar\Lambda_\nu(q;t)]\) (비부호 목표 0).

**명제 2.** \(q_1,r_x,C\) 가 있어 \(|q|\le q_1\), \(|x|\le r_x\), 주변이 콤팩트 근방에 있을 때 \(|J_G(q,x)-J_T(q,x)|\le C(|q|+|x|)^4\).

*증명.*
1. **해석성.** \(\nu_a\) 는 가우스 꼬리라 \(\bar\Lambda_\nu(q;t)\) 는 \(t=0\) 근방에서 \(t\) 에 해석적이고 \(q\) 에 일차다. \(t=0\) 에서의 평균은 (비부호 평균 0, 부호 \(\mathbb E_\pi\epsilon\cdot\mathbb E\phi^s=q\cdot0=0\)) 모든 \(q\) 에서 0 이다 (\(\tilde f\) 가 중심화되어 있고 \(\mathbb E\tilde f_1\tilde f_2=0\)). 헤시안 \(H_\nu(q)=\pi_+\mathrm{Cov}^++\pi_-\mathrm{Cov}^-\succ0\) (LD 1.5 첫 항목의 다항식 독립 논증, \(|q|\le1/2\)).
   해석적 역함수 정리로 \(J_\nu(q,x)\) 는 \((q,x)\in[-q_1,q_1]\times B_{r_x}\) 의 근방에서 해석적이고, 주변 모수에 대해 균일하다 (콤팩트).
2. **영점.** \(J_\nu(q,0)=0\), \(\partial_xJ_\nu(q,0)=0\) (최소점). 그러므로 \(D:=J_G-J_T\) 는 \(D(q,x)=\tfrac12x^{\mathsf T}A(q)x+\mathcal T(q)[x,x,x]+O(|x|^4)\), \(A,\mathcal T\) 는 \(q\) 에 해석적.
3. **대칭.** \(\pi_\pm(-q)=\pi_\mp(q)\), \(\Lambda^-(t_u,t_s)=\Lambda^+(t_u,-t_s)\) 이므로 \(\bar\Lambda_\nu(-q;t_u,t_s)=\bar\Lambda_\nu(q;t_u,-t_s)\), 따라서 \(J_\nu(-q,-x)=J_\nu(q,x)\). 그러므로 \(A(-q)=A(q)\), \(\mathcal T(-q)=-\mathcal T(q)\), 특히 \(\mathcal T(0)=0\).
4. **\(q=0\) 의 2차항.** \(A_\nu(q)=[(H_\nu^{-1})_{ss}]^{-1}=H_{ss}-H_{su}H_{uu}^{-1}H_{us}\). \(q=0\) 이면 \(\pi_\pm=\tfrac12\) 이고 \(\mathrm{Cov}^\pm(\phi^u,\pm\phi^s)\) 가 상쇄되어 \(H_{su}=0\), \(H_{ss}=\mathrm{Cov}_{\nu_1\otimes\nu_2}(\phi^s)=\mathrm{diag}(v_1,v_2,v_1v_2)\) (\(\mathrm{Var}_\nu\tilde f_a=v_a\), \(\mathbb E\tilde f_1^2\tilde f_2=0\), \(\mathbb E\tilde f_1\tilde f_2^2=0\)). 이것은 \(\nu=G,T\) 에서 같으므로 \(A(0)=0\).
5. 3, 4 와 해석성으로 \(\|A(q)\|\le Cq^2\), \(\|\mathcal T(q)\|\le C|q|\) 이고 \(|D|\le C(q^2|x|^2+|q||x|^3+|x|^4)\le C(|q|+|x|)^4\). ∎

**비고.**
- 이 논증은 SKc:215-223 의 네 문장 (\(q=0\) 의 혼합 공분산 0, 부호 공분산 일치, 다항식 독립, 동시 반전) 을 그대로 식으로 쓴 것이다. \(w\) 성분은 비부호 블록에만 있으므로 4단계의 \(H_{ss}\) 에 들어가지 않는다.
- \(p\) 의 홀짝은 쓰지 않는다 (LOWER.md:142 의 정정과 같음). 쓰인 것은 \(T_a\), \(G_a\) 의 1·2차 \(f\) 모멘트 일치와 복제 독립뿐이다.
- \(J_\nu\) 를 \(u\) (z 부호 통계량) 까지 넣은 18 특징 비용으로 정의해도, 축약 \(J^{(f)}_\nu=\inf_uJ_\nu\) 는 위 9특징 비용과 같다 (축약 원리). LOWER.md:140 의 \(|J_G^{(f)}-J_T^{(f)}|\le C(|q|+|x|)^4\) 가 바로 명제 2 다.
- [수치만] `holes/check_legendre4.py` → `holes/check_legendre4.log` (7절): \(D/\lambda^4\to-0.0140\) (\(\lambda\to0\)), \(D/\lambda^2,D/\lambda^3\to0\), \(\lambda\to-\lambda\) 대칭.

## 3. 항목 3: SKc 만 인용한 단계

### 3.1 \(W_1\) 붕괴 (SKc:381-404) 를 식으로 [증명]
**설정.** 두 스핀 \(X=[x^1,x^2]\), \(X^{\mathsf T}X=nG_0\). \(Q_{\rm top}\in\mathbb R^{n\times2}\) 를 \(\mathrm{span}X\) 의 정규직교 기저, \(Q_{\rm res}\) 를 여공간의 기저 (\(X\) 만의 결정적 함수) 로 두고 \(L:=Q_{\rm top}^{\mathsf T}X\) (\(L^{\mathsf T}L=nG_0\)).
상 열 \(Y=[y^1,y^2]\) 은 실제에서 \(y^a=Ax^a\), 기준 \(\mathsf R\) 에서 \(y^a=x^a\circ f^a\) (\(f^a\) 행 iid \(N(m_a,v_a)\), \(x_i^2=1\) 이라 \(y^a\sim N(m_ax^a,v_aI)\)). 장은 두 경우 모두 \(f^a=x^a\circ y^a\).
\(Y_{\rm top}:=Q_{\rm top}^{\mathsf T}Y\in\mathbb R^{2\times2}\), \(Y_{\rm res}:=Q_{\rm res}^{\mathsf T}Y\in\mathbb R^{(n-2)\times2}\).
GOE 는 \(\mathrm{Var}A_{ij}=1/n\) (\(i\ne j\)), \(\mathrm{Var}A_{ii}=2/n\), 밀도 \(\propto e^{-n\,\mathrm{tr}A^2/4}\).

**사실 1 (실제).** \(O=[Q_{\rm top},Q_{\rm res}]\) 로 \(O^{\mathsf T}AO\) 는 GOE 다. 그러므로 \(A_{tt}:=Q_{\rm top}^{\mathsf T}AQ_{\rm top}\) (대칭 \(2\times2\), 좌표 3 개, 밀도 \(\gamma_n(a)\propto e^{-n\,\mathrm{tr}a^2/4}\)) 와 \(A_{rt}:=Q_{\rm res}^{\mathsf T}AQ_{\rm top}\) (성분 iid \(N(0,1/n)\)) 는 독립이다.
\(Y_{\rm top}=A_{tt}L\), \(Y_{\rm res}=A_{rt}L\) 이고 \(Y_{\rm res}\) 의 행은 iid \(N(0,L^{\mathsf T}L/n)=N(0,G_0)\) 이다.
**사실 2 (기준).** \(x^a\in\mathrm{span}\,Q_{\rm top}\) 이므로 \(Y_{\rm top}\) 의 열 \(a\) 는 \(N(m_aL_a,v_aI_2)\) (밀도 \(p^{\mathsf R}_4\), 4차원 비특이), \(Y_{\rm res}\) 행은 iid \(N(0,V_0)\), \(V_0=\mathrm{diag}(v_1,v_2)\), 서로 독립이고 \(z\) 와도 독립이다.
**사실 3.** \(N(0,G_0)^{\otimes(n-2)}/N(0,V_0)^{\otimes(n-2)}\) 의 밀도비는 \(\varrho(S):=(\det V_0/\det G_0)^{(n-2)/2}\exp(-\tfrac n2\mathrm{tr}[(G_0^{-1}-V_0^{-1})S])\), \(nS:=Y_{\rm res}^{\mathsf T}Y_{\rm res}=Y^{\mathsf T}(I-P_X)Y\) 이다.
이것은 SKc:383-386 의 식이고 \(\det S\) 를 쓰지 않는다. \(S=K_0-\tilde H_0^{\mathsf T}G_0^{-1}\tilde H_0\), \(\tilde H_0=X^{\mathsf T}Y/n\) (GOE 에서는 대칭).

**붕괴 항등식.** 사건 \(E\) 를 행 \((f^a_i,z^a_i)\) 의 가측 집합 (절단 \(\mathcal C\), 게이트, Gram·\(s\) 상자) 이라 하고
\(\Phi_E(\tau):=\mathbb E_{\mathsf R}\bigl[\varrho(S)\,LR_z(s)\,\mathbf1_E(Q_{\rm top}\tau+Q_{\rm res}Y_{\rm res},z)\bigr]\) (\(Y_{\rm res},z\) 에 대한 기대값, \(\tau\) 고정) 로 두면
\[
 \mathbb P_{\rm act}(E)=\int_{{\rm Sym}_2}\gamma_n(a)\,\Phi_E(aL)\,da=\int_{{\rm Sym}_2}\frac{\gamma_n(a)}{p^{\mathsf R}_4(aL)}\,\bigl(p^{\mathsf R}_4\Phi_E\bigr)(aL)\,da. \tag{★}
\]
*증명.* 사실 1 과 \(z\perp A\) 로 \(\mathbb P_{\rm act}(E)=\int\gamma_n(a)\,\mathbb E[\mathbf1_E(Q_{\rm top}aL+Q_{\rm res}Y_{\rm res},z)]\,da\) 이다 (\(Y_{\rm res}\sim N(0,G_0)^{\otimes}\), \(z\) 실제).
사실 3 과 \(LR_z\) 의 정의로 이 내부 기대값을 \(\mathsf R\) 아래로 바꾸면 \(\Phi_E(aL)\) 이다. ∎
사실 2 로 \(\mathsf R\) 아래 \((Y_{\rm top},Y_{\rm res},z)\) 가 독립이므로, 모든 \(F\ge0\) 에 대해 \(\mathbb E_{\mathsf R}[F]=\int p^{\mathsf R}_4(\tau)\Phi_F(\tau)d\tau\) 이다. 즉 \(p^{\mathsf R}_4\Phi_E\) 는 "기준 행 표지의 4좌표 부분밀도" 의 **모든 점에서 정의된 판** 이다.
(★) 가 SKc:391-394 의 "기준 부분밀도를 그 가우스 밀도로 나누고 실제 3좌표 밀도를 곱한다" 를 정확히 적은 것이다.

**상계 [증명].**
1. \(\gamma_n(a)/p^{\mathsf R}_4(aL)=\mathrm{poly}(n)\exp\bigl(n[-\tfrac14\mathrm{tr}T_0^2+\sum_a\frac{|(a-m_a)L_a|^2}{2nv_a}]\bigr)\), \(T_0=G_0^{-1/2}H_0G_0^{-1/2}\) (\(L=\sqrt n\,OG_0^{1/2}\), \(O\) 직교, 이므로 \(\mathrm{tr}a^2=\mathrm{tr}T_0^2\); SKc:369).
2. \(S\), \(s\) 가 작은 상자에 있으므로 \(\varrho\,LR_z\le\exp(n[\sup_{\rm box}\{\tfrac12\log\tfrac{\det V_0}{\det G_0}-\tfrac12\mathrm{tr}((G_0^{-1}-V_0^{-1})S)+\Gamma_z(s)\}+\omega(\delta)+O(1/n)])\) (1.2 로 \(LR_z\) 전인자 \(e^{O(1)}\)). 지수는 \(S\) 에 일차라 연속이다 (SKc:397-398).
3. \(\bar z^a\) 를 점 조건화하면 (LD:132) 행은 블록별 iid 이고, \(Y_{\rm top}\) 은 네 부호 블록 합 \(X^{\mathsf T}Y=(\sum f^1,\sum\sigma f^1,\sum f^2,\sum\sigma f^2)\) 의 \(L^{-\mathsf T}\) 상이다. \(L\) 의 조건수는 \(\sqrt{(1+|q|)/(1-|q|)}\) 로 유계 (SKc:395-397).
   기울기 \(\theta\) (유한 시행, 콤팩트 \(\Theta_0\)) 에 대해 \(E\) 위 \(\mathbf1_E\le e^{n(\theta\cdot\bar\phi-\theta\cdot x_0+|\theta|\delta)}\mathbf1_{\mathcal C}\) 이므로
   \((p^{\mathsf R}_4\Phi_E)(\tau)\le\sup(\varrho LR_z)\,e^{-n(\theta\cdot x_0-\bar\Lambda(\theta))+n|\theta|\delta}\,\mathrm{dens}_{T_\theta}(Y_{\rm top}=\tau)\).
   이 부등식의 마지막 인자 \(e^{n\bar\Lambda}\mathrm{dens}_{T_\theta}\) 와 \(p^{\mathsf R}_4\Phi_{e^{n\theta\bar\phi}\mathbf1_{\mathcal C}}\) 의 일치는 Fubini 로 \(\tau\) 에 대해 거의 모든 곳에서 성립한다.
   (검토 반영 2026-12-10: 이전 판은 "양변 연속이라 모든 점" 이라 썼으나, \(E\) 가 \(H_0\) 상자를 포함하면 \(\tilde H_0=L^{\mathsf T}\tau/n\) 이 \(\tau\) 만의 함수라 \(\mathbf1_E\) 가 \(\tau\) 에 불연속이므로 틀렸다.)
   점별 성립은 필요 없다: (★) 는 \(a\in{\rm Sym}_2\) 에 대한 3차원 적분이고 \(a\mapsto aL\) 은 단사 선형이지만 상은 \(\mathbb R^4\) 의 영집합이므로, 대신 다음처럼 한다.
   \(H_0\)·Gram 상자 지시함수는 \(\tau\) 만의 함수이므로 \(\Phi_E\) 밖으로 꺼내 \(\mathbf1_{B_{\rm top}}(\tau)\) 로 쓰고, 남는 사건 \(E'\) (절단, \(S\)·\(s\)·게이트 상자, 모두 \(Y_{\rm res},z\) 를 포함) 에 대해 \(\tau\mapsto p^{\mathsf R}_4\Phi_{E'}\) 와 오른쪽 Fourier 판이 모두 연속이므로 (아래 괄호) 모든 점에서 일치한다. 결론은 바뀌지 않는다.
4. \(\mathrm{dens}_{T_\theta}\) 는 선형 특징 6 개 (네 \(f\) 블록 합, \(\bar w^1,\bar w^2\)) 의 밀도이고, LD 1.5 마지막 항목으로 \(\le Cn^{3}\) 이다. 대칭 목표에서도 같다 (점별 상계).
   \(\bar w^a=\mu_a\) 조건화의 분모는 정확한 가우스 밀도 \((n/2\pi\xi_1^{(n)})^{1/2}\) 이다 (LD:61). 변수를 합에서 \(Y_{\rm top}\) 으로 바꾸면 \(n\) 의 거듭제곱만 바뀐다.
   (3단계의 연속성: \(|q|\le q_1<1-2/n\) 이면 어떤 \(e_i\) 도 \(\mathrm{span}X\) 에 없어 각 \(f_i\) 가 \(Y_{\rm res}\) 의 0 아닌 일차식이고, 절단 경계가 가우스 영집합이다. 작은 2차 기울기 아래 우세 수렴.)
5. \(a\) 를 상자에서 적분 (3차원, 부피 유한). 결과:
   \(\mathbb P_{\rm act}(E)\le\mathrm{poly}(n)\exp\bigl(n\sup_{\rm box}[-c^{\rm GOE}_{\rm Gram}+c^{\mathsf R}_{\rm Gram}+\Gamma_z]-n(\theta\cdot x_0-\bar\Lambda(\theta))+n\omega(\delta)\bigr)\).
   여기서 \(c^{\rm GOE}_{\rm Gram}-c^{\mathsf R}_{\rm Gram}=\tfrac14\mathrm{tr}T_0^2-[\mathsf R\text{ 의 위 좌표 비용}]+\tfrac12[\mathrm{tr}((G_0^{-1}-V_0^{-1})S)-\log\tfrac{\det V_0}{\det G_0}]\) 이다.
   Wishart 비용 차에서 \(\log\det S\) 가 상쇄되므로 형식적 (F) 의 GOE/\(\mathsf R\) Gram 비와 지수가 같다. 이후 SKc:370-380 의 대수 (두 단일 비용을 빼서 \(\Gamma_{\rm GOE}\)) 는 GOE 만의 계산이다 [인용, F0:71-73 에서 수치 대조].

**혼합에서 바뀐 줄.**
- SKc:392 "row-mark": 행 표지가 \(\mathbf1\{f_i\ge b\}\) 에서 \((\mathbf1\{\sqrt cf^a_i+z^a_i\ge b\},z^a_i)_a\) 로 바뀐다. 피적분함수 \(\mathbf1_E\) 와 곱인자 \(LR_z\) 가 \(\Phi_E\) 안에 들어가는 것뿐이다.
- SKc:399-401 "four-mean density ... four linear features": \(\bar z^a\) 점 조건화로 선형 특징이 6 개가 되고, 지지가 반평면 곱이다. 위 4단계가 근거다 (LD 1.5).
- SKc:383-391, 393-398, 402-404 는 \(A\), \(X\), 기준 가우스만 쓰므로 그대로다.

### 3.2 \(\mathfrak r\) (F0:42-44, LOWER.md:63) 와의 관계
F0 (F) 의 첫 인자 \(p_{\rm GOE}(d\mathcal G)/p_{\mathsf R}(d\mathcal G)\) 는 \(\mathcal G\) 가 GOE 에서 \(W_1\) 이 묶인 3+3 차원, \(\mathsf R\) 에서 4+3 차원이라 문자 그대로는 정의되지 않는다.
(★) 가 그 정확한 대체물이다. LOWER.md 3.1 의 "\(LR_z\) 떼어내기" 는 (★) 의 \(\Phi_E\) 안에서 그대로 성립한다: \(LR_z\le e^{n(\Gamma_z(s_0)+\omega(\delta))+O(1)}\) 를 상자 위 상수로 꺼낸다.
그러므로 `review/RV_F0MIX.md`:25 의 미확인 항목 1 과 LD 3.3 첫 항목이 닫힌다.

### 3.3 나머지 SKc 인용 단계의 판정
기준: 논증이 \((A,x^1,x^2)\) 의 법칙 (직교 불변성, 스펙트럼) 과 "피적분함수가 행의 음 아닌 가측 함수" 라는 사실만 쓰면, \(z\perp A\) 이므로 글자 그대로 옮겨진다.
행 법칙의 꼴 (반직선 절단) 을 쓰는 줄만 바뀐다.

| SKc 줄 | 내용 | 판정 | 바뀌는 줄과 근거 |
|---|---|---|---|
| 93-150 | 스펙트럼 단면·테이퍼 | 그대로 [인용] | 값 \((m,V,k)\) 만 바뀜 (Msp:34-39). \(\lvert r_{sp}\rvert<1\) 은 PR:31 |
| 152-169 | 스펙트럼 가중치 \(W\), 방향 측도 게이트 | 그대로 [인용] | 없음 (GOE 고유벡터 좌표만) |
| 171-187 | 한 행 인자 \(p_1\), \(S_g\) | 바뀜 | LD 2.2-2.3 [증명] |
| 189-201 | 쌍 통계량, Haar 틀 | 그대로 [인용] | 없음 (\(z\perp A\) 라 \(z\) 를 고정해도 성립, F0:36-38) |
| 203-209 | 쌍 행 인자 \(\Theta(1)e^{n(J_G-J_T)}\) | 바뀜 | 주장 M (1.3) |
| 210-228 | Legendre 역전 | 바뀜 (특징에 \(w\)) | 명제 2 (2절) |
| 230-261 | Fourier 국소 밀도 | 바뀜 | LD 1 [증명] |
| 263-288 | 빈 Wishart, 정규화 | 그대로 [인용] | 없음 (고유값 조건부 Wishart) |
| 289-294 | Gram 섭동이 행 반평면을 넓히는 양 | 문구만 바뀜 | \(f\) 가 \(C\epsilon(1+|f|)\) 움직이면 \(\{\sqrt cf+z\ge b\}\) 가 \(\sqrt cC\epsilon(1+|f_1|+|f_2|)\) 만큼 넓어진다. 경계는 유한 개 초평면 \(\{\sqrt cf_a+z_a=b\}\) 이고 \(z\) 가 가우스라 같은 우세 수렴 |
| 296-312 | 극한 혼합 측도, (sk-raw-haar) | 그대로 [인용] + \(\Gamma_z\) 항 | LOWER.md 5.1 |
| 314-325 | 작은 공 | GOE 부분 그대로 | \(H_p\) 부분은 Z4 (LOWER.md 4.3), 4차는 명제 2 |
| 327-346 | 유한 덮개 | 그대로 [인용] | "continuous local row cost" 를 \(J^{\rm mix}\) (유한 시행, 하반연속) \(+\Gamma_z\) (연속, F0:102) 로 읽음 |
| 348-404 | 공 밖 \(F_0\) | 바뀜 | F0 4.3 [증명], 붕괴는 3.1 |
| 406-421 | \(J_T\) 하계, \(F_0\le-k_0(\cdot)+Cq^2\) | 바뀜 | F0 3.3, 4.3 |
| 422-433 | 먼 겹침, 해밍 끝, 가중치 상한 | 바뀜 | (H3) 과 TT (LOWER.md:180-182). 426-429 의 전 GOE 대각 보정은 GOE 만이라 그대로 [인용, SK 초안 상태] |
| 437-464 | 다섯 특징 밀도, Wishart 하계 | 그대로 [인용] | 없음 |
| 465-473 | L9 조립 | 바뀜 | 1.4 |
| 475-491 | PZ, hollow 이전, 집중, 마무리 | 그대로 (인용 대상만 교체) | 집중 TT:223-235, hollow PV2:26-29, 테이퍼 LD 2.3 |

"그대로" 인 단계의 상태는 SK 원고의 상태를 따른다 (SK 쪽 검토 기록은 이 폴더에 없음, 미확인).
(검토 반영 2026-12-10) 표의 모든 "그대로" 행과 426-429 행은 **[인용, SK 초안 상태]** 로 읽는다. 이 문서가 확인한 것은 "그 단계가 \(z\) 나 행 절단 꼴을 쓰지 않는다" 는 이전 가능성뿐이고, SK 단계 자체의 정확성은 확인하지 않았다.

## 4. 항목 4: 큰 \(Q\) 꼬리와 공 밖 큰 \(|q|\) [증명]

**사실.** 가중치는 \(\omega=WW_z\mathbf1_{\rm gate}\mathbf1_{\mathcal C}\mathbf1\{Q\in\mathcal W_Q,P\in\mathcal W_P\}/p_1\) (LD:70) 이므로 지지 위에서 \(Q_a\in\mathcal W_Q\) (유계 창) 이다.
SKc:348-351, 433 의 순서대로 원시 쌍으로 넘길 때 \(\omega_1\omega_2\le M^2\,\mathbf1_{{\rm supp}\,\omega_1}\mathbf1_{{\rm supp}\,\omega_2}\) 를 쓴다. 이때 스펙트럼 가중치 \(W\) 만 상한으로 지우고, 행의 함수인 지시함수 \(\mathbf1\{Q_a\in\mathcal W_Q\}\), \(\mathbf1\{(m_a,v_a)\in\text{게이트}\}\) 는 남겨 둔다.
(★) 는 행의 임의의 가측 사건에 대한 항등식이므로 이 사건을 그대로 받는다.

**결론.**
1. **\(|q|\le q_1\), 공 밖.** \(|\bar z^a|,|\check z^a|\le\sqrt{Q_a}\), \(|P_\times|\le\sqrt{Q_1Q_2}\) 라 \(s\) 는 콤팩트 \(K_s\) 안이다. 유한 개 상자 \(B'\) 로 덮을 수 있고 (개수는 \(n\) 무관), 각 상자에서 3.1 상계를 쓴다.
   \(\Gamma_z\le C|q|^{p-2}(1+2Q_{\max})\le C'q^2\) (\(p\ge4\), F0:100) 이고 이것은 F0 4.3 의 \(C_\epsilon q^2\) 에 합쳐진다.
   상수 순서: 공 반지름 \(r\) 을 먼저 정하고 \(q_1\le r/2\) 로 둔다. 그러면 공 밖 \(|q|\le q_1\) 에서 \(W_1^2+w^2\ge c(W_1^2+W_2^2)-Cq^2\ge cr^2/4-Cq_1^2\) 이다.
   \(q_1\) 을 더 줄이면 \(F_0^{\rm mix}\le-k_0cr^2/8\) 의 고정 간격이 생긴다 (SKc:420-421 과 같은 순서, LOWER.md:179 의 \(r\to q_1\)).
2. **\(q_1\le|q|\le1-\epsilon_H\).** F0 를 쓰지 않는다. 원시 쌍의 1차 모멘트 \(\le e^{n(\Psi_0(q;e,e)+o(1))}\) (TT 4절, 모든 통계량 포함, \(Q\) 제한 없음 [인용]) 와 (H3), Lemma S 연속성으로 간격 \(g_0(q_1)>0\) 를 얻는다 (LOWER.md:180). 따라서 LD:138 의 "공 밖 큰 \(|q|\) 에서 상수 비교" 는 필요 없다.
3. **해밍 끝.** 엔트로피만 쓴다 (LOWER.md:182).

F0:123 ("\(Q\) 가 큰 영역 [증명 개요]") 은 게이트가 없는 원시 개수에 대한 것이고, 정리 L 의 경로에서는 쓰이지 않는다.
(게이트 없이 해야 한다면: 단일 \(z\) 법칙 아래 \(\mathbb P(Q_a\ge Q)\le e^{-n(\beta Q-\Lambda(\beta))}\) (\(\beta<1/(2\xi_1)\)) 의 선형 비용이 \(\Gamma_z\le C|q|^{p-2}(1+Q_1+Q_2)\) 를 \(C|q|^{p-2}<\beta/2\) 에서 이긴다. 다만 \(p_1\) 정규화와의 결합은 적지 않았고, 필요 없으므로 [미유도] 로 둔다.)

## 5. 항목 5: Mx:59 "as in Theorem C" 의 \(c\) 범위 [증명 + 인증 인용]

Mx:59 는 두 부분이다.
1. **\(q<0\).** \(p\) 짝수면 \(\xi(-q)=\xi(q)\) 라 \(\Psi(-q)=\Psi(q)\) (CE:95, Mc:35-36). \(c\) 를 쓰지 않는다 [증명].
2. **\(q_1\le q<1\).** CE:136-138 의 \(\Psi(q;e)\le\Sigma(e)+H(\tfrac{1-q}2)\) 이 근거다.
   - 그 증명이 쓰는 것은 세 가지다: \(\Phi_2\le\Phi\), \(J\) 의 오목성, 가우스 률의 주변화 단조성. 모두 \(c\) 와 무관한 구조 사실이다 (CE:136-137 확인).
   - (검토 반영 2026-12-10) CE 는 \((0.9,4)\) 문서다 (CE:10). 쓰인 \(\Psi\) 는 SM Prop P2 의 식이다. TT:136-140 (Prop P2 재진술) 의 정의 \(\Psi_b=\log2+H(w_q)+\sup_tG_q\), \(G_q=-\tfrac12x^{\mathsf T}\Gamma(q)^{-1}x+\sum_\rho w_\rho J_{C_\rho(q)}(u_\rho)\) 에는 \(c\) 의 특정값이 없고, \(c\) 는 \(\Gamma(q)\), \(C_\rho\) 를 통해서만 들어간다. 이것은 줄을 읽어 확인했다.
   - 그러나 두 가지는 줄 단위로 대조하지 않았다 **[미확인]**: SM 원문 (`../second-moment/PROOF.md`) 의 Prop P2 가 일반 \(c\) 에서 같은 식인지, CE:137 의 마지막 단계 ("남는 sup 은 \(\Sigma(e)-\log2\)") 가 쓰는 annealed 식 (A) 이 일반 \(c\) 판인지. 원고 Mx 가 같은 끝점 처리를 \(c\in[9/16,1]\) 전체에 쓰고 (XC:23) AI 검토 1회를 거쳤다는 것은 간접 근거일 뿐이다.
   - \(c\) 에 의존하는 것은 \(\Sigma_c\) 의 하계뿐이다. CF:115-126 이 \(c\)-상자 \(\times\) \(e\)-띠마다 \(\Sigma\) 하계 \(S_{\min}\) 을 2변수 2차 구간 형식으로 인증한다 (`strip_Smin`, CF:96-106). \(S_{\min}\le0\) 이면 실행을 멈춘다 (CF:119).
   - 같은 곳에서 \(H(\delta)\) 의 위 끝 \(<S_{\min}\) 인 \(\delta\) 를 찾아 \(q_1=\mathrm{up}(1-2\delta)\) 로 둔다 (assert, CF:126). 그 띠의 \(q\) 덮개는 \([Q_A,q_1]\) 이다 (CF:128-133, 부피 검사 CF:159).
   - \(q\ge q_1\) 이면 \((1-q)/2\le\delta<1/2\) 이고 \(H\) 가 \([0,1/2]\) 에서 증가하므로 \(\Psi\le\Sigma+H(\delta)<\Sigma+S_{\min}\le2\Sigma\) 이다.
   - 띠는 \([1/2,E_H(c\text{-상자})]\) 를 덮고 \(E_H\ge E_t(c)\) (CF:112-114 의 `taurange.tau_range`, XC:60-61) 이므로 \(e=E_t(c)\) 를 포함한다. 완료된 \(c\)-상자의 합집합은 \([9/16,1]\) 이다 (`../explicit-c/logs/check_far_cover.log`: "cboxes 55 covered up to 1.0, GAPS none, BAD none").
   - 표 XC:105-120 의 \(c\) 구간별 \(q_1\) 최대값은 0.9355-0.9609, \(S_{\min}\) 최소값은 0.0963 이다.

**결론.** (H3) 의 \(q_1\le|q|<1\) 부분은 \(p=4\), 모든 \(c\in[9/16,1)\), \(e\in[1/2,E_t(c)]\) 에서 성립한다. 끝점 부등식은 [증명] (CE, 검토 상태는 CE 를 따름, 일반 \(c\) 의 SM·A 식 대조는 [미확인]) 이고 \(q_1\) 선택은 [인증] (원고 기준 AI 검토 1회, Mx:70-75).
LOWER.md 7절의 (H3) 행은 이 항목으로 막힌 곳이 없다. 나는 인증 실행을 다시 돌리지 않았고, 로그와 코드만 읽었다.

## 6. 정리 L 의 라벨 (제안, LOWER.md 는 고치지 않음)

다섯 항목이 위처럼 닫히면 LOWER.md:189-192 의 이유 목록은 모두 해소된다. 정리 L 은 다음 라벨이 맞다고 본다:
**[증명] (독립 검토 전)**, 단 다음 [인용] 에 의존한다.
- SK 의 GOE·스펙트럼 단계 (표 3.3 의 "그대로" 행): 상태는 SK 원고를 따른다.
- TT (쌍 1차 모멘트, Lemma S, 집중 TT:223-235), PV2:26-29 (hollow 이전).
- (H1)-(H3) 은 \(p=4\), \(c\in[9/16,1)\) 에서 [인증] (LOWER.md 7절, 5절).

남은 것:
- 이 문서 1-5절의 독립 검토. 검토 포인트: (i) 1.2(b) 의 \(O(1/n)\) 균일성과 \(\mathrm{tr}|E|\) 상계; (ii) 1.3 4단계의 꼬리 Chernoff; (iii) (★) 의 점별 정의와 3단계의 "거의 모든 곳 → 모든 점" 연속성 논증; (iv) 4절의 "지시함수를 남기고 \(W\) 만 지운다" 가 SKc:433 의 순서와 맞는지.
- 홀수 \(p\) (LOWER-ODD.md, 다른 에이전트 작업 중) 는 이 문서 범위 밖이다. 명제 2 는 홀짝을 쓰지 않는다. 주장 M 은 Z4 를 쓰므로 \(p\ge4\) 다.

## 7. 수치 대조 [수치만]

**`holes/check_legendre4.py` → `holes/check_legendre4.log`** (명제 2):
- 설정: \(c=0.9\), \(p=4\), \(\xi_1=0.2\), 서로 다른 두 주변 (\(T\) 의 \((m,v,\mu)=(0.8247,0.5507,0.2106)\), \((0.3746,0.4176,0.4514)\)), 방향 \((q,x)=\lambda(0.5;0.4,-0.3,0.5)\). 9특징 Newton, \(f\) 격자 901 점, \(w\) 는 닫힌 꼴 (\(\Phi\), Mills 비).
- \(D/\lambda^4\): \(\lambda=0.4,0.2,0.1,0.05\) 에서 \(-0.01642,-0.01456,-0.01412,-0.01402\).
- \(D/\lambda^3\): \(-6.6\times10^{-3}\to-7.0\times10^{-4}\) (0 으로 감).
- \(\lambda=-0.1\) 의 \(D\) 가 \(\lambda=0.1\) 과 같다 (\(-1.4123\times10^{-6}\)): 대칭.
- \(q=0\) 에서 \(D/|x|^4\) 상수 (\(-0.0276\)): \(\mathcal T(0)=0\), \(A(0)=0\) 과 맞음.
- 실행 약 1 분, 실행 전 계산 프로세스 수 6, load 7.47.

**`holes/check_multilin_cov.py` → `holes/check_multilin_cov.log`** (1.2(b)): 아래 결과 줄 참조.
- 설정: \(c=0.9\), \(p=4\), 가정 M 의 정확 공분산 (\(e_k\) 정수 계산) 대 F0:28 극한형 \(\Sigma_q\), \(E=\Sigma_q^{-1/2}(\Sigma^{\rm ex}-\Sigma_q)\Sigma_q^{-1/2}\).
- \(n\|E\|_{\rm op}\): \(q=0\) 에서 6.029, 6.015, 6.008, 6.004 (\(n=100,200,400,800\)); \(q=0.1\) 에서 5.74 → 5.72; \(q=0.4\) 에서 4.491 → 4.489. 즉 \(\|E\|_{\rm op}=O(1/n)\).
- \(\mathrm{tr}|E|\): 모든 행에서 5.87-6.01, \(n\) 에 대해 유계. 1.2(b) 의 두 상계와 맞음 (\(\mathrm{tr}|E|\le2n\|E\|\) 보다 훨씬 작음: 섭동이 사실상 몇 개 고유방향에 몰림).
- 실행 수 초, 실행 전 계산 프로세스 수 4, load 7.85.

## 8. 파일 (새로 만듦)
- `LOWER-HOLES.md` (이 문서)
- `holes/check_legendre4.py` → `holes/check_legendre4.log` (명제 2, 약 1 분)
- `holes/check_multilin_cov.py` → `holes/check_multilin_cov.log` (1.2(b), 수 초)
- 실행: cubic-proof/holes 에서 `OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 <venv>/bin/python3 -B <파일>`.
