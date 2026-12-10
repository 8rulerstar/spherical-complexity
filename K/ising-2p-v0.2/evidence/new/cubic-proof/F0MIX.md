# F0-mix: 2+p 혼합의 공 밖 원시 쌍 률 (2026-12-10)

PROOF.md 4절의 누락 보조정리를 다룬다. 표시와 약칭은 PROOF.md 머리말과 같다 ([증명] 은 이 문서 안에서 논증 완료, 독립 검토 전).
`SKc=<spherical-complexity>/K/sk-stable-counts-v0.5/sections/cubic.tex`, `Msp`, `CD`, `TT`, `PV2` 는 PROOF.md 와 같음.

## 0. 결론

1. **표현식 (1단계) [증명, 큰 편차 조립은 SK 인용].** 원시 쌍 확률이 정확히 세 인자로 갈라진다 (2절 식 (F)):
   GOE Gram 밀도비 (SKc:359-380 그대로) × \(H_p\) 가우스 가능도비 (명시 통계량 7개의 함수) × 곱 기준 법칙 아래의 절단 확률.
   그 결과 \(F_0^{\rm mix}=E(q)+\Gamma_{\rm GOE}(q;G)+\Gamma_z(q;s)-J^{\rm mix}\) 이고 \(\Gamma_z\) 는 닫힌 꼴 (식 (Z)).
2. **\(q\) 정칙성 (5단계) [증명].** \(|q|\le q_1\) 에서 \(\Gamma_{\rm GOE}(q;G)=W_1^2/2+qw+O(q^2)\) (일반 주변, 계수 손계산), \(\Gamma_z(q;s)\le C|q|^{p-2}(1+Q_1+Q_2)\).
   \(J^{\rm mix}\) 는 \(q\) 에 균일한 하계만 쓴다 (\(q\) 에 대한 Lipschitz 성은 증명하지 않았고 필요 없음).
3. **보조정리 F0-mix [증명 개요 → 핵심 부등식은 증명].** 짝수 \(p\ge4\) 에서
   \(F_0^{\rm mix}\le-(\tfrac14-\tfrac34\eta-\epsilon)W_1^2-(\tfrac k4-\epsilon)w^2+C_\epsilon q^2\) (\(\eta\) 는 3.3 의 정밀도 손실). \(p=3\) 이면 오차가 \(C_\epsilon|q|\) 이고, 고정 간격 용도로는 여전히 충분하다 (4.3) (\(Q\) 는 콤팩트로 자른 뒤). PROOF.md 4절 2-4 단계는 표현식과 맞는다 (4절).
4. 남는 것: 큰 편차 조립의 세부 (SKc:381-404 의 특이 잔차 Gram 처리, 국소 밀도) 는 SK 를 인용한 [증명 개요] 이고, 단일 행 비율 함수의 주변 통계량 \((Q_a)\) 방향 엄격 오목성은 [증명 개요].

## 1. 설정과 통계량

두 스핀 \(x^1,x^2\), 겹침 \(q\), \(\sigma_i=x^1_ix^2_i\) (\(\sum\sigma_i=nq\)). 게이지 장: GOE 부분 \(f^a_i=x^a_i(Ax^a)_i\), \(H_p\) 부분 \(z^a_i=x^a_i\partial_iH_p(x^a)\),
뒤집기 장 \(y^a=\sqrt c f^a+z^a\) (Msp:11-14). 안정: \(y^a_i\ge b\) 모든 \(i,a\).
\(A\) 와 \(H_p\) 는 독립 (PV2:70-72 보조정리 3.1).

**GOE 통계량 (Gram)** (SKc:359-363): \(G_0=\begin{pmatrix}1&q\\q&1\end{pmatrix}\), \(H_0=\begin{pmatrix}m_1&W_1\\W_1&m_2\end{pmatrix}\), \(K_0=\begin{pmatrix}m_1^2+v_1&W_2\\W_2&m_2^2+v_2\end{pmatrix}\).
\(f\) 의 사이트 평균으로 쓰면 [증명, 정의 대입]: \(m_a=\overline{f^a}\), \(W_1=n^{-1}\sum\sigma_if^1_i=n^{-1}\sum\sigma_if^2_i\) (\(x^{2\mathsf T}Ax^1=x^{1\mathsf T}Ax^2\) 로 묶임),
\(m_a^2+v_a=\overline{(f^a)^2}\), \(W_2=n^{-1}(Ax^1)\cdot(Ax^2)=n^{-1}\sum\sigma_if^1_if^2_i\). 중심화: \(l_a=W_1-m_aq\), \(w=W_2-(m_1+m_2)W_1+m_1m_2q\) (SKc:193-194).

**\(H_p\) 통계량**: \(Q_a=\overline{(z^a)^2}\), \(P_\times=n^{-1}\sum\sigma_iz^1_iz^2_i\), \(\bar z^a\), \(\check z^a=n^{-1}\sum\sigma_iz^a_i\). 에너지가 \(\bar z^a=r_a-\sqrt c\,m_a\) 를 고정한다 (Msp:13-14).

**\(H_p\) 공분산** [증명, CD:111 과 같은 식]: \(\mathrm{Cov}(z^a_i,z^b_j)=\xi_p'(q_{ab})\sigma^{ab}_i\delta_{ij}+\xi_p''(q_{ab})\sigma^{ab}_i\sigma^{ab}_j/n\), \(\xi_p(q)=(1-c)q^p/2\).
비고 [증명]: GOE 장도 같은 꼴 \(\mathrm{Cov}(f^a_i,f^b_j)=q_{ab}\sigma^{ab}_i\delta_{ij}+\sigma^{ab}_i\sigma^{ab}_j/n\) (\(\xi_2=q^2/2\)) 이지만, \(\sum\sigma_i(f^1_i-f^2_i)\equiv0\) 이라 특이하다. 그래서 GOE 부분은 가우스 가능도비 대신 SK 의 Gram·Haar 틀을 쓴다.

## 2. 표현식 (1단계)

### 2.1 세 인자 분해 [증명]
기준 법칙 \(\mathsf R\): 복제마다 독립, \(f^a\) 의 행은 iid \(N(m_a,v_a)\) (\(z\) 와 독립), \(z^a\) 는 그 복제의 실제 단일 법칙 (평균 수준 \(\xi_p''(1)/n\) 항 포함), 두 복제 독립.
(a) \(A\) 가 GOE 이면 Gram \(\mathcal G=(G_0,H_0,K_0)\) 가 주어졌을 때 \((f^1,f^2)\) 는 그 Gram 을 갖는 집합 위에서 균등 (잔차 틀이 Haar), 그리고 \(\mathsf R\) 의 \(f\) 부분을 같은 Gram 으로 조건화한 것과 같다 (SKc:196-201 [인용]: 곱 가우스 밀도가 그 집합 위에서 상수).
(b) \(z\) 는 \(A\) 와 독립이므로 (a) 는 \(z\) 를 고정해도 성립한다. 따라서 절단 사건 \(\mathcal C=\{\sqrt cf^a+z^a\ge b\}\) 에 대해
  \(\mathbb P_{\rm act}(\mathcal C\mid\mathcal G,z)=\mathbb P_{\mathsf R}(\mathcal C\mid\mathcal G,z)\).
(c) \(z\) 의 실제 법칙과 \(\mathsf R\) 의 \(z\) 법칙은 둘 다 비특이 가우스 (\(|q|\le q_1\), 2.2) 이고 가능도비 \(LR_z\) 는 \(s=(Q_1,Q_2,P_\times,\bar z^1,\bar z^2,\check z^1,\check z^2)\) 만의 함수 (2.2 의 식).
(a)-(c) 를 합치면 밀도 수준에서
\[
 \mathbb P_{\rm act}(\mathcal C,\ \mathcal G\in d\mathcal G,\ s\in ds)=\frac{p_{\rm GOE}(d\mathcal G)}{p_{\mathsf R}(d\mathcal G)}\cdot LR_z(s)\cdot\mathbb P_{\mathsf R}(\mathcal C,\ \mathcal G\in d\mathcal G,\ s\in ds). \tag{F}
\]
첫 인자의 정의 (특이 잔차 Gram 포함, \(W_1\) 묶임에 따른 차원 차이) 는 SKc:381-404 의 처리를 그대로 쓴다 [인용]. \(z\) 는 그 논증에 들어가지 않는다.

### 2.2 \(\Gamma_z\): \(H_p\) 가능도비의 닫힌 꼴 [증명]
\(\xi_1:=\xi_p'(1)\), \(\rho:=\xi_p'(q)/\xi_1=q^{p-1}\), \(\kappa_q:=\xi_p''(q)\). 실제 공분산 \(\Sigma_q=P_q+n^{-1}UM_qU^{\mathsf T}\):
\(P_q\) 는 사이트별 \(\xi_1\begin{pmatrix}1&\rho\sigma_i\\\rho\sigma_i&1\end{pmatrix}\), \(U=[u_1,u_2,u_3,u_4]\) (\(u_1=(\mathbf1,0)\), \(u_2=(0,\mathbf1)\), \(u_3=(\sigma,0)\), \(u_4=(0,\sigma)\)),
\(M_q=\mathrm{diag}(\kappa_1,\kappa_1)\oplus\kappa_q\begin{pmatrix}0&1\\1&0\end{pmatrix}\). 기준은 \(P_{\rm ref}=\xi_1I\), \(M_{\rm ref}=\mathrm{diag}(\kappa_1,\kappa_1,0,0)\).
Woodbury 식 \(\Sigma^{-1}=P^{-1}-n^{-1}P^{-1}UM(I+GM)^{-1}U^{\mathsf T}P^{-1}\), \(G:=U^{\mathsf T}P^{-1}U/n\) 와
행렬식 보조정리 \(\det\Sigma=\det P\det(I+GM)\) 로 (\(M\) 이 특이해도 성립)
\[
\begin{aligned}
 \Gamma_z^{(n)}(q;s):=\tfrac1n\log LR_z
 ={}&-\tfrac12\log(1-\rho^2)-\frac{\rho^2(Q_1+Q_2)-2\rho P_\times}{2\xi_1(1-\rho^2)}\\
 &+\tfrac12\ell_q^{\mathsf T}M_q(I+G_qM_q)^{-1}\ell_q-\tfrac12\ell_0^{\mathsf T}M_{\rm ref}(I+G_{\rm ref}M_{\rm ref})^{-1}\ell_0
 -\tfrac1{2n}\log\frac{\det(I+G_qM_q)}{\det(I+G_{\rm ref}M_{\rm ref})},
\end{aligned}\tag{Z}
\]
\(\ell_q=U^{\mathsf T}P_q^{-1}z/n=\frac1{\xi_1(1-\rho^2)}(\bar z^1-\rho\check z^2,\ \bar z^2-\rho\check z^1,\ \check z^1-\rho\bar z^2,\ \check z^2-\rho\bar z^1)\), \(\ell_0=\xi_1^{-1}(\bar z^1,\bar z^2,\check z^1,\check z^2)\),
\[
 G_q=\frac1{\xi_1(1-\rho^2)}\begin{pmatrix}1&-\rho q&q&-\rho\\-\rho q&1&-\rho&q\\q&-\rho&1&-\rho q\\-\rho&q&-\rho q&1\end{pmatrix},\qquad G_{\rm ref}=G_q|_{\rho=0}.
\]
(사이트 블록 역행렬과 \(\sum\sigma_i=nq\), \(\sigma_i^2=1\) 로 각 성분을 계산.) 마지막 항은 \(O(1/n)\). \(\Gamma_z:=\lim\Gamma_z^{(n)}\) 은 처음 네 항.
가역성 [증명]: 행렬식 보조정리로 \(\det(I+G_qM_q)=\det\Sigma_q/\det P_q\). \(P_q\) 의 고유값은 \(\xi_1(1\pm\rho)\), \(n^{-1}\kappa_1(u_1u_1^{\mathsf T}+u_2u_2^{\mathsf T})\succeq0\), \(n^{-1}\kappa_q(u_3u_4^{\mathsf T}+u_4u_3^{\mathsf T})\) 의 고유값은 \(0,\pm\kappa_q\) (\(u_3\perp u_4\), \(|u_3|^2=|u_4|^2=n\)).
그러므로 \(\Sigma_q\succeq(\xi_1(1-|\rho|)-|\kappa_q|)I\succ0\) (\(p\ge3\), 작은 \(|q|\): \(\rho,\kappa_q\to0\)) 이고 \(\det(I+G_qM_q)>0\). \(\Sigma_{\rm ref}\succeq\xi_1I\) 도 같다.
[수치만] `check_gamma.py` (c): 유한 \(n\) 의 정확한 \(n^{-1}\log LR\) 과 (Z) 의 처음 네 항 차이에 \(n\) 을 곱한 값이 \(q\in\{0,\pm0.1,\pm0.3\}\), \(n=200,800\) 에서 \(0\) 또는 \(+0.031\) 로 \(n\) 에 무관, 즉 버린 \(O(1/n)\) 행렬식 항과 맞는다 (`check_gamma.log`; numpy slogdet 의 RuntimeWarning 이 찍혔으나 값은 \(n\) 사이에 일관).
주의: `check_gamma.py` 는 \(\rho\le0.027\) 범위만 보았고 버린 행렬식 항을 직접 계산하지 않았다. 행렬식 항 일치는 검토자의 `review/rv_z.py` 로 확인되었다 (검토자 실행, 로그는 `review/` 에 없고 이 문서에서 재실행하지 않음; `review/RV_F0MIX.md`).

### 2.3 \(\Gamma_{\rm GOE}\) [인용 + 증명]
SKc:376-380: 두 단일 원시 비용을 뺀 GOE 대 기준 Gram 비용은
\(\Gamma_{\rm GOE}(q;\mathcal G)=-\tfrac12\log\det G_0-\tfrac14(\mathrm{tr}\,T_0^2-m_1^2-m_2^2)-\tfrac12(\mathrm{tr}\,B-v_1-v_2)\),
\(S=K_0-H_0G_0^{-1}H_0\), \(B=G_0^{-1/2}SG_0^{-1/2}\), \(T_0=G_0^{-1/2}H_0G_0^{-1/2}\) [인용]. 같은 주변에서 SKc:355-358 의 \(F_0\) 에서 엔트로피와 \(-J_T\) 를 뺀 것과 같다 ([수치만] `check_gamma.py` (a), 차이 \(\le10^{-15}\) 급).

### 2.4 조립 [증명 개요, SK 인용]
쌍의 수 \(2^n\binom n{n(1-q)/2}\) (Stirling, TT:142), (F) 의 세 인자, 그리고 \(\mathsf R\) 아래 절단 확률을 두 단일 절단 확률로 나눈 것의 큰 편차
(기울인 곱 행 법칙 \(T_1\otimes T_2\) 아래 부호 통계량의 Legendre 비용 \(J^{\rm mix}\), 패리티 가중 \(\pi_\pm=(1\pm q)/2\), SKc:208-216 과 같은 꼴) 를 합치면
두 단일 원시 지수 대비 원시 쌍 률은
\[
 F_0^{\rm mix}(q;\mathcal G,s)=E(q)+\Gamma_{\rm GOE}(q;\mathcal G)+\Gamma_z(q;s)-J^{\rm mix}(q;l_1,l_2,w,s),\qquad E(q)=H(\tfrac{1+q}2)-\log2. \tag{R}
\]
\(T_a\) 는 단일 행 \((f,z)\) 법칙의 I-투영. 주변 통계량이 목표 (annealed 최적) 에 있으면 Lemma K0 (Msp:45-52) 의 최적 법칙과 같다:
\((g,z)\) 가 \(N(\cdot,\mathrm{diag}(1,\xi_1))\) 를 \(\{\sqrt cg+z\ge b\}\) 로 자르고 선형 기울인 것 (\(\gamma=0\)). 단일 \(z\) 법칙의 평균 수준 항은 \(\bar z^a\) 만의 함수라 단일 정규화에서 상쇄된다.
\(J^{\rm mix}\) 에 들어가는 교차 부호 통계량 (\(\epsilon f^1z^2\) 등) 은 (R) 의 다른 항에 없으므로 축약 원리로 최소화되어 사라진다.

## 3. \(q\) 정칙성 (5단계) [증명]

**3.1 \(\Gamma_{\rm GOE}\).** \(G_0^{-1}=I-qJ+O(q^2)\), \(G_0^{-1/2}=I-\tfrac q2J+O(q^2)\) (\(J=\begin{pmatrix}0&1\\1&0\end{pmatrix}\)).
\((W_1,w)\) 를 고정하면 \(W_2=w+(m_1+m_2)W_1-m_1m_2q\).
- \(q=0\): \(\mathrm{tr}\,T_0^2=m_1^2+m_2^2+2W_1^2\), \(\mathrm{tr}\,B=v_1+v_2-2W_1^2\) 이라 \(\Gamma_{\rm GOE}(0)=-W_1^2/2+W_1^2=W_1^2/2\) (SKc:415-416 과 같음).
- \(\partial_q\) at 0: \(\partial_q\mathrm{tr}\,T_0^2=-2\,\mathrm{tr}(JH_0^2)=-4W_1(m_1+m_2)\);
  \(\partial_q\mathrm{tr}(G_0^{-1}S)=-\mathrm{tr}(JK_0)+2\,\mathrm{tr}(JH_0^2)=-2W_2+4W_1(m_1+m_2)=-2w+2(m_1+m_2)W_1\); \(\partial_q\log\det G_0=0\).
  합: \(W_1(m_1+m_2)+w-(m_1+m_2)W_1=w\).
- 따라서 \(\Gamma_{\rm GOE}(q;\mathcal G)=W_1^2/2+qw+R(q;\mathcal G)\), \(|R|\le Cq^2\) (\(\Gamma_{\rm GOE}\) 는 \(|q|\le1/2\), 콤팩트 통계량에서 해석적). 같은 주변이면 SKc:355-358 을 미분해도 \(w\).
  [수치만] `check_gamma.py` (b): 서로 다른 주변 6점에서 중심차분 \(\partial_q\Gamma_{\rm GOE}(0)=w\) (`check_gamma.log`).

**3.2 \(\Gamma_z\).** (Z) 에서 \(\rho=0\), \(\kappa_q=0\) 이면 (\(q\) 는 그대로) 첫 두 항이 0 이고 \(M_{\rm ref}(I+G_{\rm ref}M_{\rm ref})^{-1}=\mathrm{diag}(\tfrac{\kappa_1}{1+\kappa_1/\xi_1}I_2,0)\) 가 \(q\) 에 무관하므로 셋째와 넷째 항이 같다.
그러므로 \(p\ge3\) 이면 \(\Gamma_z(0;s)\equiv0\). \(|q|\le q_1\) 에서 \(N(\rho,\kappa_q):=M_q(I+G_qM_q)^{-1}\) 는 \((\rho,\kappa_q)\) 에 매끄럽고 \(\ell_q-\ell_0\cdot(\ldots)=O(\rho)|\ell_0|\) 이므로
\[
 \Gamma_z(q;s)\le\underbrace{\rho^2}_{-\frac12\log(1-\rho^2)}+\frac{|\rho|(Q_1+Q_2)}{2\xi_1(1-\rho^2)}+C(|\rho|+|\kappa_q|)(Q_1+Q_2)\le C|q|^{p-2}(1+Q_1+Q_2)
\]
(\(2\rho P_\times\le|\rho|(Q_1+Q_2)\), \(-\rho^2(Q_1+Q_2)\le0\), \(|\bar z^a|,|\check z^a|\le\sqrt{Q_a}\)). \(\Gamma_z\) 는 \(q\) 에 대해 \(C^1\) 이고 \(Q\) 콤팩트에서 Lipschitz.

**3.3 \(J^{\rm mix}\) 의 \(q\) 균일 하계.** \(J^{\rm mix}\ge\) (축약) \(f\) 부호 통계량만의 비용 \(J^{(f)}(q;l_1,l_2,w)\). 그리고
- (선형 시행) \(f\) 주변의 정밀도 \(\alpha_a\) (2.4 의 \(T_a\) 아래 모든 선형 기울기에서 \(\mathrm{Var}\,f\le1/\alpha_a\)) 이면 \(J^{(f)}\ge(\alpha_1l_1^2+\alpha_2l_2^2)/(2(1-q^2))\).
  증명: 패리티 블록 평균 \(\mu_\pm\) 에 대해 \(\pi_+\mu_++\pi_-\mu_-=0\) (주변 평균 고정), \(\pi_+\mu_+-\pi_-\mu_-=l\) 이므로 \(\mu_\pm=\pm l/(2\pi_\pm)\),
  블록 비용 \(\ge\alpha(\pi_+\mu_+^2+\pi_-\mu_-^2)/2=\alpha l^2/(2(1-q^2))\). SKc:406-410 와 같은 식.
- (곱 시행) \(J^{(f)}\ge k\,w^2\) (콤팩트 목표 위, \(f\) 의 가우스 꼬리, SKc:411-413).
- \(\alpha_a\ge1-\eta\): \(f\) 주변 밀도는 \(e^{-f^2/2}\times\)(Prékopa 로 log-concave 인 \(z\) 적분) \(\times\) 기울기, 목표에서 \(\gamma=0\) (PROOF.md 2.3 의 \(\kappa'(V_y)=0\)) 이라 Brascamp-Lieb 로 \(\alpha_a=1\);
  목표 근방에서 2차 기울기가 \(O(\text{편차})\) 라 \(\alpha_a\ge1-\eta\).

## 4. PROOF.md 4절 2-4 단계 재점검

**4.1 2단계 (\(q=0\) 에서 \(H_p\) 이득 0).** (Z) 로 확인: \(\Gamma_z(0;s)\equiv0\) (3.2). PROOF.md 의 서술과 일치 [증명].
**4.2 3단계 (\(\alpha\ge1\)).** \(T_a\) 가 (R) 에서 쓰는 기울인 법칙과 같음을 2.4 에서 확인. 주의: 정밀도는 \(f\) 의 **기준 분산 \(v_a\) 대비**가 아니라 절대값 1 이다 (GOE 장의 비절단 분산 1). PROOF.md 서술과 일치 [증명].
**4.3 4단계와 보조정리.** (R), 3.1-3.3 을 합치면 \(|q|\le q_1\), 통계량 콤팩트, 주변 목표 근방에서 (\(l_a=W_1-m_aq\), \(l_1^2+l_2^2\ge2W_1^2-C|q||W_1|\))
\[
 F_0^{\rm mix}\le\tfrac12W_1^2+|q||w|+Cq^2+C|q|^{p-2}(1+Q)-\tfrac34(1-\eta)W_1^2+C|q||W_1|-\tfrac14kw^2
 \le-(\tfrac14-\tfrac34\eta-\epsilon)W_1^2-(\tfrac k4-\epsilon)w^2+C_\epsilon(q^2+|q|^{p-2}).
\]
(\(E(q)\le0\), \(J^{(f)}\ge\tfrac34\cdot\text{선형}+\tfrac14\cdot\text{곱}\) 은 두 하계의 볼록 결합, SKc:413-414.) \(p\ge4\) 이면 오차가 \(C_\epsilon q^2\): SKc:417-419 의 "\(F_0\le-k_0(W_1^2+w^2)+Cq^2\)" 의 혼합판 [증명, 2.4 조립은 개요].
\(p=3\) 이어도 오차 \(C|q|\) 라 "고정 공의 여집합에서 작은 \(|q|\) 에 고정 간격" (SKc:420-421) 은 성립한다. \(p=3\) 이 깨지는 곳은 이 단계가 아니라 작은 공의 4차 상계다.
\(Q\) 가 큰 영역: \(z\) 의 가우스 제곱 지수 모멘트로 고정 양의 2차 기울기가 임의로 큰 비용을 준다 (SKc:75-76 의 분산 절단과 같은 방식) [증명 개요].
주변 통계량이 목표에서 벗어난 경우: 단일 지수의 엄격 최대 (Lemma K0 의 유일성, PROOF.md 2.2-2.3 의 2차 하계) 와 \(Q_a\) 방향의 같은 성질이 필요. 앞의 둘은 [증명], \(Q_a\) 방향 (단일 률을 \((\bar h,r,v,Q)\) 로 넓힌 것의 비퇴화) 은 지수족 공분산 양정치로 [증명 개요].

## 5. 남은 것

1. 2.4 의 조립: SKc:381-404 의 특이 잔차 Gram, 4개 평균의 밀도 상계 (Fourier) 를 (F) 에 맞춰 다시 적기 [증명 개요]. \(z\) 는 독립 가우스라 새 어려움은 없다고 본다 [추정].
2. 단일 률의 \(Q_a\) 방향 비퇴화 [증명 개요].
3. 독립 검토 전. 검토 포인트: (Z) 의 \(G_q\), \(\ell_q\) 성분; 3.1 의 \(\partial_q\Gamma_{\rm GOE}(0)=w\); 2.1(b) 에서 \(z\) 를 고정한 조건부 균등성.

## 6. 파일 (이 폴더, 새로 만듦)

- `F0MIX.md` (이 문서)
- `check_gamma.py` → `check_gamma.log`: (a) SK 일반 Gram 식 대 같은 주변 표시식, (b) \(\partial_q\Gamma_{\rm GOE}(0)\) 대 \(w\), (c) (Z) 대 유한 \(n\) 정확 가능도비 (\(n=200,800\)).
  실행 `OMP_NUM_THREADS=1 <venv>/bin/python3 -B check_gamma.py` (수 초, numpy 만).
