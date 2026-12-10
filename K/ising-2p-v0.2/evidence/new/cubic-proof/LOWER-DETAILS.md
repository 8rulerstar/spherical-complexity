# LOWER-DETAILS: 정리 L 의 세 [증명 개요] 단계 풀어 쓰기

작성 2026-12-10. 대상: `LOWER.md` 5.3 (4변수 Fourier), 3.3 (단일 가중치), 3.1 의 \(W_1\) 조건화 (SKc:381-404).
약칭은 `LOWER.md` 0절과 같다. SKc = `spherical-complexity-fix/K/sk-stable-counts-v0.5/sections/cubic.tex`, Msp = `manuscript/ising-2p-v0.1/sections/spectral.tex`.

| 절 | 내용 | 라벨 |
|---|---|---|
| 1 | 4변수 행 Fourier 국소 밀도, 명시 상수 | [증명] (단, 중간 고리의 \(\eta\) 는 콤팩트성 상수, 존재만) |
| 2 | 단일 가중치 \(p_1=\Theta(1)e^{nA^{\rm mix}}\), \(S_g\) 항등식, 게이트 | [증명] (스펙트럼 프로파일 부분은 SKc:152-169, 93-150 [인용]) |
| 3 | \(W_1\) 조건화의 혼합판 | 혼합 고유 부분 [증명], GOE 붕괴 단계 자체는 SKc:381-404 [인용] |
| 4 | \(\Gamma_z/q^4\) 불일치 기록 | [수치만] |

## 1. 4변수 행의 Fourier 국소 밀도 [증명]

### 1.1 설정
- 사이트 \(i\) 의 행 \(X_i=(f_1,z_1,f_2,z_2)\in D:=\{\sqrt cf_1+z_1>b\}\times\{\sqrt cf_2+z_2>b\}\subset\mathbb R^4\). \(D\) 는 두 열린 반평면의 곱이라 열린 볼록 집합이다.
- 패리티 \(\epsilon_i=\sigma^1_i\sigma^2_i\in\{\pm1\}\), 블록 크기 \(n_\pm=n(1\pm q)/2\). \(|q|\le1/2\) 이면 \(n_\pm\ge n/4\) 이다. \(c_1:=1/4\).
- 기울인 사이트 법칙 \(p_{\theta,\epsilon}(x)=Z_{\theta,\epsilon}^{-1}\mathbf1_D(x)\exp(-\tfrac12x^{\mathsf T}P_{\theta,\epsilon}x+h_{\theta,\epsilon}\cdot x)\). 기울기 \(\theta\) 는 콤팩트 집합 \(\Theta_0\) 에 있다 (Chernoff 시행과 정합 기울기, `LOWER.md` 3.2 와 2절의 \(\gamma<1/2\), \(\beta<1/(2\xi_p'(1))\)). 다음 세 상수가 양수·유한이다 (연속성과 콤팩트성):
  \(\pi_0:=\inf_{\Theta_0}\lambda_{\min}(P)>0\), \(H:=\sup_{\Theta_0}|h|\), \(Z_{\min}:=\inf_{\Theta_0}Z>0\).
- 특징 (18개, `LOWER.md`:136 의 정정과 같음): 비부호 \(\phi^{u}=(f_a,z_a,f_a^2,z_a^2,f_az_a)_{a=1,2}\) (10), 부호 \(\epsilon\phi^{s}\), \(\phi^s=(f_1,z_1,f_2,z_2,f_1f_2,z_1z_2,f_1z_2,z_1f_2)\) (8). 아래 논증은 이 중 어떤 부분집합 \(d\le18\) 에도 그대로 쓰인다.
- 주파수 \(t=(u,s)\in\mathbb R^{10}\times\mathbb R^8\). 블록 \(\epsilon\) 의 위상은 \(P_{t,\epsilon}(x)=u\cdot\phi^u(x)+\epsilon\,s\cdot\phi^s(x)\) 이다.
  단항식 계수 벡터를 \(c_\epsilon(t)\) 라 쓴다. 선형부 \(\ell_\epsilon\in\mathbb R^4\), 2차 단항식 계수 \(a_\epsilon\in\mathbb R^{10}\), 대칭행렬 \(A_\epsilon\) (\(x^{\mathsf T}A_\epsilon x\) 가 2차부) 로 \(|c_\epsilon|^2=|\ell_\epsilon|^2+|a_\epsilon|^2\), \(\|A_\epsilon\|_F\le|a_\epsilon|\le\sqrt2\|A_\epsilon\|_F\).

### 1.2 단위 구 위의 블록 하계 (명시 상수 1)
선형부의 \(f_a,z_a\) 계수는 \(u_{\rm lin}+\epsilon s_{\rm lin}\), 2차부의 \(f_a^2,z_a^2,f_az_a\) 계수는 \(u_{\rm quad}\) (두 블록 공통), 교차 \(f_1f_2,\dots\) 계수는 \(\epsilon s_{\rm cross}\) 다. 따라서
\(|c_+|^2+|c_-|^2=2|u_{\rm lin}|^2+2|s_{\rm lin}|^2+2|u_{\rm quad}|^2+2|s_{\rm cross}|^2=2|t|^2\),
즉 \(\max_\epsilon|c_\epsilon(t)|\ge|t|\). SKc:237-238 의 "invertibility of the combined linear change" 의 상수가 여기서는 정확히 1 이다 [증명].

### 1.3 콤팩트 고리 \(r_0\le|t|\le R_1\) [증명, 상수는 존재만]
\(|c_\epsilon(t)|>0\) 인 블록에서 \(P_{t,\epsilon}\) 은 상수가 아닌 다항식이다 (특징들이 상수를 법으로 일차독립인 서로 다른 단항식). 상수가 아닌 다항식은 열린 집합 \(D\) 위에서 위상이 상수일 수 없으므로 \(|\mathbb E_{\theta,\epsilon}e^{iP_{t,\epsilon}}|<1\) 이다. \((t,\theta)\) 에 대한 연속성과 콤팩트성으로
\(\eta:=\sup\{\min_\epsilon|\varphi_{\theta,\epsilon}(t)|:\ r_0\le|t|\le R_1,\theta\in\Theta_0\}<1\)
(여기서 1.2 의 좋은 블록을 고른다). \(\eta\) 는 명시하지 않는다. 이것은 SKc:238-240 과 같은 수준이고, 국소 밀도의 \((1+o(1))\) 에만 들어가므로 명시가 필요 없다.

### 1.4 큰 주파수 \(R=|t|\ge R_1\) (명시 상수)
좋은 블록 \(\epsilon\) (\(|c_\epsilon|\ge R\)) 을 고정하고 \(\psi=p_{\theta,\epsilon}\) 이라 쓴다. 포락 상수
\(E_{\rm env}:=\sup_{\Theta_0,\,|e|=1}\int_{e^\perp}\sup_{s\in\mathbb R}\psi(y+se)\,dy\le Z_{\min}^{-1}(2\pi/\pi_0)^{3/2}e^{H^2/(2\pi_0)}\)
(근거: \(-\tfrac12x^{\mathsf T}Px+h\cdot x\le-\tfrac{\pi_0}2|x|^2+h\cdot x=-\tfrac{\pi_0}2|x-h/\pi_0|^2+\tfrac{|h|^2}{2\pi_0}\) 를 직접 완성제곱한다. \(s\) 에 대한 sup 를 잡은 뒤 가로 3차원 가우스 적분이 \((2\pi/\pi_0)^{3/2}\) 를 준다. 값은 이전 판과 같다.)
- **경우 Q: \(|a_\epsilon|\ge R^{1/2}\).** \(\|A\|_{\rm op}\ge\|A\|_F/2\ge R^{1/2}/(2\sqrt2)\) (4차원). 주 고유벡터 \(e\) 방향 직선 위에서 위상의 2계 도함수 크기는 \(\mu=2|\lambda|\ge R^{1/2}/\sqrt2\) 로 상수다. 직선과 \(D\) 의 교집합은 구간이다 (볼록). 그 위에서 \(\psi\) 는 가우스 꼴이라 단봉이고 변동 \(\le2\sup\psi\).
  van der Corput 2계 판 (상수 8): \(|\int e^{iP}\psi\,ds|\le8\mu^{-1/2}(\sup\psi+V(\psi))\le24\cdot2^{1/4}R^{-1/4}\sup_s\psi\).
  가로 방향 적분으로 \(|\varphi_\epsilon(t)|\le29\,E_{\rm env}R^{-1/4}\).
- **경우 L: \(|a_\epsilon|<R^{1/2}\).** \(R\ge2\) 이면 \(|\ell|\ge(R^2-R)^{1/2}\ge R/\sqrt2\) 이고 어떤 좌표 \(j\) 에서 \(|\ell_j|\ge R/(2\sqrt2)\).
  상자 \(B_R=\{|x_k|\le R^{1/8}\}\) 위에서 \(|\partial_j(x^{\mathsf T}Ax)|\le2\|A\|_F|x|\le4R^{5/8}\) 이다. \(R\ge4096\) 이면 이것이 \(\le R/(4\sqrt2)\) 이므로 \(|\partial_jP|\ge\mu_L:=R/(4\sqrt2)\) 이다.
  \(\partial_jP\) 는 \(x_j\) 의 일차식이라 좌표선 위에서 단조이다. \(B_R\cap D\) 와 좌표선의 교집합은 구간이다. 부분적분 한 번 (경계 \(2\sup\psi\), \(V(\psi)\le2\sup\psi\), \(1/\partial_jP\) 의 변동 \(\le1/\mu_L\)) 으로 \(|\int|\le5\sup\psi/\mu_L\).
  상자 밖 질량은 \(\le C_E e^{-\pi_0R^{1/4}/4}\), \(C_E:=4\cdot2\,Z_{\min}^{-1}(4\pi/\pi_0)^2e^{H^2/\pi_0}\) (좌표별 가우스 꼬리, 보수적).
  합하면 \(|\varphi_\epsilon(t)|\le29E_{\rm env}R^{-1}+C_Ee^{-\pi_0R^{1/4}/4}\).
- **결론.** \(C_1:=29E_{\rm env}+\sup_{R\ge1}R^{1/4}C_Ee^{-\pi_0R^{1/4}/4}\) 로 두고 \(R_1:=\max(4096,(2C_1)^4)\) 이면, \(|t|\ge R_1\) 에서 \(|\varphi_\epsilon(t)|\le C_1|t|^{-1/4}\le\tfrac12\).
  그러므로 \(\bigl|\prod_i\varphi_{\epsilon_i}(t)\bigr|\le(C_1|t|^{-1/4})^{c_1n}\) 이고, \(c_1n/4>d+1\) 이면 \(\int_{|t|\ge R_1}\le C_d\,2^{-c_1n+4(d+1)}R_1^{d}\) 로 지수적으로 작다.

### 1.5 원점 근방과 국소 극한 [증명]
- \(K''_\theta=\pi_+\mathrm{Cov}_{\theta,+}(\phi_+)+\pi_-\mathrm{Cov}_{\theta,-}(\phi_-)\) (\(\phi_\epsilon=(\phi^u,\epsilon\phi^s)\)). \(t\ne0\) 이면 1.2 의 좋은 블록에서 \(t\cdot\phi_\epsilon\) 이 상수가 아닌 다항식이므로 분산이 양수다. 그러므로 \(K''\succ0\), 콤팩트성으로 \(\lambda_K:=\inf_{\Theta_0}\lambda_{\min}(K'')>0\).
- \(\kappa_3:=\sup_{\Theta_0}\max_\epsilon\mathbb E|\phi_\epsilon-\mathbb E\phi_\epsilon|^3<\infty\) (가우스 꼬리). 누율 생성함수의 Taylor 나머지로 \(|t|\le r_0:=\lambda_K/(4C_3\kappa_3)\) 에서
  \(\bigl|\log\prod_i\varphi_{\epsilon_i}(t)e^{-it\cdot n\bar\mu}+\tfrac n2t^{\mathsf T}K''t\bigr|\le C_3\kappa_3n|t|^3\le\tfrac n4t^{\mathsf T}K''t\)
  (\(C_3\) 은 절대 상수). 그러므로 피적분함수는 \(e^{-nt^{\mathsf T}K''t/4}\) 로 지배된다.
- \(t=\tau/\sqrt n\) 로 바꾸고 우세 수렴을 쓰면, 평균 \(\bar Y=n^{-1}\sum\phi_{\epsilon_i}(X_i)\) 의 밀도가 그 평균에서
  \((n/2\pi)^{d/2}\det(K''_\theta)^{-1/2}(1+o(1))\) 이고, \(o(1)\) 은 \(\theta\in\Theta_0\), \(|q|\le1/2\) 에 균일하다.
  1.3 의 고리 기여는 \(\le\mathrm{vol}(B_{R_1})\eta^{c_1n}\) 이다.
- **다항 상계 (\(W_1\) 용).** 같은 세 영역 분할로, 임의의 점 \(y\) 에서 \(\mathrm{dens}_{\bar Y}(y)\le C\,n^{d/2}\) (상수는 \(\Theta_0\) 에 균일). 선형 특징만일 때 (예: 3절의 네 평균) 1.4 의 경우 Q 가 생기지 않으므로 같은 상계가 더 쉽게 나온다.

**SK 와의 차이.** 차원 2→4, 지지 (반직선 곱 → 반평면 곱), 특징 7→18. 쓰인 성질은 (i) 지지의 볼록성, (ii) 특징의 다항식 독립, (iii) 기울기 정밀도의 균일 하계 \(\pi_0\) 셋뿐이고 모두 성립한다.
**남은 것:** 없음 (\(\eta\), \(C_3\) 는 존재만 쓰는 상수).
**z 의 평균 수준 항 (재검토 반영 2026-12-10).** \(\mathsf R\) 의 \(z^a\) 는 \(z^a=\zeta_a\sigma^a+w^a\) (\(w^a\) iid \(N(0,\xi_p'(1))\), \(\zeta_a\sim N(0,\xi_p''(1)/n)\), E4 공분산 F0:28) 로 쓸 수 있다. \(\zeta\) 를 고정하거나 \(|\zeta|\le1\) 에서 sup 를 잡으면 안 된다: 반평면이 \(O(1)\) 이동하고 기울기 정규화가 \(n a\zeta\) 만큼 바뀌어, \(\zeta\) 적분에서 률 \(O(1)\), 즉 지수 \(O(n)\) (\(e^{na^2\xi_p''/2}\) 꼴) 를 잃는다. \(\Gamma_z\) 는 실제 법칙 대 \(\mathsf R\) 의 비라 \(\mathsf R\) 자신의 \(\zeta\) 비용을 담지 않는다. 대신 2.2 의 2단계처럼 \(s\) 의 성분인 \(\bar z^a\) (복제 \(a\) 자신의 스핀 방향 평균, F0:27) 를 점 조건화한다. 그러면 \(z^a-\bar z^a\sigma^a=w^a-\bar w^a\sigma^a\) 가 \(\bar z^a\) 와 독립이므로 \(z^a\mid\bar z^a=\mu_a\) 는 \(w^a\mid\bar w^a=\mu_a\) 와 같은 법칙이고 \(\zeta\) 는 정확히 사라진다. 조건부 법칙은 iid 행 \(N(\mu_a\sigma^a_i,\xi_p'(1))\) 을 선형 통계량 \(\bar w^a\) 하나로 조건화한 것이므로, 2.2 의 3단계와 같은 비율 표현 (분자: \(\bar w^a\) 를 특징에 더한 iid 행의 국소 밀도, 분모: 정확한 가우스 밀도 \((n/2\pi\xi_p'(1))^{1/2}\)) 으로 1.4-1.5 가 그대로 적용된다 [증명].

## 2. 단일 가중치와 \(S_g\) 항등식 [증명, 스펙트럼 부분은 인용]

### 2.1 게이트와 가중치 (정의)
단일 스핀 (게이지 \(\sigma=\mathbf1\)) 의 행 \((f_i,z_i)\), \(f\) 는 GOE 장 \(h\), \(y=\sqrt cf+z\), 절단 \(\mathcal C=\{y_i\ge b\ \forall i\}\).
- 게이트 통계량: 스펙트럼 프로파일이 정하는 \((m,v)=(\bar f,\overline{(f-\bar f)^2})\) (SKc:162-169 [인용]), 에너지 창의 \(\mu=\bar z\), 그리고 창 통계량 \(Q=\overline{z^2}\), \(P=\overline{fz}\) (검토 반영: `LOWER.md`:76 에 \(Q\) 추가).
- \(Q\), \(P\) 의 창 중심은 아래 2.2 의 \(T\) 아래 평균 \(Q^*=\mathbb E_Tz^2\) (보조정리 N 의 \(Q^*\)), \(P^*=\mathbb E_Tfz\) 로 잡는다.
- \(p_1(m,v,\mu):=\mathbb P(\mathcal C\cap\{Q\in\mathcal W_Q,P\in\mathcal W_P\}\mid\text{스펙트럼 좌표},\bar f=m,\mathrm{var}f=v,\bar z=\mu)\) 를 **실제 점 \((m,v,\mu)\) 에서의 정확한 조건부 확률**로 정의한다 (SKc:172-174 의 \(p_1(m_i,v_i)\) 와 같은 방식).
- 가중치 \(\omega=W\,W_z\,\mathbf1_{\rm gate}\mathbf1_{\mathcal C}\mathbf1\{Q\in\mathcal W_Q,P\in\mathcal W_P\}/p_1\). \(W\) 는 SKc:160-169 의 스펙트럼 밀도비, \(W_z\) 는 \(\bar z\sim N(0,\sigma_{\bar z}^2/n)\) 를 \(N(\mu^*,\sigma_{\bar z}^2/n)\) 로 바꾸는 가우스 밀도비 (\(\sigma_{\bar z}^2=\xi_p'(1)+\xi_p''(1)=(1-c)p^2/2\)).
- **기대값.** \(z\perp A\) 이므로 정의에 의해 \(\mathbb E[\omega\mid\text{스펙트럼},\bar z]=WW_z\mathbf1_{\rm gate}\) 이고, \(\mathbb E\omega=1-o(1)\) 은 SK 의 스펙트럼 부분 (SKc:162-168) 과 \(\bar z\) 창의 가우스 사실에서 나온다 [증명].

### 2.2 \(p_1=\Theta(1)e^{nA^{\rm mix}}\) [증명, 1절 사용]
1. **\(f\) 의 표현.** 스펙트럼 좌표를 주면 장의 잔차 방향은 \(u^\perp\) 에서 균일하다 (SKc:171-172, 불변성). 따라서 \(f\) 의 법칙은 iid \(N(m,v)\) 행을 \((\bar f,\overline{f^2})=(m,m^2+v)\) 로 조건화한 것과 같다.
2. **\(z\) 의 표현.** \(z=\zeta\mathbf1+w\) (\(w\) iid \(N(0,\xi_p'(1))\), \(\zeta\sim N(0,\xi_p''(1)/n)\) 독립) 이다. \(\bar z=\zeta+\bar w\) 와 \(z-\bar z\mathbf1=w-\bar w\mathbf1\) 은 독립이다. 그러므로 \(z\mid\bar z=\mu\) 의 법칙은 \(w\mid\bar w=\mu\) 의 법칙과 같다. 평균 수준 항은 조건화로 정확히 사라진다 (F0:83 의 상쇄를 점 조건화로 정확히 한 것).
3. **비율 표현.** 행 \((f_i,w_i)\) 가 iid \(G=N(m,v)\otimes N(\mu,\xi_p'(1))\) 일 때 (가우스 모수족에서 충분통계량 조건부 법칙은 기저 평균과 무관), \(Y=(f,f^2,w)\), \(y^*=(m,m^2+v,\mu)\) 로
   \(p_1=\mathbb P_G(E,\bar Y\in dy^*)/\mathbb P_G(\bar Y\in dy^*)\), \(E=\mathcal C\cap\{\text{창}\}\).
4. **기울기.** \(T\propto G\,e^{\theta\cdot Y}\mathbf1\{\sqrt cf+w\ge b\}\) 에서 \(\mathbb E_TY=y^*\) 인 \(\theta\) 는 지수족의 기울기 사상이 미분동형이라 유일하고 \((m,v,\mu)\) 에 대해 해석적이다 (보조정리 N 증명 1단계와 같은 사실). 그러면
   \(\mathbb P_G(E,\bar Y\in dy^*)=e^{-nD(T\|G)}\,\mathbb P_T(\text{창},\bar Y\in dy^*)\).
5. **분자의 국소 밀도.** 1절을 한 블록, 2변수 행 \((f,w)\), 지지 반평면, 특징 \((f,f^2,w,w^2,fw)\) (\(d=5\)) 로 쓴다.
   - \(\bar Y\) 의 \(T\) 아래 밀도는 \(y^*\) 에서 \((n/2\pi)^{3/2}\det K_T^{-1/2}(1+o(1))\).
   - 창의 여사건: Chernoff 기울기로 \((Q,P)\) 를 창 밖으로 미는 비용 \(\ge c_W>0\) (창 중심이 \(T\) 평균. \(Q\) 쪽은 보조정리 N 의 2차 하계. \(P\) 쪽은 보조정리 N 이 다루지 않으므로 같은 지수족 논증을 \(fz\) 통계량에 적용한다: 다항식 \(1,f,f^2,w,w^2,fw\) 가 반평면 위에서 일차독립이라 확장족의 헤시안이 \(\mathrm{Cov}^{-1}\succ0\) 이고, \(\beta_P=0\) 이 임계점이다 [증명]). 기울인 5특징 밀도는 1.5 의 다항 상계를 따른다. 그러므로 \(\mathbb P_T(\text{창}^c,\bar Y\in dy^*)/dy\le Cn^{5/2}e^{-c_Wn}\).
   - 따라서 \(\mathbb P_T(\text{창},\bar Y\in dy^*)/dy=(n/2\pi)^{3/2}\det K_T^{-1/2}(1+o(1))\).
6. **분모.** \(G\) 아래 \(\bar Y\) 는 \(y^*\) 가 평균이고 밀도는 정확한 가우스·카이제곱 꼴로 \((n/2\pi)^{3/2}\det K_G^{-1/2}(1+o(1))\).
7. 합치면 \(p_1=(\det K_G/\det K_T)^{1/2}(1+o(1))\,e^{nA^{\rm mix}}\), \(A^{\rm mix}:=-D(T\|G)\). 비 \(\det K_G/\det K_T\) 는 \((m,v,\mu)\) 의 콤팩트 근방에서 0 과 \(\infty\) 에서 떨어져 있으므로 \(\Theta(1)\) 이고, \(o(1)\) 은 국소 균일하다 ∎.
   SK 판 \(A_1=h(T_1)-\tfrac12\log(2\pi ev)=-D(T_1\|N(m,v))\) (SKc:176-177) 과 같은 꼴이다.

### 2.3 \(S_g\) 항등식 [증명]
**주장.** 모든 \(b\) 와 \((m,v)\), \(\mu=r_e(m)-\sqrt cm\) 에 대해
\[
\log2+A^{\rm mix}(m,v,\mu)-C(m,v)-\frac{\mu^2}{2\sigma_{\bar z}^2}=\log2+\Phi_{e,b}(m,v),\qquad C(m,v)=\frac{m^2}4+\frac{v-1-\log v}2\ \ (\text{SKc:102}).
\]
특히 \((m,v)=(\bar h^*,V_y)\) 에서 우변은 \(\Sigma_b(e)\) 다 (보조정리 K0, Msp:45-53).

*증명.*
1. \((g,z)\) 좌표에서 \(\rho=N(0,C)\) 는 \(N(0,1)\otimes N(0,\xi_p'(1))\) 이다 (\(\xi'(1)=c+\xi_p'(1)\), Msp:19). 같은 좌표에서 \(B\) 는 \(\mathrm{diag}(1,\xi''(1)-c)=\mathrm{diag}(1,\xi_p''(1))\) 이므로 \(C+B=\mathrm{diag}(2,\sigma_{\bar z}^2)\) 다. 검산: \(\det(C+B)=2\cdot(1-c)p^2/2=(1-c)p^2\), Msp:21 과 일치.
2. 그러므로 Msp:29 의 \(Q(\bar h,r)=\tfrac12\bar w^{\mathsf T}(C^{-1}-(C+B)^{-1})\bar w=\frac{m^2}4+\frac{\mu^2}2\Bigl(\frac1{\xi_p'(1)}-\frac1{\sigma_{\bar z}^2}\Bigr)\).
3. 2.2 의 \(T\) 는 \(\rho\) 를 \((g,g^2,z)\) 로 기울이고 \(y\ge b\) 로 자른 것이다. \(\lambda y=\lambda\sqrt cg+\lambda z\) 이므로 이것은 \(K_b\) 의 지수족 \((g,y,g^2)\) (Msp:25) 과 같은 족이고, 제약 \(\mathbb E g=m\), \(\mathbb E g^2=m^2+v\), \(\mathbb E y=\sqrt cm+\mu=r\) 도 같다. 그러므로 \(T\) 는 \(K_b(m,r,v)\) 의 I-사영이고 \(K_b=D(T\|\rho)\).
4. 연쇄 법칙: \(D(T\|\rho)=D(T\|G)+\mathbb E_T\log\frac{dG}{d\rho}\). 직접 계산하면
   \(\mathbb E_T\log\frac{N(m,v)}{N(0,1)}(g)=\frac{m^2+v-1-\log v}2\), \(\mathbb E_T\log\frac{N(\mu,\xi_p')}{N(0,\xi_p')}(z)=\frac{\mu^2}{2\xi_p'(1)}\).
   따라서 \(A^{\rm mix}=-K_b+\frac{m^2+v-1-\log v}2+\frac{\mu^2}{2\xi_p'(1)}\).
5. 좌변 \(=\log2-K_b+\frac{m^2}4+\frac{\mu^2}2(\frac1{\xi_p'}-\frac1{\sigma_{\bar z}^2})=\log2+Q-K_b=\log2+\Phi_{e,b}(m,v)\) ∎.

**쓰임.** 가중치는 지지 위에서 \(\omega\le\exp(n[\log2-S_g+o_{\rm gate}(1)+o_n(1)])\), \(S_g:=\log2+A^{\rm mix}-I(g\rho)-\mu^{*2}/(2\sigma_{\bar z}^2)\) 이다 (\(n^{-1}\log W_z\to\mu^{*2}/(2\sigma_{\bar z}^2)\)).
SK 테이퍼 (SKc:146, \(I(g\rho)\le C(m,V)+F(s)+C\kappa s^3+O(s^4)\)) 를 \(m=\bar h^*\), \(V=V_y\), \(k=2-\bar h^*\) 로 쓰면 위 항등식으로 \(S_g\ge\Sigma-F(s)-C\kappa s^3-O(s^4)\) 이다.
스펙트럼 프로파일 부분은 GOE 만의 계산이라 SKc:93-150 [인용] 이고, 혼합에서 바뀌는 것은 \((m,V,k)\) 값뿐이다 (Msp:34-39 의 \(f(u_c(v,2-\bar h))\) 가 SK 와 같은 각 비용이라는 원고 서술).

### 2.4 \(f\cdot z\) 교차 게이트와 \(Q\) 게이트가 하는 일 [증명]
쌍 비율에서 복제별 \(T_a/G_a\) 로그 밀도비는 사이트별로 \(f,z,f^2,z^2,fz\) 의 2차식이다 (`LOWER.md`:144). 합하면 \(n\) 곱하기 \((\bar f,\bar z,\overline{f^2},Q,P)\) 의 일차식이다.
게이트가 이 다섯을 모두 목표의 \(o_{\rm gate}(1)\) 안에 묶으므로 로그비는 \(n[\text{목표값}+o_{\rm gate}(1)]\) 이다 (SKc:208-209 의 대응). \(P\) 나 \(Q\) 가 빠지면 이 일차식의 해당 계수가 0 이 아닌 한 \(o_{\rm gate}\) 로 줄지 않는다. 계수가 0 인지는 확인하지 않았다 (필요 없음: 게이트에 넣으면 끝).
\(P,Q\) 창은 \(p_1\) 의 사건 안에 들어 있으므로 2.1 의 기대값 \(1-o(1)\) 을 해치지 않는다.

**남은 것.** (a) 스펙트럼 게이트 부분 (SKc:152-169) 은 인용이다. (b) \(W_z\) 와 에너지 창의 결합: 에너지가 \(\bar y\) 를 고정하고 \(\bar h=m\) 이 게이트에 있으므로 \(\bar z\) 창 = 에너지 창 (Msp:13-14) 이다 [증명]. 그 밖에 빈칸 없음.

## 3. \(W_1\) 조건화 (SKc:381-404) 의 혼합판

### 3.1 SK 단계의 요약 [인용, SKc:381-404]
(i) 잔차 \((n-2)\) 좌표에서 공분산 \(V_0\to G_0\) 의 밀도 변화 로그가 \((n-2)\log(\det V_0/\det G_0)/2-n\,\mathrm{tr}[(G_0^{-1}-V_0^{-1})S]/2\) 이다.
(ii) 위 두 스핀 좌표를 분리한다. 기준에서는 네 위 좌표가 비특이 4차원 가우스, GOE 에서는 세 좌표 (대칭 압축 블록) 다. 대칭 목표마다 기준의 행 표지 부분밀도를 그 가우스 밀도로 나누고 실제 3좌표 밀도를 곱한다.
(iii) 위 좌표와 네 부호 블록 평균 사이 선형 사상의 조건수가 작은 \(|q|\) 에서 유계다.
(iv) 잔차 2차 좌표 셋은 작은 상자에 두고 \(S\) 의 매끄러운 밀도비를 쓴다.
(v) Chernoff 기울기 아래 네 평균의 밀도가 Fourier 역변환으로 다항 유계다.
결론: \(\det S\) 로 나누지 않고 같은 trace 상계를 얻는다.

### 3.2 혼합판에서 확인할 것과 확인 [증명]
1. **(F) 의 정확성.** 실제 법칙은 \(f\)(GOE) \(\perp z\)(\(H_p\)), \(\mathsf R\) 도 \(f\perp z\) 다. 결합 밀도비는 \([f\text{ 의 GOE/기준 비}]\times LR_z(s)\) 로 정확히 곱으로 갈린다. 앞 인자는 SK 와 **같은 함수** \(\mathfrak r\) (Gram 통계량만의 함수) 다. \(\mathbf1_{\mathcal C}\) 는 \((f,z)\) 를 묶지만 피적분함수 안의 지시함수일 뿐이다. 그러므로 (ii) 의 "나누고 곱하기" 는 \(\mathfrak r\) 에만 작용하고, 혼합에서 바뀌는 것은 행 표지 뿐이다.
   행 표지는 SK 의 \(\mathbf1\{f_i\ge b\}\) 에서 \((\mathbf1\{\sqrt cf^a_i+z^a_i\ge b\},z^a_i)_{a=1,2}\) 로 바뀐다. 표지는 \(A\) 와 독립이다.
2. **(iii)** 은 \(\sigma^1,\sigma^2\) 만의 사실이라 그대로다.
3. **(iv)** 는 \(\mathfrak r\) 의 \(S\) 의존만 쓰므로 그대로다.
4. **(v) 의 혼합판.** 필요한 것은 기준 행 표지 부분밀도에서 네 \(f\) 평균 (선형 특징) 의 밀도가, 콤팩트 Chernoff 기울기와 대칭 위 목표에서 \(\le Cn^{2}\) 라는 것이다.
   - (폐기, 아래 항목으로 대체) \(\zeta=(\zeta_1,\zeta_2)\) (1.5 끝) 를 고정하면 행 \((f_1,z_1,f_2,z_2)\) 가 블록별 iid 이고 지지가 반평면 곱이다. 1.5 의 다항 상계 (\(d=4\), 선형 특징만) 가 \(\theta\), \(|\zeta|\le1\) 에 균일하게 성립한다.
   - **(재검토 반영)** \(\zeta\) 에 대한 sup 는 쓰지 않는다 (1.5 끝의 이유). \(\bar z^a\) 는 \(s\) 의 성분이므로 \(B'\) 안에서 \(\bar z^a\) 값으로 분해하고 각 점에서 조건화한다. 그러면 행은 1.5 끝의 비율 표현으로 iid 행 문제가 되고, 다항 상계는 선형 특징 6개 (네 \(f\) 평균 + \(\bar w^1,\bar w^2\)) 로 쓴다. \(\mathsf R\) 아래 \(\bar z^a\) 의 밀도 \(N(0,\sigma_{\bar z}^2/n)\) 는 명시 가우스이고, 같은 인자가 단일 정규화 (2.1 의 \(W_z\), 2.3) 에 그대로 있어 지수 수준에서 맞춰진다 (F0:83 의 상쇄를 점 조건화로 정확히 한 것). 전인자는 복제당 \(n^{1/2}\) 꼴로 다항이다.
5. **\(LR_z\) 의 위치.** \(LR_z\) 는 \(s\)-상자 \(B'\) 위에서 상수배 \(e^{n(\Gamma_z(s_0)+\omega(\delta))}\) 로 먼저 꺼낸다 (`LOWER.md` 3.1). 그 뒤의 적분은 \(\mathfrak r\cdot\mathbf1_{\mathcal C}\mathbf1_B\mathbf1_{B'}\) 를 \(\mathsf R\) 로 적분한 것이고, 여기에 (i)-(v) 가 행 표지만 바꿔 적용된다.
6. **결론.** \(\mathbb P_{\rm act}(\mathcal C,\mathcal G\in B,s\in B')\le\mathrm{poly}(n)\,e^{n(\Gamma_z(s_0)+\omega(\delta))}\exp(-n[\text{같은 trace 상계 with }J_T^{\rm mix}])\). \(J_T^{\rm mix}\) 는 18특징의 유한 Chernoff 시행으로 정의된다 (`LOWER.md` 3.2).

### 3.3 남은 것 (정확히)
- **SK 단계 자체.** SKc:381-404 는 SK 원고에서도 문단 수준 서술이다. 혼합판의 위 확인은 "SK 단계가 맞다면 혼합에도 맞다" 이다. SK 단계 (ii) 의 붕괴 (4좌표 기준 밀도 → 3좌표 GOE 밀도의 교체) 를 식으로 다시 쓰는 일은 하지 않았다. 이것은 SK 원고의 몫이며, 그 전까지 이 항목은 [인용] 이다.
- **큰 \(Q\) 꼬리 (검토자 미확인, 열린 항목).** 5번에서 \(LR_z\) 를 상자 위에서 꺼내려면 \(s\) 가 콤팩트여야 한다. 콤팩트 밖에서 \(\Gamma_z\le C|q|^{p-2}(1+Q_1+Q_2)\) (F0 3.2) 이고, \(Q_a\) 의 \(T\) 아래 비용은 \(Q_a\) 에 대해 선형 이상으로 자라므로 (지수족 꼬리, 기울기 \(\beta<1/(2\xi_p'(1))\)) 작은 \(|q|\) 에서 흡수될 것으로 보인다. 다만 공 밖 큰 \(|q|\) (\(q_1\le|q|\)) 에서 상수 비교는 적지 않았다 [미확인].

## 4. \(\Gamma_z/q^4\) 불일치 기록 [수치만]
- `lower/check_gz_order.log`:1 은 \((c,p)=(0.9,4)\): \(q=3\cdot10^{-3}\) 에서 \(0.79997\).
- 같은 로그 :2 는 \((0.8,4)\): \(0.39999\).
- 두 값 모두 맞다. 내 이전 보고의 "\(\approx0.80\) at \((0.9,4)\)" 는 :1 이고, 조정자가 본 0.40 은 :2 의 \((0.8,4)\) 다.
- 두 값 모두 예시 입력 \(\mu=0.8\), \(Q^*-\mu^2=0.15\) 에서 계산한 것이다. 실제 \((0.9,4)\) 목표값에서의 계수는 아니다.
- 검토자의 조밀 공분산 재계산 (`review/lower/gz_dense.py`, 예시 \(\mu=(0.5,1.1)\), \(V=(0.3,0.2)\)) 은 \((0.7,4)\) 에서 0.229 를 준다 (조밀 계산은 이 점 하나). \((0.9,4)\) 의 0.800 은 검토자가 해석적 \(L_1/L_2\) 식으로 재현한 것이고 조밀 계산이 아니다. 나는 재실행하지 않았다 (실행 시점 프로세스 수 7, 상한에 걸림).
- 증명에는 계수의 유한성만 쓰인다 (Z4, `LOWER.md`:87-111). 절대값은 결론에 영향이 없다.
