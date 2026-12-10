# Ising 2+p 3차 결손: 상계 쪽 증명과 하계 쪽 이식 점검 (2026-12-10)

표시: [증명] 이 문서 안에서 논증 완료(초안, 독립 검토 전), [증명 개요] 구조와 핵심 단계만, [인용] 다른 문서의 결과(그 문서의 상태를 따름),
[수치만] 부동소수 값(구간 인증 아님), [인증] 구간 인증 결과의 인용, [미유도] 아직 적지 않음, [추정] 근거 없는 판단.
사람 검토 없음. 이 문서의 어떤 단계도 독립 검토 전이다.

줄 인용 약칭 (모두 읽기만 함):
- `M=../manuscript/ising-2p-v0.1/sections/` (`Msp=M/spectral.tex`, `Man=M/annealed.tex`)
- `P1=../spectral/PROOF.md`, `PV2=../spectral/PROOF-v2.md`, `CD=../quenched-above/CUBIC-DEFICIT.md`, `TT=../theorem-T/THEOREM-T.md`
  (원고 안 `evidence/` 사본과는 절대경로 표기 두세 줄만 다르고 줄 번호는 같음, `diff` 로 확인)
- `SKc=<spherical-complexity>/K/sk-stable-counts-v0.5/sections/cubic.tex`

기호: \(0<c<1\), \(p\ge3\), \(b=0\) (아래 1절은 \(b\ge0\) 그대로 성립), \(a=\sqrt c(p-2)/(2p)\), \(r_e(\bar h)=p(e-a\bar h)\) (Msp:31, PV2:52),
\(F_e(r)=J((r-b)/\sqrt{\xi'(1)})-\tfrac12(e,r)M^{-1}(e,r)^{\mathsf T}\) (\(r\le b\)이면 \(-\infty\)), Man:85-91.
\(r^*(e)=\arg\max F_e\), \(\bar h^*=(e-r^*/p)/a\), \(v^*=V_y(r^*)\), \(k(e)=2-\bar h^*\), \(D(e)=\bar h^*+v^*-2\) (Man:114-118, PV2:60).
\(f(u)=\tfrac12(\log(1+u)-u+u^2/2)\), \(u_c(v,k)=\max(0,\min(1,v/k-1))\) (Msp:34-36, 규약 P1:59-61). \(u^*(e):=D(e)/k(e)\), \(d=e-E_t\).

## 0. 결론

1. **후보 정리 cj:cubic 의 1번(상계 쪽)은 [증명] 으로 올릴 수 있다** (2절, 정리 C1). 가정: Theorem upper (Msp:74-107, [인용, StProof]) 와 \(\Sigma_0(E_t)>0\).
   홀수 \(p\) 포함 모든 \(p\ge3\). 원고가 빠졌다고 적은 "SKc:86-91 국소 Legendre 논증의 혼합판" (Msp:158-160) 을 다른 방식으로 채웠다:
   \(\bar h\) 방향 곡률이 **전역 상수** \(1/(2(1-c))\) 이상임을 보이고(보조정리 A), \(v\) 방향은 지수족 Legendre 변환의 국소 2차 하계(보조정리 B)로 처리한다.
   부산물: \(E_t\) 근방에서 \(|\Sigma-U-f(u^*_+)|\le C(u^*_+)^4\) (명제 C), 즉 \(\Sigma-U=K d^3+O(d^4)\).
2. **2번(하계 쪽, 짝수 \(p\ge4\))은 [증명 개요] 그대로다.** 이식 단계표는 3절. 막힌 곳은 CD:122-128 의 진단과 같다: 공 밖 원시 상계 \(F_0\) 의 혼합판.
   이번에 그 안의 **\(q=0\) 엄격 부등식**은 Brascamp-Lieb 로 SK 보다 여유 있게 성립함을 보였다(정밀도 \(\alpha\ge1\) 대 SK 의 \(0.8\), 필요 \(>2/3\)) [증명, 표현식 가정 아래].
   4절 F0-mix 는 `F0MIX.md` (2026-12-10 추가) 에서 표현식 (세 인자 분해, \(H_p\) 가능도비 닫힌 꼴) 과 \(q\) 정칙성을 적어 핵심 부등식까지 [증명] 으로 올렸다.
   남은 것은 큰 편차 조립 세부 (SK 인용, [증명 개요]), 국소 밀도(Fourier) 재작성, 독립 검토다.
   **갱신 (2026-12-10, `LOWER.md`).** 하계 쪽을 정리 L (LOWER.md 6절, [증명 개요]) 로 정리했다. 가설은 (H1) \(\Sigma_0(E_t)>0\), (H2) \(E_t\) 위 \(D_0>0\), (H3) \(E_t\) 의 쌍 조건이다.
   혼합 고유 부분은 [증명] 으로 올렸다: 보조정리 N (\(Q_a\) 비퇴화), Z4 (\(H_p\) 기여 \(O(q^4)\)), \(LR_z\) 떼어내기, \(J^{\rm mix}\) 대칭의 적용 범위.
   (H1)-(H3) 은 \(p=4\), \(c\in[9/16,1)\) 에서 [인증] 이다. 짝성은 4차 대칭이 아니라 Z4 와 \(q<0\) 처리에만 쓰인다 (LOWER.md 5.2).
3. 작은 부산물 [증명]: \(E_t\) 에서 스펙트럼 단면 조건 \(|r_{sp}|<1\) 이 모든 \((c,p)\) 에서 성립 (\(r_{sp}=1-V_y\in(0,c/\xi'(1))\)). CD:100 은 \((0.9,4)\) 수치만이었다.

## 1. SK 증명의 구조 (SKc 줄로 확인)

정리 th:sk-cubic (SKc:12-22) 는 \(\underline s,\overline s\) 둘 다에 대해 \((\Sigma-s_0)/\delta^3\to D'(e_c)^3/(6v_c^3)\).
- 상계 쪽(결손 \(\ge\)): \(\overline s\le\max(0,U)\) (SKc:25-84, Markov SKc:81-84) 와 \(\Sigma-U=(V/d-1)^3/6+O(D^4)\) (SKc:86-91).
- 하계 쪽(결손 \(\le\)): 꼭지 질량을 끝 근처 혹으로 옮긴 스펙트럼 프로파일 \(g\) (SKc:93-150), 가중 계수 (SKc:152-187), 쌍 분해 (SKc:189-226),
  국소 밀도 (SKc:230-261), 빈·Gram (SKc:263-304), 작은 공 (SKc:305-325), 덮개와 공 밖 \(F_0\) (SKc:327-421), 먼 겹침과 해밍 끝 (SKc:422-433),
  \(q\sim n^{-1/2}\) (SKc:436-473), Paley-Zygmund·집중·hollow·마무리 (SKc:475-491).

## 2. 상계 쪽: \(\liminf_{d\downarrow0}(\Sigma_0-\overline s)/d^3\ge K(c,p)\) [증명]

### 2.1 출발점 [인용]
- (I1) Theorem upper: GOE 판에서 창 꼴 상계, 특히 \(\overline s(e)\le\max\{0,U_b(e)\}\) (Msp:74-85, PV2:117-145, [인용, StProof]).
- (I1') hollow 판의 \(\overline s\) [증명] (PV2:163-164 는 확률과 \(\mathbb EY\) 의 고정 창 꼴만 다루므로 여기서 따로 적는다).
  \(\epsilon>0\), 정리 1' 의 \(\delta_0(\epsilon)\) 를 잡는다. GOE 판: \(\delta\le\delta_0\) 이면 \(Y\le\log2+1/n\) (\(X\le2^n\)), Jensen, \(\mathbb P(T_\vartheta^c)+\mathbb P(E_a^c)\to0\) 으로
  \(\limsup_n\mathbb EY^{\rm GOE}_{n,\delta}\le\limsup_n\tfrac1n\log(1+\mathbb E[Z_\delta1_{T_\vartheta}1_{E_a}])\le\max\{0,U_b(e)+\epsilon\}\).
  hollow 판: \(a'>0\) 에 대해 \(\{|\Delta_T|\le a'\}\) 위에서 \(X^{\rm hol}_n(b,(e-\eta,e+\eta))\le X^{\rm GOE}_n(b,(e-\eta-a',e+\eta+a'))\) (PV2:26-29 [인용, 증명]). 그러므로
  \(\mathbb EY^{\rm hol}_{n,\eta}\le\mathbb EY^{\rm GOE}_{n,\eta+a'}+(\log2+1/n)\mathbb P(|\Delta_T|>a')\), 둘째 항 \(\to0\) (\(n\to\infty\)).
  극한 순서 \(n\to\infty\), \(\eta\to0\), \(a'\to0\): \(a'\le\delta_0/2\), \(\eta\le\delta_0/2\) 이면 \(\limsup_n\mathbb EY^{\rm hol}_{n,\eta}\le\max\{0,U_b(e)+\epsilon\}\);
  \(\eta\to0\) 으로 \(\overline s^{\rm hol}(e)\le\max\{0,U_b(e)\}+\epsilon\), 이 값은 \(a'\) 에 무관하고 \(\epsilon\) 은 임의. ∎
- (I2) 점별 항등식: \(r_e(\bar h)>b\) 인 모든 \(\bar h\) 와 \(v\ge0\) 에서
  \(\Phi_{e,b}(\bar h,v)=F_e(r_e(\bar h))-R(\bar h,r_e(\bar h),v)\), \(R:=K_b-K_{0,b}\ge0\).
  근거: \(Q-K_{0,b}=J-\tfrac12\bar w^{\mathsf T}(C+B)^{-1}\bar w\) (PV2:51, 보조정리 2.1 PV2:36-48) 와 \(\bar w^{\mathsf T}(C+B)^{-1}\bar w=(e,r)M^{-1}(e,r)^{\mathsf T}\) (PV2:52-55). 모두 점별 등식 [인용, 증명].
  \(r_e(\bar h)\le b\) 이면 \(K_{0,b}=+\infty\) 라 \(\Phi=-\infty\).
- (I3) \(\inf_vK_b(\bar h,r,v)=K_{0,b}(\bar h,r)\), 최소점은 \(v=V_y(r)\) 하나 (P1:136-141, PV2:50) [인용, 증명]. 그러므로 \(\Sigma_b(e)=\log2+F_e(r^*(e))\) (PV2:49-56).
- (I4) \(J\) 는 \((0,\infty)\) 에서 오목, \(J'(u)=s(t(u))\) (Man:56-58). \(t(u)\) 는 \(t+s(t)=u\) 의 해.

### 2.2 보조정리 A (\(\bar h\) 방향 전역 곡률) [증명]
모든 \(e\) 와 \(\bar h\) 에서 \(\varphi_e(\bar h):=F_e(r_e(\bar h))\) 는 \(\varphi_e(\bar h^*)-\varphi_e(\bar h)\ge\dfrac{(\bar h-\bar h^*)^2}{4(1-c)}\) 를 만족한다. 또 \(r^*(e)\), \(\bar h^*(e)\), \(v^*(e)\), \(D(e)\) 는 \(e\) 의 해석 함수.

*증명.* \(s(t)=\phi(t)/\Phi(t)\) 는 해석적이고 \(s'=-s(t+s)\in(-1,0)\) (절단 정규 분산 \(1-s(t+s)\in(0,1)\)). 그래서 \(t(u)\) 는 음함수 정리로 해석적, \(J=\log\Phi(t)+s^2/2\) 도 해석적이고
\(J''(u)=s'(t)/(1+s'(t))=-s(t+s)/(1-s(t+s))<0\). 따라서 \(r>b\) 에서 \(F_e''(r)=J''/\xi'(1)-(M^{-1})_{22}\le-(M^{-1})_{22}\).
\(M=T(C+B)T^{\mathsf T}\), \(\det T=a\), \(\det(C+B)=(1-c)p^2\) (Msp:21), \(M_{11}=\xi(1)=1/2\) (PV2:54) 이므로 \((M^{-1})_{22}=M_{11}/\det M=1/(2a^2(1-c)p^2)\).
\(dr_e/d\bar h=-pa\) 이므로 \(\varphi_e''(\bar h)=(pa)^2F_e''\le-1/(2(1-c))\) (정의역 \(\{r_e(\bar h)>b\}\) 는 구간). 최대점에서 \(\varphi_e'=0\) 이고 정의역 밖은 \(-\infty\) 이므로 Taylor 로 주장.
해석성: \(\partial_rF_e(r)=0\) 은 \((e,r)\) 의 해석 방정식이고 \(\partial_r^2F_e<0\) 이라 음함수 정리로 \(r^*(e)\) 해석적. \(V_y(r)=1-(c/\xi')(1-V(t))\) (Man:114-117) 도 \(r>b\) 에서 해석적. ∎

비고: \(c\to1\) 에서 곡률 \(\to\infty\) 는 SK 에서 \(\bar h=2e\) 로 고정되는 것과 맞는다. P1:166 의 [계산] 가정 "비퇴화 \(\partial^2_{\bar h}\sup_v\Phi_e<0\)" 은 이것으로 증명된다.

### 2.3 보조정리 B (\(v\) 방향 국소 2차 하계) [증명]
\(I_0=[E_t,E_t+\delta_1]\) (\(\delta_1>0\) 작게) 에 대해 \(\sigma,\lambda_2,\rho_0>0\) 이 있어, \(e\in I_0\), \(|\bar h-\bar h^*(e)|\le\rho_0\), \(r=r_e(\bar h)\) 이면
\[
 R(\bar h,r,v)\ge\lambda_2\min\{(v-V_y(r))^2,\ \sigma^2\}\qquad(v\ge0).
\]
*증명.* \(\Lambda_b(\theta)\), \(\theta=(\alpha,\lambda,\gamma)\in\Theta=\mathbb R^2\times(-\infty,1/2)\) 는 기저 측도 \(\mathbf1\{y\ge b\}\rho\) 위 충분통계량 \(T=(g,y,g^2)\) 의 지수족 로그 정규화 상수다.
\(\Theta\) 는 열린 집합이고 그 위에서 \(\Lambda_b\) 는 유한·해석적, \(\nabla^2\Lambda_b=\mathrm{Cov}_\theta(T)\succ0\)
(\(a_1g+a_2y+a_3g^2\) 가 열린 반평면 위에서 상수이면 다항식 항등으로 \(a=0\)). 그러므로 \(\nabla\Lambda_b\) 는 \(\Theta\) 에서 열린 집합 \(\mathcal O\) 로 가는 해석적 미분동형이고,
\(\mu\in\mathcal O\) 에서 \(\Lambda_b^*(\mu)=\langle\theta(\mu),\mu\rangle-\Lambda_b(\theta(\mu))\) (오목 쌍대 목적함수의 임계점), \(\nabla^2\Lambda_b^*(\mu)=\mathrm{Cov}_{\theta(\mu)}(T)^{-1}\). \(K_b(\bar h,r,v)=\Lambda_b^*(\bar h,r,\bar h^2+v)\) (Msp:28).
\(r>b\) 에서 \(K_{0,b}\) 의 쌍대 최적점 \(\theta_0=(\alpha_0,\lambda_0,0)\) 가 존재하고 (PV2:40-46 의 명시 해), 1차 조건과 P1:137-140 의 분산 계산으로 \(\nabla\Lambda_b(\theta_0)=(\bar h,r,\bar h^2+V_y(r))=:\mu_0\in\mathcal O\).
그러므로 \(\kappa(v):=K_b(\bar h,r,v)\) 는 \(\mu_0\) 근방에서 해석적이고 \(\kappa(V_y(r))=K_{0,b}\), \(\kappa'(V_y(r))=\gamma(\mu_0)=0\), \(\kappa''=[\mathrm{Cov}^{-1}]_{33}\ge1/\lambda_{\max}(\mathrm{Cov})\).
\(e\mapsto\mu_0(e)=(\bar h^*,r^*,\bar h^{*2}+v^*)\) 는 연속이라 \(P_0=\mu_0(I_0)\) 는 \(\mathcal O\) 안의 콤팩트, 닫힌 \(\epsilon_0\) 근방 \(N\subset\mathcal O\) 를 잡는다. \(2\lambda_2:=1/\max_N\lambda_{\max}(\mathrm{Cov}_{\theta(\mu)}T)\).
\(V_y\) 의 Lipschitz 성으로 \(\rho_0,\sigma\) 를 작게 잡으면 \(|\bar h-\bar h^*|\le\rho_0\), \(|v-V_y(r)|\le\sigma\) 인 점 \((\bar h,r,\bar h^2+v)\) 와 선분 전체가 \(N\) 안. 거기서 Taylor 로 \(R\ge\lambda_2(v-V_y(r))^2\).
\(|v-V_y(r)|>\sigma\) 이면 \(\kappa\) 의 볼록성 (\(K_b\) 는 Legendre 변환이라 볼록) 과 \(V_y(r)\) 에서의 최소로 \(R\ge\lambda_2\sigma^2\). ∎

### 2.4 명제 C (\(U\) 의 국소 전개) [증명]
\(e\in I_0\) 에서 \(C,\delta_2>0\) 이 있어 \(e\in[E_t,E_t+\delta_2]\) 이면
\[
 f(u^*_+)-C(u^*_+)^4\ \le\ \Sigma_b(e)-U_b(e)\ \le\ f(u^*_+),\qquad u^*_+=\max(u^*(e),0).
\]
*증명.* \(\Psi_e(\bar h,v):=\Sigma_b(e)-\log2-\Phi_{e,b}(\bar h,v)\ge0\) 이고 \(U_b\) 의 정의 (Msp:37-39) 로 \(\Sigma_b-U_b=\inf_{\bar h\le2,v\ge0}\{\Psi_e+\phi\}\), \(\phi:=f(u_c(v,2-\bar h))\).
(I2) 로 \(\Psi_e=[\varphi_e(\bar h^*)-\varphi_e(\bar h)]+R\). \(x=(x_1,x_2)=(\bar h-\bar h^*,v-v^*)\), \(L_V\) 를 \(V_y\) 의 Lipschitz 상수, \(\ell=paL_V\) 라 하면 \(|V_y(r)-v^*|\le\ell|x_1|\).
- 상자 \(B=\{|x_1|\le\rho_1,|x_2|\le\rho_2\}\), \(\rho_2\le\sigma/2\), \(\rho_1=\min(\rho_0,\rho_2/(2\ell+1))\). \(B\) 안에서 \(|v-V_y(r)|\le2\rho_2\le\sigma\) 이므로
  \(\Psi_e\ge\frac{x_1^2}{4(1-c)}+\theta\lambda_2(v-V_y(r))^2\) (\(R\ge\theta R\), \(\theta\in(0,1]\)). \((v-V_y(r))^2\ge x_2^2/2-\ell^2x_1^2\) 이고 \(\theta=\min(1,1/(8(1-c)\lambda_2\ell^2))\) 로 잡으면
  \(\Psi_e\ge\lambda|x|^2\), \(\lambda=\min(1/(8(1-c)),\theta\lambda_2/2)\).
- \(B\) 밖: \(|x_1|>\rho_1\) 이면 \(\Psi_e\ge\rho_1^2/(4(1-c))\). \(|x_1|\le\rho_1,|x_2|>\rho_2\) 이면 \(|v-V_y(r)|\ge\rho_2-\ell\rho_1\ge\rho_2/2\) 라 \(\Psi_e\ge\lambda_2\min(\rho_2^2/4,\sigma^2)\). 둘 중 작은 값을 \(\eta_0>0\) 이라 한다.
- 벌점: \(f'(u)=u^2/(2(1+u))\ge0\) 이므로 \(\phi\ge0\). \(B\) 안에서는 \(k=2-\bar h\ge k_0:=V_y(E_t)/2\), \(v>0\) 이 되게 \(\delta_1,\rho_2\) 를 줄인다 (\(k(E_t)=v^*(E_t)=V_y(E_t)>\tau^2>0\)).
  그러면 \(u=v/k-1\) 은 \(B\) 에서 Lipschitz 상수 \(L_u\) 를 갖고, \(u<u^*\) 일 때 \(f(u^*_+)-f(\mathrm{clip}\,u)\le\sup_{[0,u^*_+]}f'\cdot|u-u^*|\le\frac{(u^*_+)^2}{2}L_u|x|\), \(u\ge u^*\) 이면 단조성으로 \(\phi\ge f(u^*_+)\) (\(u^*\le1\)).
- 합: \(B\) 안에서 \(\Psi_e+\phi\ge f(u^*_+)+\lambda|x|^2-\frac{L_u(u^*_+)^2}{2}|x|\ge f(u^*_+)-\frac{L_u^2}{16\lambda}(u^*_+)^4\). \(B\) 밖에서 \(\ge\eta_0\ge f(u^*_+)\) (\(\delta_2\) 를 작게).
- 위쪽: \((\bar h^*,v^*)\) 에서 \(\Psi_e=0\), \(\bar h^*<2\), \(\phi=f(u^*_+)\). 모든 상수는 \(e\in I_0\) 에 균일. ∎

### 2.5 정리 C1 (후보 정리 1번) [증명, (I1) 인용]
\(0<c<1\), \(p\ge3\), \(b=0\), 가정 M, hollow 또는 GOE 판. \(E_t\) 가 \(D_0\) 의 영점이고 \(\Sigma_0(E_t)>0\) 이면
\[
 \Sigma_0(e)-U_0(e)=K_+d^3+O(d^4),\qquad \liminf_{d\downarrow0}\frac{\Sigma_0-\overline s}{d^3}\ge K(c,p),\qquad K_+=\max(K,0),\ K=\frac{D'(E_t)^3}{6V_y(E_t)^3}.
\]
*증명.* 보조정리 A 로 \(D\) 해석적, \(D(E_t)=0\) 이므로 \(k(E_t)=V_y(E_t)\), \(u^*=(D'(E_t)/V_y(E_t))d+O(d^2)\). \(f(u)=u^3/6+O(u^4)\) 과 명제 C 로 첫 식.
\(\Sigma_0\) 연속 (Man:89-91) 이라 작은 \(d\) 에서 \(\Sigma_0(e)>K_+d^3+Cd^4\ge\Sigma_0-U_0\), 따라서 \(\Sigma_0-\max(0,U_0)=\Sigma_0-U_0\). (I1), (I1') 로 \(\Sigma_0-\overline s\ge\Sigma_0-U_0\). ∎

조건 \(\Sigma_0(E_t)>0\): 표 지점에서 0.121~0.188 (P1:173-186, [수치만]). \((0.9,4)\) 에서 0.1419 (CD:134 [인용]).
[수치만] 명제 C 의 대조: `check_f_ustar.py` 로 `../spectral/u_table.log` 의 \(\Sigma-U\) 를 \(f(u^*)\) 와 비교. 6개 \((c,p)\), \(u^*\in[0.005,0.32]\) 에서
\((\Sigma-U-f(u^*))/u^{*4}\in[-0.33,-0.12]\) 로 유계 (`check_f_ustar.log`). \(U\) 자체가 BFGS 값이라 인증은 아니다.

## 3. 하계 쪽 (\(\limsup(\Sigma_0-\underline s)/d^3\le K\)) 이식표

갱신 (2026-12-10): 최신 상태표는 LOWER.md 1절이다. 아래 표는 기록으로 남긴다. "쌍 행 4차 대칭" 줄의 "짝수 \(p\) 에서" 는 LOWER.md 5.2 에서 정정되었다: (F) 분해에서는 짝성이 필요 없다.

| SK 단계 (SKc 줄) | 2+p 로 옮겨지나 | 이유 / 상태 |
|---|---|---|
| 스펙트럼 단면, 테이퍼 (93-150) | 그대로 [증명, SK 인용] | 반원 위 측도의 순수 사실. \(m\to\bar h^*\), \(d\to k\), \(v\to V_y\). 필요 조건 \(\lvert r_{sp}\rvert<1\): \(E_t\) 에서 \(r_{sp}=\bar h^*-V_y/k=1-V_y\in(0,c/\xi'(1))\) (\(V_y\in(\tau^2,1)\), Man:116) 이라 모든 \((c,p)\) 에서 성립 [증명], 근방은 연속성 |
| 한 가중치 (152-187) | 수정 필요 [증명 개요] | 행 절단이 \(y=\sqrt c\,g+z\) 에 걸리고 에너지는 \((\bar h,r)\) 두 통계량. \(p_1\) 의 국소 밀도 \(\Theta(1)\) 를 3통계량·2차원 행으로 다시 적어야 함 (CD:106). \(S_g\to\Sigma-F(s)\) 항등식은 Lemma K0 (Msp:45-66) 의 \(\gamma=0\) 성질로 맞음 |
| 쌍 행 4차 대칭 \(\lvert J_G-J_T\rvert\le C(\cdot)^4\) (189-226) | 짝수 \(p\ge4\) 에서 [증명 개요] | GOE 부분은 그대로. \(H_p\) 교차 공분산의 차수 세기 E4 (CD:113-119) 를 재확인: \(\mathrm{Cov}(z_i,z'_j)=\xi_p''\sigma_i\sigma_j/n+\xi_p'\sigma_i\delta_{ij}\) 에서 세 평균 수준 합 \(p^2\xi_p\), \(q\xi_p''+\xi_p'\), \(\xi_p''+q\xi_p'\) 를 손계산으로 다시 얻음. 모든 항의 총차수 \(\ge p\). \(p=3\) 은 3차 항이 생겨 깨짐 |
| 국소 밀도 Fourier (230-261) | 재작성 필요 [증명 개요] | 행이 2차원이고 절단이 부드러운 경계. 분량 문제 (CD:144) |
| 빈 확률·Gram 정규화 (263-304) | 그대로 | GOE·Haar 틀만 씀 |
| 작은 공 (305-325) | 위 두 줄이 되면 그대로 [증명 개요] | 엔트로피+Gram 의 2차 항 상쇄는 GOE 틀 그대로. \(H_p\) log det 은 \(O(q^{2(p-2)})\) |
| 공 밖 원시 상계 \(F_0\) (327-421) | 핵심 부등식 [증명], 조립 [증명 개요] | F0MIX.md: 표현식 (F), (Z), (R) 과 \(F_0^{\rm mix}\le-(\tfrac14-\epsilon)W_1^2-(\tfrac k4-\epsilon)w^2+C(q^2+\lvert q\rvert^{p-2})\). \(p=3\) 도 이 단계는 성립 |
| 먼 겹침, 해밍 끝 (422-433) | \((P_{E_t})\) 가 있으면 [증명 개요] | \((0.9,4)\) 에서만 CE 정리 C [인용, 인증] (CD:131-135). 다른 \((c,p)\) 는 인증 없음 |
| \(q\sim n^{-1/2}\) (436-473) | [증명 개요] | 5통계량 밀도 상계는 GOE 부분만 씀. \(H_p\) 항은 4차 이상으로 흡수 |
| PZ, 집중, hollow, 마무리 (475-491) | [증명 개요] | 집중은 TT 5.6 (TT:223-235) [인용], hollow 은 PV2:26-29 |

참고 [추정]: 차수 세기만 보면 홀수 \(p\ge5\) 도 \(H_p\) 항의 총차수가 \(p\ge5\) 라 4차 상계와 충돌하지 않는다. 짝성은 \(q<0\) 처리와 \(\Psi\) 대칭(CD:135)에 쓰인다. 검토하지 않음.

## 4. 최소 누락 보조정리 F0-mix

**진술.** 짝수 \(p\ge4\), \(e\) 가 \(E_t\) 근방, 두 주변 목표가 \((\bar h^*,V_y)\) 근방일 때, \(q_1,k_0,C>0\) 이 있어 \(|q|\le q_1\) 과 콤팩트 목표 집합의 모든 GOE 부호 통계량 \((W_1,w)\) 에서
원시 쌍 률 (두 단일 원시 지수 대비, SKc:353-358 의 \(F_0\) 에 해당) 이 \(F_0^{\rm mix}(q;W_1,w)\le-k_0(W_1^2+w^2)+Cq^2\).
이것이 있으면 SKc:327-347 의 덮개 논증과 SKc:420-433 이 그대로 이어진다 (\(k_0\), \(q_1\) 은 \(s\) 와 무관해야 하고, 아래 경로에서는 무관).

**갱신 (2026-12-10).** 아래 1, 5 단계는 `F0MIX.md` 2-3절에서 적었다. 1단계는 세 인자 분해 (F) 와 닫힌 꼴 (Z) 로 [증명] (조립은 SK 인용 [증명 개요]),
5단계는 \(\Gamma_{\rm GOE}=W_1^2/2+qw+O(q^2)\), \(\Gamma_z\le C|q|^{p-2}(1+Q)\) 로 [증명]. 2-4 단계는 표현식과 일치 (F0MIX.md 4절). 아래 원래 경로 서술은 기록으로 남긴다.

**증명 경로.**
1. [미유도] 표현식. GOE 부분은 SKc:359-397 의 Gram 계산 (\(G_0,H_0,K_0\), Wishart \(B\)) 이 그대로다 (GOE 는 \(h=Ax\) 로만 들어감).
   \(H_p\) 부분은 \(A\) 와 독립인 가우스 \((z^1,z^2)\), 교차 공분산은 3절 E4 줄. 필요한 것: 이 둘을 합친 원시 쌍 률이
   "\(q=0\) 값 + \(O(|q|\,|z|+q^2+|q|\,|z|^2)\)" 꼴이라는 명시 식과, SKc:375-397 처럼 특이 잔차 Gram 에서도 성립하는 분해.
2. [증명] \(q=0\) 에서 \(H_p\) 이득은 0: \(p\ge3\) 이면 \(\xi_p(0)=\xi_p'(0)=\xi_p''(0)=0\) 이라 두 복제의 \(z\) 가 독립이고, 단일 복제 법칙(평균 수준 \(1/n\) 상관 포함)은 단일 정규화와 같다.
   따라서 \(q=0\) 의 비엔트로피 이득은 GOE trace 항 \(W_1^2/2\) 뿐 (SKc:415-416 과 같음).
3. [증명] 정밀도 하계. 기울어진 행 법칙 \((g,z)\) 는 \(N(0,\mathrm{diag}(1,\xi_p'(1)))\) (\(\mathrm{Cov}(g,z)=\sqrt c-\sqrt c=0\), Msp:19 의 \(C\)) 에 볼록 집합 \(\{\sqrt cg+z\ge b\}\) 지시함수와 선형 기울기를 곱한 것.
   \(g\) 주변 밀도는 \(e^{-g^2/2}\cdot\Phi_\lambda(g)\) 이고 Prékopa (TT:72 F1 [인용]) 로 \(\Phi_\lambda\) 는 log-concave, 즉 퍼텐셜 2계 도함수 \(\ge1\).
   Brascamp-Lieb 로 모든 선형 기울기에서 \(\mathrm{Var}\,g\le1\), 즉 \(\log\mathbb Ee^{t(g-\mathbb Eg)}\le t^2/2\): \(\alpha\ge1\). 주변 목표에서 \(\gamma=0\) (보조정리 B) 이므로 2차 기울기 보정 없음.
   축약 원리로 \(z\) 부호 통계량을 최적화해도 \(J_T^{\rm mix}\ge\) \(g\) 부호 평균만의 비용 \(\ge\alpha(l_1^2+l_2^2)/2\) (\(q=0\)).
4. [증명, 1 가정 아래] \(q=0\): SKc:410-417 의 3/4, 1/4 가중을 그대로 쓰면 \(F_0^{\rm mix}(0;W_1,w)\le W_1^2/2-\tfrac34\alpha W_1^2-\tfrac14kw^2\le-\tfrac14W_1^2-\tfrac k4w^2\).
   SK 는 \(\alpha>0.8\) (SKc:416) 로 \(>2/3\) 을 넘겼고, 혼합은 \(\alpha\ge1\) 이라 여유가 더 크다. 곱 부호 통계량의 \(J_T\ge k\lvert w\rvert^2\) 는 행 법칙의 가우스 꼬리(퍼텐셜 헤시안 하계)로 SKc:405-409 그대로.
5. [미유도] \(q\ne0\): 1 의 표현식에서 \(q\) 에 1차인 항은 Young 부등식으로 \(Cq^2\) 에 흡수 (SKc:415-419 와 같은 방식). \(H_p\) 교차항은 \(O(q^{p-2})\) 이라 \(p\ge4\) 에서 문제없음.

요약: F0-mix 에서 실제로 비어 있는 것은 **1 의 명시 표현식과 그 \(q\) 정칙성**뿐이고, 결정적 부등식(4)은 성립한다. CD:125-128 이 "비교식 미유도" 라 한 부분 중 \(q=0\) 비교는 2-4 로 메워진다.

## 5. 남은 것 (정확히)

1. 4절 F0-mix: 1, 5 단계는 F0MIX.md 로 채움. F0MIX.md 5절 2번 (\(Q_a\) 비퇴화) 은 LOWER.md 2절 보조정리 N 으로 [증명]. 조립 세부는 LOWER.md 3절 ([증명 개요], 혼합 고유 부분은 [증명]).
2. 가중치와 쌍의 국소 밀도 \(\Theta(1)\) (Fourier) 를 2차원 행·부드러운 절단으로 재작성 (SKc:230-261 대응): LOWER.md 3.3, 5.3 에 구조를 적음 [증명 개요, 세부 상수 미작성].
3. E4 와 대칭 논증의 독립 검토 (CD:113-120). E4 의 세 합은 LOWER.md 5.4 에서 다시 계산하고 유한 \(n\) 정확 공분산과 대조했다 [수치만]. 사람·독립 검토는 아직이다.
4. \((P_{E_t})\) (= LOWER.md 의 (H3)): \(p=4\), \(c\in[9/16,1)\) 에서 [인증 + 극한 논증] (LOWER.md 7절, \((0.9,4)\) 포함). 짝수 \(p\ge6\) 는 \(c\) 가 1 근처에서 정리 E (StOutline) 수준, 그 밖은 미확인.
5. 2절은 (I1) Theorem upper 에 기댄다. (I1) 이 쓰는 것은 PV2 정리 1' (PV2:117-145, [증명]) 이고, P1:116-117 의 이전 판은 여전히 스케치다. 그 정리의 AGZ 정리 번호 미재확인 (M/remarks.tex 9.2 의 6번 항목) 은 그대로 남는다.
6. 독립 검토 기록 (2026-12-10): 2.1-2.5 절 검토에서 수학 오류 없음, 필수 수정 2건 (Msp 줄 인용, (I1') hollow 논증) 반영. 독립 재계산 `review/rv_0.9_4.log` ((0.9,4): \(E_t=0.67541089\), \(K=7.67310\); \(d=0.005,0.01,0.02\) 의 \(\Sigma-U\) 가 `../spectral/u_table.log` 와 5자리 일치) [수치만]. 원래 검토 포인트: 보조정리 A 의 \((M^{-1})_{22}\) 계산과 \(dr_e/d\bar h=-pa\), 보조정리 B 의 \(\mu_0\in\nabla\Lambda_b(\Theta)\), 명제 C 의 상자 반지름 선택 순서.

## 6. 원고 반영 제안 (원고는 수정하지 않음)

- cj:cubic 1번 (Msp:154-160): 가정 "\(\Sigma_0(E_t)>0\)" 을 붙여 StProof 로 올릴 수 있음. 증명은 2절 (보조정리 A, B, 명제 C).
- Msp:146-149 의 "re-optimizing ... changes the value only at order \(D^4\)" 는 명제 C 로 증명됨.
- 2번의 "\(\lvert r_{sp}\rvert<1\)" 은 \(E_t\) 에서 일반적으로 증명됨 (3절 첫 줄).

## 7. 파일 (이 폴더에 새로 만듦, 다른 폴더 수정 없음)

- `PROOF.md` (이 문서)
- `F0MIX.md`, `check_gamma.py` → `check_gamma.log` (2026-12-10 추가, F0MIX.md 6절).
- `LOWER.md`, `lower/check_E4.py` → `lower/check_E4.log`, `lower/check_gz_order.py` → `lower/check_gz_order.log` (2026-12-10 추가, LOWER.md 8절).
- `check_f_ustar.py` → `check_f_ustar.log`: `../spectral/u_table.log` 를 읽어 \((\Sigma-U)/f(u^*)\) 와 \((\Sigma-U-f(u^*))/u^{*4}\) 출력. 실행 `<venv>/bin/python3 -B check_f_ustar.py ../spectral/u_table.log` (1초 미만, 새 최적화 없음).
