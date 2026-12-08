# Uniform density bound for the finite Jacobi taper

[증명] Fix \(M\ge2\). Assume \(m=m(s)\) belongs to a sufficiently small fixed neighborhood of the critical mean \(m_c\in(1,2)\), \(d=2-m\), and \(v=d(1+s)\) for \(s>0\) sufficiently small at fixed \(M\). Write \(\sigma(dx)=\sqrt{4-x^2}\,dx/(2\pi)\) on \([-2,2]\). There is a half-line Jacobi spectral probability \(\nu_s=g_s\sigma\) with mean \(m\), central variance \(v\), no exterior or threshold eigenvalues, and no threshold resonances. Uniformly in \(s\) and \(m\) as above,
\[
 0<g_s(x)\le \frac{C_M}{2-|x|},\qquad -2<x<2 .
\]
The GOE cost conditional on the initial two Jacobi coordinates, divided by \(s^3\), tends to a number in \([1/6,\,1/6+9/(8M^3)]\).

## Coefficients and edge solutions

[증명] Put \(J=\lceil M/s\rceil,\ h=M/J,\ F(x)=(1+x)^{-1}-x/[M(1+M)]\) and \(r_j=sF((j-1)h)\) for \(1\le j\le J+1\). Start with root diagonal \(a_0=m\) and bond \(t_0=\sqrt v\). For \(1\le j\le J\) set
\[
 a_j^0=-\frac{r_j-r_{j+1}+r_jr_{j+1}}{2+r_{j+1}},
 \qquad t_j^2=1+a_j^0 .
\]
Set \(\eta=\min(s^5,(1-t_J)^2/2)>0\). Change only the last diagonal, setting \(a_J=a_J^0-\eta\), and use \(a_j=a_j^0\) for the other indices in this range. For \(j>J\) take \(a_j=0,t_j=1\). The rooted moments are \(m,m^2+v\), directly from the action on the root vector.

[증명] All \(|a_j^0|=O_M(s^2)\). The bonds are increasing for small \(s\). In \(-a_j^0=(r_j-r_{j+1})/(2+r_{j+1})+r_jr_{j+1}/(2+r_{j+1})\) the latter summand decreases in \(j\) by monotonicity in each factor. For the former, the numerator has a successive drop at least \(s h^2\min_{[0,M]}F''\), of order \(s^3\) with positive constant at fixed \(M\). The denominator change contributes \(O_M(s^4)\) to the difference of quotients since successive increments of \(r_j\) are \(O_M(s^2)\). This proves monotonicity on \(1,\dots,J\); \(t_0<t_1\) since \(v\) stays bounded below one. At the last step \(r_J\asymp_M s^2\), by \(F'(M)<0\), and \(a_J^0=-r_J/2\). Hence \((1-t_J)^2\ge c_M s^4\).

[증명] Let \(P_0(x)=1,\ P_1(x)=(x-m)/t_0\) and
\[
 t_j P_{j+1}(x)=(x-a_j)P_j(x)-t_{j-1}P_{j-1}(x) .
\]
For the untuned chain at \(x=2\), \(P_j/P_{j-1}=t_{j-1}/(1+r_j)\) through \(j=J+1\). The root ratio follows from \(d=v/(1+s)\), and the recurrence follows from \(t_j^2=(1+r_{j+1})(1-a_j^0-r_j)\). The products stay between \(c_M\) and \(C_M\) since \(\sum_{j\le J}r_j=O_M(1)\), \(\sum_{j=1}^J|1-t_j|=O_M(s)\), and \(t_0\) stays bounded away from zero. After detuning, \(P_{J+1}\) increases by \(\eta P_J/t_J\) and the earlier values stay fixed. With \(K=J+1\), the terminal slope \(P_{K+1}-P_K=P_K-t_JP_J=\eta P_J/t_J\) is strictly positive. The upper edge solution is positive everywhere and grows linearly on the free continuation.

[증명] At the lower edge put \(y_j=(-1)^jP_j(-2)\). Then \(y_0=1,\ y_1=(2+m)/t_0\) and \(t_0(y_1-y_0)\ge c>0\). Subsequently
\[
 t_j(y_{j+1}-y_j)=t_{j-1}(y_j-y_{j-1})+(2+a_j-t_j-t_{j-1})y_j .
\]
Before detuning the last coefficient is at least \((1-t_j)^2\) for \(1\le j\le J\) by monotonicity and \(2+a_j^0=1+t_j^2\). Its slack at \(J\) exceeds \(\eta\). At \(j>J\) it stays nonnegative. Thus the positive flux stays bounded below, giving \(y_j\ge1+c'j\) and a strictly positive terminal slope. A positive root solution \(u\) at energy \(2\) gives the elementary factorization of the form of \(2I-A\) on every finitely supported \(f\) as \(\sum_j t_j u_j u_{j+1}|f_j/u_j-f_{j+1}/u_{j+1}|^2\). Apply it also to the alternating conjugate of \(-A\) using \(y\). This excludes exterior spectrum. Each edge has a unique root solution with nonzero terminal slope, excluding resonances and edge eigenvalues.

## Density and transfer estimates

[증명] At \(x=2\cos\theta\), \(0<\theta<\pi\), set \(c=\cos\theta,\ S=\sin\theta\). The density relative to \(\sigma\) equals
\[
 g_s(x)=\big|P_{K+1}(x)-e^{-i\theta}P_K(x)\big|^{-2}.
\]
Indeed the outgoing resolvent solution on the free tail is a multiple of \(e^{-i(j-K)\theta}\). Its conserved Wronskian with the root solution gives the outgoing multiple as the reciprocal of \(P_{K+1}-e^{-i\theta}P_K\) up to a unit sign, since there is a unit source at the root and \(t_K=1\). The outgoing current gives the negative imaginary part of the root resolvent as \(S|P_{K+1}-e^{-i\theta}P_K|^{-2}\). The denominator is nonzero inside the band since \(P_{K+1},P_K\) cannot vanish simultaneously. The finite continued fraction is rational in the free-tail resolvent; its continuous boundary value on each compact interior interval gives the density there by Stieltjes inversion. There are no edge atoms, so \(\nu_s=g_s\sigma\) on the full line.

[증명] For \(\tau=\min(\theta,\pi-\theta)\ge\epsilon_M s\), advance
\[
 Y_j=(P_j,(cP_j-t_{j-1}P_{j-1})/S).
\]
The transfer has rows \(((c-a_j)/t_j,S/t_j)\) and \(((c(c-a_j)-t_j^2)/(St_j),c/t_j)\). It has determinant one and differs from a rotation in operator norm by at most \(C(|a_j|+|1-t_j|)/S\). The product and inverse product from \(j=1\) to \(K-1\) therefore have norms at most \(\exp(C_Ms/S)\). The initial norm is at least \(t_0\) because \(c(Y_1)_1-S(Y_1)_2=t_0\). At \(K\) the density denominator is \(S^2\|Y_K\|^2\) since \(P_{K+1}-cP_K=cP_K-t_{K-1}P_{K-1}\). As \(S\ge2\tau/\pi\), this gives \(g_s\le C_M/S^2\).

[증명] For \(\tau\le\epsilon_Ms\) use \(\ell=+1\) near the upper edge and \(\ell=-1\) near the lower. Put \(y_j=\ell^jP_j(2\ell\cos\tau),\ \zeta=2\cos\tau,\ X_j=(y_j,(y_j-t_{j-1}y_{j-1})/s)\). Its transfer has rows
\[
 ((\zeta-1-\ell a_j)/t_j,s/t_j),\qquad
 ((\zeta-1-\ell a_j-t_j^2)/(s t_j),1/t_j).
\]
For \(\tau\le s\) this differs from the identity by \(O_M(s)\), and from the \(\tau=0\) transfer by \(O_M(\tau^2/s)\). Telescoping the \(K-1=J\) factors bounds the difference of their products by \(C_M\tau^2/s^2\). Also \(\|X_1(\tau)-X_1(0)\|\le C\tau^2/s\). At the upper edge \(\|X_1(0)\|\le C\) since \(y_1-t_0=(d-v)/t_0=O(s)\). At the lower edge \(\|X_1(0)\|\le C/s\). The error in \(y_K\) relative to its edge value is at most \(C_M(\tau/s)^2\) at the upper edge and \(C_M(\tau/s)^2/s\) at the lower edge. The respective edge values are at least \(c_M\) and \(c_M/s\). Choose \(\epsilon_M\in(0,1)\) sufficiently small to preserve half of both bounds. The density denominator is at least \(S^2P_K^2\), proving \(g_s\le C_M/S^2\) in this range as well. Now \(S^2=(2-|x|)(2+|x|)/4\ge(2-|x|)/2\).

## Cost

[증명] The conditional GOE rate is \(\sum_{j=1}^J[a_j^2/4+(t_j^2-1-\log(t_j^2))/2]\). The change at \(J\) costs \(O_M(s^7)\), and the unmodified summand equals \((a_j^0)^2/2+O(|a_j^0|^3)\). Uniform Taylor expansion gives \(a_j^0/s^2=-(F^2-F')/2+o_M(1)\) at the corresponding lattice points. Riemann summation and integration of \(F^2F'\) give
\[
 \lim_{s\downarrow0}\frac{\mathrm{cost}}{s^3}
 =\frac18\int_0^M(F^2-F')^2\,dx
 =\frac16+\frac18\int_0^M(F^2+F')^2\,dx .
\]
Writing \(h_0=1/[M(1+M)]\), \(F^2+F'=-h_0(1+2x/(1+x)-h_0x^2)\), whose absolute value is at most \(3h_0\). This yields the claimed interval for the limiting cost. The law constrains the angular spectral data of one spin. A joint count needs a separate pair argument. [Jacobi action identity](../edge-expansion/ACTION.md)

[수치만] The replay compares scalar orthogonal-polynomial propagation with the backward complex continued fraction on nine parameter pairs. The maximum relative difference across the sampled angles is below \(4.3\cdot10^{-10}\). At every pair, reversing the terminal detuning gives a negative root Schur pivot at \(2\) with all tail pivots positive. By continuity and monotonicity above the tail spectrum this signals an eigenvalue greater than \(2\). Taking \(\eta=s^5\) without the finite-size minimum allowed the lower-edge diagonal-dominance comparison to fail for \(M=8,s=.04\); the minimum above handles these test sizes as well. The sign control uses 60-digit evaluation. [Replay](check.py) · [Output](check.log)

## Reverse entropy of the directional density

[증명] The preceding coordinate cost also has an exact angular form. For a tail starting at \(j\) let \(G_j(z)=\langle e_j,(z-A_j)^{-1}e_j\rangle\) and let \(g_j\) be its density relative to \(\sigma\). Every tail is a principal compression of an operator bounded between \(-2I\) and \(2I\), hence has no exterior spectrum. The boundary Schur formula gives \(g_j/g_{j+1}=t_j^2|G_j|^2\) inside the band. Set \(H_j(w)=G_j(w+w^{-1})/w\). It is holomorphic and nonvanishing for \(|w|<1\), since \(G_j\) has a strict imaginary sign off the real axis and a strict sign on either exterior ray. At zero \(H_j(0)=1\) and the root moments of the tail give
\[
 \log H_j(w)=a_j w+(a_j^2/2+t_j^2-1)w^2+O(w^3).
\]
A boundary average weighted by \(\sigma\) on the full unit circle has weight \((1-\cos 2\theta)/(2\pi)\). Thus the real logarithm has weighted average \(-(a_j^2/2+t_j^2-1)/2\). This coefficient computation extends from circles of radius below one to the boundary since \(H_j\) is rational, and each boundary zero or pole contributes an integrable logarithm with its radial limit in \(L^1\). For instance factor into linear terms, and use \(|1-re^{i\theta}|^2=(1-r)^2+2r(1-\cos\theta)\) to dominate the negative logarithm for \(r\ge1/2\). Using \(|w|=1\) then gives exactly
\[
 -\tfrac12\int\log(g_j/g_{j+1})\,d\sigma
 =\frac{a_j^2}4+\frac{t_j^2-1-\log(t_j^2)}2.
\]
Telescoping to the free tail shows that \(-\frac12\int\log g_s\,d\sigma\) is \(m^2/4+(v-1-\log v)/2\) plus the conditional cost above.
