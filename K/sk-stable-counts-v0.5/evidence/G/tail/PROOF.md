# Gaussian tails for the full zero-temperature saddle

[증명] In the order used for differentiation the five parameters are
\((q,k,l,s_2,x)\). The following box includes the branch points tested here:
\[
 .55\le q\le .90,\quad 0\le k\le .16,\quad -.05\le l\le .02,\quad
 10^{-5}\le s_2\le .0005,\quad 0\le x\le .25,\quad 1.8\le y\le4.3 .
\]
Let \(A=|a|,B=|b|,R=1+A+B\) for independent standard normals. Put
\(D=1-q, w=\sqrt q\,a, Y=(y\sqrt q+l/\sqrt q)a+\sqrt{s_2}b\),
\(u_\pm=(Dy+k-l\pm w)/\sqrt D\) and \(T=(Dy+k-l)^2/(2D)\).
The logarithms of the half-line weights are \(T\pm Y+\log\Phi(u_\pm)\);
their log sum is \(L\). The sign with \(\pm w\ge0\) has
\(u_\pm\ge0\). Using both upper bounds \(\Phi\le1\) and this lower
bound \(\Phi\ge1/2\) gives \(|L|\le6+4.2A+.023B\).
In particular \(W=\exp(xL)\le\exp(1.5+1.05A+.006B)\).

[증명] The positive half-line mean in canonical coordinates is
\(M(u)=u+\phi(u)/\Phi(u)\). Its derivative is the variance of the
tilted positive half-normal, strictly positive and below one since
\(M'=1-(\phi/\Phi)M\). Thus \(0<M(u)\le1+\max(0,u)\) and
\(\phi(u)/\Phi(u)\le1+|u|\). From the displayed parameter box one gets
\(|u_\pm|\le4R\), \(|\partial u_\pm|\le23R\),
\(|\partial T|\le10\), \(|\partial Y|\le160R\) for any one of the
five partials. For instance the \(q\) derivative of \(u_\pm\) is
\(-y/(2\sqrt D)+(k-l\pm w)/(2D^{3/2})\pm a/(2\sqrt{qD})\).
For the further derivative in \(y\), one has \(\partial_y u_\pm=\sqrt D\), \(\partial_y T=Dy+k-l\), and \(\partial_y Y=w\). These satisfy the very same bounds. Each logarithmic half-line weight has derivative at most \(300R^2\).
The same holds for \(L\) by convex combination. Each normalized sign
weight has derivative at most \(150R^2\), from \(p_+p_-\le1/4\).
The two conditional field magnitudes \(h_\pm=\sqrt D M(u_\pm)\)
are at most \(4R\) and their derivatives at most \(30R\).
Hence both their normalized mean \(h\) and its signed version
\(h_s\) have derivatives at most \(1230R^3\).
Write \(S=p_+-p_-\), \(B_h=h_s-w-(k-l)S\).
Then \(|B_h|\le6R\) and \(|\partial B_h|\le1500R^3\).
By the product rule, each of
\[
 W(1, S^2,h-wS,B_hS,B_h^2,L,h)
\]
and each of its six derivatives (including the external variable \(y\)) has absolute value at most
\(10^5 R^4 \exp(1.5+1.05A+.006B)\).
If the numerical coordinate is \(b_0=\sqrt{s_2}\), its derivative multiplies the displayed \(s_2\) derivative by \(2b_0<1\). These inequalities apply to unnormalized raw integrals. Any division
by their normalizing integral is performed afterwards.

[증명] Since \(r^4e^{-r/2}\le(8/e)^4\) for \(r\ge0\),
\(R^4\le130 e^{(A+B)/2}\). A union bound and an exact folded
Gaussian exponential integral give the common error outside
\([-T_0,T_0]^2\) bounded by
\[
  4(130)10^5 e^{1.5+(1.55^2+.506^2)/2}
  [\Phi(1.55-T_0)+\Phi(.506-T_0)] .
\]
This also covers the implementation with \(a\) folded onto the
positive half-line. The bounds on all partials justify differentiating
under the integral. The script evaluates this same expression at 18
and at a shortened cutoff as a discrimination control.
