# The optimal sample-wide scalar band envelope

**[증명]** Conditional on the independent quadratic matrix and a spectral subspace of rank \(r\), the supremum of the normalized pure-six field on that unit sphere is distributed as \(\sqrt{br/N}\) times the supremum of the standard pure-six model with covariance \((z\cdot z')^6/r\). This follows by equality of Gaussian covariances. Thus for a fixed band of semicircle mass \(\rho(B)>0\) the supremum tends in probability to \(P_6\sqrt{b\rho(B)}\). The statement applies jointly to any fixed finite list of bands by a union bound. In the limits used in this note, \(N\) tends to infinity before varying \(k\).

**[증명]** In Auffinger, Ben Arous and Černý's normalization, Theorem 2.12 identifies this \(P_6\), by symmetry and even degree, with \(E_0(6)\), the root (2.22) of the annealed minima rate on the gapped branch. In the conventions of the present note that rate above the Hessian edge \(e_0=2\sqrt{5/6}\) is
\[
 T(z)=(1-\log6)/2+30t^2/2-\log t-z^2/2,\qquad
 t=2/(6z+\sqrt{36z^2-120}) .
\]
Indeed the scalar shift is \(6z\) and the semicircle Hessian variance is 30. Equivalently \(T(z)=\tfrac12\log5-z^2/5-[(z/e_0)\sqrt{(z/e_0)^2-1}-\operatorname{arcosh}(z/e_0)]\), which is their (2.16) expression for \(\Theta_{0,6}(-z)\) on this branch. Its derivative \(6t-z<0\) for \(z>e_0\). [Auffinger, Ben Arous and Černý, Theorems 2.5 and 2.12](https://arxiv.org/pdf/1003.1129)

**[구간산술 인증]** The two expressions are checked with directed rounding at the rational endpoints \(1.9586659989<P_6<1.958666\). Replacing the upper endpoint by \(1.958665\) gives a strictly positive rate there. The outward upper constant suffices for a typical constraint and the lower constant can be used when proving an obstruction to all sharp scalar envelope tests. The random rank \(r/N\) converges to the semicircle band mass; any arbitrarily small positive tolerance in the envelope is imposed before taking the volume limit. [Independent formulas and actual control](../../checks/Q/pure_cap.py)
