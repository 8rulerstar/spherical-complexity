# A matrix Parisi upper from conditionally independent spin neighbors

[증명] The following upper retains correlations among the thermal neighbors of a stable seed. Restrict seeds at a fixed positive energy and any additional field or spectral profile. For a seed \(x\), let \(u_i=x_i f_i(x)\) with \(c\le f_i(x)\le1\) for some fixed \(c>0\). The factors may depend on the matrix, all aligned fields and \(x\). Within the chosen class assume the seed-dependent numbers
\[
  n^{-1}\sum_i f_i^2,\qquad n^{-1}\sum_i H_2((1+f_i)/2),\qquad
               (2n)^{-1}u^\top A u
\]
are restricted to shrinking windows about \(q_*,h_*,E_*\), respectively. For each fixed odd \(k\) define \(Q_k\) to have ones on its diagonal and \(q_*\) elsewhere. For \(\beta\ge0\) let \(F_k(\beta,Q_k)\) be the quenched limiting pressure per original site of \(k\) Ising replicas of the **same** bonds, with energy tilt \(\beta\sum_{\ell=1}^k H(y^\ell)\), all pair overlaps fixed in shrinking windows about \(Q_k\), and counting measure on the cube. Put
\[
       \epsilon_k=\Pr\{\operatorname{Bin}(k,(1-c)/2)>k/2\}.
\]
Then the local upper exponent \(s_{\rm class}\) of this seed population satisfies
\[
      s_{\rm class}\ \le\
       \max\{0, F_k(\beta,Q_k)-k\beta E_*-kh_*+H_2(\epsilon_k)\}.
\]
The deterministic field-dependent channel and the trial \((k,\beta)\) can be optimized separately in each profile. This is a multi-replica **upper**; it does not assert equality for any number of replicas.

[증명] At fixed disorder and nonempty class sample \(X\) uniformly from it. Given \(X=x\), sample all the signs \(Y_i^\ell\) independently with mean \(u_i\). Then the entropy of these \(k\) arrays given \(X\) is \(nk(h_*+o(1))\), their expected total energy is \(nk(E_*+o(1))\) by hollowness, and their empirical off-diagonal overlaps concentrate at \(q_*+o(1)\) uniformly over \(x\), by independence over sites and boundedness. Coordinatewise majority of the \(k\) samples has error probability at most \(\epsilon_k\) in estimating \(X_i\), since the sign bias toward \(x_i\) is at least \(c\). Thus \(H(X\mid Y^1,\ldots,Y^k)\le nH_2(\epsilon_k)\). Uniform mean entropy and energy assumptions can instead be replaced by lower bounds when \(\beta\ge0\), with the indicated errors.

[증명] For each fixed enlarged tolerance for \(Q_k\) the joint samples lie inside its window with conditional probability tending to one uniformly over seeds. Remove the event of its complement in the entropy upper: if its mass is \(\delta_n\), its contribution to the total Shannon entropy is at most \(H_2(\delta_n)+\delta_n kn\log2\). On \(\|A\|\le K\) the energy change from removing it is \(O(\delta_n knK)\). The Gibbs entropy inequality on the retained event therefore bounds the output entropy by the log constrained partition function minus \(nk\beta E_*+o(n)\). Combine with the preceding conditional entropy identity, take the size limit, then shrink the overlap window. The pressure in any nonempty fixed overlap window concentrates under Gaussian disorder, since it has normalized Lipschitz constant \(O(k\beta/\sqrt n)\). The matrix-overlap Parisi upper follows from Lemma 2 in Panchenko's vector-spin paper, with all species having the same pure two-spin coefficient \(\beta/\sqrt2\) and spin law uniform on \(\{\pm1\}^k\). Add \(k\log2\) for counting measure. Its fixed-overlap sharpness for the **unrestricted neighbors** follows by Theorem 2; it does not impose stable rows on these neighbors. [Panchenko, Lemma 2 and Theorem 2](https://arxiv.org/pdf/1512.04441)

[증명] As a concrete profile choice on a compact field interval use \(f_i=\ell+d h_i(x)\) with \(c\le f_i\le1\). Write \(M_j=n^{-1}x^\top A^j x\), \(M_1=2e\). Then \(u=\ell x+d Ax\),
\[
 q_*=\ell^2+2\ell d M_1+d^2 M_2,\qquad
 2 E_*=\ell^2 M_1+2\ell d M_2+d^2 M_3 .
\]
Thus the auxiliary energy is controlled by the same three one-state spectral moments used in the row and Rayleigh bounds. In particular \(M_2=m^2+v\), \(M_3=m^3+2mv+va\), where \(a\) is the Rayleigh quotient of the normalized residual. The entropy \(h_*\) uses only the one-state empirical field law. With general fields one may clip \(f\) and control its quadratic energy by an operator norm and the RMS clipping error. No clipping is needed on a compact law and feasible affine trial.

[증명] For \(q_*=1\) all scalar signs agree and the overlap window must be interpreted by the same limiting prescription; choosing \(f\equiv1\) simply recovers the unconstrained thermodynamic energy-shell upper at inverse temperature \(k\beta\). A useful improvement needs a nonconstant channel, or other information about the fields. For fixed \(e\), controlling the fully unrestricted stable count also requires taking a supremum over the seed profiles that can occur. A value for one profile alone does not suffice.
