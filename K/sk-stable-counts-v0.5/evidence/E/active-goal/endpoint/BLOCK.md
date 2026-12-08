# A positive cost for simultaneous single-spin stability under the Gibbs law

[증명] Let $A_{ij}=A_{ji}=g_{ij}/\sqrt n$ for independent standard normal bonds, $A_{ii}=0$, $H(x)=x^tAx/2$, and $h_i(x)=x_i(Ax)_i$. Write $G_\beta(x)=e^{\beta H(x)}/Z_\beta$. For each fixed $0\le\beta<\infty$ define
\[
 p=(1+\exp(8.2\beta))^{-1},\quad
 \alpha=\left(\frac{p}{9600(1+\beta)}\right)^2,\quad
 \kappa(\beta)=\alpha p/3200.
\]
With probability tending to one in the bonds,
\[
 G_\beta\{h_i\ge0\ \forall i,\ H/n\ge .65\}
 \le 2\exp[-p\lfloor\alpha n\rfloor/3200].
\]
The constants are conservative. The proof uses the full energy and the stability constraints, with no variance cut on the counted states.

[증명] Put $k=\lfloor\alpha n\rfloor$, and choose a uniform $k$-subset $S$ independently of the graph. With probability tending to one over the matrix, its norm is at most $2.01$ and at least three quarters of the sets $S$ satisfy $\|A_{SS}\|\le3\sqrt{k/n}$. Indeed, on the unit sphere of dimension $k$, the increment variance of $u^tA_{SS}u$ is bounded by $4(1-\langle u,v\rangle^2)/n\le 4\|u-v\|^2/n$. This follows by adding an independent diagonal of variance $2/n$ and expanding the squared Frobenius norm. Gaussian comparison with $2g\cdot u/\sqrt n$ bounds the mean of its maximum by $2\sqrt{k/n}$, also for the negative matrix. Both maxima are $\sqrt{2/n}$-Lipschitz in the bonds. Gaussian variance control and Chebyshev imply failure probability $O(1/k)$ for each fixed block. For the full matrix, use $k=n$ with threshold $2.01$. Markov's inequality on the fraction of bad blocks proves the assertion about their abundance. [Tropp, Theorem 10.18 and Corollary 3.9](https://tropp.caltech.edu/notes/Tro21-Probability-High-LN-corr.pdf)

[증명] Work on this matrix event. Every state in the displayed Gibbs event satisfies $n^{-1}\sum h_i\ge1.3$, $n^{-1}\sum h_i^2\le2.01^2$, and $h_i\ge0$. Consequently more than $.02n$ of its fields are in $[.2,4]$. The sum on $h_i<.2$ is at most $.2n$, and the sum on $h_i>4$ is at most $2.01^2n/4$. Dividing the remaining sum by 4 gives this count. For each such state a random $S$ samples at least $.01k$ of these fields with probability tending to one uniformly in the state. The hypergeometric variance is at most $k/4$. Combining this with the good-block fraction, at least half of the choices of $S$ have both properties, for all sufficiently large $n$.

[증명] Given a good $S$ and fixed exterior $x_{S^c}$, let $b_i=(A_{S S^c}x_{S^c})_i$ and $I=\{i\in S:.1\le |b_i|\le4.1\}$. Write $s=x_S$. At most $900\alpha k$ sites have $|(A_{SS}s)_i|\ge.1$, since $\|A_{SS}s\|^2\le 9\alpha k$. If $S$ sampled $.01k$ of the moderate aligned fields above, then $|I|\ge k/200$, using $900\alpha\le p/400\le.005$. Any stable interior assignment, for this exterior, has at most $900\alpha k$ mismatches $s_i b_i<0$ on $I$. Each mismatch would otherwise have a negative full aligned field. The set $I$ depends only on the frozen exterior and the matrix.

[증명] In the product spin law proportional to $\exp(\beta\sum b_i s_i)$, mismatches are independent and each has probability at least $p$ on $I$. When $|I|\ge k/200$, their total has mean $\mu\ge pk/200$. The probability of at most $900\alpha k\le\mu/2$ mismatches is at most $e^{-\mu/8}\le e^{-pk/1600}$. For example, applying Markov to $2^{-N}$ and using $1-x\le e^{-x}$ proves this inequality since $(1-\log2)/2>1/8$. Restoring the internal Gibbs energy scales event probabilities by at most $\exp(\beta k\|A_{SS}\|)\le e^{pk/3200}$, using the ratio of the largest and smallest possible exponential factors. Conditional on any frozen exterior with qualifying $I$, the Gibbs mass of stable interiors is at most $e^{-pk/3200}$. Sum over exteriors and average over good choices of $S$. Each full state counted in the statement contributes to at least half of all choices, which gives the factor 2. The fixed-$\beta$ order of limits ensures $k\to\infty$.

## Consequences for the local exponent

[증명] Put $p_{\rm SK}(\beta)=\lim_n n^{-1}\mathbb E\log Z_\beta$ and $P=\lim_n n^{-1}\max H$. For each $e>.65$ take an energy window of radius $r<e-.65$. Removing the Gibbs weight on it, letting $n\to\infty$ and then $r\downarrow0$, gives the quenched upper
\[
 S_{\rm st}^+(e)\le [p_{\rm SK}(\beta)-\beta e-\kappa(\beta)]_+ .
\]
Here (S^+) is the sequential limsup of the mean of (n^{-1}\log(1+Y)). The same upper applies in probability with any positive slack. The normalized logarithm of the count is bounded, and (n^{-1}\log Z_\beta) has variance (O_\beta(1/n)) by its Gaussian Lipschitz bound. [Talagrand, Theorem 1.1](https://annals.math.princeton.edu/wp-content/uploads/annals-v163-n1-p04.pdf)

[증명] In particular, for every $.65<e<P$, the stable complexity is strictly below the complexity of the **unrestricted energy shell**. To verify the comparator, choose a minimizer $\beta_e$ of $p_{\rm SK}(\beta)-\beta e$ over $\beta\ge0$. This function tends to infinity since $p_{\rm SK}(\beta)\ge\beta P$. Its minimizer is positive since a direct Jensen bound gives $\log2\le p_{\rm SK}(\beta)\le\log2+\beta^2/4$. Here the lower bound follows by averaging $H$ over configurations. Differentiability gives $p'_{\rm SK}(\beta_e)=e$. For fixed $r>0$, Chernoff's inequality at $\beta_e\pm t$ bounds each Gibbs energy tail outside $e\pm r$ by $e^{-ntr/2}$ with high disorder probability, on choosing a fixed sufficiently small $t>0$ and using pressure concentration. Removing the weights in the shell, then sending $r\downarrow0$, identifies its quenched log count per spin as $S_{\rm all}(e)=p_{\rm SK}(\beta_e)-\beta_e e\ge\beta_e(P-e)>0$. The positive-part inequality above gives $S_{\rm st}^+(e)<S_{\rm all}(e)$. The comparator counts stable and unstable configurations together. This strict inequality supplies neither an exact stable complexity nor a positive stable lower bound. [Panchenko, Theorem 1](https://arxiv.org/pdf/0709.1514#page=2) · [Auffinger and Chen, Theorem 1](https://arxiv.org/pdf/1606.05335)

[증명] An energy-shell entropy lower bound cannot be transferred to stable counts merely by relaxing configurations uphill. Such a transfer would require a bound on the sizes of attraction basins and control of the final energies. The block calculation controls Gibbs mass in the opposite direction. The usual exponential Markov interpolation from the annealed partition function would also replace the quenched pressure by a generally larger number.
