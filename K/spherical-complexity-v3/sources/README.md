# Primary sources and their use in the manuscript

The source links identify the editions used. The current manuscript and its certificate suites are independent of local paper downloads.

## Primary preprints

| Paper and local file | Passages and scope |
|---|---|
| McKenna and Wu, [arXiv:2611.08374v1](https://arxiv.org/abs/2611.08374v1) | Remark 3.6, printed p. 15, discusses the difficulty of rigorously computing a spherical quenched complexity that differs from the annealed value. The paper's model-specific computations concern Ising spin glasses. The remark supplies historical context. |
| Subag, [arXiv:2601.15966v1](https://arxiv.org/abs/2601.15966v1), [ICM proceedings, vol. 6](https://doi.org/10.1137/25M1806557) | Section 3.1 surveys annealed and quenched counts. Theorems 3.1 and 3.2 give an annealed formula and a pure-model quenched result, respectively. The section distinguishes energy constraints from radial-derivative constraints and discusses mixed-model results. |
| Kent-Dobias, [arXiv:2306.12752v1](https://arxiv.org/abs/2306.12752v1), [published article](https://doi.org/10.1209/0295-5075/acf521) | Equations (2) to (4) introduce counts at fixed energy and stability and their replica computation. Figure 2 illustrates a 3+5 mixture. Equation (14) gives the fixed-energy and stability bifurcation line used to derive the two thresholds in this mixture. |

## Complexity and the ground state

| Source | Result used or compared |
|---|---|
| Auffinger and Ben Arous, [published paper](https://doi.org/10.1214/13-AOP862), [author manuscript](https://arxiv.org/pdf/1110.5872) | Theorems 1.1 and 1.4 give the annealed exponential rates at fixed index and for the total energy-restricted count. The symmetry in law under changing the sign of the Hamiltonian exchanges minima and maxima. |
| Chen and Sen, [published paper](https://doi.org/10.1007/s00220-016-2808-3), [author manuscript](https://arxiv.org/pdf/1512.08492) | Theorem 1 is the zero-temperature Parisi variational principle for the spherical ground-state energy. It concerns the maximal energy of a sample. |
| Auffinger and Zhou, [published paper](https://doi.org/10.1007/s00220-025-05487-z) | Use the journal numbering. Equation (3) defines the scalar equation for the 1-RSB boundary. Theorem 1(1) classifies 2+3, and Theorem 1(2)(a) to (c) classifies the three zero-temperature branches for 2+s with s at least 4. In the published Theorem 1(2a), the right endpoint belongs to 1-RSB. Lemma 22 and the construction in the proof of Theorem 1(2b) give the contact used here. Equations (47) and (48) are written in the FRSB case of that proof. The publisher HTML locates Lemma 22 in the 2+s discussion immediately after Lemma 21. Its hypothesis is the open 1-FRSB sector and its conclusion concerns the unique interior zero of the scalar function. In this revision a direct dual variational certificate proves optimality of the representative profile. |
| Belius and Schmidt, [arXiv:2207.14361v1](https://arxiv.org/pdf/2207.14361v1) | Theorem 1.1 proves exponential matching of the two moments for local maxima with radial derivative in shrinking windows about a point in the stated range. Energy is integrated out. Theorem 3.1 treats the overlap comparison in their proof. |
| Ben Arous, Subag and Zeitouni, [published paper](https://doi.org/10.1002/cpa.21875), [author manuscript](https://arxiv.org/pdf/1804.10573) | Condition M and Lemma 9 concern deep critical points with energy and radial-derivative marks in the perturbative regime. Proposition 31 provides mixtures near a pure model satisfying Condition M. |
| Subag and Zeitouni, [published paper](https://doi.org/10.1063/5.0070582), [author manuscript](https://arxiv.org/pdf/2109.03163) | Theorem 1 and Corollary 2 treat pure spherical models with p at least 32. For thresholds above the bottom, Corollary 2 identifies the limit in probability of the normalized logarithm of the cumulative count. |
| Subag, [published paper](https://doi.org/10.1002/cpa.21922), [author manuscript](https://arxiv.org/pdf/1812.04588) | Lemma 3 proves a uniform Hessian spectral-edge estimate for a general mixture. The manuscript's projective Morse argument derives its own uniform estimate for interior eigenvalue quantiles. |

## Probability and topology

| Source | Result used |
|---|---|
| Azaïs and Wschebor, [Wiley, Chapter 6](https://doi.org/10.1002/9780470434642.ch6), [authors' text](https://www.math.univ-toulouse.fr/~azais/styles/other/student/level.pdf) | Theorem 6.2 gives the Rice expectation, Theorem 6.3 gives factorial moments for distinct points, and Theorem 6.4 allows weights. For two marked points one applies the weighted formula to the product field away from the diagonal and then exhausts the domain. |
| Borell, [published paper](https://doi.org/10.1007/BF01425510), [scan of the article](https://dornsife.usc.edu/sergey-lototsky/wp-content/uploads/sites/211/2023/06/Borell-Subspace-original.pdf) | Theorem 3.1 gives the Gaussian enlargement inequality used to amplify the probability of robust maxima. |
| Hatcher, [Algebraic Topology, author's text](https://pi.math.cornell.edu/~hatcher/AT/AT.pdf) | Example 2.42 computes the cellular boundary maps for real projective space. They vanish with coefficients in the field of two elements. |
| Milnor, [Morse Theory, original text](https://luis.impa.br/aulas/topdif/Milnor_MorseTheory.pdf) | Theorems 3.1 and 3.2 give sublevel deformation across a regular interval and cell attachment at an isolated nondegenerate critical point. These justify the projective sublevel selectors. |


## Fixed-energy additions in v3

* The two model-specific crossing energies are obtained by inserting the annealed all-index and maximum optimizers into equation (14). The phase lines in the two papers use different printed normalizations of the energy-independent term. The derivation in the introduction states the convention. [Kent-Dobias, Eq. (14)](https://arxiv.org/pdf/2306.12752) · [Kent-Dobias and Kurchan, Sec. VII.B, Eq. (68)](https://kent-dobias.com/files/Kent-Dobias_2023_How.pdf)
* The all-index FRSB numbers are numerical stationary evaluations at signed energy minus E with the stability extremized. The published worked examples in Sec. VIII are for different mixtures. [Kent-Dobias and Kurchan, Eq. (54)](https://doi.org/10.1103/PhysRevE.107.064111)
* Remark 3.6 discusses the difficulty of computing the different quenched rate. The interior results of this manuscript give strict inequalities, asymptotics and bounds. [McKenna and Wu, Remark 3.6](https://arxiv.org/html/2611.08374v1#S3.SS1)
* The corrected v4 of the near-ground paper gives the radial mark, Hessian bound and separation of near-ground components for even models without full RSB endpoint behavior. [Sellke, Proposition 1.2, Theorem 1.3 and Corollary 1.5](https://arxiv.org/html/2409.15728v4#S1.SS1)
* The Gaussian regularization estimate is uniform under deterministic shifts and supplies a Wegner bound for the log determinant. [Aizenman et al., Theorem 1, (1.8)](https://arxiv.org/pdf/1509.01799)
* The pure-six band cap follows from the even pure ground energy and the one-point rate. [Auffinger, Ben Arous and Černý, Theorems 2.5 and 2.12](https://arxiv.org/pdf/1003.1129)
