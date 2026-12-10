# Endpoint inequality for general c (version 0.2 note, 10 December 2026)

Claim: Psi(q;e,e) <= Sigma(e) + H((1-q)/2) holds for every c in (0,1), p >= 3, not only for (0.9,4).
This note only records where c enters; it adds no new argument. Line numbers refer to the files in this package.

Proof of the inequality: `evidence/certify-even/PROOF.md`, lines 136-137 (written for (0.9,4)). Its steps:

1. Pair formula. `evidence/second-moment/PROOF.md`, lines 77-79 (Prop P2): Psi(q;e1,e2) = log 2 + H(w_q) + sup_t { -1/2 x^T Gamma(q)^{-1} x + sum_rho w_rho J_{C_rho}(t_rho/w_rho - b 1) }.
   c enters only through Gamma(q) and the site covariances C_rho, whose general-c form is at line 62 (C_rho = [[xi'(1), sigma_rho xi'(q)], [sigma_rho xi'(q), xi'(1)]], with xi(q) = (c q^2 + (1-c) q^p)/2).
2. Annealed formula. `evidence/annealed/PROOF.md`, lines 101-102, stated for 0 < c < 1, p >= 3 (Theorem A, line 108).
   The covariance M of (e, r) is q-independent and given for general c at line 68; the decomposition it rests on is at lines 57-59.
3. The remaining steps carry no c:
   - Phi_2 <= Phi for |r| < 1 (bivariate Gaussian tail below the marginal tail);
   - concavity of J (`evidence/annealed/PROOF.md`, line 80);
   - a Gaussian rate with (T_h, E, E') fixed is at least the marginal rate of (T_h, E).

Status: the inequality inherits the label of Prop P2 as given in version 0.1 (not upgraded here).
The interval certificates that use it (choice of q1 per e-strip, `evidence/certify-even/PROOF.md`, line 138, and the copies in `evidence/new/explicit-c2/calc/`) are unchanged.
