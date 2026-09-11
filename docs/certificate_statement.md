# Mathematical statement and its role

This snapshot supports Proposition 13.2 of Donglei Du,
*Concave Roofs and Downward Recovery for DR-Submodular Polynomial Maximization:
Approximation and Explicit-Input Hardness*, manuscript dated 11 September 2026.
Its analytical proof is in Appendix H and its rational parameter calculations
are in Appendix I. The three-page PDF in this folder reproduces pages 61--63
of that manuscript without changing their text or mathematical content.
The `.tex` files are unchanged source fragments, not a standalone LaTeX project;
their cross-references and numerical citation labels refer to the full article.

## Gaussian profile

Let Phi be the standard normal cumulative distribution function. For a
standard bivariate normal vector (Z,Z') with correlation rho, define

\[
\Gamma_\rho(a,b)
=\Pr[Z\le\Phi^{-1}(a),\ Z'\le\Phi^{-1}(b)],
\qquad D_\rho(a,b)=a-\Gamma_\rho(a,b),
\]

with endpoint values defined by continuity. Put

\[
\rho_{AA}=-\frac{977403}{1355500},\qquad
\rho_{BA}=-\sqrt{\frac{2135637}{24580637}},\qquad
\rho_{BB}=-\frac{933}{9067},
\]

and

\[
\Psi(a,b)=\frac{1493}{10000}D_{\rho_{AA}}(a,a)
+\frac{6627}{10000}D_{\rho_{BA}}(b,a)
+\frac{1880}{10000}D_{\rho_{BB}}(b,b).
\]

The certified proposition is

\[
\Psi(a,b)\le\frac{58213}{1000000}
+\frac{64713}{100000}
\left(\frac a{1000000}+\frac{999999b}{1000000}\right)
\qquad((a,b)\in[0,1]^2).
\]

## Exact test parameters

\[
\pi_A=10^{-6},\quad\pi_B=1-10^{-6},\quad
q_A=\frac{2289}{5000},\quad q_B=\frac{933}{10000},
\]

\[
W_{AA}=\frac{1493}{10000},\quad W_{BA}=\frac{6627}{10000},\quad
W_{BB}=\frac{1880}{10000},\quad W_{AB}=0,
\]

\[
p_{AA}=\frac{73}{500}q_A^2,\qquad p_{BA}=p_{BB}=0.
\]

Here p_st is the probability of the pair (1,1), and the other atoms are
q_s-p_st, q_t-p_st, and 1-q_s-q_t+p_st. The exact derived quantities are

\[
\mu=\frac{186600729}{2000000000},\quad
C=\frac{17893931095731}{125000000000000},\quad
\beta=\frac{58213}{1000000},\quad\lambda=\frac{64713}{100000},
\]

\[
\frac{\beta+\lambda\mu}{C}
=\frac{118590464878885}{143151448765848}.
\]

## Proof scope and existing replay

The C verifier covers the continuum of Gaussian profiles by adaptive
subdivision with derivative enclosures. Its argument uses the analytic
quadrature remainder and rounding-error allowances specified in Appendix H.
It is an MPFR-based computer-assisted proof, rather than an exact-rational
or Lean formalization. In the program and its output, `L` denotes the
quantity denoted by H_G in the manuscript.

The supplied original output and the separate replay record dated
11 September 2026 are byte-for-byte identical. They report 256-bit MPFR,
4,000 trapezoidal panels, 595 visited cells, 298 certified/pruned cells,
and maximum subdivision depth 23. The minimum recorded pruning margin is
8.4277705231228239e-9. Appendix H includes an additional absolute 1e-12
allowance for the final binary64 cell-bound assembly. The exact mathematical
target is 58213/1000000, not its rounded binary64 display.

The Python script separately checks rational parameters and derived ratios;
it does not certify the Gaussian inequality on its own. The UGC-hardness
conclusion also uses the analytical reduction in Sections 11--13 of the
full manuscript. Neither that reduction nor the separate degree-twelve
Lean and arity-four recovery proofs is a conclusion of this program.

No mathematical verifier was rerun when this GitHub publication kit was
prepared. The new checks were limited to file identity, extraction fidelity,
and manuscript-insertion compatibility.
