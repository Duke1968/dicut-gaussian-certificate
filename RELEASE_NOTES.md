# Gaussian certificate v1.0.0

This release packages the source and proof records supporting Proposition 13.2
of *Concave Roofs and Downward Recovery for DR-Submodular Polynomial
Maximization: Approximation and Explicit-Input Hardness*.

The `certificate/` directory is identical to `anc/explicit_input_hardness/`
in the merged manuscript's source. `docs/` includes the exact statement and
unchanged analytical appendices. The original verifier, local header, exact
parameter script, and all existing replay records are unchanged.

The recorded Gaussian replay uses 256-bit MPFR, 4,000 trapezoidal panels,
595 visited cells, 298 pruned cells, and maximum subdivision depth 23.
Appendix H supplies the analytic and numerical error analysis. The Python
check covers the rational parameters, not the continuum inequality.

Release assets:
- `dicut_gaussian_certificate_v1.0.0.zip`
- `RELEASE_SHA256SUMS`

The named ZIP is the prepared scientific snapshot. GitHub's automatically
generated source archive is a separate file and has a different checksum.

Publishing this release does not constitute a new mathematical replay.
The separate degree-twelve Lean and arity-four recovery artifacts are outside
this repository.
