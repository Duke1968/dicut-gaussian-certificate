# Gaussian soundness certificate for cardinality-constrained Max-DiCut

[Zenodo v1.0.1](https://doi.org/10.5281/zenodo.25870940) · [Tagged source](https://github.com/Duke1968/dicut-gaussian-certificate/tree/v1.0.1) · [Citation metadata](CITATION.cff)

## Archival edition v1.0.1

This edition preserves the [v1.0.0 verifier, parameters and transcripts](https://github.com/Duke1968/dicut-gaussian-certificate/tree/v1.0.0) for [Appendices H and I](https://arxiv.org/abs/2610.04027v1). The MIT license covers the original verifier code. The manuscript extracts retain their separate terms.

**Author:** Donglei Du  
**Prepared snapshot version:** 1.0.0

This repository accompanies Proposition 13.2 and Appendices H--I of
*Concave Roofs and Downward Recovery for DR-Submodular Polynomial Maximization:
Approximation and Explicit-Input Hardness* (11 September 2026 manuscript).

Start with [the exact statement and scope](docs/certificate_statement.md)
and [the original analytical appendices](docs/appendices_H_I.pdf).
The proof concerns one affine Gaussian inequality over the entire profile
square; the computational-hardness reduction is given in the full article.

## Files

- [`certificate/`](certificate/): the unchanged ten-file ancillary snapshot,
  including C verifier, local MPFR header, rational-parameter script, original
  output, and the replay/environment/compilation records from 11 September 2026.
- [`certificate/README.md`](certificate/README.md): build and reproduction commands.
- [`docs/`](docs/): the precise statement, original Appendix H/I source fragments,
  and their three-page PDF extract.
- [`SNAPSHOT_SHA256SUMS`](SNAPSHOT_SHA256SUMS): hashes of every file under
  `certificate/` and `docs/`.
- [`PUBLICATION_PROVENANCE.json`](PUBLICATION_PROVENANCE.json): source identities
  and the scope of the publication-preparation checks.

The ten files under `certificate/` are byte-for-byte copies of
`anc/explicit_input_hardness/` in the merged source package. The internal
`certificate/SHA256SUMS` is preserved unchanged; it lists the other nine files.

## Checking file identity

From the repository root on macOS:

```sh
shasum -a 256 -c SNAPSHOT_SHA256SUMS
```

From the repository root on a system with GNU coreutils:

```sh
sha256sum -c SNAPSHOT_SHA256SUMS
```

These commands check identity, not mathematical correctness. The manuscript's
error bounds and the verifier's coverage argument supply the proof obligations.

## Reproducing the computation

See [`certificate/README.md`](certificate/README.md) for the exact recorded
Linux environment and compilation command. With an ordinary C11 development
installation providing GMP and MPFR, run from `certificate/`:

```sh
cc -O2 -std=c11 -Wall -Wextra verify_dicut_0828427_mpfr.c \
  -lmpfr -lgmp -lm -o verify_dicut
./verify_dicut
python3 verify_exact_parameters.py
```

Use round-to-nearest binary64 arithmetic and no fast-math or unsafe
floating-point reassociation. The included local MPFR header is part of the
preserved source; the environment record identifies the tested library and
compiler. The documented replay is on Linux x86_64, not a newly tested macOS
build. Software installation is unnecessary merely to read or publish the files.

Do not overwrite the archived output when running a new replay. The two original
unused-constant compiler warnings are recorded in the compilation transcript.
These commands do not invoke either of the article's other verification projects.

## Version citation

The [version 1.0.1 archive](https://doi.org/10.5281/zenodo.25870940) preserves the verifier and certificates from [commit cbca544a](https://github.com/Duke1968/dicut-gaussian-certificate/tree/cbca544a2f248558f6303590214485f15562b7d4).

Use the repository's versioned release together with its full commit identifier
and the checksum of the named release ZIP. `CITATION.cff` supplies the software
title, author and archival version.

## License

The original verifier code authored for this project is licensed under
the MIT License; see LICENSE.

Third-party code and dependencies retain their respective licenses.
The MIT License does not override any existing third-party notices.

The manuscript PDF and LaTeX extracts in docs/ are excluded from this
software license.

Please cite the accompanying paper and the version of the certificate
used in your work.
