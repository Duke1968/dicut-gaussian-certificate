# Gaussian certificate for the two-type directed test

This directory supports Proposition 13.2 and Appendix H of the merged article.

## Original files

The following files are byte-for-byte copies of the supplied hardness package:

- `verify_dicut_0828427_mpfr.c`
- `mpfr_min_local.h`
- `verify_dicut_0828427_mpfr_output.txt`
- `verify_exact_parameters.py`

The C program certifies the Gaussian inequality by MPFR evaluation, analytic
quadrature error bounds, outward allowances, and adaptive subdivision. It does
not implement a Lean proof, and it does not verify the combinatorial reduction.
The exact-parameter script checks the rational test data and derived ratios.
The variable called `L` in the source/output is denoted by `H_G` in Appendix H.

## Reproduction

Use a C11 compiler, the GMP header/library, MPFR, and the C math library. Compile
without fast-math or unsafe floating-point reassociation; use round-to-nearest
binary64 arithmetic (53-bit significand). In an ordinary development installation:

```sh
cc -O2 -std=c11 -Wall -Wextra verify_dicut_0828427_mpfr.c \
  -lmpfr -lgmp -lm -o verify_dicut
./verify_dicut
python3 verify_exact_parameters.py
```

The `-O2` option is a C compiler option; it is not Python's `-O` option. The
commands above do not invoke the separate Lean or arity-four projects.

The 11 September 2026 replay used the exact compilation command below because
that Linux installation exposed the versioned MPFR shared library directly:

```sh
cc -O2 -std=c11 -Wall -Wextra verify_dicut_0828427_mpfr.c \
  -l:libmpfr.so.6 -lgmp -lm -o verify_dicut
```

The compiler reported two unused-constant warnings (`LIP_A`, `LIP_B`); compilation
and both verification commands succeeded. The new full replay took 23.37 seconds
in the recorded environment; this is a measurement of that run, not a runtime
prediction for another computer.

## New records

`replay_2026_09_11.txt` is byte-for-byte identical to the original supplied output.
It records 256-bit precision, 4,000 trapezoidal panels, 595 visited cells, 298
pruned cells, and maximum reached depth 23. `exact_parameters_2026_09_11.txt`,
`environment_2026_09_11.txt`, and `compile_2026_09_11.txt` record the new parameter
check, environment, and compilation. No original verifier or parameter was changed.

Appendix H additionally accounts for final binary64 assembly with an absolute
10^-12 allowance. The recorded minimum pruning margin exceeds 8.42e-9, which also
covers the difference between the binary64 comparison target and the exact
rational target. Acceptance is against the exact bound 58213/1000000.

The local `SHA256SUMS` identifies this supplied subset and its new records. It is
not the original hardness package's 15-file manifest, which also covered its
standalone manuscript and publisher template. The originals are retained in the
complete author bundle. Hashes establish file identity, not mathematical validity.
