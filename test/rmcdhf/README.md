# MCDHF source checks and regression utilities

## Source checks

Run from the RelAtom root after configuring a full checkout with
`BUILD_TESTING=ON`. Use the path to your own configured build.

```fish
set build_dir ../temp/tests/relatom-gf16
ctest --test-dir "$build_dir" -R '^f2018_mcdhf_source_(layout|rejections)$' \
    --no-tests=error --output-on-failure
```

[Source layout](check_source_layout.py) pins the original upstream and F2018
compatibility manifests. It rejects retired solver directories and targets,
and application copies of shared Fortran files or modules. Serial and MPI may
use the same local filenames. The nine module names in `APP_VARIANTS` have
separate implementations in the two programs. Review any new split explicitly
so removing the shared copy cannot hide an accidental duplicate. The shared
radial solver lives in `src/apps/mcdhf/common/`. The two driver directories
are `src/apps/mcdhf/serial/` and `src/apps/mcdhf/mpi/`.

The configured target list and feature switches determine which applications
are enabled. For each enabled solver and for `rmcdhf_common`, the sources in
`compile_commands.json` must match the Fortran files in that target's directory.
Test drivers can compile the same sources separately. Keep these source
directories in the checkout even for a partial build. Reconfigure after
changing a target's source list.

[Rejection tests](test_source_layout.py) create isolated source and build fixtures
and verify both the accepted cases and the reason for each rejection.
Use the [historical checks](../archive/README.md) to investigate migration
records. Numerical changes still require the relevant solver and output tests.

## Retained utilities

This directory contains shared readers and comparison utilities for the original
RMCDHF programs. The four `rmcdhf_orbopt*` programs and their
dedicated runners, SLURM templates, fixtures and policy tests were removed on
2026-11-08. See the [historical results](../../docs/archive/orbopt/evidence-0024-orbopt-as2-diagnostics.md)
for trials of the retired programs.

- The rejected strict/diagnostic variants and their dedicated tests were removed
  on 2026-11-11; see [retirement scope](../../docs/implemented/adr-0002-retire-strict-and-diagnostic-rmcdhf.md).
- `compare_rwfn.py`, `compare_sum.py`, `crosscheck_rwfn.py` and
  `compare_fine_structure.py` remain generic readers/comparison utilities.

CMake registers the original-program tests under `test/f2018`. The fixed-sweep
comparison driver writes its own TOML fixture and has no dependency on retired solvers.
Configure and compile using the [RelAtom build instructions](../../manual/build.md).
Use CTest to run the registered regressions.

```fish
ctest --test-dir build-gf16 \
  -R 'f2018_first_sweep_driver|f2018_ci_damping_mcdhf' --output-on-failure
```

These small software fixtures do not establish physical or active-space convergence.

## Independent radial derivative check

[weak_radial_derivative.py](weak_radial_derivative.py) checks the derivative
part of the radial Dirac integral using exact polynomial panel coefficients.
Run it without arguments for the analytic refinement check, or pass a native
wavefunction to inspect same-κ pairs. Supply `--speed-of-light` if the calculation
uses a nondefault value. Compare both the directional gap and the variation
across interpolation degrees. This offline diagnostic extends truncated
orbitals with zeros. It does not replace production quadrature.

```fish
../relatom-workflows/.venv/bin/python test/rmcdhf/weak_radial_derivative.py
```
