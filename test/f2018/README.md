# F2018 compatibility regressions

These are software checks. They do not establish atomic-model convergence or
physical accuracy. The strict `check.py` runner requires GNU Fortran 16 and
ships a warning budget for the 16.2 series, including the server's 16.2.1.
For toolchain setup, see the [RelAtom build instructions](../../manual/build.md).

The regular CMake/CTest flow registers:

- `f2018_nmtejj_parity`: 22,701 integer lookup
  inputs per implementation, compared with a frozen stdout SHA-256 from the
  d1260ba GNU 15.3.0 legacy libraries. The fixture records the original source
  hashes. These cover hits, misses, all three table branches and the upper guard.
- `f2018_storage_bytes`: scalar, empty, multidimensional, strided and packed
  intrinsic payloads. Arrays must be allocated/associated when passed.
- `f2018_system_paths`: real production POSIX/MPI helper interfaces in a
  disposable directory; no MPI launcher is required for the successful helper
  path. Tests include quoted paths, failure states, short buffers, shell wait
  status, exit status and buffered file output. Run on Linux/POSIX.

The separate baseline comparison uses two independent builds that read `nucleus.nml`
and V3 descriptors and write the current radial and mixing streams. It prepares a
synthetic finite-nucleus Z=10 `1s^2` descriptor and header with the V3
`RCSFS_TEST_CLI`, copies the same input bytes to each run directory, runs
preparation followed by **one SCF iteration**, and compares binary
wavefunction/mixing/spin-angular outputs for the serial `mcdhf` solver. Match compiler,
math library, options and thread counts; the script does not certify the supplied
binary directories' provenance automatically.

```fish
set suite_venv (realpath ../relatom-workflows/.venv)
set -gx RCSFS_TEST_CLI "$suite_venv/bin/rcsfs"
set -gx TMPDIR (realpath ../temp/tests)
"$suite_venv/bin/python" test/f2018/compare_first_sweep.py \
  --reference-bindir ../temp/tests/suite-f2018-reference/bin \
  --candidate-bindir ../temp/tests/suite-f2018-candidate/bin \
  --output ../temp/tests/suite-f2018-first-sweep
```

The output directory must not already exist. Inputs, stdout/stderr and per-file
hashes remain there for diagnosis. Success is byte equality; tolerances are not
relaxed if a difference occurs. This check does not cover CI damping, multi-root
SCF convergence, full RCI or transition properties.

The interface stage additionally registers `f2018_linear_algebra_contracts`,
`f2018_interface_rejections`, and `f2018_mpi_contracts_1/2/4`. These exercise
LP64 BLAS/LAPACK values, rejected invalid call patterns, and actual MPI payloads.
`f2018_blas_lapack_config` exercises the configure-time LP64 checks with
same-symbol static fixtures. It reconfigures a previously successful build
and verifies rejection of a requested ILP64 interface, a 64-bit default
integer caller, and ILP64 in either library position. The project runs the
same probes against the libraries selected for each actual build.
The MPI contracts use `mpi_f08` datatypes and statuses, with point-to-point
messages and a variable-count gather containing zero-length contributions.
They also exercise all four in-place reduction helpers with zero elements,
1,093,303 double precision values (the Ge AS5 Slater table length), and
2,186,606 integers. The root-only checks verify that workers retain their inputs.
To reproduce the former ifx stack failure on Linux, run the tests under an
8 MiB stack limit in a configured build with MPI enabled.

```fish
prlimit --stack=8388608 -- ctest --test-dir "$build_dir" --output-on-failure -R '^f2018_mpi_contracts_[124]$'
```

`f2018_mpi_count_overflow_2/4` require a diagnostic and nonzero exit when only
rank 1 exceeds the default MPI count range. The indexed MCP sparse writer
regressions cover occupied and empty ranks at 2 and 4 processes.
The orbopt programs are retired; their old binaries are not current test targets.

`f2018_davidson_contracts` calls production
`estimate_sparse_initial_basis`,
`multiply_sparse_symmetric_matrix`, and `solve_davidson_eigenpairs`. They check diagonal
initial estimates, sparse multiplication, and the lowest eigenpair of a fully
coupled 6-by-6 tridiagonal matrix against its analytic eigenvalue and residual
(1e-12). These protect the callback interfaces and the MGS zero-column boundary.
`f2018_davidson_early` additionally exercises
an isolated 2-by-2 block with analytic lowest eigenvalue 1. A directly converged
residual must be accepted before preconditioning/MGS, even in the first loops;
the energy/coefficient three-loop guards remain unchanged. Both cases check
finite values, eigenvalues, explicit residuals and normalization at 1e-12.

The [Davidson lifecycle fixture](davidson_lifecycle.F90) runs as
`f2018_davidson_lifecycle` and `f2018_davidson_lifecycle_mpi` (two ranks).
It checks zero counters on early failures, including a short workspace on
the last rank. On diag(1,…,6) it perturbs the first product by −0.25 on the
first component and requires independent verification to return −1004.
The next clean solve and an outer solve with a local nested callback must
match the two reference eigenpairs bit for bit. The same session switches
between one and two roots, exhausts a one-step budget and rejects nonfinite
initial and expansion batches without counting them. A coupled matrix checks
all diagonal bits for 0.5, 0.1 and 1e−20. The neighbor test checks all seven
slots through initialization, correction, expansion and completion.

`f2018_solver_dimensions` exercises one and several blocks with the
zero-based MCP count table. The sentinel must stay outside the offset sums.
[`f2018_library_modules`](library_modules.f90) checks 17 compile-time constants
and 15 compile-time unit scales against corrected B0 values or their original
expressions. It also checks the binary64 results of mass, mass shift and
magnetic moment conversions with a non-unit input.

[`f2018_relativity_state`](relativity_state.f90) switches between the vacuum
speed and 137.0, compares five coefficients bit for bit, and probes the
smallest subnormal, the largest finite value and adjacent values at cache
boundaries. Initialization must leave overflow, underflow, invalid and
divide-by-zero flags clear. The restart position test changes the current
speed before restoring the saved speed and its reciprocal.

[`f2018_shared_physics`](shared_physics.f90) checks the original Coulomb,
Fermi, Landé and QED expressions at a working light speed of 137.0.
It includes the point-nucleus equality and failure cases, a finite
nucleus and zero angular momentum. The nuclear input tests cross point
and finite charge distributions with static and finite masses. The MPI
probe compares the raw inputs, normalization and sampled potential bits.

[`f2018_radial_factors` and its MPI variant](radial_factor_lifecycle.F90)
use raw input columns over points 2 through N. They check whole-column
budgets, generation changes, preservation of fallback values, and release
at SCF and CI boundaries. On GNU/Linux the test executable alone wraps
malloc to fail one allocation on the last rank. Both ranks must discard
their candidates. The Breit table test also rebuilds each group while the
other remains installed. The restart test warms Hartree and Breit slots
before restoring a different grid of the same length.

[`f2018_scf_factor_cache` and its MPI variant](scf_factor_cache.F90)
compare both exchange sources bit for bit for zero, one and two columns.
The fixture changes the grid, speed and nuclear model, exercises unsafe
unused inputs and checks that a potential refresh keeps the grid column.
On GNU/Linux one rank also fails the allocation to test collective fallback.

[`f2018_breit_kernel_cache` and its MPI variant](breit_kernel_cache_test.F90)
compare both kernel arrays, the two frequencies and radial integrals with
cold four-slot evaluations. The fixture covers reversed pairs, eviction,
the two frequency thresholds, collective fallback and invalid derived orders.

[`f2018_breit_powers`](breit_power_cache.f90) compares the original and cached
integer powers and Hartree Z values bit for bit over two grids, including
short and full support. It checks disabled, full-hit, one-column and unsafe
range paths. The serial and MPI Breit table fixtures rebuild each missing
group with cached powers and compare both groups against uncached tables.
An endpoint impulse isolates the outer Hartree factor one point before
the endpoint. It checks the rounded product `(r**k)*r` separately from
the direct Breit power `r**(k+1)`. The fixture alternates which path
warms first and checks that releasing the Breit table preserves Hartree state.

`f2018_scf_state_lifecycle` checks 2→3→2 selected roots, zero and nonzero
multiplier counts, preservation of the current inputs during history reset,
and repeated cleanup of the selection, offsets and potential work arrays.
It also switches between full and short grids, including a scale change at
fixed length. A unit sample at each of the last five support endpoints checks
the physical Hartree Y and Z values and the unscaled quadrature padding for
positive ranks through the maximum supported rank. Rank zero retains its
orthonormal limit.

[Multiplier tests](scf_multiplier_pairs.f90) enumerate four-column update orders,
occupations and frozen flags. They check packed labels, one-time selection, invalid
duplicate indices and the signed P/Q constraint source before distribution over
1, 2, 3, 4 and 48 simulated ranks. These tests need no atomic input or MPI launcher.

The default `joint` stops varied EOL runs on the first sweep that passes both checks.
Explicit `joint2` requires two consecutive joint passes.
The optional `s` dialogue enables diagnostics and supports `legacy`, `joint`, `joint2` and `fixed`.
The serial and MPI fixtures compare both output streams byte for byte
at the same budget, including a single-criterion exit, interrupted joint
streaks in the decision test, a frozen calculation, bad input recovery
and a two-root reconstruction of all three change metrics.
The [SCF stopping checks](check_scf_stopping.py) run the finite-nucleus
Z=10, 1s² fixture through `f2018_scf_stopping_serial` and
`f2018_scf_stopping_mpi` (two ranks). They check a one-sweep budget and
the explicit `legacy` energy-only exit with the default grid. With the same budget,
the original `y` input must report the limit. A separate `n` fixture specifies
a tolerance of 1e-5 to reach two joint passes and compares the result with
pressing Enter at the optional stopping prompt. A second budgeted run
recovers the penultimate energy from the mixing file at full precision.
A frozen replay recomputes the single Hamiltonian element from the final
orbital. A one-step restart reports the occupation-weighted change on
the common radial grid. This measures an update, without assigning a
physical convergence threshold to it. The two-root replay uses 1s² and
2s², a 2:1 weight ratio and three sweeps. It checks both root energies
at the printed precision and compares phase-independent overlaps within
each implementation. Both drivers also compare the first sweep across two
weights bracketing the old occupation cutoff. The hybrid policy reproduces
the jump. The smooth and sum policies must remove it. The one-CSF frozen
replay allows eight ulps for reader renormalization and reintegration.

[Radial boundary fixtures](radial_boundaries.f90) exercise invalid turning points,
zero pivots, exhausted tails, extreme norms and dependent columns.
[Method 3 tail fixtures](radial_boundaries.f90) use manufactured radial equations
to check simultaneous and staggered first hits, a rebound, disjoint pass
windows, the last legal row, invalid data and a shared zero pivot. A coupled
case checks the combined equations with a large multiplier and compares
both spinors bitwise with detailed output on and off.
The [two-rank fixture](scf_radial_mpi.f90) checks failure attribution,
including paired tail exhaustion on rank 1, and the rank-ordered union
of origin partners. These fixtures do not launch an atomic solver.

[Policy checks](scf_decisions.f90) round-trip omitted and explicit phase
choices with the real prompt reader and log writer on a scratch unit.
They exercise default adaptive recovery, the explicit relative control,
and blank damping replies. The two-rank fixture checks the initial policy
and resetting it after an explicit relative selection.
[Correlation phase fixtures](correlation_phase.f90) use synthetic P/Q pairs
to distinguish origin and overlap signs, including a Q-dominated change,
both damping paths, another varied column, frozen and spectroscopic columns,
near-zero overlap, and a partial order whose first orbital ID exceeds the prefix length. The two-rank radial fixture checks sign and ambiguity
disagreement without running a solver.

[Phase diagnostics](scf_phase.f90) exercise selector validation, label signs,
cancellation and a unit transfer matrix. The [synthetic angular probe](../angular_cache_probe.F90)
checks block-local occupation parity, direct and cached replay, and the unchanged
ordinary contraction after probing. These tests do not run an SCF calculation.

The [radial defect tests](radial_defects.f90) check a manufactured spinor
on a nonlinear grid, source and component perturbations, refinement and
the production inward and outward interval equations. They exercise the
read-only interior kernels with explicit fields. Reconstruction of an
EOL snapshot and the physical boundary conditions require separate checks.

[SCF decision tests](scf_decisions.f90) cover strict energy comparison,
zero and extreme finite energies, nonfinite inputs, frozen orbitals and
the distinction between energy, orbital, joint and budget exits. The radial
checks include degenerate variation equations, guard history isolation and
reset. The serial and MPI stopping fixtures enable the guard on the 4:1
two-root case through `relatom.toml`. They check omitted defaults,
rejection of invalid settings and recorded choices with relative and fixed half damping.
Both must retry method
4, and half damping must exercise phase alignment. The energy window catches
the observed instability and does not certify physical convergence.

`f2018_sparse_empty_rank` calls the indexed RANGULAR_MPI sparse writer with occupied
and empty partitions and checks its MCP records. Only this diagnostic test
compilation poisons local integers (`-finit-integer=-999999`) to catch the former
uninitialized empty-rank index deterministically. The BLAS contract also checks
SLAMCH/DLAMCH return types.

The [common acceptance roster](required.json) includes two MCDHF checks for
every build configuration, even when both application targets are disabled.

- [`f2018_mcdhf_source_layout`](../rmcdhf/check_source_layout.py) verifies
  the two original import records, retired solver names, shared module
  ownership and the Fortran files compiled for each enabled solver target.
- [`f2018_mcdhf_source_rejections`](../rmcdhf/test_source_layout.py) exercises
  those rules on disposable fixtures. Each negative case requires a specific
  diagnostic. Ordinary source edits and legitimate serial/MPI variants must pass.

See the [source checks](../rmcdhf/README.md#source-checks) for focused commands.
The [archived checks](../archive/README.md) preserve the Plan 0009 index and
the whole-file MCDHF migration history at their respective revisions.
Current development does not regenerate either historical baseline.

The rejected strict/diagnostic solvers and their exclusive tests have been removed;
see [retirement scope](../../docs/implemented/adr-0002-retire-strict-and-diagnostic-rmcdhf.md).

The current suite also registers:

- `f2018_weights_*`: the shared RMCDHF weight reader, with equal, standard,
  custom and retry inputs. A test-only integer poison exposes the former undefined
  read extent; no production default initialization is added.
- `f2018_rk_count_*`: the serial and MPI RCI Slater-integral tabulation routines with a counted SLATER seam,
  simulated rank layouts 1–4, empty partitions, repeated calls and integer-boundary
  arithmetic. These are cache-partition checks, not full RCI or large-count MPI tests.
- `f2018_interp_contracts`: finite polynomial values, first node, short/zero tables,
  singleton extrapolation with an explicit unavailable-accuracy message, exact
  singleton lookup, empty-table rejection, and 71 regular points. ACCY is unchanged.
- `f2018_dgemvmpi_1/2/4`: actual N/T/C products, guards, an empty rank/dimension,
  and rejection of unsupported strides before data access/communication.

The existing Davidson tests also check preservation of earlier projected columns
and another root's convergence flag. A removed unreachable branch is distinguished
from a demonstrated numerical bug in the [compatibility guide](../../docs/implemented/design-0004-f2018-compatibility.md).

## Acceptance profiles and mandatory runner

Load GNU Fortran 16.2, the compatible MPI and BLAS/LAPACK environment, and put a
V3-capable `rcsfs` on `PATH`. Set `FC` and `OMPI_FC` to the same compiler and
configure a new directory. Use `gfortran-16` if the host uses versioned names.

```fish
set -gx FC (command -v gfortran)
set -gx OMPI_FC $FC
$FC -dumpfullversion
mpifort -dumpfullversion
set build_dir ../temp/tests/suite-gf16-check
./configure.sh --debug --profile f2018-check --build-dir "$build_dir" \
  -DRCSFS_TEST_CLI=(command -v rcsfs)
../relatom-workflows/.venv/bin/python test/f2018/check.py "$build_dir" --jobs 4
```

Current production defaults to `f2018-release` with O2 and target OpenMP only.
Use `f2018-check`/Debug for standard/interface/runtime diagnostics and
`f2018-audit`/Release for optimized standard/interface/warning diagnostics.
For Audit, omit `--debug`, use `--profile f2018-audit`, and configure a separate build directory.
All use automatic local storage; the legacy profile, implicit-SAVE switches and
the former `check.py --audit` compatibility mode are retired. See
[current build policy](../../docs/implemented/design-0002-fortran-build-profiles.md).
Before the strict and diagnostic solvers were retired, the strict normalization
stage passed both all-target profiles with 74/74 tests. Its two restart cases
converge in 11 cycles with unchanged inputs,
assertions and thresholds. That record, the earlier Linux 71/73 and macOS 64/68
results remain historical evidence. The matrix/warning stage added one Python
infrastructure test; the repair batch adds 18 regression entries, giving 93 tests
in the historical full configuration. That 32-configuration run passed, totaling 1,960 CTest executions with no failures
or skips and no warning-budget increases. Current registered-scope acceptance
is not full P0–P9 certification.

`check.py` refreshes configuration, verifies `required.json`, compiler identity,
all compile commands and target coverage, builds all targets, verifies the
per-file warning budget in Check/Audit, and checks every CTest result. Production
reports warning collection as not performed rather than declaring warnings clear. Missing diagnostic warning records,
new/increased warnings, missing tests, failures, and skips fail the run. `--inventory-only`
does not run a build or tests and reports that limited status. Logs, source,
compiler and object identities are retained under the build directory;
see [compatibility and validation limits](../../docs/implemented/design-0004-f2018-compatibility.md).
The required list covers current programs/tests, not the still-missing F00–F10
suite. Labels are `f2018_unit`, `f2018_serial`, `f2018_mpi`,
`f2018_properties`, and `f2018_io`; no real-case test is registered yet.

`configure.sh` defaults to all ordinary serial, MPI and OpenMP applications.
It updates compatible existing build caches. Repeat any `--no-serial`, `--no-mpi`,
or `--no-openmp` options when reconfiguring a reduced build. The script accepts
`--prefix PATH` and quoted `-D...` arguments. Targets write modules separately;
`gj` no longer copies into source `bin/` during a build. Default installation
is `<build>/install`, or the explicit prefix. Validation does not install.

## Complete configuration matrix and warning baseline

`matrix.py` enumerates Check, Audit and production Release over
`GRASP_BUILD_SERIAL_APPS`, `GRASP_ENABLE_MPI` and `GRASP_JJ2LSJ_OPENMP`:
**24 ordinary builds**, with eight combinations per profile. The rangular OpenMP
implementation and its matrix axis were removed on 2026-11-16. Warning budgets
retain their historical IDs with angular OpenMP disabled (`-a0` where needed).
The active GNU 16 baseline covers all 16 Check/Audit configurations.
With serial and MPI both disabled, CMake still builds the shared libraries,
jj2lsj and their applicable tests. A partial
`--case` selection never reports full-matrix acceptance.

```fish
set -gx FC (command -v gfortran)
set -gx OMPI_FC $FC
set matrix_dir ../temp/tests/suite-gf16-matrix
../relatom-workflows/.venv/bin/python test/f2018/matrix.py "$matrix_dir" \
  --rcsfs-cli (command -v rcsfs) \
  --parallel-configs 2 --jobs 3
```

This configures, builds and tests every case, checks the target groups and
OpenMP flags, and enforces the warning baseline for Check/Audit. Each
case retains its CTest XML and acceptance summary; `matrix-validate.json`
reports the full result. MPI execution requires local process communication.
The run is a correctness regression, not a performance benchmark.

Diagnostic profiles default to `GRASP_CAPTURE_WARNINGS=ON`; production uses OFF. A diagnostic compiler launcher
records GNU SARIF diagnostics separately for every object, including zero-warning
compilations, and preserves any existing compiler launcher. Records contain the
command and source/object hashes. Parallel log interleaving cannot attach a
warning to the wrong file. `check.py` rejects missing/stale records; after enabling
capture on an older build, use a fresh directory or rebuild with `--clean-first`.
The launcher adds only diagnostic-format flags, preserving numerical options.

The [GNU 16.2 JSON baseline](../../docs/reference/f2018/gfortran16-debug-removal.json)
covers 25,436 compilations of 1,112 inputs across 16 Check and Audit configurations
using GNU Fortran 16.2.1 on Linux x86_64. See the
[per-file report](../../docs/reference/f2018/evidence-0160-gnu16-debug-removal.md).
Compared with the [application separation budget](../../docs/reference/f2018/gfortran16-application-separation.json),
each configuration lost four warnings in the retired ASCII plotter. Five test
diagnostics moved with unchanged source statements. No new warnings appeared.
The [earlier report](../../docs/reference/f2018/evidence-0159-gnu16-application-separation.md)
and [review](../../docs/reviews/evidence-0158-application-separation.md#编译告警)
cover the source before retirement of the legacy debug menu.
The previous [windowed storage budget](../../docs/reference/f2018/gfortran16-windowed-angular.json),
[per-file report](../../docs/reference/f2018/evidence-0140-gnu16-windowed-angular.md),
[Plan 0037 budget](../../docs/reference/f2018/gfortran16-application-layout.json)
and its [comparison](../../docs/archive/plan-0037-grasp-shared-module-ownership.md#results)
remain available for their corresponding source trees.
The inventory hashes configured Fortran inputs under `<build>/` and links to their
templates in the report. Diagnostic builds also compile the optional Davidson replay
driver listed in the compilation database. This does not launch a replay.
The [Plan 0016 budget](../../docs/reference/f2018/gfortran16-warning-baseline.json)
retains the historical `column_ends` warning for the former MPI implementation.

Diagnostic identity includes target, source, position, warning option and message;
counts are separate for each configuration. A new diagnostic cannot be offset by
removing another, or by removing it from another target. The default budget
accepts 16.2 patch releases, including 16.2.1, and applies the same source,
target, and warning checks on each. When reading it at the default path, the checker
applies the GNU 16.2 patch-series policy. External budgets specify a compatible
series with `compiler_series` or require their recorded compiler version.
The runner records the exact compiler version used. Platform-specific diagnostics
that exceed the budget require review.
`-w` and `-Wno-*` cannot hide warnings in strict acceptance.

`correctness-review` flags potential uninitialized values, bounds, narrowing,
truncation, interface mismatch and implicit static-storage risks. These are
**unresolved review items**, not a list of proven bugs or accepted exceptions.
A warning-regression pass says there is no increase relative to the recorded
baseline; it does not satisfy P3's separate correctness-warning clearance gate.
An uninitialized value is read before a defined value has been established by
assignment, input, initialization or a procedure result; a Fortran declaration
alone does not guarantee zero. `-Wmaybe-uninitialized` can also mean that the
compiler cannot prove the assignment path or that a branch is unreachable.
Diagnostic counts are not counts of variables or confirmed bugs: one issue can
appear at several positions or in several targets. Verify the dataflow and valid
inputs, and repair the actual contract rather than initializing everything to zero.
Linker diagnostics and compiler calls made inside disposable Python test fixtures
remain in their logs and are outside this CMake Fortran compilation baseline.

To explicitly establish a replacement candidate, first collect all builds without
claiming test acceptance. The recorder requires all 16 ordinary diagnostic cases and refuses to
overwrite an existing baseline:

```fish
../relatom-workflows/.venv/bin/python test/f2018/matrix.py "$matrix_dir" \
  --rcsfs-cli (command -v rcsfs) \
  --stage build --parallel-configs 2 --jobs 3
../relatom-workflows/.venv/bin/python test/f2018/warning_inventory.py record \
  "$matrix_dir" --output "$matrix_dir/candidate-warnings.json"
../relatom-workflows/.venv/bin/python test/f2018/matrix.py "$matrix_dir" \
  --rcsfs-cli (command -v rcsfs) \
  --baseline "$matrix_dir/candidate-warnings.json"
```

Review source/diagnostic differences before intentionally replacing the checked-in
baseline, including reductions after fixes; no validation command updates it
automatically. Rebuild the Markdown index with `warning_inventory.py report`.
The former `--audit` compatibility mode is removed; production validation never certifies strict
acceptance. The infrastructure regression `f2018_matrix_warnings_driver` checks
the independent OpenMP combinations, checked-in baseline coverage for every
diagnostic case, and negative parser, coverage, hash, version and budget cases
without running atomic calculations.

```fish
../relatom-workflows/.venv/bin/python test/f2018/warning_inventory.py report \
  --output docs/reference/f2018/evidence-0140-gnu16-windowed-angular.md
```

## Production CI damping branch

`ci_damping.F90` compiles the serial and MPI RMCDHF matrix implementations with controlled
assembly/eigensolver/input seams and the real BLAS library. It checks FIRST,
nonzero two-root damping/Schmidt orthogonalization, a zero-damping control,
nonzero block offsets and finite normalized orthogonal outputs. The full MPI
configuration registers one serial case and MPI cases at 1, 2 and 4 ranks. The fixture also exercises the MPI IENDC allocation's required
zero lower bound. End-to-end validation uses separate SCF and RCI fixtures.

The same fixture starts from the orthogonal columns (0.8, 0.6) and (−0.6, 0.8)
and returns the identity on the next diagonalization. Damping factors (0.5, 0)
and (0.5, 0.5) must both yield (3, 1) and (−1, 3) divided by √10. Once a
preceding column has changed, a zero damping factor skips the history term
but still requires projection against the earlier columns.

## Complete first-sweep comparison

The comparator requires exactly seven binary outputs and the frozen MCP record
shape, decodes complete finite wavefunction/mixing records, and checks program
completion and the expected single-iteration limit. All stdout/stderr and native
scientific text are compared. Only the anchored date/time and duration records
are normalized, including the legacy seconds line following `Wall time:`. Warnings, scientific
values and stop states remain significant. Every failure leaves a structured
`comparison.json` and the available input/output logs.

The comparison runs the serial `mcdhf` solver in both builds.
Reference and candidate binary directories must be different. Their compiler,
math library and flags still need independent verification; executable hashes
are identities, not an automatic proof of matching build provenance.

## High angular momenta and Breit tables

`f2018_breit_angular_limits` enumerates all four-tuples of nonzero signed
kappa from -11 through 10. It independently constructs the direct and
exchange sets from tensor ranks 1 through 21, both triangles and odd
radial parity. Four Racah sums for j = 21/2 check the 3j symbol and the
direct magnetic weight at K = 1, 9, 17 and 21.

[Kernel reference data](breit_kernel_reference.txt) contain order, argument,
Phi minus one and Psi minus one. For orders k = 0 through 22 and arguments
0.2, 1, 5, 12, 22.5, 24 and 45, evaluate
`hyp0f1(k + 1.5, -x*x/4) - 1` and `hyp0f1(0.5 - k, -x*x/4) - 1`
at 80 decimal digits before rounding. The test uses a unit wave number
and bounds the absolute difference by `2e-12 * max(1, abs(reference))`.
Running the test requires no multiprecision package.

`f2018_breit_tables` and `f2018_breit_tables_mpi` use a 51-point grid
with step 0.1 and synthetic spinors. They compare two- and three-orbital
tables against direct evaluation, exercise ordered cache keys, growth and
basis changes, and test the old capacity boundaries using pair counts.
The harness checks nonzero exits, diagnostics and unchanged matrix bytes
for rejected inputs, including fresh and restart paths. These probes do
not diagonalize a physical Hamiltonian.

## Hydrogenic orbitals and solver dimensions

`f2018_hydrogenic_limits` compares both the estimator and the SCF fallback with
[80-digit analytic references](../../docs/reviews/evidence-0043-hydrogenic-orbitals.md).
The [fixture](hydrogenic_reference.txt) stores n, kappa, sample index, last retained index,
origin coefficient, P, Q and positive binding energy. The test uses 590 points,
checks sample relative errors and the absolute squared-norm error against 1e-10,
and checks the CI density self-ratio against 1e-12. These bounds apply to this
fixture only. `f2018_hydrogenic_empty` requires the empty-support diagnostic.

`f2018_solver_dimensions` exercises [allocation-free boundary cases](../../docs/reviews/evidence-0044-solver-dimensions.md)
and checks a three-block layout with sentinels. `f2018_ci_workspace_rejection`
and its MPI counterpart call the real file entry points with an oversized
root span. Both must reject the selection and preserve an existing mixing file.
`f2018_davidson_checks_mpi` also checks a broadcast split into 3, 3 and 2 elements.

## Mixing output failures

`f2018_mixing_output` and `f2018_mixing_output_mpi` check a 272-byte two-block
stream and a complete rewrite. The [fixture](mixing_output_contracts.F90) uses a
[POSIX file limit](mixing_file_limit.c) to deny the last 16 bytes on the first
pass or on the rewrite. Only the writer sets the limit and ignores `SIGXFSZ`.
The process must reject the incomplete pass, remove its staging file, preserve
the previous destination byte for byte and exit with a nonzero status before
the timeout. A successful snapshot must match the completed stream. With two MPI ranks, rank zero checks
that the stream is disconnected before calling the production abort handler
while the other rank waits at a barrier.

## MPI Davidson consistency

`f2018_davidson_driver_mpi_{1,2,4}` uses the production MPI driver with independent
dense residuals and analytic projectors. The two-rank test perturbs rank 1 by
three ULPs before broadcasting and checks the inputs inside the real product
callback. A separate injection after broadcast must fail. It also checks
worker abort, missing columns, nonfinite data, short workspace, a corrupted
cache, both spectrum ends, warm starts and the 65/100 restart schedule.
It compares the trial sequence fingerprint and the returned bits with checks
on and off. `f2018_davidson_checks_mpi` retains the replicated negative control.
`f2018_davidson_mcdhf` and `f2018_davidson_mcdhf_mpi` exercise 1,999- and 2,000-row direct solves.
The [iterative blocks](davidson_mcdhf.F90) use 2,001, 3,066, 4,001 and 4,131
rows with nonzero offsets and roots 1 and 3.
They verify cold fallback for missing or zero columns, change the coupling
before warm reuse and reject a nonfinite initial matrix. The serial test also
starts a tridiagonal chain at the first coordinate and requires status 2048
to stop the block solve before any unconverged roots reach SCF.

For the optional [Plan 0020 replay](../../docs/plans/plan-0020-mpi-davidson-consistency.md),
use an MPI test build. From its own scratch directory with `build_dir` set
to the absolute build path, run the following with the matching MPI launcher.

```fish
cmake --build "$build_dir" --target test.f2018_davidson_replay_mpi
set replay "$build_dir/test/f2018/test.f2018_davidson_replay_mpi"
env RELATOM_DAVIDSON_CHECKS=1 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 \
    timeout 240 mpiexec -n 2 "$replay" -1,-1,15 0,0,15 0,8,15 0,16,15 0,32,15 \
    8,0,15 16,0,15 32,0,15 -2,0,15 0,0,500
```

Each argument is the packed-matrix byte offset, workspace byte offset and
iteration budget. Offsets are modulo 64. Use -1 for natural allocation and -2
in the first field for a three-ULP injection before broadcast. The owner
prints column fingerprints and upper-triangle dot products. The last four
fields of `DONE` give elapsed, broadcast, operator and worker request wait
times in seconds. Status 2048 is expected at 15 iterations. Require zero
status and five verified residuals below the requested tolerance for the
converged case.

## RCI Davidson storage paths

The [policy comparison](davidson_policies.f90) runs as `f2018_davidson_policies_mpi`
with two ranks. For each policy the same tridiagonal chain runs in serial
and distributed sparse storage. The original 2,279-row CI example pins the old 2,000-row leading block and 66-column limit.
Keep the 4,279-row CI and 4,169-row MCDHF controls at their historical
4,000-row leading order. The current defaults use 2,279 and 2,169 rows
respectively so that the same chain lengths extend past the 2,000-row boundary.
The 170-site MCDHF chain distinguishes 42 and 82 basis columns
at a fixed budget of 200. Check the analytic sine mode and residual before
accepting a root. Only rank zero retains a failed diagnostic approximation.

- `f2018_ci_boundary_{serial,mpi}` checks [both profiles](check_ci_boundary.py).
  Orders 1,999 and 2,000 are direct. At 2,001 rows check the memory and
  disk expansion widths and budgets. The 3,066- and 4,131-row synthetic
  cases cover the iterative block sizes in the Zn I AS2 comparison.
- `f2018_solver_dimensions` accepts root 2,000, rejects 2,001 and checks the adjacent
  workspace limits at 7,669,438 and 10,737,312 rows for root 30. It retains
  the old 120-column overflow case. The serial and MPI rejection fixtures
  also require invalid profiles to leave a previous mixing file untouched.
- `f2018_ci-solver_matrix_summary` checks high root labels in CI and SCF
  energies, both difference tables and the CI mixing summary.
- `f2018_ci_products_{serial,mpi}` checks two fixed columns against exact
  sparse, packed and disk products. Rank 3 of four owns no entries.
- `f2018_ci_initial_mpi` also corrupts only the worker's last disk record
  outside the leading block. Invalid row indices and NaN must abort before
  the initializer returns.

- `f2018_ci_span_{serial,mpi}` requests roots 1 and 4 of diag(1,…,5)
  with a leading order of four. Check both eigenvalues and oriented unit
  vectors. A zero vector also has zero residual.
- `f2018_davidson_neighbor` inspects the first preconditioner request on a
  six-row matrix. The fourth projected value must be 3.5 + √0.5 for the
  correction to root 3. It also exercises a full-span solve and a zero column.
- `f2018_ci_selection_{serial,mpi}` checks reversed, gapped and permuted
  roots against their original coordinates, including a disk-backed solve.
- `f2018_ci_initial_{serial,mpi}` links a DSPEVX double only into the
  [initialization fixture](ci_initial_failure.F90). The [driver](check_ci_initial.py)
  requires a valid control and rejects nonzero INFO, a missing root and a
  nonfinite coefficient before the disk or dense initializer can return.
  Both MPI fixtures use two ranks, as does the MPI selection test.

The `f2018_ci-solver_{sparse,disk}_serial` tests and the
`f2018_ci-solver_{sparse,dense,disk}_mpi_{1,2,4}` tests run the RCI block solver
on the same 12-column symmetric tridiagonal matrix. Each rank writes its
own restart records. The fixture supplies a leading-block limit of three,
uses a zero memory limit for disk, and stores explicit zero entries to select
MPI dense memory. It checks the storage diagnostic, energies, phase-aligned
coefficients, normalized residuals and orthogonality for roots 1 and 3
against the analytic sine modes. MPI tests enable the checks, repeat the solve
and check the next record and oriented coefficients. The production applications pass limits of
2,000 CSFs and 268,435,456 matrix elements.

## RCI restart records

`f2018_rci_restart_position` replays partial and complete scans on a synthetic
rank 4 of 48 with 6,097 saved rows, then 16,483 and 16,878 complete rows in
successive blocks. It includes 157,308- and 131,076-byte row payloads. After
appending the second block it rereads both blocks and verifies their row
counts, entry counts and diagonal sums. `f2018_sparse_offset_counts` also
checks immediate append after EOF at a missing header and inside a block.

`ci-solver_restart_serial` and `ci-solver_restart_mpi_{1,2,4}` use `wfn-estimator` and
the production RCI writer to prepare a four-CSF block with two selected roots.
Each test compares a fresh calculation, a restart with a complete matrix and
a restart where one file ends cleanly before its matrix block. Each layout
also rejects a descriptor with two CSFs swapped in the same block. The serial
and two-rank tests cover missing files, invalid signatures, malformed basis digests, out-of-range counts
and short records. They reproduce completed and partially written self-energy matrices using the saved
orbital cutoff. With two ranks, they also reject shards with different run IDs or inconsistent cutoffs
before replacing the mixing output. The writer and verifier use eight-byte signatures without record markers. Serial requires `CI-RST-S`, and MPI requires `CI-RST-M` even with one rank. Legacy files are rejected.

`f2018_ci-solver_matrix_summary` checks the printed serial count and density at the
Zn I AS6 dimensions without allocating the matrix.
