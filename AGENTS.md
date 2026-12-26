# RelAtom Fortran

In the RelAtom workspace, also follow the [parent instructions](../AGENTS.md) for
environment setup, build locations, calculation authorization and two-layer Git operations.
Use fish for all user-facing commands and label shell blocks `fish`.

## Scope and ownership

Applications live in `src/apps/`, shared libraries in `src/lib/`, sample inputs
and reference outputs in `data/`, and development tests in `test/`.
For serial and MPI variants use one application root with `common/`, `serial/`
and `mpi/` subdirectories. Register the application once and keep module search
paths separate for each target. See the [source layout and interface map](docs/implemented/design-0047-application-layout.md).

### Shared libraries and retained programs

Use `mcdhf` and `mcdhf_mpi` for MCDHF builds, grid patching and acceptance.
Keep [retired variants](docs/implemented/adr-0002-retire-strict-and-diagnostic-rmcdhf.md)
out of production targets. Reuse the `relatom_base`, `core`, `davidson_eigensolver`
and `mpi_module` targets across applications. Preserve suite MPI helpers.

For grid or capacity changes follow [shared parameters](docs/implemented/design-0003-shared-grid-parameters.md)
and [patcher instructions](scripts/README.md). Define capacities only in
`cal_constants.f90` and re-export them unchanged via `grasp_parameters`.
Preserve defaults of 215 for `orbital_index_radix`, 590 for `max_radial_points`
and 127 for `max_orbitals`. Derive workspace capacity by adding 10 and reduced
orbital capacities by subtracting 1 or 2.

Preserve each entry point's point/finite-nucleus settings and ACCY initialization
order, including `radial-density`. Finite nuclei default to 590 radial points.
RMCDHF sets ACCY before interactive grid input. Supply ACCY explicitly when
changing H in restart inputs. Use separate source copies per parameter set,
preserve omitted settings, keep local configuration ignored and rebuild after patching.

## Environment and checks

For server builds and F2018 acceptance use GNU Fortran 16 with matching MPI and
BLAS/LAPACK. Check [build prerequisites](configure.sh) for CMake and, when
building the Rust reader from source, Rust and Cargo.
Use `gfortran-16` where versioned. Confirm both version checks report major 16.

```fish
set -gx FC (command -v gfortran)
set -gx OMPI_FC "$FC"
$FC -dumpfullversion
mpifort -dumpfullversion
```

From this submodule use a fresh out-of-source directory when changing source
trees or compilers. In copied sources use absolute workspace paths. For V3
descriptor fixtures put a compatible `rcsfs` on `PATH` or set `-DRCSFS_TEST_CLI`
to its absolute path during configuration.

```fish
set build_dir "$PWD/../temp/tests/relatom-gf16"
./configure.sh --build-dir "$build_dir"
cmake --build "$build_dir" --parallel 4
ctest --test-dir "$build_dir" --output-on-failure
```

- Use `--debug` with a separate build directory. The wrapper enables serial
  applications and MPI by default. For direct CMake builds pass
  `-DCMAKE_Fortran_COMPILER="$FC"` and enable `-DGRASP_BUILD_SERIAL_APPS=ON`
  for serial targets. Keep machine settings local in CMake cache variables,
  compiler environment variables or `CMakeLists.user`.
- For [strict F2018 acceptance](test/f2018/README.md) use the GNU 16.2 warning
  budget, including 16.2.0 and 16.2.1. Run workspace Python helpers with
  `../relatom-workflows/.venv/bin/python`. Do not create a venv or run
  `uv sync` or `uv run` here.
- Filter CTest for affected programs. Broaden coverage for shared parameters,
  libraries, numerical routines and builds. Keep tests near the program or in
  `test/` and document inputs. Separate build success, numerical agreement,
  physical convergence and accuracy in reports.

### Server calculation and test packages

- Recompile Fortran as needed. When the Rust reader code is unchanged,
  link directly to the server's prebuilt `libcsf_descriptor.a`. Accept the
  archive's file path as a build argument or via `RUST_READER_LIB`. In the
  package, set the imported CMake target `csf_descriptor`'s `IMPORTED_LOCATION`
  to the resolved absolute file path. Skip Rust cache discovery and fingerprint
  checks. Do not invoke Cargo or rustc, even for version checks. If the archive
  is missing, unreadable or incompatible, report the path and error and stop.
  Only rebuild the Rust library when its source has changed.
- Let users choose MPI ranks and threads per rank at launch. Under SLURM,
  derive the launcher and thread settings from `SLURM_NTASKS` and
  `SLURM_CPUS_PER_TASK`. Keep build parallelism separate. If saved angular
  shards or replay metadata require a fixed layout, explain the constraint
  and ask for the runtime layout before packaging unless already specified.

## Coding Style & Naming Conventions

Use four-space indentation, lowercase snake_case for Fortran files and symbols,
and structured control flow with unlabeled statements and unnamed constructs.
Group dependencies, interfaces, arguments and key declarations with comments.
Put procedures in modules for a single explicit interface. In `relatom_base`
use one lowercase module per matching `.f90` file. For migrated `*_interface`
modules keep the implementation filename. Serial and MPI alternatives may share
a module name when each target selects one implementation.

Use functional names such as `spin-angular`, `hyperfine` and `gj`. Identify the
Fortran standard by build profile. For migrations check [program names](docs/implemented/design-0005-program-naming.md)
and [library names](docs/implemented/design-0006-shared-library-naming.md).

## Documentation and review

Use the [documentation index](docs/README.md). File current guides in
`implemented/`, pending work in `plans/`, reviews in `reviews/`, theory in
`reference/` and historical material in `archive/`. Record the source revision
and distinguish implementation from physical validation.

Use `type-NNNN-slug.md` with lowercase hyphenated ASCII slugs and types `plan`, `evidence`,
`design` or `adr`. Allocate the next four-digit ID per type across all directories,
including archives. Preserve IDs on moves and never reuse retired IDs. Only
process records use `YYYY-MM-DD-type-NNNN-slug.md`, referencing the original ID.
Keep filenames unique. Update the index, links and examples on rename, preserving
revision-pinned URLs. Check affected references and examples.

Use short imperative commit subjects. PRs should explain scientific or numerical
impact, tests run, related issues and relevant sample input or output changes.
