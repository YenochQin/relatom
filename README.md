# RelAtom

[中文](README_ZH.md) | English

RelAtom is a Fortran suite for relativistic atomic structure and property
calculations based on GRASP. It optimizes radial orbitals with multiconfiguration
Dirac–Hartree–Fock (MCDHF) and calculates atomic states and energy levels with
relativistic configuration interaction (RCI).

The suite includes tools for nuclear input, initial orbitals, spin-angular
coefficients, energy levels, jj–LSJ labels, and biorthogonal transformation.
Its property programs calculate radiative transitions, hyperfine constants,
Landé factors, isotope shifts, radial electron densities, and natural orbitals.
The suite provides serial and MPI executables and an OpenMP jj–LSJ converter.
Applications that load a configuration state function (CSF) basis use V3
Parquet descriptors and their companion TOML headers.

All applications except `energy-levels` read calculation parameters from
[per-layer TOML](manual/config.md). Run a program without arguments to read
`relatom.toml` in its launch directory, or use `-c FILE` to select another file.
`--check-config [FILE]` validates the selected program table without starting a calculation.

## Download and build

Use a shallow clone of `main` to download the latest commit and its complete
source tree, including the Rust reader, tests, sample data and manual.

```fish
git clone --depth 1 --branch main https://github.com/YenochQin/relatom.git
and cd relatom
```

Follow the [build and installation guide](manual/build.md) from the repository
root. For production builds, pass `-DBUILD_TESTING=OFF` to `./configure.sh`.
For [strict acceptance](test/f2018/README.md), leave development tests enabled.

### Toolchains

RelAtom supports only these three combinations. Please test any other combination yourself.

| `./configure.sh` option | Fortran compiler | MPI | BLAS/LAPACK (LP64) |
| --- | --- | --- | --- |
| `--oneapi` | Intel oneAPI `ifx` | Intel MPI (`mpiifx`) | oneMKL |
| `--aocc` | AMD AOCC `aof` | Open MPI built with the AOCC toolchain | AOCL |
| `--gnu` | GNU `gfortran` | Open MPI built with the GNU toolchain | Any compatible LP64 BLAS/LAPACK found by CMake |

With `--gnu`, CMake searches all supported vendors by default. To select a specific
provider, add e.g. `-DBLA_VENDOR=FlexiBLAS`. Check `Linked libraries` in the
configuration summary for the selected libraries.

Run `./configure.sh` without a preset to keep automatic detection. For a new
Release build with `FC` unset, it tries the CPU vendor's toolchain first and
falls back to GNU Fortran if needed. An explicit preset fails if a required
dependency is unavailable. Use a fresh build directory when switching toolchains.

## Repository layout

| Directory | Contents |
| --- | --- |
| [`manual/`](manual/README.md) | Build instructions, calculation workflow, and program manuals. The manual is in Chinese. |
| [`src/apps/`](src/apps/) | Application families with [common, serial and MPI sources](docs/implemented/design-0047-application-layout.md). |
| [`src/lib/`](src/lib/) | Shared numerical, I/O, and parallel libraries. |
| [`rust/`](rust/) | Rust CSF reader, state file services and C ABI. |
| [`docs/`](docs/README.md) | Technical designs, validation evidence, and development records. |
| [`data/`](data/) and [`test/`](test/) | Sample inputs, reference outputs, and tests. |
| [`scripts/`](scripts/README.md) | Grid configuration and development utilities. |

Distributed under the [MIT License](LICENSE). RelAtom is based on
[GRASP2018 by Froese Fischer, Gaigalas, Jönsson, and Bieroń](https://doi.org/10.1016/j.cpc.2018.10.032).
