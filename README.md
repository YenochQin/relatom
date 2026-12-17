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

## Download and build

Once a version is published on [GitHub Releases](https://github.com/YenochQin/relatom/releases),
download **Source code (tar.gz)** under **Assets** and extract it.

To build the current `main` branch with the manual, use a shallow sparse checkout.

```fish
git clone --depth 1 --branch main --filter=blob:none --no-checkout \
    https://github.com/YenochQin/relatom.git
and cd relatom
and git sparse-checkout set --no-cone \
    '/src/' '/rust/' '/cmake/' '/manual/' '/CMakeLists.txt' '/configure.sh' \
    '/README.md' '/README_ZH.md' '/LICENSE'
and git checkout main
```

Follow the [build and installation guide](manual/build.md) from the extracted or
cloned source directory. The sparse checkout supports a production build.
Development tests and the manual's sample data and technical references are in
the full source tree. Use the full tree for [strict acceptance](test/f2018/README.md).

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
| [`src/apps/`](src/apps/) | Application sources and implementation notes. |
| [`src/lib/`](src/lib/) | Shared numerical, I/O, and parallel libraries. |
| [`rust/`](rust/) | Rust CSF reader, state file services and C ABI. |
| [`docs/`](docs/README.md) | Technical designs, validation evidence, and development records. |
| [`data/`](data/) and [`test/`](test/) | Sample inputs, reference outputs, and tests. |
| [`scripts/`](scripts/README.md) | Grid configuration and development utilities. |

Distributed under the [MIT License](LICENSE). RelAtom is based on
[GRASP2018 by Froese Fischer, Gaigalas, Jönsson, and Bieroń](https://doi.org/10.1016/j.cpc.2018.10.032).
