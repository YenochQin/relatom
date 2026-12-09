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
    '/src/' '/cmake/' '/manual/' '/CMakeLists.txt' '/configure.sh' \
    '/README.md' '/README_ZH.md' '/LICENSE'
and git checkout main
```

Follow the [build and installation guide](manual/build.md) from the extracted or
cloned source directory. The sparse checkout supports a production build.
Development tests and the manual's sample data and technical references are in
the full source tree. Use the full tree for [strict acceptance](test/f2018/README.md).

| Directory | Contents |
| --- | --- |
| [`manual/`](manual/README.md) | Build instructions, calculation workflow, and program manuals. The manual is in Chinese. |
| [`src/apps/`](src/apps/) | Application sources and implementation notes. |
| [`src/lib/`](src/lib/) | Shared numerical, I/O, and parallel libraries. |
| [`docs/`](docs/README.md) | Technical designs, validation evidence, and development records. |
| [`data/`](data/) and [`test/`](test/) | Sample inputs, reference outputs, and tests. |
| [`scripts/`](scripts/README.md) | Grid configuration and development utilities. |

Distributed under the [MIT License](LICENSE). RelAtom is based on
[GRASP2018 by Froese Fischer, Gaigalas, Jönsson, and Bieroń](https://doi.org/10.1016/j.cpc.2018.10.032).
