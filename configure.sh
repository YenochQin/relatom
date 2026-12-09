#!/usr/bin/env bash
set -euo pipefail
export GRASP="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
build_directory="build"
# The default command configures every retained ordinary application, including
# wfn-estimator. Explicit options below may select a smaller or extended scope.
cmake_args=(-DGRASP_BUILD_SERIAL_APPS=ON -DGRASP_ENABLE_MPI=ON
            -DGRASP_JJ2LSJ_OPENMP=ON)
mpi_enabled=ON

# Quote command arguments for the fish commands displayed to the user.
fish_quote() {
    local value=$1
    value=${value//\\/\\\\}
    value=${value//\'/\\\'}
    printf "'%s'" "$value"
}

cache_value() {
    sed -n "s/^${1}:[^=]*=//p" "$build_abspath/CMakeCache.txt"
}

show_next_steps() {
    local build_arg python_executable install_prefix
    local build_scope="CUSTOM: compile only the selected program groups listed below"
    local compile_description="Compile the selected program groups"
    local wfn_estimator_status="not selected"
    build_arg=$(fish_quote "$build_abspath")
    install_prefix=$(cache_value CMAKE_INSTALL_PREFIX)
    if grep -Fxq wfn-estimator "$build_abspath/f2018-targets.txt"; then
        wfn_estimator_status="included"
    fi
    if [[ $(cache_value GRASP_BUILD_SERIAL_APPS) == ON &&
          $(cache_value GRASP_ENABLE_MPI) == ON &&
          $(cache_value GRASP_JJ2LSJ_OPENMP) == ON ]]; then
        build_scope="ALL ENABLED PROGRAMS: serial + MPI + OpenMP"
        compile_description="Compile all enabled programs, including wfn-estimator"
    fi
    cat <<EOF

Build configuration
  Source:          $GRASP
  Build directory: $build_abspath
  Profile:         $(cache_value GRASP_FORTRAN_PROFILE) ($(cache_value CMAKE_BUILD_TYPE))
  Fortran:         $(cache_value CMAKE_Fortran_COMPILER)
  Build scope:     $build_scope
  wfn-estimator:    $wfn_estimator_status
  Serial applications:            $(cache_value GRASP_BUILD_SERIAL_APPS)
  MPI applications:               $(cache_value GRASP_ENABLE_MPI)
  Open MPI osc/sm default:        $(cache_value GRASP_OPENMPI_OSC_SM)
  OpenMP: jj2lsj=$(cache_value GRASP_JJ2LSJ_OPENMP)
  Development tests:              $(cache_value BUILD_TESTING)
  CSFG extension:                 removed

Output locations
  Executable programs: $build_abspath/bin
  Libraries:           $build_abspath/lib
  Optional install:    $install_prefix

Next commands (fish; usable from any working directory)

$compile_description.
   cmake --build $build_arg --parallel 4
EOF
    if [[ -f "$GRASP/test/f2018/check.py" ]] && grep -q . "$build_abspath/f2018-tests.txt"; then
        python_executable=$(cache_value Python3_EXECUTABLE)
        if [[ -z "$python_executable" ]]; then
            python_executable=$(cache_value _Python3_EXECUTABLE)
        fi
        cat <<EOF

Run all registered tests.
   ctest --test-dir $build_arg --output-on-failure

   The GNU Fortran 16 acceptance runner also checks compiler flags and targets.
   Use the f2018-check or f2018-audit profile for strict acceptance.
   $(fish_quote "$python_executable") $(fish_quote "$GRASP/test/f2018/check.py") $build_arg --jobs 4
   Result:   $build_abspath/audit/acceptance/summary.json
   Test log: $build_abspath/audit/acceptance/ctest.log
EOF
    fi
    cat <<EOF

Point generated RelAtom Workflows jobs to the built programs.
   set -gx RELATOM_BIN_DIR $(fish_quote "$build_abspath/bin")
   Workflows also reads this directory from server_settings.relatom_bin_dir.

Optionally install to $install_prefix.
   cmake --install $build_arg
   Installed programs: $install_prefix/bin
   To use the installed programs with RelAtom Workflows:
   set -gx RELATOM_BIN_DIR $(fish_quote "$install_prefix/bin")
EOF
}

show_help() {
    local python_option=""
    if [[ -x "$GRASP/../relatom-workflows/.venv/bin/python" ]]; then
        local shared_python
        shared_python="$(cd "$GRASP/../relatom-workflows/.venv/bin" && pwd)/python"
        python_option=" -DPython3_EXECUTABLE=$(fish_quote "$shared_python")"
    fi
    cat <<EOF
Configure the supported serial, MPI and jj2lsj OpenMP programs.
This includes wfn-estimator. Compilation is the next step shown after configuration.

Usage: ./configure.sh [options] [-DNAME=VALUE ...]
  --no-serial       Explicitly omit ordinary serial applications, including wfn-estimator
  --no-mpi          Disable MPI programs (enabled by default)
  --no-openmp       Disable jj2lsj OpenMP support
  --debug           Use a Debug build; default directory becomes build-debug
  --profile NAME    f2018-release (production), f2018-check or f2018-audit
  --build-dir PATH  Build directory (default: build); compatible caches are updated
  --prefix PATH     Optional installation prefix (default: <build>/install)
  --pic             Enable position-independent code
  -h, --help        Show this help

Configure all ordinary programs with MPI and jj2lsj OpenMP on a GNU 16 server.
  set -gx FC (command -v gfortran)
  set -gx OMPI_FC \$FC
  \$FC -dumpfullversion
  mpifort -dumpfullversion
  ./configure.sh --build-dir build-gf16$python_option

Use gfortran-16 if the server installs a versioned command.

GNU Fortran >= 15, Rust >= 1.99.0, Cargo, CMake >= 3.31 and BLAS/LAPACK are required.
The bundled CSF reader builds into lib/libcsf_descriptor.a with the other libraries.
Cargo uses a C compiler to build the reader's Zstd dependency.
Cargo uses --locked and downloads missing dependencies by default.
Set -DGRASP_CSF_READER_OFFLINE=ON to use only cached dependencies.
Development tests default to ON when test/ is present. Pass -DBUILD_TESTING=OFF
for a production-only build. The f2018-check and f2018-audit profiles require
the full source tree and BUILD_TESTING=ON. Development tests require Python.
For descriptor fixture tests, put a V3-capable rcsfs on PATH or set -DRCSFS_TEST_CLI=PATH.
MPI programs also require a compatible MPI Fortran environment.
Load the compiler/MPI environment before configuring.
MPI builds with this script default to Open MPI's osc/sm component.
Pass -DGRASP_OPENMPI_OSC_SM=OFF to use MPI's component selection defaults.
Use --debug with --profile f2018-check. Release/audit use Release builds.
The completion message reports the selected options and exact next commands.
Reusing a build directory applies these defaults again; repeat any opt-out options.
Use a new directory when changing the source tree or compiler.
EOF
}

while (($#)); do
    case "$1" in
        -h|--help) show_help; exit 0 ;;
        --debug) build_directory="build-debug"; cmake_args+=(-DCMAKE_BUILD_TYPE=Debug); shift ;;
        --pic) cmake_args+=(-DCMAKE_POSITION_INDEPENDENT_CODE=ON); shift ;;
        --no-mpi) mpi_enabled=OFF; cmake_args+=(-DGRASP_ENABLE_MPI=OFF); shift ;;
        --no-serial) cmake_args+=(-DGRASP_BUILD_SERIAL_APPS=OFF); shift ;;
        --no-openmp) cmake_args+=(-DGRASP_JJ2LSJ_OPENMP=OFF); shift ;;
        --profile|--prefix|--build-dir)
            if (($# < 2)) || [[ -z "$2" ]]; then echo "Missing value for $1; see ./configure.sh --help" >&2; exit 2; fi
            case "$1" in
                --profile) cmake_args+=("-DGRASP_FORTRAN_PROFILE=$2");;
                --prefix) cmake_args+=("-DCMAKE_INSTALL_PREFIX=$2");;
                --build-dir) build_directory="$2";;
            esac
            shift 2 ;;
        -DGRASP_ENABLE_MPI=*|-DGRASP_ENABLE_MPI:*=*)
            mpi_enabled=${1#*=}
            cmake_args+=("$1")
            shift ;;
        -D*) cmake_args+=("$1"); shift ;;
        *) echo "Unknown option: $1; see ./configure.sh --help" >&2; exit 2 ;;
    esac
done
# Put the default first so an explicit OSC choice can override it.
cmake_args=("-DGRASP_OPENMPI_OSC_SM=$mpi_enabled" "${cmake_args[@]}")
if [[ -n ${FC:-} ]]; then
    cmake_args+=("-DCMAKE_Fortran_COMPILER=$FC")
    export OMPI_FC="${OMPI_FC:-$FC}"
fi
if [[ "$build_directory" = /* ]]; then
    build_abspath="$build_directory"
else
    build_abspath="$GRASP/$build_directory"
fi
if [[ -e "$build_abspath" ]]; then
    if [[ ! -f "$build_abspath/CMakeCache.txt" ]] ||
       [[ $(cache_value CMAKE_HOME_DIRECTORY) != "$GRASP" ]]; then
        echo "ERROR: Existing directory is not a configured build of this source tree: $build_abspath" >&2
        echo "Choose a new directory with --build-dir PATH." >&2
        exit 1
    fi
    # Changing compilers in an existing cache can mix incompatible objects and
    # modules. CMake retains the cached compiler when no override is supplied.
    requested_compiler=""
    for argument in "${cmake_args[@]}"; do
        case "$argument" in
            -DCMAKE_Fortran_COMPILER=*|-DCMAKE_Fortran_COMPILER:*=*)
                requested_compiler=${argument#*=} ;;
        esac
    done
    if [[ -n "$requested_compiler" ]]; then
        resolved_compiler=$(command -v "$requested_compiler" || true)
        if [[ -z "$resolved_compiler" ]] ||
           [[ ! "$resolved_compiler" -ef "$(cache_value CMAKE_Fortran_COMPILER)" ]]; then
            echo "ERROR: Requested Fortran compiler differs from the existing build: $requested_compiler" >&2
            echo "Choose a new directory with --build-dir PATH when changing compilers." >&2
            exit 1
        fi
    fi
    echo "Updating the existing build configuration: $build_abspath"
fi
cmake -S "$GRASP" -B "$build_abspath" "${cmake_args[@]}"
build_abspath=$(cd "$build_abspath" && pwd)
echo "Configuration complete. Continue with the build and validation commands below."
show_next_steps
