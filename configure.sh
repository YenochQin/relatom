#!/usr/bin/env bash
set -euo pipefail
export GRASP="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
build_directory=""
# The default command configures every retained ordinary application, including
# wfn-estimator. Explicit options below may select a smaller or extended scope.
cmake_args=(-DGRASP_BUILD_SERIAL_APPS=ON -DGRASP_ENABLE_MPI=ON
            -DGRASP_JJ2LSJ_OPENMP=ON)
toolchain=""
preset=""
requested_compiler=""
profile=f2018-release
build_type=Release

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
    local mpi_wrapper=disabled mpi_launcher=disabled
    if [[ $(cache_value GRASP_ENABLE_MPI) == ON ]]; then
        mpi_wrapper=$(cache_value MPI_Fortran_COMPILER)
        mpi_launcher=$(cache_value MPIEXEC_EXECUTABLE)
    fi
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
  BLAS/LAPACK:     $(cache_value BLA_VENDOR) (LP64)
  Linked libraries: $(cache_value GRASP_LAPACK_LIBRARIES)
  MPI wrapper:     $mpi_wrapper
  MPI launcher:    $mpi_launcher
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
  Rust cache:          $(cache_value GRASP_RUST_CACHE_DIR)
  Optional install:    $install_prefix

Next commands (fish; usable from any working directory)
EOF
    local mpi_library
    mpi_library=$(cache_value MPI_mpi_LIBRARY)
    if [[ "$mpi_launcher" == /* && "$mpi_library" == /* && "$mpi_launcher" != /usr/bin/* ]]; then
        cat <<EOF

Use the selected MPI before other MPI installations in this shell.
   set -gx PATH $(fish_quote "$(dirname "$mpi_launcher")") \$PATH
   set -gx LD_LIBRARY_PATH $(fish_quote "$(dirname "$mpi_library")") \$LD_LIBRARY_PATH
EOF
    fi
    cat <<EOF

$compile_description.
   cmake --build $build_arg --parallel 4
EOF
    if [[ -f "$GRASP/test/f2018/check.py" ]] && grep -q . "$build_abspath/f2018-tests.txt"; then
        cat <<EOF

Run all registered tests.
   ctest --test-dir $build_arg --output-on-failure
EOF
        if [[ $(cache_value GRASP_COMPILER_ID) == GNU ]]; then
            python_executable=$(cache_value Python3_EXECUTABLE)
            if [[ -z "$python_executable" ]]; then
                python_executable=$(cache_value _Python3_EXECUTABLE)
            fi
            cat <<EOF

   The GNU Fortran 16 acceptance runner also checks compiler flags and targets.
   Use the f2018-check or f2018-audit profile for strict acceptance.
   $(fish_quote "$python_executable") $(fish_quote "$GRASP/test/f2018/check.py") $build_arg --jobs 4
   Result:   $build_abspath/audit/acceptance/summary.json
   Test log: $build_abspath/audit/acceptance/ctest.log
EOF
        fi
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
  --oneapi          Intel ifx + Intel MPI + oneMKL
  --aocc            AMD aof + Open MPI built with the AOCC toolchain + AOCL
  --gnu             GNU Fortran + GNU-built Open MPI + auto-detected LP64 BLAS/LAPACK
  --toolchain NAME  Legacy compiler selection: auto (default), oneapi, aocc or gnu
  --no-serial       Explicitly omit ordinary serial applications, including wfn-estimator
  --no-mpi          Disable MPI programs (enabled by default)
  --no-openmp       Disable jj2lsj OpenMP support
  --debug           Use a Debug build; default directory becomes build-debug
  --profile NAME    f2018-release (production), f2018-check or f2018-audit
  --build-dir PATH  Build directory (default: build); compatible caches are updated
  --rust-cache-dir PATH  Shared Rust cache (default: .relatom-rust beside the build directory)
  --prefix PATH     Optional installation prefix (default: <build>/install)
  --pic             Enable position-independent code
  -h, --help        Show this help

Without a selector, new release builds try oneapi on Intel CPUs and aocc on AMD CPUs.
Missing or incompatible vendor tools fall back to gfortran and LP64 BLAS/LAPACK.
Explicit selections never fall back. Use one preset per build directory.
  ./configure.sh --oneapi --build-dir build-ifx
  ./configure.sh --aocc --build-dir build-aof
  ./configure.sh --gnu --build-dir build-gnu
Set MKLROOT, AOCL_ROOT or MPI_HOME for a custom installation.
With --gnu, CMake searches all BLAS/LAPACK vendors by default.
Use -DBLA_VENDOR=NAME to narrow the search, e.g. -DBLA_VENDOR=FlexiBLAS.
For other compiler and MPI combinations, use --toolchain NAME without a preset.
Debug and audit profiles use GNU Fortran.

Configure all ordinary programs with MPI and jj2lsj OpenMP on a GNU 16 server.
  set -gx FC (command -v gfortran)
  set -gx OMPI_FC \$FC
  \$FC -dumpfullversion
  mpifort -dumpfullversion
  ./configure.sh --gnu --build-dir build-gf16$python_option

Use gfortran-16 if the server installs a versioned command.

Use ifx, aof or GNU Fortran >= 15 with Rust >= 1.99.0, Cargo, CMake >= 3.31 and BLAS/LAPACK.
Configuration checks the shared Rust cache. The build runs Cargo only on a miss
and stages lib/libcsf_descriptor.a in each build directory. Relative cache paths
are resolved from the source root, like --build-dir.
Cargo uses a C compiler to build the reader's Zstd dependency.
Cargo uses --locked and downloads missing dependencies by default.
Set -DGRASP_CSF_READER_OFFLINE=ON to use only cached dependencies.
Development tests default to ON when test/ is present. Pass -DBUILD_TESTING=OFF
for a production-only build. The f2018-check and f2018-audit profiles require
the full source tree and BUILD_TESTING=ON. Development tests require Python.
For descriptor fixture tests, put a V3-capable rcsfs on PATH or set -DRCSFS_TEST_CLI=PATH.
MPI programs also require a compatible MPI Fortran environment.
Load the compiler/MPI environment before configuring.
Only Open MPI builds default to the osc/sm component. For ifx, prefer Intel MPI's mpiifx.
Pass -DGRASP_OPENMPI_OSC_SM=OFF to use MPI's component selection defaults.
Use --debug with --profile f2018-check. Release/audit use Release builds.
The completion message reports the selected options and exact next commands.
Reusing a build directory applies these defaults again; repeat any opt-out options.
Use a new directory when changing the source tree or compiler.
EOF
}

select_toolchain() {
    if [[ -n "$toolchain" ]]; then
        echo "Choose only one of --oneapi, --aocc, --gnu or --toolchain NAME." >&2
        exit 2
    fi
    toolchain=$1
}

while (($#)); do
    case "$1" in
        -h|--help) show_help; exit 0 ;;
        --oneapi|--aocc|--gnu)
            preset=${1#--}
            select_toolchain "$preset"
            shift ;;
        --debug) cmake_args+=(-DCMAKE_BUILD_TYPE=Debug); shift ;;
        --pic) cmake_args+=(-DCMAKE_POSITION_INDEPENDENT_CODE=ON); shift ;;
        --no-mpi) cmake_args+=(-DGRASP_ENABLE_MPI=OFF); shift ;;
        --no-serial) cmake_args+=(-DGRASP_BUILD_SERIAL_APPS=OFF); shift ;;
        --no-openmp) cmake_args+=(-DGRASP_JJ2LSJ_OPENMP=OFF); shift ;;
        --profile|--prefix|--build-dir|--rust-cache-dir|--toolchain)
            if (($# < 2)) || [[ -z "$2" ]]; then echo "Missing value for $1; see ./configure.sh --help" >&2; exit 2; fi
            case "$1" in
                --profile) cmake_args+=("-DGRASP_FORTRAN_PROFILE=$2");;
                --prefix) cmake_args+=("-DCMAKE_INSTALL_PREFIX=$2");;
                --build-dir) build_directory="$2";;
                --rust-cache-dir)
                    cache_directory=$2
                    if [[ "$cache_directory" != /* ]]; then cache_directory="$GRASP/$cache_directory"; fi
                    cmake_args+=("-DGRASP_RUST_CACHE_DIR:PATH=$cache_directory");;
                --toolchain) select_toolchain "$2";;
            esac
            shift 2 ;;
        -DCMAKE_Fortran_COMPILER=*|-DCMAKE_Fortran_COMPILER:*=*)
            requested_compiler=${1#*=}; shift ;;
        -D*) cmake_args+=("$1"); shift ;;
        *) echo "Unknown option: $1; see ./configure.sh --help" >&2; exit 2 ;;
    esac
done

# Prefer the active environment. The usual Linux installations can also be
# used without evaluating shell startup files or launching an interactive fish.
find_compiler() {
    local candidate
    case "$1" in
        gnu) command -v gfortran-16 || command -v gfortran; return ;;
        oneapi)
            command -v ifx && return
            set -- "${CMPLR_ROOT:-}/bin/ifx" "${ONEAPI_ROOT:-/opt/intel/oneapi}/compiler/latest/bin/ifx" \
                "$HOME/intel/oneapi/compiler/latest/bin/ifx" ;;
        aocc)
            command -v aof && return
            set -- "${AOCC_ROOT:-}/bin/aof" "$HOME"/.local/opt/aocc-*/aocc-compiler-*/bin/aof \
                /opt/AMD/aocc-compiler-*/bin/aof /opt/aocc-compiler-*/bin/aof ;;
    esac
    for candidate in "$@"; do
        if [[ -x "$candidate" ]]; then
            printf '%s\n' "$candidate"
            return
        fi
    done
    return 1
}

toolchain=${toolchain:-auto}
case "$toolchain" in
    auto|gnu|oneapi|aocc) ;;
    *) echo "Unknown toolchain: $toolchain; choose auto, oneapi, aocc or gnu." >&2; exit 2 ;;
esac
for argument in "${cmake_args[@]}"; do
    case "$argument" in
        -DGRASP_FORTRAN_PROFILE=*|-DGRASP_FORTRAN_PROFILE:*=*) profile=${argument#*=} ;;
        -DCMAKE_BUILD_TYPE=*|-DCMAKE_BUILD_TYPE:*=*) build_type=${argument#*=} ;;
    esac
done
if [[ "$toolchain" != auto ]]; then
    if [[ -n "$requested_compiler" ]]; then
        echo "Choose either a toolchain or -DCMAKE_Fortran_COMPILER." >&2
        exit 2
    fi
    requested_compiler=$(find_compiler "$toolchain") || {
        echo "No compiler found for $toolchain. Load its environment first." >&2
        exit 1
    }
else
    requested_compiler=${requested_compiler:-${FC:-}}
fi
cmake_args=("-DGRASP_OPENMPI_OSC_SM:STRING=AUTO" "${cmake_args[@]}")
cmake_args+=("-DGRASP_TOOLCHAIN_PRESET:STRING=$preset")
if [[ -z "$build_directory" ]]; then
    build_directory=build
    if [[ "$build_type" == Debug ]]; then build_directory=build-debug; fi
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
    if [[ -n "$requested_compiler" ]]; then
        resolved_compiler=$(command -v "$requested_compiler" || true)
        if [[ -z "$resolved_compiler" ]] ||
           [[ ! "$resolved_compiler" -ef "$(cache_value CMAKE_Fortran_COMPILER)" ]]; then
            echo "ERROR: Requested Fortran compiler differs from the existing build: $requested_compiler" >&2
            echo "Choose a new directory with --build-dir PATH when changing compilers." >&2
            exit 1
        fi
    fi
    requested_compiler=$(cache_value CMAKE_Fortran_COMPILER)
    if [[ -z "$requested_compiler" ]]; then
        echo "ERROR: Incomplete compiler cache. Choose a new directory with --build-dir PATH." >&2
        exit 1
    fi
    # Earlier --gnu runs cached OpenBLAS before dependency checks completed.
    # Clear only that failed default, before applying any explicit -DBLA_VENDOR.
    if [[ "$preset" == gnu && $(cache_value GRASP_TOOLCHAIN_PRESET) == gnu &&
          $(cache_value BLA_VENDOR) == OpenBLAS && -z $(cache_value GRASP_COMPILER_ID) ]]; then
        cmake_args=(-UBLA_VENDOR "${cmake_args[@]}")
    fi
    echo "Updating the existing build configuration: $build_abspath"
fi

configure_compiler() {
    local compiler mpi_compiler
    compiler=$(command -v "$1") || { echo "Fortran compiler not found: $1" >&2; return 1; }
    shift
    mpi_compiler=${OMPI_FC:-$compiler}
    if [[ -n "$preset" ]]; then mpi_compiler=$compiler; fi
    FC="$compiler" OMPI_FC="$mpi_compiler" cmake "$@" -S "$GRASP" -B "$build_abspath" \
        "${cmake_args[@]}" "-DCMAKE_Fortran_COMPILER:FILEPATH=$compiler"
}

configure_auto() {
    # Only a new, automatically selected release build can retry with GNU.
    local cpu vendor="" compiler log
    local -a retry=()
    if [[ "$profile" == f2018-release && "$build_type" == Release && -r /proc/cpuinfo ]]; then
        cpu=$(awk '/^vendor_id[[:space:]]*:/ {print $3; exit}' /proc/cpuinfo)
        case "$cpu" in
            GenuineIntel) vendor=oneapi ;;
            AuthenticAMD) vendor=aocc ;;
        esac
        echo "Detected CPU vendor: ${cpu:-unknown}"
    fi
    if [[ -n "$vendor" ]] && compiler=$(find_compiler "$vendor"); then
        echo "Checking $vendor toolchain: $compiler"
        mkdir -p "$(dirname "$build_abspath")"
        mkdir "$build_abspath"
        log="$build_abspath/configure-$vendor.log"
        if configure_compiler "$compiler" > "$log" 2>&1; then
            cat "$log"
            return
        fi
        if [[ -f "$build_abspath/CMakeCache.txt" && -n $(cache_value GRASP_COMPILER_ID) ]]; then
            cat "$log" >&2
            return 1
        fi
        echo "Cannot configure $vendor. Falling back to GNU Fortran. See $log" >&2
        awk '/^CMake Error/ {show=1; next} show && !NF {exit} show {print}' "$log" >&2
        # Discard only the failed probe's cache in this newly created directory.
        retry=(--fresh)
    elif [[ -n "$vendor" ]]; then
        echo "No $vendor compiler found. Falling back to GNU Fortran."
    fi
    compiler=$(find_compiler gnu) || { echo "GNU Fortran >= 15 was not found." >&2; return 1; }
    configure_compiler "$compiler" "${retry[@]}"
}

if [[ -n "$requested_compiler" ]]; then
    configure_compiler "$requested_compiler"
else
    configure_auto
fi
build_abspath=$(cd "$build_abspath" && pwd)
echo "Configuration complete. Continue with the build and validation commands below."
show_next_steps
