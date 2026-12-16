"""Exercise presets, CPU selection, fallback and cache reuse without a compiler."""

import os
import subprocess
import tempfile
from pathlib import Path


def main() -> None:
    source = Path(__file__).resolve().parents[1]
    with tempfile.TemporaryDirectory(
        dir=Path.cwd(), prefix="toolchain selection "
    ) as temp:
        work = Path(temp)
        wrapper = work / "configure.sh"
        wrapper.write_text(
            (source / wrapper.name)
            .read_text()
            .replace("/proc/cpuinfo", '"$GRASP/cpuinfo"')
        )
        wrapper.chmod(0o755)
        for name in ("gfortran-16", "ifx", "aof"):
            (work / name).touch(mode=0o755)

        def mpi_bin(compiler: str, wrapper: str = "mpifort") -> Path:
            directory = work / "mpi" / compiler / "bin"
            directory.mkdir(parents=True)
            (directory / "mpiexec").touch(mode=0o755)
            script = directory / wrapper
            script.write_text(f"""#!/bin/sh
case "$1" in
    --showme:version) echo "mpifort: Open MPI 5.0" ;;
    --showme:command) echo "${{OMPI_FC:-/opt/bin/{compiler}}}" ;;
    *) exit 1 ;;
esac
""")
            script.chmod(0o755)
            return directory

        gnu = mpi_bin("gfortran-16")
        amd = mpi_bin("aof")
        intel = mpi_bin("ifx", "mpiifx")
        # Use the real cache and library selection. Simulate a dependency failure
        # before selection and a separate project error after selection.
        (work / "CMakeLists.txt").write_text("""
cmake_minimum_required(VERSION 3.31)
project(policy LANGUAGES NONE)
get_filename_component(compiler "${CMAKE_Fortran_COMPILER}" NAME)
if(compiler STREQUAL "ifx")
    set(CMAKE_Fortran_COMPILER_ID IntelLLVM)
elseif(compiler STREQUAL "aof")
    set(CMAKE_Fortran_COMPILER_ID LLVMFlang)
else()
    set(CMAKE_Fortran_COMPILER_ID GNU)
endif()
include("${TOOLCHAIN_MODULE}")
if(compiler STREQUAL REJECT)
    message(FATAL_ERROR "Missing dependency")
endif()
set(GRASP_COMPILER_ID "${CMAKE_Fortran_COMPILER_ID}" CACHE INTERNAL "")
if(FAIL_PROJECT)
    message(FATAL_ERROR "Unrelated project error")
endif()
file(WRITE "${CMAKE_BINARY_DIR}/f2018-targets.txt" "")
""")
        env = {
            **os.environ,
            "PATH": os.pathsep.join(
                map(str, (work, gnu, amd, intel, os.environ["PATH"]))
            ),
            "FC": "",
            "AOCL_ROOT": "",
            "OMPI_FC": "gfortran",
        }
        for variable in ("BLA_VENDOR", "MPI_HOME", "I_MPI_ROOT"):
            env.pop(variable, None)

        def configure(name: str, cpu: str, *args: str, fail: bool = False) -> str:
            (work / "cpuinfo").write_text(f"vendor_id : {cpu}\n")
            result = subprocess.run(
                [
                    wrapper,
                    "--build-dir",
                    name,
                    "--no-mpi",
                    f"-DTOOLCHAIN_MODULE={source}/cmake/FortranToolchain.cmake",
                    *args,
                ],
                cwd=work,
                env=env,
                check=False,
                stdout=subprocess.PIPE,
                stderr=subprocess.STDOUT,
                text=True,
                timeout=30,
            )
            assert (result.returncode != 0) == fail, result.stdout
            return result.stdout

        assert "Intel10_64lp_seq (LP64)" in configure("intel", "GenuineIntel")
        assert "AOCL (LP64)" in configure("amd", "AuthenticAMD")
        assert "Intel10_64lp_seq (LP64)" in configure("intel", "AuthenticAMD")
        assert "differs" in configure(
            "intel", "GenuineIntel", "--toolchain", "gnu", fail=True
        )
        assert "All (LP64)" in configure("unknown", "unknown")
        assert "All (LP64)" in configure("debug", "AuthenticAMD", "--debug")
        retry = configure("retry", "AuthenticAMD", "-DREJECT=aof")
        assert "Falling back" in retry and "All (LP64)" in retry
        assert "Falling back" not in configure(
            "forced", "GenuineIntel", "--toolchain", "aocc", "-DREJECT=aof", fail=True
        )
        assert "Falling back" not in configure(
            "project", "GenuineIntel", "-DFAIL_PROJECT=ON", fail=True
        )
        env["FC"] = "ifx"
        assert "Intel10_64lp_seq (LP64)" in configure("env", "AuthenticAMD")
        assert "AOCL (LP64)" in configure(
            "cli", "GenuineIntel", "-DCMAKE_Fortran_COMPILER=aof"
        )
        assert "OpenBLAS (LP64)" in configure(
            "blas", "GenuineIntel", "-DBLA_VENDOR=OpenBLAS"
        )

        # A preset takes precedence over CPU, FC, OMPI_FC and BLA_VENDOR.
        env["BLA_VENDOR"] = "Generic"
        for preset, vendor, directory, mpi_wrapper in (
            ("oneapi", "Intel10_64lp_seq", intel, "mpiifx"),
            ("aocc", "AOCL", amd, "mpifort"),
            ("gnu", "All", gnu, "mpifort"),
        ):
            args = (f"--{preset}", "-DGRASP_ENABLE_MPI=ON")
            for _ in range(2):
                output = configure(preset, "unknown", *args)
                assert f"{vendor} (LP64)" in output, output
                assert f"MPI wrapper:     {directory / mpi_wrapper}" in output, output
                assert f"MPI launcher:    {directory / 'mpiexec'}" in output, output
        assert "AOCL_mt (LP64)" in configure(
            "mt", "unknown", "--aocc", "-DAOCL_ROOT=/opt/aocl/MT"
        )
        assert "FlexiBLAS (LP64)" in configure(
            "gnu-flexi", "unknown", "--gnu", "-DBLA_VENDOR=FlexiBLAS"
        )
        assert "FlexiBLAS (LP64)" in configure("gnu-flexi", "unknown", "--gnu")
        configure("gnu-cached", "unknown", "--gnu", "-DBLA_VENDOR=OpenBLAS")
        assert "OpenBLAS (LP64)" in configure("gnu-cached", "unknown", "--gnu")
        # An incomplete old --gnu cache pinned OpenBLAS even when it was absent.
        configure(
            "gnu-retry",
            "unknown",
            "--gnu",
            "-DBLA_VENDOR=OpenBLAS",
            "-DREJECT=gfortran-16",
            fail=True,
        )
        assert "All (LP64)" in configure("gnu-retry", "unknown", "--gnu", "-DREJECT=")
        assert "requires BLA_VENDOR=AOCL" in configure(
            "conflict", "unknown", "--aocc", "-DBLA_VENDOR=Generic", fail=True
        )
        assert "requires BLA_VENDOR=Intel10_64lp_seq" in configure(
            "intel-conflict", "unknown", "--oneapi", "-DBLA_VENDOR=Generic", fail=True
        )
        assert "Open MPI" in configure(
            "mismatch",
            "unknown",
            "--aocc",
            "-DGRASP_ENABLE_MPI=ON",
            f"-DMPI_HOME={gnu.parent}",
            fail=True,
        )
        assert "Falling back" not in configure(
            "missing", "GenuineIntel", "--aocc", "-DREJECT=aof", fail=True
        )
        configure("two", "unknown", "--oneapi", "--aocc", fail=True)
        configure("mixed", "unknown", "--gnu", "--toolchain", "gnu", fail=True)
        configure("fc", "unknown", "--aocc", "-DCMAKE_Fortran_COMPILER=ifx", fail=True)


if __name__ == "__main__":
    main()
