"""Exercise CPU selection, fallback and cache reuse with a compiler-free CMake fixture."""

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
            "PATH": f"{work}{os.pathsep}{os.environ['PATH']}",
            "FC": "",
            "AOCL_ROOT": "",
        }
        env.pop("BLA_VENDOR", None)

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


if __name__ == "__main__":
    main()
