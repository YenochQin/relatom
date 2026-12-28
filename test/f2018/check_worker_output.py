"""Exercise MPI startup with only its output filename replaced by a test seam."""
from __future__ import annotations

import os
import re
from pathlib import Path
import subprocess
import sys
import tempfile


def main() -> None:
    compiler, mpifort, mpiexec, version_dir = sys.argv[1:]
    root = Path(__file__).resolve().parents[2]
    text = (root / "src/lib/mpi/mpi_utilities.f90").read_text()
    declaration = re.search(r"(?im)^[ \t]*subroutine[ \t]+start_mpi_application[ \t]*\(", text)
    assert declaration is not None, "MPI startup routine declaration missing"
    start = declaration.start()
    ending = re.search(r"(?im)^\s*end(?:\s+subroutine(?:\s+start_mpi_application)?)?\s*$", text[start:])
    assert ending is not None, "MPI startup routine ending missing"
    body = text[start:start + ending.end()] + "\n"
    body, count = re.subn(r"file\s*=\s*(['\"])/dev/null\1", "file=output_path", body)
    assert count == 1, "Expected exactly one worker output filename"
    source = ("module startup_probe\nuse mpi_runtime, only: initialize_mpi_runtime\n"
              "implicit none\ncharacter(1024) :: output_path\ncontains\n" + body + "end module\n")
    driver = """program output_probe
use startup_probe
use input_error_handling, only: open_required_file
use mpi_f08
use program_banners, only: nucleus_startup
use, intrinsic :: iso_fortran_env, only: int64, output_unit
implicit none
integer::rank,ranks,length,status,file_unit
integer(int64)::count
character(MPI_MAX_PROCESSOR_NAME)::host
character(16)::mode
call get_command_argument(1,mode)
call get_command_argument(2,output_path)
call start_mpi_application(rank,ranks,host,length,count,'probe','probe','none','none',mode/='visible'.and.mode/='fatal',startup=nucleus_startup)
if (mode == 'fatal' .and. rank == 1) call open_required_file(file_unit,trim(output_path),'write','new')
write(output_unit,'(a,i0)') 'visible rank ',rank
call mpi_barrier(MPI_COMM_WORLD,status)
call mpi_finalize(status)
end program
"""
    env = dict(os.environ, OMPI_FC=compiler)
    with tempfile.TemporaryDirectory(prefix="mpi-output-") as temporary:
        work = Path(temporary)
        (work / "probe.f90").write_text(source + driver)
        subprocess.run([mpifort, "-std=f2018", "-fcheck=all",
                        "-ffree-line-length-none", str(root / "src/lib/core/program_banners.f90"),
                        str(root / "src/lib/core/terminal_output.f90"),
                        "-I", version_dir, str(root / "src/lib/version/relatom_version.f90"),
                        str(root / "src/lib/core/run_timer.f90"),
                        str(root / "src/lib/core/csf_progress.f90"),
                        str(root / "src/lib/relatom_base/cal_constants.f90"),
                        str(root / "src/lib/relatom_base/grasp_parameters.f90"),
                        str(root / "src/lib/relatom_base/input_error_handling.f90"),
                        str(root / "src/lib/mpi/mpi_io_errors.f90"),
                        str(root / "src/lib/mpi/mpi_runtime.f90"),
                        str(root / "src/lib/mpi/mpi_run_logging.f90"), "probe.f90", "-o", "probe"],
                       cwd=work, env=env, check=True, capture_output=True, text=True)
        for mode, path in (("quiet", "/dev/null"), ("failure", str(work)), ("visible", str(work))):
            result = subprocess.run([mpiexec, "-n", "2", str(work / "probe"), mode, path],
                                    cwd=work, env=env, capture_output=True, text=True, timeout=20)
            assert result.returncode == 0, (mode, result.stdout, result.stderr)
            assert "visible rank 0" in result.stdout
            assert result.stdout.count("Start Calculation:") == 1, result.stdout
            input_title = result.stdout.index("\nInput files\n")
            input_source = result.stdout.index("  Input source      stdin (nuclear parameters)")
            assert result.stdout.index("Start Calculation:") < input_title < input_source, (mode, result.stdout, result.stderr)
            assert result.stdout.count("Participating nodes:") == 1, result.stdout
            if mode == "failure":
                assert "MPI worker output warning: rank=1; iostat=" in result.stderr, result.stderr
            else:
                assert "MPI worker output warning" not in result.stderr, result.stderr
            if mode == "quiet":
                assert "visible rank 1" not in result.stdout, result.stdout
            if mode == "visible":
                assert "visible rank 1" in result.stdout, result.stdout
        # Rank zero reaches a barrier. A worker's required-file failure must abort the group.
        path = work / "absent" / "report"
        result = subprocess.run([mpiexec, "-n", "2", str(work / "probe"), "fatal", str(path)],
                                cwd=work, env=env, capture_output=True, text=True, timeout=20)
        assert result.returncode != 0 and "MPI rank 1" in result.stderr, result.stderr
        assert str(path) in result.stderr and not path.exists(), result.stderr
    print("MPI worker output: quiet, visible and nonfatal open failure passed on two ranks")


if __name__ == "__main__":
    main()
