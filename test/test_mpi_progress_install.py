"""Build a downstream MPI progress reporter against installed modules and static archives."""
from pathlib import Path
import subprocess
import sys
import tempfile


def main(cmake: str, build: Path, compiler: str) -> None:
    with tempfile.TemporaryDirectory(dir=Path.cwd()) as tmp:
        work = Path(tmp)
        prefix = work / "install"
        for library in ("core", "mpi"):
            subprocess.run([cmake, "--install", build / "src/lib" / library, "--prefix", prefix], check=True)
        (work / "progress.f90").write_text(
            'program consumer\n'
            '    use mpi_run_logging, only: csf_progress_reporter\n'
            '    implicit none\n'
            '    type(csf_progress_reporter) :: progress, large_block, worker\n'
            '    call progress%report("Probe", 1, 1, 1, distributed=.true.)\n'
            '    call worker%report("Hamiltonian", 5, 48, 810146, reporting_rank=47)\n'
            '    call large_block%report("Biorthogonal initial angular coefficients", 12, 12345678, 12345678, distributed=.true.)\n'
            'end program consumer\n'
        )
        lib = prefix / "lib"
        subprocess.run([compiler, f"-I{lib}/mpi_module", f"-I{lib}/core", "-c", "progress.f90"], cwd=work, check=True)
        subprocess.run([compiler, "progress.o", f"-L{lib}", "-lmpi_module", "-lcore", "-o", "progress"],
                       cwd=work, check=True)
        output = subprocess.check_output([work / "progress"], cwd=work, text=True)
        lines = output.splitlines()
        assert all(len(line) <= 80 for line in lines), output
        assert lines[0] == "Probe block 1: CSF 1/1 (rank 0)", output
        assert lines[1] == "Hamiltonian block 5: CSF 48/810146 (rank 47)", output
        assert "".join(lines[2:]) == "Biorthogonal initial angular coefficients block 12: CSF 12345678/12345678 (rank 0)", output


if __name__ == "__main__":
    main(sys.argv[1], Path(sys.argv[2]), sys.argv[3])
