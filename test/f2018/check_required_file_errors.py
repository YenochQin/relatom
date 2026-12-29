"""Exercise required-file failures using disposable copies of the production services."""
from pathlib import Path
import subprocess
import sys
import tempfile


DRIVER = """program file_errors
    use, intrinsic :: iso_fortran_env, only: int64
    use input_error_handling, only: open_required_file, fail_file_io
    use posix_services, only: open_receipt, publish_receipt, read_random_identity
    implicit none (type, external)
    integer :: unit, status
    integer(int64) :: identity(2)
    character(16) :: scenario
    character(512) :: message
    character(:), allocatable :: staging

    call get_command_argument(1, scenario)
    select case (scenario)
    case ("entropy")
        call read_random_identity(identity, status, message)
        if (status /= 0) call fail_file_io("Random source", status, message)
        if (transfer(identity,repeat(" ",16)) /= "0123456789abcdef") error stop "Wrong identity bytes"
    case ("unwritable")
        call open_required_file(unit, "missing/summary", "write", "new")
    case ("read_only")
        call open_required_file(unit, "input", "read", "old")
        write(unit, "(a)", iostat=status, iomsg=message) "complete"
        if (status /= 0) call fail_file_io("Writing input", status, message, 3)
    case ("close")
        call open_receipt(unit, "receipt", staging)
        write(unit, "(a)") "complete"
        call publish_receipt(unit, staging, "receipt")
    end select
end program
"""


def main(compiler: str) -> None:
    src = Path(__file__).resolve().parents[2] / "src/lib"
    shared = src / "relatom_base"
    with tempfile.TemporaryDirectory(prefix="required-files-") as directory:
        work = Path(directory)
        platform = (src / "core/posix_services.f90").read_text()
        assert platform.count('"/dev/urandom"') == 1
        (work / "platform.f90").write_text(platform.replace('"/dev/urandom"', '"missing-entropy"'))
        # Inject a delayed failure after CLOSE so the test is independent of filesystem buffering.
        services = (shared / "input_error_handling.f90").read_text()
        close = "close(unit, iostat=status, iomsg=message)"
        assert services.count(close) == 1
        services = services.replace(close, close + '\n        status = 1\n        message = "simulated close failure"')
        (work / "services.f90").write_text(services)
        (work / "driver.f90").write_text(DRIVER)
        (work / "input").write_text("original")
        subprocess.run([compiler, "-std=f2018", "-fcheck=all", shared / "cal_constants.f90",
                        shared / "grasp_parameters.f90", "services.f90", "platform.f90", "driver.f90",
                        "-o", "probe"], cwd=work, check=True)
        for scenario, diagnostic in (("entropy", "Random source"), ("unwritable", "missing/summary"),
                                     ("read_only", "Symmetry block 3"), ("close", "simulated close failure")):
            result = subprocess.run([work / "probe", scenario], cwd=work, capture_output=True, text=True)
            assert result.returncode != 0 and diagnostic in result.stderr, (scenario, result)
        # The staging identity must be complete, even if the stream has a short tail.
        source = work / "missing-entropy"
        source.write_bytes(b"0123456789abcde")
        short = subprocess.run([work / "probe", "entropy"], cwd=work, capture_output=True, text=True)
        assert short.returncode != 0 and "Incomplete staging identity" in short.stderr, short
        source.write_bytes(b"0123456789abcdefextra")
        subprocess.run([work / "probe", "entropy"], cwd=work, check=True)
        assert (work / "input").read_text() == "original"
        assert not (work / "receipt").exists()


if __name__ == "__main__":
    main(sys.argv[1])
