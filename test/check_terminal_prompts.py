"""Missing config must fail even when stdin is open and no input arrives."""

import subprocess
import sys
from pathlib import Path
from tempfile import TemporaryDirectory


def check(command: list[str], work: Path) -> None:
    with subprocess.Popen(
        command,
        cwd=work,
        stdin=subprocess.PIPE,
        stdout=subprocess.PIPE,
        stderr=subprocess.PIPE,
    ) as process:
        try:
            code = process.wait(timeout=15)
        finally:
            if process.poll() is None:
                process.kill()
        output, errors = process.communicate()
    assert code != 0 and b"relatom.toml" in errors, (command, output, errors)
    assert b"Name of state:" not in output and b"(y/n)" not in output, output
    assert not (work / "nucleus.nml").exists()


def main(args: list[str]) -> None:
    with TemporaryDirectory(dir=Path.cwd()) as directory:
        work = Path(directory)
        # An obsolete default file and a live stdin pipe must both be ignored.
        (work / "config.toml").write_text('conf="stale"\n[nucleus]\n')
        if args[0] == "--mpi":
            check(args[1:], work)
        else:
            for program in args:
                check([program], work)


if __name__ == "__main__":
    main(sys.argv[1:])
