"""An invalid initial eigenpair must stop the block before its basis is used."""

import subprocess
import sys


def check(command: list[str]) -> None:
    mpi = len(command) > 1
    for storage in ("disk", "dense"):
        cases = [
            ("ok", "initial basis returned"),
            ("failed", "status=1"),
            (
                "short",
                "computed=1 expected=2"
                if mpi
                else "Incomplete initial Hamiltonian eigenpairs",
            ),
            (
                "nan",
                "status=-1002" if mpi else "Nonfinite initial Hamiltonian eigenpairs",
            ),
        ]
        if storage == "disk":
            cases.extend(
                (fault, "Invalid CI restart row")
                for fault in ("badrow", "badvalue", "badshift", "repeat")
            )
            cases.extend(
                [
                    ("count", "matrix row entry count"),
                    ("marker", "row record length"),
                    ("trunc", "restart matrix row,"),
                ]
            )
        for fault, diagnostic in cases:
            result = subprocess.run(
                [*command, storage, fault],
                capture_output=True,
                text=True,
                timeout=20,
                check=False,
            )
            output = result.stdout + result.stderr
            print(storage, fault, result.returncode, flush=True)
            assert (result.returncode == 0) == (fault == "ok"), output
            assert diagnostic in output, output
            if fault != "ok":
                assert "initial basis returned" not in output, output


if __name__ == "__main__":
    check(sys.argv[1:])
