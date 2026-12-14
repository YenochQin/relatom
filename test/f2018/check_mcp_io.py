"""Require controlled failures on bad MCP input and exact valid/empty payloads."""
from __future__ import annotations

import argparse
import os
from pathlib import Path
import re
import subprocess
import tempfile


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("executable", type=Path)
    parser.add_argument("--mpiexec")
    parser.add_argument("--ranks", type=int, default=2)
    args = parser.parse_args()
    command = [str(args.executable.resolve())]
    if args.mpiexec:
        command = [args.mpiexec, "-n", str(args.ranks), *command]
    # The fixture corrupts only the last rank's input.
    corrupt_rank = args.ranks - 1 if args.mpiexec else 0
    cases = ("valid", "empty", "missing", "global-header", "block-sizes", "block-labels",
             "channel-header", "basis", "flags", "magic", "rank", "legacy", "short-digest",
             "invalid-digest", "sparse-block-id", "block-id", "label", "payload", "sentinel",
             "short-global-header", "short-label", "short-payload")
    with tempfile.TemporaryDirectory(prefix="mcp-io-") as temporary:
        for case in cases:
            folder = Path(temporary) / case
            folder.mkdir()
            result = subprocess.run(
                [*command, case], cwd=folder, capture_output=True, text=True, timeout=15,
                env=os.environ | {"OMP_NUM_THREADS": "1", "OPENBLAS_NUM_THREADS": "1"},
            )
            output = result.stdout + result.stderr
            if case in {"valid", "empty"}:
                assert result.returncode == 0 and "PASS MCP reader input" in output, (case, output)
            else:
                assert result.returncode != 0 and "Input I/O failure: spin-angular" in output, (case, output)
                sparse_cases = {"missing", "global-header", "short-global-header", "block-sizes",
                                "block-labels", "sparse-block-id"}
                suffix = 30 if case in sparse_cases else 31
                expected_file = folder / f"mcp-rank-{corrupt_rank}.{suffix}"
                assert any(
                    f"Input I/O failure: spin-angular {routine} " in output
                    for routine in ("input", "orbital potential")
                ), (case, output)
                unit = re.search(r"unit=(-?\d+);", output)
                assert unit and int(unit[1]) < 0, (case, output)
                if case == "missing":
                    assert f"spin-angular input open {expected_file.name}" in output, (case, output)
                else:
                    assert int(unit[1]) < -1, (case, output)
                    # INQUIRE(NAME=) can return a relative name or an absolute path.
                    reported = re.search(r"^Input file: (.+)$", output, re.MULTILINE)
                    assert reported and (folder / reported[1]).resolve() == expected_file.resolve(), (case, output)
                assert "Corrupt MCP was accepted" not in output, (case, output)
                if "short" in case:
                    status = re.search(r"iostat=(-?\d+)", output)
                    assert status and int(status[1]) > 0, (case, output)
            print(f"{case}: {'accepted' if case in {'valid', 'empty'} else 'rejected with context'}")


if __name__ == "__main__":
    main()
