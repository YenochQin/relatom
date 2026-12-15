"""Check the diagnostic values and sampling schedule on a two-rank fixture."""

import os
import re
import subprocess
import sys


def main() -> None:
    result = subprocess.run(
        sys.argv[1:],
        env=os.environ | {"RELATOM_DAVIDSON_CHECKS": "1"},
        stdout=subprocess.PIPE,
        text=True,
        timeout=50,
        check=True,
    )
    lines = result.stdout.splitlines()
    checks = [line for line in lines if line.startswith("Davidson check ")]
    assert "PASS Davidson MPI diagnostics" in result.stdout
    assert len(checks) == 103, len(checks)
    assert checks[0].startswith("Davidson check probe ")
    assert [float(x) for x in re.findall(r"=\s*([0-9.]+E[+-]\d+)", checks[0])] == [
        1,
        3,
        2,
        4,
    ], checks[0]
    expected = []
    for iteration in range(1, 101):
        if iteration in (65, 100):
            expected.extend(
                [
                    ("before_restart", iteration, 70, 1),
                    ("after_restart", iteration, 35, 1),
                ]
            )
        elif iteration == 1:
            expected.append(("initial", 1, 6, 1))
        else:
            size = iteration + 5 if iteration < 65 else iteration - 30
            expected.append(("expand", iteration, size, size))
    for line, (stage, iteration, size, first) in zip(checks[1:], expected, strict=True):
        assert line.startswith(
            f"Davidson check {stage} iter={iteration} subspace={size} first_col={first} "
        ), line
        values = re.findall(r"=\s*([0-9.]+E[+-]\d+)", line)
        assert len(values) == 4 and max(map(float, values)) < 1e-10, line
    assert sum(line.startswith("Davidson Ritz ") for line in lines) == 500
    assert sum("abs_delta=NA" in line for line in lines) == 5


if __name__ == "__main__":
    main()
