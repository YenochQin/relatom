"""Validate the product protocol independently of the legacy replicated probe."""

import os
import re
import subprocess
import sys


def run(scenario: str, *, checks: bool = True, fails: bool = False) -> str:
    result = subprocess.run(
        [*sys.argv[2:], scenario],
        env=os.environ | {"RELATOM_DAVIDSON_CHECKS": str(int(checks))},
        stdout=subprocess.PIPE,
        check=False,
        stderr=subprocess.STDOUT,
        text=True,
        errors="replace",
        timeout=30,
    )
    output = result.stdout
    assert (result.returncode != 0) == fails, output[-2000:]
    if not fails:
        assert f"PASS MPI driver {scenario}" in output, output[-2000:]
        assert "bitwise=F" not in output
    return output


def main() -> None:
    for scenario in ("lower", "cluster"):
        output = run(scenario)
        assert output.count("independent") == 2
        assert "bitwise=T" in output
        assert "seq=2 width=1" in output
        assert "verification_products=" in output
    if int(sys.argv[1]) != 2:
        return
    run("upper")
    run("short")
    run("missing")
    run("nan")
    run("badproduct")
    assert "first_mismatch_col=1 rank=1" in run("after", fails=True)
    assert "injected worker failure" in run("worker", fails=True)
    assert re.search(r"cache_error=\s+1\.0000000E\+000", run("cache"))
    output = run("limit")
    assert "status=2048" in output
    assert "products=107 diagnostic_products=313 verification_products=0" in output
    assert output.count("Davidson Ritz ") == 500
    assert output.count("Davidson check ") == 102
    for iteration in (65, 100):
        assert f"before_restart iter={iteration} subspace=70" in output
        assert (
            f"after_restart iter={iteration} subspace=35 first_col=1 rank_diff=NA"
            in output
        )
    for line in output.splitlines():
        if line.startswith("Davidson check "):
            assert (
                max(map(float, re.findall(r"=\s*([0-9.]+E[+-]\d+)", line))) < 1e-10
            ), line
    plain = run("lower", checks=False)
    assert "Davidson check " not in plain
    formal = re.findall(r"formal bits.*", plain)
    assert len(formal) == 2 and formal == re.findall(r"formal bits.*", run("lower"))


if __name__ == "__main__":
    main()
