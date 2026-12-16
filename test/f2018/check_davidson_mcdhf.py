"""Exercise the production threshold and failure handoff in serial and MPI."""

import os
import re
import subprocess
import sys


def main() -> None:
    serial = sys.argv[1] == "--serial"
    command = sys.argv[2:] if serial else sys.argv[1:]
    modes = ("normal", "invalid", "limit") if serial else ("normal", "invalid")
    for mode in (*modes, "compact"):
        result = subprocess.run(
            [*command, mode],
            env=os.environ
            | {
                "RELATOM_DAVIDSON_CHECKS": "1",
                "RELATOM_DAVIDSON_PROFILE": "compact" if mode == "compact" else "default",
                "OPENBLAS_NUM_THREADS": "1",
                "MKL_NUM_THREADS": "1",
            },
            stdout=subprocess.PIPE,
            check=False,
            stderr=subprocess.STDOUT,
            text=True,
            errors="replace",
            timeout=85 if mode in ("normal", "compact") else 25,
        )
        output = result.stdout
        if mode == "limit":
            assert result.returncode != 0, output
            assert "MCDHF Davidson failed, block=2 status=2048" in output, output
            assert "published unconverged roots" not in output, output
        elif mode == "invalid":
            reason = (
                "Nonfinite initial Hamiltonian"
                if serial
                else "DSPEVX block=2 status=-1002"
            )
            assert result.returncode != 0 and reason in output, output
            assert "Davidson batch" not in output
            assert "Davidson warm start=" not in output
        else:
            assert result.returncode == 0 and "PASS MCDHF root selection" in output, (
                output
            )
            limit = 46 if mode == "compact" else 86
            orders = (2001, 3066, 4001, 4131)
            assert "direct_limit=2000 initial_order=2000" in output, output
            assert re.findall(r"Davidson order=.*?budget=\d+", output) == [
                f"Davidson order={n} roots=3 initial_limit=2000 subspace_limit={limit} width=1 budget=600"
                for n in orders for _ in range(4)
            ], output
            assert re.findall(r"Davidson warm start=([TF])", output) == list("FFFT") * len(orders), output
            if not serial:
                assert output.count("Davidson verified block=2") == 12 * len(orders), output
            assert "bitwise=F" not in output


if __name__ == "__main__":
    main()
