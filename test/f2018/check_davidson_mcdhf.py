"""Exercise the production threshold and failure handoff under MPI."""

import os
import re
import subprocess
import sys


def main() -> None:
    for mode in ("normal", "invalid"):
        result = subprocess.run(
            [*sys.argv[1:], mode],
            env=os.environ
            | {
                "RELATOM_DAVIDSON_CHECKS": "1",
                "OPENBLAS_NUM_THREADS": "1",
                "MKL_NUM_THREADS": "1",
            },
            stdout=subprocess.PIPE,
            check=False,
            stderr=subprocess.STDOUT,
            text=True,
            errors="replace",
            timeout=85 if mode == "normal" else 25,
        )
        output = result.stdout
        if mode == "invalid":
            assert result.returncode != 0 and "DSPEVX block=2 status=-1002" in output, (
                output
            )
            assert "Davidson batch" not in output
        else:
            assert result.returncode == 0 and "PASS MCDHF root selection" in output, (
                output
            )
            assert re.findall(r"Davidson warm start=([TF])", output) == list("FFFT"), (
                output
            )
            assert output.count("Davidson verified block=2") == 12, output
            assert "bitwise=F" not in output


if __name__ == "__main__":
    main()
