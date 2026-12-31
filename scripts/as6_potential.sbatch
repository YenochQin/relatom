#!/usr/bin/env python3
#SBATCH --job-name=as6-p2-0131
#SBATCH --nodes=1
#SBATCH --output=temp/tests/as6-p2-%j.log
#SBATCH --error=temp/tests/as6-p2-%j.log
#SBATCH --open-mode=append
"""Submit from the compiled AS6 package root. Launch the MCDHF-only driver once."""
from __future__ import annotations

import os
import sys
from pathlib import Path


def main() -> None:
    if "SLURM_JOB_ID" not in os.environ:
        sys.exit("Use sbatch or call scripts/run_as6_potential.py directly")
    root = Path(os.environ["SLURM_SUBMIT_DIR"]).resolve()
    driver = root / "scripts/run_as6_potential.py"
    if not driver.is_file() or not (root / "temp/tests/build/BUILT.json").is_file():
        sys.exit(f"Run build.py and submit from the package root. Submission directory {root}")
    if any(arg.split("=", 1)[0] in {"--ranks", "--threads", "--binary"} for arg in sys.argv[1:]):
        sys.exit("Use sbatch --ntasks and --cpus-per-task. This job uses the package mcdhf_mpi_diag.")
    ranks = os.environ.get("SLURM_NTASKS")
    threads = os.environ.get("SLURM_CPUS_PER_TASK", "1")
    if not ranks or int(ranks) <= 0 or int(threads) <= 0:
        sys.exit("Specify positive --ntasks and --cpus-per-task")
    os.chdir(root)
    print(f"Slurm job {os.environ['SLURM_JOB_ID']} using {ranks} ranks x {threads} threads", flush=True)
    command = [sys.executable, "-B", "-u", str(driver), "--ranks", ranks, "--threads", threads, *sys.argv[1:]]
    os.execv(sys.executable, command)


if __name__ == "__main__":
    main()
