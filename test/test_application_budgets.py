"""Exercise node grants on fixed synthetic cgroup and process snapshots."""

from __future__ import annotations

import os
import subprocess
import sys
import tempfile
from pathlib import Path


def fixture(root: Path) -> Path:
    proc = root / "proc/self"
    job = root / "group/job"
    proc.mkdir(parents=True)
    job.mkdir(parents=True)
    (proc.parent / "meminfo").write_text("MemAvailable: 4096 kB\n")
    (proc / "limits").write_text("Max address space unlimited unlimited bytes\n")
    (proc / "status").write_text("VmSize: 0 kB\n")
    (proc / "cgroup").write_text("0::/job\n")
    (proc / "mountinfo").write_text("1 0 0:1 / /group rw - cgroup2 cgroup2 rw\n")
    (job.parent / "cgroup.controllers").write_text("memory\n")
    (job / "memory.current").write_text("0\n")
    (job / "memory.high").write_text("max\n")
    return job / "memory.max"


def main(biorth: Path, isotope: Path, launcher: str, flag: str) -> None:
    env = {k: v for k, v in os.environ.items() if not k.startswith(("RELATOM_", "SLURM_"))}
    env.update(
        RELATOM_MEMORY_REPORT="detail",
        RELATOM_BIORTH_BUDGET="coordinated",
        RELATOM_BIORTH_BATCH="1",
        OPENBLAS_NUM_THREADS="1",
        OMP_NUM_THREADS="1",
    )
    with tempfile.TemporaryDirectory() as directory:
        root = Path(directory)
        limit = fixture(root)

        def launch(binary: Path, ranks: int, *args: str) -> str:
            result = subprocess.run(
                [launcher, flag, str(ranks), binary, root, *args],
                env=env,
                check=False,
                cwd=root,
                text=True,
                capture_output=True,
                timeout=25,
            )
            assert result.returncode == 0, (result.stdout, result.stderr)
            return result.stderr

        limit.write_text("1048576\n")
        for ranks in (1, 2, 4):
            log = launch(biorth, ranks)
            assert log.count("biorth budget rank=") == 4 * ranks, log
            assert log.count("biorth block rank=") == 1 + ranks + ranks // 2, log
        for method in ("d1", "d2"):
            env.update(RELATOM_ISOTOPE_INDEX=method, RELATOM_ISOTOPE_INDEX_BUDGET="shared")
            limit.write_text("1048576\n")
            log = launch(isotope, 4, "active")
            (line,) = [s for s in log.splitlines() if s.startswith("isotope layout ")]
            values = dict(item.split("=") for item in line.split()[2:])
            peak, build, private, shared, heap = (
                int(values[key])
                for key in ("node_peak_B", "build_peak_B", "publish_private_B", "shared_B", "heap_per_rank_B")
            )
            assert peak == max(build, private + shared + 4 * heap)
            publication = [dict(item.split("=") for item in line.split()[1:]) for line in log.splitlines()
                           if line.startswith("memory stage=budget_comparison operation=isotope-publish ")]
            (host,) = [row for row in publication if row["scope"] == "host"]
            mappings = [row for row in publication if row["scope"] == "address_space"]
            assert int(host["delta_B"]) == shared + 4 * (328 + heap)
            assert len(mappings) == 4 and all(int(row["delta_B"]) == shared + 328 + heap for row in mappings)
            # Restore exactly the modeled peak on top of four 328-byte
            # angular commitments. An equal private share cannot fund it.
            limit.write_text(f"{2 * (peak + 4 * 328)}\n")
            log = launch(isotope, 4, "active")
            assert log.count("indexed=T") == 4, log
            env["RELATOM_ISOTOPE_INDEX_BUDGET"] = "legacy"
            log = launch(isotope, 4, "fallback")
            assert log.count("indexed=F") == 4, log
            env.update(RELATOM_ISOTOPE_INDEX_BUDGET="shared", RELATOM_ISOTOPE_INDEX_MIB="0")
            log = launch(isotope, 4, "fallback")
            assert log.count("indexed=F") == 4, log
            env.pop("RELATOM_ISOTOPE_INDEX_MIB")
            print(method, "peak", peak, "shared", shared, "private heap", heap)


if __name__ == "__main__":
    main(Path(sys.argv[1]).resolve(), Path(sys.argv[2]).resolve(), *sys.argv[3:])
