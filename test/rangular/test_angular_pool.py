"""Paged generation, variable frames and same-generation compatibility."""

import os
import subprocess
import sys
import tempfile
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "scripts"))
from analyze_angular_profile import memory_report


def main(probe: Path, writer: Path) -> None:
    env = {k: v for k, v in os.environ.items() if not k.startswith(("RELATOM_", "SLURM_"))}
    env["RELATOM_MEMORY_REPORT"] = "detail"
    with tempfile.TemporaryDirectory() as directory:
        root = Path(directory)
        subprocess.run([probe], cwd=root, env=env, check=True, timeout=30)
        for fault in ("offset", "count", "header", "footer"):
            result = subprocess.run([probe, fault], cwd=root, env=env, capture_output=True, text=True, timeout=10)
            message = "Invalid frame directory" if fault in ("offset", "count") else "Invalid frame metadata"
            assert result.returncode and message in result.stderr, result
        assert not list(root.iterdir())
        control = root / "control"
        pool = root / "pool"
        for work, modes in ((control, ("profile", "lbl")), (pool, ("pool", "pool-lbl"))):
            work.mkdir()
            with (work / "memory.log").open("w") as log:
                for mode in modes:
                    subprocess.run([writer, mode], cwd=work, env=env, stderr=log, check=True, timeout=30)
        files = {path.name for path in control.glob("*.spin-angular")}
        assert len(files) in (6, 7)
        assert files == {path.name for path in pool.glob("*.spin-angular")}
        for name in files:
            assert (control / name).read_bytes() == (pool / name).read_bytes(), name
        assert (pool / "full.spin-angular").read_bytes() == (pool / "reused.spin-angular").read_bytes()
        events = memory_report([pool / "memory.log"])["events"]
        usage = [row for row in events if row["stage"] == "sort_pool"]
        assert len(usage) == len(files) - 2
        for row in usage:
            assert row["live_B"] <= row["peak_B"] <= row["budget_B"]
            assert row["largest_batch_B"] <= row["batch_limit_B"]
        assert usage[0]["batches"] == usage[1]["batches"] == 0
        assert usage[2]["batches"] > 1 and usage[2]["directory_B"] >= 16 * usage[2]["batches"]


if __name__ == "__main__":
    main(Path(sys.argv[1]).resolve(), Path(sys.argv[2]).resolve())
