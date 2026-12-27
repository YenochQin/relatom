"""Paged generation, variable frames and same-generation compatibility."""

import csv
import os
import subprocess
import sys
import tempfile
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "scripts"))
from analyze_angular_profile import memory_report


def io_counts(root: Path) -> list[tuple[int, int, int]]:
    """The writer emits one verified shard per scenario in this probe."""
    counts: list[tuple[int, int, int]] = []
    initial = merged = retained = 0
    with (root / "generation.rank000.csv").open(newline="") as stream:
        for row in csv.DictReader(stream):
            value = int(row["records"])
            if row["stage"] == "sort_run_bytes":
                initial += value
            elif row["stage"] == "sort_merge_bytes":
                merged += value
            elif row["stage"] == "sort_pool_retained":
                retained += value
            elif row["stage"] == "sort_formal_file_bytes":
                counts.append((initial, merged, retained))
                assert (root / f"case{len(counts)}.spin-angular").stat().st_size == value
                initial = merged = retained = 0
    return counts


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
        for fault, message in {
            "tail-append": "Append after freeze",
            "tail-short": "Insufficient direct merge workspace",
            "tail-gap": "Invalid tail interval",
            "tail-order": "Invalid frame payload",
            "tail-count": "Invalid sorted channel",
            "tail-footer": "Invalid frame metadata",
        }.items():
            result = subprocess.run([probe, fault], cwd=root, env=env, capture_output=True, text=True, timeout=10)
            assert result.returncode and message in result.stderr, result
        result = subprocess.run([writer, "pool"], cwd=root, env=env | {"RELATOM_ANGULAR_SEAL": "invalid"},
                                capture_output=True, text=True, timeout=10)
        assert result.returncode and "Expected baseline, release or hybrid" in result.stderr
        assert not list(root.iterdir())
        control = root / "control"
        pool = root / "pool"
        for work, modes in ((control, ("profile", "lbl")), (pool, ("pool", "pool-lbl"))):
            work.mkdir()
            with (work / "memory.log").open("w") as log:
                for mode in modes:
                    subprocess.run([writer, mode], cwd=work, env=env, stderr=log, check=True, timeout=30)
        hybrid = root / "hybrid"
        hybrid.mkdir()
        with (hybrid / "memory.log").open("w") as log:
            for mode in ("pool", "pool-lbl"):
                subprocess.run([writer, mode], cwd=hybrid, env=env | {"RELATOM_ANGULAR_SEAL": "hybrid"},
                               stderr=log, check=True, timeout=30)
        files = {path.name for path in control.glob("*.spin-angular")}
        assert len(files) in (6, 7)
        assert files == {path.name for path in pool.glob("*.spin-angular")}
        for name in files:
            assert (control / name).read_bytes() == (pool / name).read_bytes() == (hybrid / name).read_bytes(), name
        assert (pool / "full.spin-angular").read_bytes() == (pool / "reused.spin-angular").read_bytes()
        events = memory_report([pool / "memory.log"])["events"]
        usage = [row for row in events if row["stage"] == "sort_pool"]
        assert len(usage) == len(files) - 2
        tested = memory_report([hybrid / "memory.log"])["events"]
        retained = [row for row in tested if row["stage"] == "sort_pool"]
        assert len(retained) == len(usage) and retained[2]["batches"] < usage[2]["batches"]
        assert any(row["stage"] == "sort_freeze" and row["prefix_B"] and row["tail_B"] for row in tested)
        releases = [row for row in tested if row["stage"] == "angular_objects" and row["operation"] == "block_done"]
        assert len(releases) == len(files) - 3
        for row in releases:
            assert row["frames_B"] == row["intervals_B"] == row["arrays_B"] == row["segment_B"] == row["groups_B"] == 0
        assert any(row["stage"] == "angular_heap" and "heap_free_B" in row for row in tested)
        baseline_io, hybrid_io = io_counts(pool), io_counts(hybrid)
        assert len(baseline_io) == len(hybrid_io) == len(releases)
        before, after = baseline_io[2], hybrid_io[2]
        assert before[0] - after[0] == 20 * after[2] + 72 * (usage[2]["batches"] - retained[2]["batches"])
        assert sum(after[:2]) < sum(before[:2]) and after[1] <= before[1]
        print("300000-record fixture (initial B, materialized B, retained records)", before, after)
        for row in usage + retained:
            assert row["live_B"] <= row["peak_B"] <= row["budget_B"]
            assert row["largest_batch_B"] <= row["batch_limit_B"]
        assert usage[0]["batches"] == usage[1]["batches"] == 0
        assert usage[2]["batches"] > 1 and usage[2]["directory_B"] >= 16 * usage[2]["batches"]


if __name__ == "__main__":
    main(Path(sys.argv[1]).resolve(), Path(sys.argv[2]).resolve())
