"""A one-byte shortfall must stop before the allocation sentinel, without changing real limits."""
import os
import subprocess
import sys
import tempfile
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
from analyze_angular_profile import memory_report


def check_detail(command: list[str], root: Path, baseline: int) -> None:
    """A tighter parent grants the budget. The child's high watermark limits growth."""
    ranks = 2 if len(command) > 1 else 1
    parent = root / "group/job"
    leaf = parent / "private-step"
    leaf.mkdir()
    (root / "proc/self/cgroup").write_text("0::/job/private-step\n")
    (parent / "memory.current").write_text(f"{baseline + 100}\n")
    (parent / "memory.high").write_text("max\n")
    (parent / "memory.stat").write_text(
        "file 180\ninactive_file 150\nfile_dirty 20\nfile_writeback 30\n"
        "active_file 30\nfile_mapped 17\nshmem 9\nanon 75\n"
    )
    (leaf / "memory.max").write_text("1500\n")
    (leaf / "memory.high").write_text("440\n")
    (leaf / "memory.current").write_text("450\n")
    (leaf / "memory.stat").write_text("file 150\ninactive_file 100\nfile_dirty 30\nfile_writeback 20\nshmem bad\n")
    env = os.environ | {"RELATOM_MEMORY_POLICY": "auto", "RELATOM_MEMORY_REPORT": "detail"}
    result = subprocess.run([*command, root], env=env, capture_output=True, text=True, check=True, timeout=10)
    assert result.stdout.count("reached allocation boundary") == ranks
    assert "private-step" not in result.stderr and str(root) not in result.stderr
    log = root / "detail.log"
    log.write_text(result.stderr)
    events = memory_report([log])["events"]
    samples = [row for row in events if row["stage"] == "detail"]
    assert len(samples) == ranks and all(
        (row["RssAnon_B"], row["read_B"], row["write_B"]) == (12288, 210, 320) for row in samples
    )
    rows = [row for row in events if row["stage"] == "cgroup"]
    local = [row for row in rows if row["scope"] == "local"]
    node = [row for row in rows if row["scope"] == "node"]
    assert len(local) == 2 * ranks and len(node) == (2 if ranks == 2 else 0), rows
    for row in rows:
        assert row["depth"] in (1, 2) and row["block"] == 7
        assert row["operation"] == "fixture"
        assert row["local_ranks"] == (ranks if row["scope"] == "node" else 1)
        assert row["clean_B"] == row["inactive_file_B"] - row["file_dirty_B"] - row["file_writeback_B"]
        assert row["used_B"] == row["current_B"] - row["clean_B"]
        if row["depth"] == 1:
            assert (row["active_file_B"], row["file_mapped_B"], row["shmem_B"]) == (30, 17, 9)
            assert row["anon_B"] == 75
            assert row["clean_B"] == 100 and row["cgroup_B"] == 1000 - baseline
        else:
            for key in ("active_file_B", "file_mapped_B", "shmem_B"):
                assert row[key] is None and row["missing"][key] == "unknown"
            assert row["clean_B"] == 50 and row["cgroup_B"] == 1100
            if row["scope"] == "local":
                assert row["high_remaining_B"] == 40

    # Inconsistent counters cannot increase the usable allowance.
    (leaf / "memory.stat").write_text("file 80\ninactive_file 100\nfile_dirty 0\nfile_writeback 0\n")
    result = subprocess.run([*command, root], env=env, capture_output=True, text=True, check=True, timeout=10)
    log.write_text(result.stderr)
    child = [row for row in memory_report([log])["events"] if row.get("depth") == 2]
    assert child and all(row["missing"]["clean_B"] == "invalid" and row["used_B"] == 450 for row in child)


def main(command: list[str]) -> None:
    mpi = len(command) > 1
    if not mpi:
        subprocess.run(command, check=True, timeout=10)
    with tempfile.TemporaryDirectory() as directory:
        root = Path(directory)
        if not mpi:
            result = subprocess.run([*command, "objects"], capture_output=True, text=True, timeout=10, check=True,
                                    env=os.environ | {"RELATOM_MEMORY_REPORT": "detail"})
            log = root / "objects.log"
            log.write_text(result.stderr)
            rows = memory_report([log])["events"]
            assembled, released = [row for row in rows if row["stage"] == "matrix_objects"]
            assert (assembled["matrix_B"], assembled["ends_B"], assembled["previous_mixing_B"]) == (344, 16, 192)
            assert released["matrix_B"] == released["ends_B"] == 0
            basis, = [row for row in rows if row["stage"] == "basis_objects"]
            assert (basis["workspace_B"], basis["diagonal_B"], basis["integers_B"]) == (288, 96, 24)
        proc = root / "proc/self"
        group = root / "group/job"
        proc.mkdir(parents=True)
        group.mkdir(parents=True)
        (proc.parent / "meminfo").write_text("MemAvailable: 1024 kB\n")
        (proc / "status").write_text("RssAnon: 12 kB\n")
        (proc / "io").write_text("read_bytes: 210\nwrite_bytes: 320\n")
        (proc / "cgroup").write_text("0::/job\n")
        (proc / "mountinfo").write_text("1 0 0:1 / /group rw - cgroup2 cgroup2 rw\n")
        (proc / "limits").write_text("Max address space   unlimited unlimited bytes\n")
        (group.parent / "cgroup.controllers").write_text("memory\n")
        (group / "memory.max").write_text("1000\n")
        baseline = 700 if mpi else 800
        stat = group / "memory.stat"
        for policy, gap, cached in (
            ("", 1, 0), ("auto", 0, 0), ("auto", 0, 100), ("auto", 1, 0),
            ("auto", 1, 100), ("fixed", 1, 0), ("report", 1, 0),
        ):
            used = baseline + gap + cached
            if cached:
                # Both MPI ranks share this cache. Credit 100 bytes exactly once.
                stat.write_text(
                    "file 180\ninactive_file 150\nfile_dirty 20\nfile_writeback 30\n"
                )
            else:
                stat.unlink(missing_ok=True)
            (group / "memory.current").write_text(f"{used}\n")
            env = os.environ | {"RELATOM_MEMORY_REPORT": "summary"}
            env.pop("RELATOM_MEMORY_POLICY", None)
            if policy:
                env["RELATOM_MEMORY_POLICY"] = policy
            result = subprocess.run([*command, root], env=env, capture_output=True, text=True, check=False, timeout=10)
            reject = gap == 1 and policy in ("auto", "fixed")
            assert (result.returncode != 0) == reject, result
            assert ("reached allocation boundary" in result.stdout) != reject, result
            assert f"deficit_B={gap} " in result.stderr, result
            assert "stage=cgroup" not in result.stderr
            assert ("scope=cgroup" if mpi else "source=cgroup") in result.stderr, result
            if not reject:
                assert result.stdout.count("reached allocation boundary") == (2 if mpi else 1)
        check_detail(command, root, baseline)


if __name__ == "__main__":
    main(sys.argv[1:])
