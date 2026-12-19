"""Exercise Linux observations without changing the runner's resource limits."""

import os
import subprocess
import sys
import tempfile
from pathlib import Path

BINARY = Path(sys.argv[1])
ENV = {k: v for k, v in os.environ.items() if not k.startswith(("SLURM_", "RELATOM_"))}


def sample(root: Path) -> list[int]:
    result = subprocess.run(
        [BINARY, root],
        env={**ENV, "SLURM_MEM_PER_CPU": "3", "SLURM_CPUS_ON_NODE": "4", "SLURM_CPUS_PER_TASK": "1"},
        text=True, capture_output=True, check=True,
    )
    return [int(value) for value in result.stdout.split()]


def fixtures(root: Path) -> None:
    proc = root / "proc/self"
    leaf = root / "mount/task"
    proc.mkdir(parents=True)
    leaf.mkdir(parents=True)
    (root / "proc/meminfo").write_text("OtherMemAvailable: 99 kB\nMemAvailable:  8 kB\n")
    (proc / "limits").write_text("Max address space    8192   unlimited   bytes\n")
    (proc / "status").write_text("VmSize:\t 4 kB\nVmRSS:\t 3 kB\nVmHWM: 5 kB\n")
    (proc / "smaps_rollup").write_text("Pss: 2 kB\n")
    member = proc / "cgroup"
    member.write_text("0::/job/task\n")
    mounts = proc / "mountinfo"
    mounts.write_text(
        "1 0 0:1 /job/task /private rw - cgroup2 cgroup2 rw\n"
        "2 0 0:1 /job /mount rw - cgroup2 cgroup2 rw\n"
    )
    (leaf / "memory.events").write_text("high 12\noom 1\n")
    (leaf / "memory.high").write_text("4000\n")
    (leaf / "memory.current").write_text("2000\n")
    limit = leaf / "memory.max"
    limit.write_text("9000\n")
    (leaf.parent / "memory.max").write_text("10000\n")
    usage = leaf.parent / "memory.current"
    usage.write_text("9000\n")
    assert sample(root) == [8192, 1000, 8192, 4096, 3072, 5120, 2048, 2000, 12, 1, 12 * 1048576]
    # Consume the entire mount record, including a tail that looks like another mount.
    valid_mounts = mounts.read_text()
    for length in (8191, 8192, 8193):
        mounts.write_text("x" * length + "\n" + valid_mounts)
        assert sample(root)[1] == 1000
    mounts.write_text("x" * 8192 + "3 0 0:1 / /missing rw - cgroup2 cgroup2 rw\n" + valid_mounts)
    assert sample(root)[1] == 1000
    limit.write_text("max\n")
    assert sample(root)[1] == 1000
    limit.write_text("oops\n")
    assert sample(root)[1] == -4
    usage.write_text("10001\n")
    assert sample(root)[1] == 0
    usage.unlink()
    limit.write_text("max\n")
    assert sample(root)[1] == -3
    member.write_text("0::/job/..\n")
    assert sample(root)[1] == -4
    member.write_text("0::/jobs/task\n")
    assert sample(root)[1] == -1
    member.write_text("1:memory:/job/task\n")
    assert sample(root)[1] == -1
    (proc / "limits").write_text("Max address space   unlimited unlimited bytes\n")
    assert sample(root)[2] == -2


def compatibility() -> None:
    for cap in ("", "1"):
        settings = {**ENV, "RELATOM_MEMORY_POLICY": "report"}
        if cap:
            settings["RELATOM_ANGULAR_SORT_MIB"] = cap
        baseline = subprocess.run([BINARY], env=settings, text=True, capture_output=True, check=True)
        settings.update(RELATOM_MEMORY_REPORT="detail", SLURM_MEM_PER_NODE="128")
        report = subprocess.run([BINARY], env=settings, text=True, capture_output=True, check=True)
        assert baseline.stdout == report.stdout
        assert "serial block=1" in report.stderr
        assert "slurm_quota_B=" not in report.stderr
        assert "memory stage=" not in baseline.stderr and "/sys/" not in report.stderr
        if "applied_source=rank_limit" in report.stderr:
            expected = 3744 if cap else 239674
            assert report.stdout.split() == [str(expected)] * 2


def policies() -> None:
    for policy, cap, expected in (
        ("", "", 479349), ("", "1", 3744), ("fixed", "", 239674),
        ("auto", "", 479349), ("auto", "64", 239674), ("auto", "1", 3744),
    ):
        settings = ENV.copy()
        if policy:
            settings["RELATOM_MEMORY_POLICY"] = policy
        if cap:
            settings["RELATOM_ANGULAR_SORT_MIB"] = cap
        result = subprocess.run([BINARY], env=settings, capture_output=True, text=True, check=True)
        assert int(result.stdout.split()[1]) == expected
    for key, value in (("RELATOM_MEMORY_REPORT", "bad"), ("RELATOM_MEMORY_POLICY", "bad"), ("RELATOM_ANGULAR_SORT_MIB", "0"),
                       ("RELATOM_ANGULAR_SORT_MIB", "8796093022208")):
        result = subprocess.run([BINARY], env={**ENV, key: value}, capture_output=True, text=True)
        assert result.returncode != 0 and key in result.stderr + result.stdout


if __name__ == "__main__":
    with tempfile.TemporaryDirectory() as directory:
        fixtures(Path(directory))
    compatibility()
    policies()
