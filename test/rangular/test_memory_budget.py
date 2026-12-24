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
    assert sample(root) == [8192, 1000, 8192, 4096, 3072, 5120, 2048, 2000, 12, 1, 12 * 1048576, 500]
    stat = leaf.parent / "memory.stat"
    stat.write_text("file 8500\nfile_dirty 200\ninactive_file 8000\nfile_writeback 300\n")
    assert sample(root)[1] == 7000  # The leaf now limits the parent.
    for counters in ("", "file_dirty 1\n", "file_dirty bad\nfile_writeback 0\n",
                     "file_dirty 7999\nfile_writeback 200\n", "file_dirty 9223372036854775808\nfile_writeback 0\n"):
        stat.write_text("file 8500\ninactive_file 8000\n" + counters)
        assert sample(root)[1] == 1000
    for file, inactive in ((9001, 8000), (7500, 8000), (8500, -1)):
        stat.write_text(f"file {file}\ninactive_file {inactive}\nfile_dirty 0\nfile_writeback 0\n")
        assert sample(root)[1] == 1000
    stat.unlink()
    # A finite high threshold can exist without a hard limit.
    limit.write_text("max\n")
    (leaf / "memory.stat").write_text("inactive_file 1500\nfile 1600\nfile_writeback 100\nfile_dirty 200\n")
    assert sample(root)[7] == 3200
    (leaf / "memory.stat").unlink()
    limit.write_text("9000\n")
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


def cache_heavy_job(root: Path) -> None:
    # Reproduce a Slurm job and step with mostly inactive page cache.
    proc = root / "proc/self"
    job = root / "mount/job"
    step = job / "step"
    proc.mkdir(parents=True)
    step.mkdir(parents=True)
    (proc.parent / "meminfo").write_text(f"MemAvailable: {708 * 1024**2} kB\n")
    (proc / "limits").write_text("Max address space unlimited unlimited bytes\n")
    (proc / "mountinfo").write_text("1 0 0:1 / /mount rw - cgroup2 cgroup2 rw\n")
    (proc / "cgroup").write_text("0::/job/step\n")
    (job.parent / "cgroup.controllers").write_text("memory\n")
    for group, current, file, inactive in (
        (job, 803230294016, 770620665856, 757793366016),
        (step, 797841694720, 766285512704, 753475973120),
    ):
        for name in ("memory.max", "memory.high"):
            (group / name).write_text("811292688384\n")
        (group / "memory.current").write_text(f"{current}\n")
        (group / "memory.stat").write_text(
            f"file {file}\ninactive_file {inactive}\nfile_dirty 0\nfile_writeback 0\n"
        )
    values = sample(root)
    expected = 811292688384 - 803230294016 + 757793366016
    assert values[1] == values[7] == expected
    assert values[-1] == 354 * 1024**3  # Apply the tighter host limit, then reserve half.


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
        cache_heavy_job(Path(directory) / "slurm")
    compatibility()
    policies()
