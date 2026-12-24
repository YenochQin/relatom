"""A one-byte shortfall must stop before the allocation sentinel, without changing real limits."""
import os
from pathlib import Path
import subprocess
import sys
import tempfile


def main(command: list[str]) -> None:
    mpi = len(command) > 1
    if not mpi:
        subprocess.run(command, check=True, timeout=10)
    with tempfile.TemporaryDirectory() as directory:
        root = Path(directory)
        proc = root / "proc/self"
        group = root / "group/job"
        proc.mkdir(parents=True)
        group.mkdir(parents=True)
        (proc.parent / "meminfo").write_text("MemAvailable: 1024 kB\n")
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
            result = subprocess.run([*command, root], env=env, capture_output=True, text=True, timeout=10)
            reject = gap == 1 and policy in ("auto", "fixed")
            assert (result.returncode != 0) == reject, result
            assert ("reached allocation boundary" in result.stdout) != reject, result
            assert f"deficit_B={gap} " in result.stderr, result
            assert ("scope=cgroup" if mpi else "source=cgroup") in result.stderr, result
            if not reject:
                assert result.stdout.count("reached allocation boundary") == (2 if mpi else 1)


if __name__ == "__main__":
    main(sys.argv[1:])
