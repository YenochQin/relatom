"""Check MPI directory setup and run summaries with shared and split scratch roots."""
from __future__ import annotations

import errno
import os
from pathlib import Path
import re
import subprocess
import sys
import tempfile


def nested(base: Path, size: int) -> Path:
    remaining = size - len(os.fsencode(base))
    while remaining > 48:
        base /= "d" * 39
        remaining -= 40
    assert remaining >= 2
    path = base / ("x" * (remaining - 1))
    assert len(os.fsencode(path)) == size
    return path


def run(work: Path, roots: list[Path], *, use_disks: bool, permanent: Path | None = None) -> list[str]:
    permanent = permanent or work
    command = [sys.argv[1], "-n", str(len(roots)), str(Path(sys.argv[2]).resolve())]
    if use_disks:
        (work / "disks").write_text("".join(f'"{path}"\n' for path in [permanent, *roots]))
        command.extend(str(root) for root in [*roots, permanent])
    else:
        (work / "disks").unlink(missing_ok=True)

    result = subprocess.run(command, cwd=work, capture_output=True, text=True, timeout=30,
                            env=os.environ | {"MPI_TMP": str(roots[0])})
    assert result.returncode == 0, result.stdout + result.stderr
    assert all((work / root / f"{rank:03d}").is_dir() for rank, root in enumerate(roots))

    assert max(map(len, result.stdout.splitlines())) <= 80, result.stdout
    # Reassemble path components split across terminal records.
    report = result.stdout.replace("/\n", "/")
    lines = report.splitlines()
    assert lines.count(f"Start Dir: {work}") == 1, result.stdout
    assert lines.count(f"Serial I/O Dir (rank 0): {permanent}") == 1, result.stdout
    assert lines.count("Participating nodes:") == 1, result.stdout
    start = lines.index("Participating nodes:")
    hosts = re.fullmatch(r"  hosts     = (\d+)", lines[start + 1])
    assert hosts and lines[start + 2] == f"  MPI ranks = {len(roots)}", result.stdout
    host_counts = re.findall(r"^  .+: ranks=(\d+)$", result.stdout, re.MULTILINE)
    assert len(host_counts) == int(hosts[1]) and sum(map(int, host_counts)) == len(roots), result.stdout

    timestamp_pattern = r"\d{4}-\d\d-\d\d \d\d:\d\d:\d\d\.\d{3} [+-]\d{4}"
    for label in ("Start Calculation:", "Calculation Completed :"):
        timestamps = [line for line in lines if line.startswith(label)]
        assert len(timestamps) == 1, result.stdout
        assert re.fullmatch(f"{label} {timestamp_pattern}", timestamps[0]), result.stdout
    wall_seconds = re.findall(r"^Wall time: (\d+) seconds$", result.stdout, re.MULTILINE)
    assert len(wall_seconds) == 1 and int(wall_seconds[0]) >= (2 if len(roots) == 4 else 0), result.stdout
    assert lines.count("=" * 80) == 1 and "Execution complete." not in result.stdout
    assert "mpi stopped by node-" not in result.stdout + result.stderr, (result.stdout, result.stderr)
    return lines


def check_setup_failures(work: Path, launcher: list[str], binary: Path) -> None:
    # Set the environment on the ranks so the launcher cannot restore USER.
    for options, diagnostic in (
        (["-u", "MPI_TMP", "-u", "USER"], "error061 cannot read USER"),
        (["MPI_TMP=" + "x" * 1025], "error062 MPI_TMP path is too long: 1025 bytes, capacity 1024"),
        (["-u", "MPI_TMP", "USER=" + "x" * 1016], "/scratch/$USER path is too long: 1025 bytes, capacity 1024"),
    ):
        result = subprocess.run([*launcher, "env", *options, binary], cwd=work,
                                capture_output=True, text=True, timeout=15)
        assert result.returncode != 0, result.stdout + result.stderr
        assert diagnostic in result.stderr and diagnostic not in result.stdout, result
        assert "Calculation Completed :" not in result.stdout, result.stdout

    for index, label in enumerate(("serial I/O", "rank 000", "rank 001")):
        paths = [work, work / "rank zero", work / "worker"]
        paths[index] = nested(work, 1025)
        (work / "disks").write_text("".join(f"'{path}'\n" for path in paths))
        result = subprocess.run([*launcher, binary], cwd=work, capture_output=True, text=True, timeout=15)
        assert result.returncode != 0, result.stdout
        assert f"disks {label} path is too long: 1025 bytes, capacity 1024" in result.stderr, result
        assert not Path(str(paths[index])[:-1]).exists()
    (work / "disks").write_text(f"'{work}'\n'{work}'\nunquoted/worker\n")
    result = subprocess.run([*launcher, binary], cwd=work, capture_output=True, text=True, timeout=15)
    assert result.returncode != 0 and "disks rank 001: quote the path" in result.stderr, result
    assert not (work / "unquoted").exists()
    (work / "disks").unlink()


def check_lengths(work: Path) -> None:
    # Use relative roots to keep even the 127-byte case independent of TMPDIR.
    for size in (127, 128, 129, 255, 256, 257, 1023, 1024):
        root = nested(Path("长路径 with spaces"), size)
        try:
            (work / root / "000").mkdir(parents=True, exist_ok=True)
        except OSError as exc:
            if exc.errno != errno.ENAMETOOLONG:
                raise
            # Darwin limits individual pathname operations to 1023 bytes.
            # The serial field still exercises the full input and log boundary.
            print(f"Filesystem rejected rank directory for {size} bytes")
        else:
            lines = run(work, [root] * 2, use_disks=False)
            assert f"Work Dir (Parallel I/O): {root}" in lines, lines
            print(f"MPI_TMP {size} bytes: ranks 000 and 001 entered their directories and restored startup")
        if size >= 1023:
            run(work, [work / "short"] * 2, use_disks=True, permanent=nested(work, size))

    launch = nested(work, max(320, len(os.fsencode(work)) + 80))
    launch.mkdir(parents=True)
    roots = [launch / f"worker {i}" for i in range(4)]
    lines = run(launch, roots, use_disks=True, permanent=nested(work, 512))
    for rank, root in enumerate(roots):
        assert f"  {root} (ranks {rank})" in lines, lines


def check_startup_capacity(work: Path) -> None:
    # Keep MPI_TMP short so only the getcwd result reaches the fixed input limit.
    for size in (1024, 1025):
        launch = nested(work, size)
        try:
            launch.mkdir(parents=True)
        except OSError as exc:
            if exc.errno != errno.ENAMETOOLONG:
                raise
            print(f"Filesystem rejected startup directory for {size} bytes")
            continue
        scratch = work / f"scratch-{size}"
        if size == 1024:
            run(launch, [scratch] * 2, use_disks=False)
            print("Startup directory 1024 bytes: both ranks restored startup")
        else:
            result = subprocess.run(
                [sys.argv[1], "-n", "2", Path(sys.argv[2]).resolve()], cwd=launch,
                env=os.environ | {"MPI_TMP": str(scratch)}, capture_output=True, text=True, timeout=15,
            )
            assert result.returncode != 0 and not scratch.exists(), result
            assert "Current working directory path is too long: 1025 bytes, capacity 1024" in result.stderr, result
            print("Startup directory 1025 bytes: rejected before scratch creation")


def main() -> None:
    with tempfile.TemporaryDirectory(prefix="cpath-io-") as temporary:
        work = Path(temporary).resolve()
        root_a, root_b = work / "scratch A with spaces", work / "scratch B with spaces"
        root_a.mkdir()
        root_b.mkdir()

        check_setup_failures(work, [sys.argv[1], "-n", "2"], Path(sys.argv[2]).resolve())
        check_lengths(work)
        check_startup_capacity(work)
        lines = run(work, [root_a] * 2, use_disks=False)
        assert lines.count(f"Work Dir (Parallel I/O): {root_a}") == 1, lines

        lines = run(work, [root_a, root_a, root_b, root_a], use_disks=True)
        start = lines.index("Work Dir (Parallel I/O):")
        assert lines[start + 1:start + 3] == [f"  {root_a} (ranks 0-1,3)", f"  {root_b} (ranks 2)"], lines
        print("MPI startup and completion summaries passed for shared and split scratch roots")


if __name__ == "__main__":
    main()
