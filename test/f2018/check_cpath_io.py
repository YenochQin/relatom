"""Check MPI directory setup and run summaries with a shared TOML scratch root."""
from __future__ import annotations

import errno
import json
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


def configure(work: Path, root: Path) -> None:
    text = f'conf = "probe"\nmpi_tmp = {json.dumps(str(root), ensure_ascii=False)}\n[spin-angular]\n'
    (work / "relatom.toml").write_text(text, encoding="utf-8")


def run(work: Path, root: Path, ranks: int = 2) -> list[str]:
    configure(work, root)
    command = [sys.argv[1], "-n", str(ranks), str(Path(sys.argv[2]).resolve())]
    # The old file is deliberately invalid. Neither it nor the environment can redirect a rank.
    (work / "disks").write_text("obsolete\n")
    result = subprocess.run(command, cwd=work, capture_output=True, text=True, timeout=30,
                            env=os.environ | {"MPI_TMP": str(work / "ignored")})
    assert result.returncode == 0, result.stdout + result.stderr
    assert all((work / root / f"{rank:03d}").is_dir() for rank in range(ranks))
    assert not (work / "ignored").exists()
    assert (work / "disks").read_text() == "obsolete\n"

    assert max(map(len, result.stdout.splitlines())) <= 80, result.stdout
    # Reassemble path components split across terminal records.
    report = result.stdout.replace("/\n", "/")
    lines = report.splitlines()
    assert lines.count(f"Start Dir: {work}") == 1, result.stdout
    assert lines.count(f"Serial I/O Dir (rank 0): {work}") == 1, result.stdout
    assert lines.count("Participating nodes:") == 1, result.stdout
    start = lines.index("Participating nodes:")
    hosts = re.fullmatch(r"  hosts     = (\d+)", lines[start + 1])
    assert hosts and lines[start + 2] == f"  MPI ranks = {ranks}", result.stdout
    host_counts = re.findall(r"^  .+: ranks=(\d+)$", result.stdout, re.MULTILINE)
    assert len(host_counts) == int(hosts[1]) and sum(map(int, host_counts)) == ranks, result.stdout

    timestamp_pattern = r"\d{4}-\d\d-\d\d \d\d:\d\d:\d\d\.\d{3} [+-]\d{4}"
    for label in ("Start Calculation:", "Calculation Completed :"):
        timestamps = [line for line in lines if line.startswith(label)]
        assert len(timestamps) == 1, result.stdout
        assert re.fullmatch(f"{label} {timestamp_pattern}", timestamps[0]), result.stdout
    wall_seconds = re.findall(r"^Wall time: (\d+) seconds$", result.stdout, re.MULTILINE)
    assert len(wall_seconds) == 1 and int(wall_seconds[0]) >= (2 if ranks == 4 else 0), result.stdout
    assert lines.count("=" * 80) == 1 and "Execution complete." not in result.stdout
    assert "mpi stopped by node-" not in result.stdout + result.stderr, (result.stdout, result.stderr)
    return lines


def check_setup_failures(work: Path, launcher: list[str], binary: Path) -> None:
    for field, error in (
        ("", "mpi_tmp: required top-level string"),
        ('mpi_tmp = ""', "mpi_tmp: empty path"),
        ('mpi_tmp = 3', "mpi_tmp: required top-level string"),
        (f'mpi_tmp = "{"x"*1025}"', "mpi_tmp: path is too long: 1025 bytes, capacity 1024"),
    ):
        (work / "relatom.toml").write_text(f'conf="probe"\n{field}\n[spin-angular]\n')
        result = subprocess.run([*launcher, binary], cwd=work, capture_output=True, text=True, timeout=15,
                                env=os.environ | {"MPI_TMP": str(work / "ignored")})
        assert result.returncode != 0 and error in result.stderr, result
        assert "Calculation Completed :" not in result.stdout
        assert not (work / "ignored").exists()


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
            lines = run(work, root)
            assert f"Work Dir (Parallel I/O): {root}" in lines, lines
            print(f"mpi_tmp {size} bytes: ranks 000 and 001 entered their directories and restored startup")

    launch = nested(work, max(320, len(os.fsencode(work)) + 80))
    launch.mkdir(parents=True)
    root = launch / "four ranks' scratch"
    run(launch, root, ranks=4)


def check_startup_capacity(work: Path) -> None:
    # Keep mpi_tmp short so only the getcwd result reaches the fixed input limit.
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
            run(launch, scratch)
            print("Startup directory 1024 bytes: both ranks restored startup")
        else:
            configure(launch, scratch)
            result = subprocess.run(
                [sys.argv[1], "-n", "2", Path(sys.argv[2]).resolve()], cwd=launch,
                capture_output=True, text=True, timeout=15,
            )
            assert result.returncode != 0 and not scratch.exists(), result
            assert "Current working directory path is too long: 1025 bytes, capacity 1024" in result.stderr, result
            print("Startup directory 1025 bytes: rejected before scratch creation")


def main() -> None:
    with tempfile.TemporaryDirectory(prefix="cpath-io-") as temporary:
        work = Path(temporary).resolve()
        check_setup_failures(work, [sys.argv[1], "-n", "2"], Path(sys.argv[2]).resolve())
        check_lengths(work)
        check_startup_capacity(work)
        root = work / "scratch A with spaces"
        lines = run(work, root)
        assert lines.count(f"Work Dir (Parallel I/O): {root}") == 1, lines
        print("MPI setup, TOML scratch, path lengths and completion summaries passed")


if __name__ == "__main__":
    main()
