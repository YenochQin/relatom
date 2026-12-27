"""Standalone test-machine checks. Pass the compiled analyzer and a scratch directory."""

from __future__ import annotations

import argparse
import csv
import struct
import subprocess
from array import array
from itertools import combinations_with_replacement, islice
from pathlib import Path
from tempfile import TemporaryDirectory


def fixture(path: Path, *, disorder: bool = False, long_run: bool = False) -> None:
    """Two T keys and one V(1) key. Odd segment capacity exercises padding."""
    radix = 215
    positions = [2, 2, 4, 5, 2, 5, 1, 3, 6]
    if disorder:
        positions[3] = 2  # Decrease across a physical segment boundary.
    if long_run:
        positions.extend([6] * 2047)
    sparse = struct.pack("<10i", 0, 1, 3, 6, 1, 1, 2, 1, 2, 3)
    labels = (radix + 2, 3 * radix + 4, (radix + 1) * (radix**2 + 1))
    directory = struct.pack("<8q3i4x", 0, 2, 2, 3, 0, 4, 6, len(positions), *labels)
    data = bytearray()
    for i in range(0, len(positions), 3):
        part = positions[i : i + 3]
        data.extend(struct.pack(f"<{len(part)}i", *part))
        data.extend(bytes(-len(data) % 8))
        data.extend(struct.pack(f"<{len(part)}d", *([0.5] * len(part))))
    start = 184 + 88
    end = start + len(sparse) + len(data) + len(directory)
    header = struct.pack(
        "<8s64s8i8qd2i", b"ANG-CSFS", b"a" * 64, 184, 88, 3, 1, 0, 1, radix, 1,
        42, 1, 3, 4, 2, 0, 184, end, 1e-10, 0, 1,
    )
    block = struct.pack(
        "<2i10q", 0, 1, 3, 0, 3, 6, 3, len(positions), start,
        start + len(sparse), end - len(directory), end,
    )
    footer = struct.pack("<2q8s", end + 24, 42, b"ANG-DONE")
    path.write_bytes(header + block + sparse + data + directory + footer)


def read_csv(path: Path) -> list[dict[str, str]]:
    with path.open(newline="", encoding="utf-8") as stream:
        return list(csv.DictReader(stream))


def check_wide(exe: Path, root: Path) -> None:
    """Construct global CSC with exactly 2**21-1 new keys in its first window."""
    source = root / "wide.spin-angular"
    groups = (1 << 21) + 2
    capacity = 65536
    radix = 215
    start = 184 + 88
    sparse = struct.pack("<11i4x", 0, 1, 2, 3, 4, 5, 1, 2, 3, 4, 5)
    pairs = [i * radix + j for i, j in combinations_with_replacement(range(1, 65), 2)]
    keys = (a * radix**2 + b for a, b in combinations_with_replacement(pairs, 2))
    labels = array("i", islice(keys, groups))
    offsets = array("q", range(groups + 1))
    assert len(labels) == groups and labels.itemsize == 4 and offsets.itemsize == 8
    data = start + len(sparse)
    directory = data + 12 * groups
    end = directory + 32 + 8 * (groups + 1) + 4 * groups
    with source.open("wb") as stream:
        stream.write(struct.pack(
            "<8s64s8i8qd2i", b"ANG-CSFS", b"a" * 64, 184, 88, capacity, 1, 0, 1, radix, 1,
            42, 1, 5, 64, 2, 0, 184, end, 1e-10, 0, 1,
        ))
        stream.write(struct.pack("<2i10q", 0, 1, 5, 0, 5, 5, groups, groups, start, data, directory, end))
        stream.write(sparse)
        for first in range(0, groups, capacity):
            count = min(capacity, groups - first)
            positions = array("i", [1]) * count
            for index in range(max(first, groups - 3), first + count):
                positions[index - first] = 5 if index == groups - 1 else 3
            positions.tofile(stream)
            stream.write(struct.pack("<d", 1.0) * count)
        assert stream.tell() == directory
        stream.write(struct.pack("<4q", 0, 0, 0, groups))
        offsets.tofile(stream)
        labels.tofile(stream)
        assert stream.tell() == end
        stream.write(struct.pack("<2q8s", end + 24, 42, b"ANG-DONE"))
    dest = root / "wide"
    subprocess.run([exe, source, dest, "--required", "1", "--powers", "1"], check=True)
    windows = read_csv(dest / "windows.csv")
    assert [int(r["new_keys"]) for r in windows] == [groups - 3, 2, 1]
    assert [int(r["wide"]) for r in windows] == [0, 1, 1]
    assert [int(r["packed_directory_B"]) for r in windows] == [1 << 23, 16, 8]
    row = next(r for r in read_csv(dest / "summary.csv") if r["block"] == "all" and r["window_positions"] == "2")
    assert int(row["packed_directory_B"]) == (1 << 23) + 24 and row["wide_windows"] == "2"


def check(exe: Path, root: Path) -> None:
    source = root / "mpi_000.spin-angular"
    fixture(source)
    scan = root / "cache_scan.csv"
    scan.write_text(
        "rank,epoch,generation,operation,payload_B,reads\n"
        "0,1,1,build,120,3\n0,1,1,table,0,0\n", encoding="ascii",
    )
    stdout = root / "scf.stdout"
    stdout.write_text(
        " Radial functions\n1s 2s\n2p- 2p\n Enter orbitals to be varied (Updating order)\n"
        "  Varied orbitals   2p 1s\n  Selected levels   2\n", encoding="ascii",
    )

    def run(name: str, *, reject: bool = False) -> Path:
        dest = root / name
        previous = (dest / "COMPLETE").exists()
        request = ["--scf-stdout", str(stdout)] if name == "from_log" else ["--required", "1,4"]
        result = subprocess.run(
            [exe, root, dest, *request, "--singles", "--powers", "1,2",
             "--scan-csv", scan], check=False, capture_output=True, text=True,
        )
        assert (result.returncode != 0) == reject, result.stderr
        assert (dest / "COMPLETE").exists() == (previous or not reject)
        return dest

    dest = run("ok")
    summary = {
        int(r["window_positions"]): r for r in read_csv(dest / "summary.csv") if r["block"] == "all"
    }
    assert [int(summary[w]["local_groups"]) for w in (0, 2, 4)] == [3, 8, 6]
    assert summary[2]["p50"] == "1" and summary[2]["p90"] == "2"
    assert summary[2]["directory_B"] == "64" and summary[2]["packed_directory_B"] == "40"
    assert summary[2]["physical_structure_B"] == "88"  # 16 B columns + 24 B rows + 3 headers
    assert int(summary[2]["physical_body_B"]) == int(summary[2]["packed_body_B"]) + 48
    assert int(summary[0]["physical_body_B"]) == source.stat().st_size - 184 - 88 - 24
    windows = [r for r in read_csv(dest / "windows.csv") if r["window_positions"] == "2"]
    assert [int(r["new_keys"]) for r in windows] == [3, 0, 0]
    assert all(r["wide"] == "0" and r["keys_so_far"] == "3" for r in windows)
    assert sum(int(r["packed_directory_B"]) for r in windows) == 40
    lengths = read_csv(dest / "lengths.csv")
    assert {(r["length"], r["groups"]) for r in lengths
            if r["block"] == "all" and r["window_positions"] == "2"} == {("1", "7"), ("2", "1")}
    reads = {
        (int(r["window_positions"]), r["request"]): r
        for r in read_csv(dest / "reads.csv") if r["block"] == "all"
    }
    assert reads[0, "4"]["hit_B"] == "40" and reads[2, "4"]["hit_B"] == "80"
    assert reads[2, "4"]["hit_segments"] == "2" and reads[2, "4"]["segments"] == "4"
    assert reads[2, "required"]["packed_hit_B"] == "120"
    assert read_csv(dest / "observed.csv")[0]["modeled_required_B"] == "120"
    assert (run("from_log") / "reads.csv").read_bytes() == (dest / "reads.csv").read_bytes()
    run("ok", reject=True)  # Refuse to overwrite existing output.
    fixture(source, long_run=True)
    long_rows = read_csv(run("long") / "windows.csv")
    assert {(r["window_positions"], r["window"]) for r in long_rows
            if r["over_2047"] == "1"} == {("2", "3"), ("4", "2")}
    fixture(source, disorder=True)
    run("disorder", reject=True)
    source.write_bytes(source.read_bytes()[:-1])
    run("truncated", reject=True)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("exe", type=Path)
    parser.add_argument("scratch", type=Path)
    parser.add_argument("--wide", action="store_true", help="also check the real 21-bit crossover")
    args = parser.parse_args()
    with TemporaryDirectory(dir=args.scratch) as folder:
        check(args.exe.resolve(), Path(folder))
        if args.wide:
            check_wide(args.exe.resolve(), Path(folder))
    print("Windowed CSC fixture checks passed")


if __name__ == "__main__":
    main()
