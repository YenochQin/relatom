"""Exercise selection with independently encoded streams and the serial production reader."""

import csv
import hashlib
import json
import math
import os
import resource
import signal
import struct
import subprocess
import sys
import tempfile
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from relatom_config import config, write_config

HEADER = struct.Struct("<8sii")
META = struct.Struct("<iiiidd")
KEYS = [(7, -1), (7, 2), (7, -3), (8, -1)]
LENGTHS = [24, 19, 21, 32]


def fixture(scale: float = 1.0) -> bytes:
    radius = [0.0]
    factor = 1.0
    for _ in range(max(LENGTHS) - 1):
        factor *= math.exp(0.05)
        radius.append(0.01 * (factor - 1.0))
    raw = bytearray(HEADER.pack(b"RAD--WFN", len(KEYS), len(radius)))
    for i, (n, kappa) in enumerate(KEYS):
        raw.extend(META.pack(n, kappa, LENGTHS[i], 0, i + 0.125, scale * (i + 1)))
    raw.extend(struct.pack(f"<{len(radius)}d", *radius))
    for i, last in enumerate(LENGTHS):
        for multiplier in (scale, -0.03125 * scale):
            samples = [multiplier * (i + 1) * r ** (1 + i) for r in radius[:last]]
            raw.extend(struct.pack(f"<{last}d", *samples))
            raw.extend(bytes(8 * (len(radius) - last)))
    return bytes(raw)


def decode(raw: bytes) -> tuple[bytes, list[tuple[bytes, bytes, bytes]]]:
    signature, count, rows = HEADER.unpack_from(raw)
    assert signature == b"RAD--WFN"
    width = rows * 8
    offset = HEADER.size + count * META.size
    grid = raw[offset : offset + width]
    offset += width
    columns = []
    for i in range(count):
        start = HEADER.size + META.size * i
        info = raw[start : start + META.size]
        last = META.unpack(info)[2] * 8
        assert 0 < last <= width
        p = raw[offset : offset + width]
        q = raw[offset + width : offset + 2 * width]
        assert p[last:] == q[last:] == bytes(width - last)
        columns.append((info, p[:last], q[:last]))
        offset += 2 * width
    assert offset == len(raw)
    return grid, columns


def run(binary: Path, work: Path, args: dict[str, str] | list[str], code: int, limit: int = 0) -> None:
    def restrict() -> None:
        signal.signal(signal.SIGXFSZ, signal.SIG_IGN)
        resource.setrlimit(resource.RLIMIT_FSIZE, (limit, limit))

    if isinstance(args, dict):
        write_config(work, config("case", "wfn-merge", **args))
    result = subprocess.run(
        [binary] if isinstance(args, dict) else [binary, *args],
        stdin=subprocess.DEVNULL,
        cwd=work,
        check=False,
        capture_output=True,
        text=True,
        timeout=10,
        preexec_fn=restrict if limit else None,
        env={**os.environ, "GFORTRAN_CONVERT_UNIT": "big_endian"},
    )
    assert result.returncode == code, (args, result.stdout, result.stderr)
    if code:
        assert "Error [" in result.stderr or (code == 2 and "Usage:" in result.stderr), result.stderr
    else:
        assert "runtime warning" not in result.stderr, result.stderr
    assert not list(work.rglob("*.part.*"))


def command(
    mapping: str, output: str = "selected.wfn", report: str = "report"
) -> dict[str, str]:
    return {"mode": "select", "input": "source.wfn", "map": mapping,
            "output": output, "report_dir": report}


def success(binary: Path, reader: Path, work: Path) -> None:
    source = work / "source.wfn"
    raw = fixture()
    source.write_bytes(raw)
    run(binary, work, command("7s=7s,7d-=7d-,7d=7d,8s=8s", "same.wfn", "same"), 0)
    assert (work / "same.wfn").read_bytes() == raw
    run(binary, work, command("7d=12d,7s=12s,7d-=12d-"), 0)
    output = (work / "selected.wfn").read_bytes()
    grid, columns = decode(raw)
    saved_grid, selected = decode(output)
    assert saved_grid == grid[: 24 * 8]
    assert len(selected) == 3
    for slot, src in enumerate([2, 0, 1]):
        info, p, q = columns[src]
        assert selected[slot] == (struct.pack("<i", 12) + info[4:], p, q)
    summary = json.loads((work / "report/summary.json").read_text())
    assert summary["status"] == "success" and not summary["ci_ready"]
    assert summary["grid_points"] == 24 and summary["orbital_count"] == 3
    assert summary["input_sha256"] == hashlib.sha256(raw).hexdigest()
    assert summary["output_sha256"] == hashlib.sha256(output).hexdigest()
    with (work / "report/mapping.csv").open(newline="") as stream:
        records = list(csv.DictReader(stream))
    assert [r["source_key"] for r in records] == ["7d", "7s", "7d-"]
    assert [r["target_key"] for r in records] == ["12d", "12s", "12d-"]
    assert [r["source_column"] for r in records] == ["3", "1", "2"]
    assert source.read_bytes() == raw
    subprocess.run([reader], cwd=work, check=True, timeout=10)

    # Separate optimizations can save different functions with the very same keys.
    second = fixture(-1.25)
    (work / "other.wfn").write_bytes(second)
    args = command("7s=14s,8s=15s", 'new "s".wfn', "other report")
    args["input"] = "other.wfn"
    run(binary, work, args, 0)
    assert (
        json.loads((work / "other report/summary.json").read_text())["output"]
        == args["output"]
    )
    other = decode((work / args["output"]).read_bytes())[1]
    assert other[0][1:] == decode(second)[1][0][1:] != columns[0][1:]
    assert other[1][1:] == decode(second)[1][3][1:]


def invalid(binary: Path, work: Path) -> None:
    source = work / "source.wfn"
    raw = fixture()
    source.write_bytes(raw)
    args = command("7s=12s")
    for bad in (
        {}, {"mode": "merge"}, {"mode": "inspect"},
        {k: v for k, v in args.items() if k != "report_dir"},
        args | {"unknown": "x"}, command(""),
    ):
        run(binary, work, bad, 2)
    run(binary, work, ["select", "--map", "7s=7s"], 2)
    for bad_map in (
        "7s=12p",
        "7d-=12d",
        "7d=2d",
        "7s=0s",
        "7s=12s-",
        "7s=2147483648s",
        "7s=+2s",
        "7s=12s,",
        ",7s=12s",
        "7s==12s",
        "7s",
        "9s=12s",
        "7s=12s,7s=13s",
        "7s=12s,8s=12s",
        "7s=12s,,8s=13s",
    ):
        run(binary, work, command(bad_map), 3)
    source.unlink()
    run(binary, work, args, 3)
    for bad in (raw[:-1], raw + b"x", b"wrong!!!" + raw[8:]):
        source.write_bytes(bad)
        run(binary, work, args, 3)
    # Corrupt unselected columns too. P and Q are contiguous per orbital.
    last = HEADER.size + 3 * META.size
    grid = HEADER.size + len(KEYS) * META.size
    width = max(LENGTHS) * 8
    for offset, replacement in (
        (8, struct.pack("<i", 2**30)),
        (12, struct.pack("<i", 2**30)),
        (last, struct.pack("<i", 7)),
        (last + 4, struct.pack("<i", 0)),
        (last + 8, struct.pack("<i", 0)),
        (last + 4, struct.pack("<i", -(2**31))),
        (last + 8, struct.pack("<i", 33)),
        (last + 12, struct.pack("<i", 1)),
        (last + 16, struct.pack("<d", math.inf)),
        (last + 24, struct.pack("<d", math.nan)),
        (grid, struct.pack("<d", -1)),
        (grid + 8, bytes(8)),
        (grid + 16, struct.pack("<d", math.nan)),
        (grid + width + 8, struct.pack("<Q", 0x7FF0000000000001)),
        (grid + 2 * width + 8, struct.pack("<d", -math.inf)),
        (grid + 4 * width + 19 * 8, struct.pack("<d", 0.5)),
    ):
        source.write_bytes(
            raw[:offset] + replacement + raw[offset + len(replacement) :]
        )
        run(binary, work, args, 3)
    assert not (work / "selected.wfn").exists() and not (work / "report").exists()


def publication(binary: Path, work: Path) -> None:
    source = work / "source.wfn"
    raw = fixture()
    source.write_bytes(raw)
    (work / "hard").hardlink_to(source)
    (work / "soft").symlink_to(source)
    (work / "missing").symlink_to("absent")
    (work / "old").write_bytes(b"retain")
    for alias in ("source.wfn", "hard", "soft", "missing", "old"):
        run(binary, work, command("7s=12s", alias), 1)
    assert source.read_bytes() == raw and (work / "old").read_bytes() == b"retain"
    assert (work / "missing").is_symlink() and not (work / "absent").exists()
    for alias in ("source.wfn", "hard", "soft", "missing"):
        run(binary, work, command("7s=12s", report=alias), 1)
    assert source.read_bytes() == raw
    (work / "existing").mkdir()
    run(binary, work, command("7s=12s", report="existing"), 1)
    run(binary, work, command("7s=12s", report="selected.wfn"), 1)
    # The WFN alone fits 700 bytes. The final receipt does not.
    run(binary, work, command("7s=12s"), 1, limit=64)
    run(binary, work, command("7s=12s"), 1, limit=700)
    assert not (work / "selected.wfn").exists()
    assert not (work / "report/summary.json").exists()
    assert (work / "report/mapping.csv").exists()
    run(binary, work, command("7s=12s"), 1)
    assert not (work / "selected.wfn").exists()


def main(binary: Path, reader: Path) -> None:
    with tempfile.TemporaryDirectory(dir=Path.cwd()) as directory:
        root = Path(directory)
        for case in ["success", "invalid", "publication"]:
            (root / case).mkdir()
        run(binary, root, ["--help"], 0)
        success(binary, reader, root / "success")
        invalid(binary, root / "invalid")
        publication(binary, root / "publication")


if __name__ == "__main__":
    main(Path(sys.argv[1]).resolve(), Path(sys.argv[2]).resolve())
