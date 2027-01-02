"""Check TRN--ANG v2 reuse and rejection on disposable Ni shards."""

from __future__ import annotations

import argparse
import csv
import shutil
import struct
import subprocess
import sys
import tempfile
from collections.abc import Iterator
from pathlib import Path

from relatom_config import config
from test_descriptor_pipeline import execute


def replace_i32(raw: bytes, offset: int, value: int) -> bytes:
    return raw[:offset] + struct.pack("<i", value) + raw[offset + 4:]


def directories(raw: bytes) -> list[tuple[int, int, list[tuple[int, int]]]]:
    """Locate every block and group without reading a Fortran object."""
    assert raw[:8] == b"TRN--ANG" and struct.unpack_from("<i", raw, 8)[0] == 2
    assert struct.unpack_from("<i", raw, 12) == (2,)
    orbitals, ni, nf = struct.unpack_from("<3i", raw, 20)
    pos = 192 + 16 * orbitals + 12 * (ni + nf)
    blocks = []
    for i in range(1, ni + 1):
        for f in range(1, nf + 1):
            start = pos
            a, b, groups = struct.unpack_from("<3i", raw, pos)
            assert (a, b) == (i, f)
            pos += 12
            entries = []
            for _ in range(groups):
                _, count = struct.unpack_from("<ii", raw, pos)
                entries.append((pos, count))
                pos += 8 + 16 * count
            blocks.append((start, pos, entries))
    assert raw[pos:] == struct.pack("<q8s", pos, b"TRN-DONE")
    return blocks


def forbidden_group(raw: bytes) -> bytes:
    """Insert one otherwise valid group in the Ni J=0 to J=0 E2 block."""
    orbitals, ni, _, op, _, _, rank = struct.unpack_from("<7i", raw, 20)
    side = 192 + 16 * orbitals
    bra = struct.unpack_from("<3i", raw, side)
    ket = struct.unpack_from("<3i", raw, side + 12 * ni)
    row = max(rank, 0) + 1
    assert op == 2 and bra[0] == ket[0] == 1 and bra[2] >= row and ket[2] >= 1
    blocks = directories(raw)
    start, end, entries = blocks[0]
    assert not entries
    donor = next(groups[0][0] for _, _, groups in blocks if groups)
    label, = struct.unpack_from("<i", raw, donor)
    group = struct.pack("<4id", label, 1, row, 1, 1.0)
    body = replace_i32(raw[:end], start + 8, 1) + group + raw[end:-16]
    return body + struct.pack("<q8s", len(body), b"TRN-DONE")


def corruptions(raw: bytes) -> Iterator[tuple[str, bytes]]:
    """Use a correct footer even for structural changes to the payload."""
    for field, offset in (
        ("version", 8), ("convention", 12), ("radix", 16), ("orbitals", 20),
        ("initial blocks", 24), ("final blocks", 28), ("multipole", 32), ("option", 36),
        ("ranks", 40), ("rank", 44), ("cutoff", 48), ("tensor threshold", 56),
        ("orbital n", 192), ("orbital kappa", 196), ("initial map", 200), ("final map", 204),
    ):
        yield field, raw[:offset] + bytes([raw[offset] ^ 1]) + raw[offset + 1:]
    yield "pre-Final tensor convention", replace_i32(raw, 12, 1)
    yield "previous internal cutoff", raw[:56] + struct.pack("<d", 1.0e-8) + raw[64:]
    side = 192 + 16 * struct.unpack_from("<i", raw, 20)[0]
    for j in (0, 4, 8):
        yield "partition", replace_i32(raw, side + j, 0)

    def sealed(body: bytes) -> bytes:
        return body + struct.pack("<q8s", len(body), b"TRN-DONE")

    blocks = directories(raw)
    start, end, gs = next(b for b in blocks[2:-2] if len(b[2]) >= 2)
    yield "missing block", sealed(raw[:start] + raw[end:-16])
    yield "duplicate block", sealed(raw[:end] + raw[start:-16])
    yield "missing last block", sealed(raw[:blocks[-1][0]])
    yield "extra body", sealed(raw[:-16] + bytes(8))
    yield "extra trailer", raw + b"x"
    yield "truncation", raw[:-1]
    yield "wrong block", replace_i32(raw, start + 4, 0)
    yield "group count", replace_i32(raw, start + 8, 2**31 - 1)
    first, second = gs[0][0], gs[1][0]
    yield "duplicate label", raw[:second] + raw[first:first + 4] + raw[second + 4:]
    yield "decreasing label", raw[:first] + raw[second:second + 4] + raw[first + 4:second] + raw[first:first + 4] + raw[second + 4:]
    yield "invalid label", replace_i32(raw, first, -1)
    yield "zero count", replace_i32(raw, first + 4, 0)
    yield "oversized group", replace_i32(raw, first + 4, 2**31 - 1)
    yield "bad initial row", replace_i32(raw, first + 8, 0)
    yield "bad final row", replace_i32(raw, first + 12, 2**31 - 1)
    for value in (float("inf"), float("nan")):
        yield "nonfinite weight", raw[:first + 16] + struct.pack("<d", value) + raw[first + 24:]
    longest, n = max((g for _, _, entries in blocks for g in entries), key=lambda x: x[1])
    assert n > 1024
    pair = longest + 8 + 1024 * 16
    yield "out of order across pages", raw[:pair] + raw[pair - 16:pair - 8] + raw[pair + 8:]


def failed_write(work: Path, binary: Path, launcher: list[str], limited: Path | None) -> None:
    """Failure on one rank must leave even the successful peer's old target intact."""
    data = Path(__file__).resolve().parents[1] / "data"
    for name in ("nucleus.nml", "test.wfn", "test.mix", "test_desc.parquet", "test_header.toml"):
        shutil.copyfile(data / name, work / name)
    report = work / "test.test.mcdhf.transition.csv"
    report.write_bytes(b"previous complete report\n")
    foreign = work / "other.angular.cache.part.foreign"
    foreign.write_bytes(b"unrelated")
    directories = [work / "000", work / "001"] if launcher else [work]
    # The small E8 stream fits the limit. A later E2 failure must also
    # preserve E8, even if the peer has finished sealing all its shards.
    files = [d / f"4.test.test.rtransition.{op}.angular.cache" for d in directories for op in ("e8", "e2")]
    for path in files:
        path.parent.mkdir(exist_ok=True)
        path.write_bytes(b"old shard")
    plan = config("test", "transition", source="mcdhf", final_state="test", multipoles=["E8", "E2"])
    if limited is not None:
        execute(limited, work, plan, launcher, native=True, failure="file size limit exceeded")
    else:
        limit = (
            "import os, resource, sys; "
            "resource.setrlimit(resource.RLIMIT_FSIZE, (131072, 131072)); "
            "os.execv(sys.argv[1], sys.argv[1:])"
        )
        execute(binary, work, plan, [sys.executable, "-c", limit], native=True, failure="file size limit exceeded")
    assert report.read_bytes() == b"previous complete report\n"
    assert all(p.read_bytes() == b"old shard" for p in files)
    assert list(work.rglob("*.part*")) == [foreign] and foreign.read_bytes() == b"unrelated"
    execute(binary, work, plan, launcher, native=True)
    assert report.read_bytes().startswith(b"upper_file,")
    assert all(p.read_bytes().endswith(b"TRN-DONE") for p in files)
    assert list(work.rglob("*.part*")) == [foreign] and foreign.read_bytes() == b"unrelated"


def regression(work: Path, binary: Path, reader: Path, launcher: list[str]) -> None:
    data = Path(__file__).resolve().parents[1] / "data"
    for name in ("nucleus.nml", "test.wfn", "test.mix", "test_desc.parquet", "test_header.toml"):
        shutil.copyfile(data / name, work / name)
    ranks = 2 if launcher else 1
    report = work / "test.test.mcdhf.transition.csv"

    def run(request: str, hits: int, *, rebuilds: int = 0, save: bool = True, m1: bool = False) -> bytes:
        options = {"m1_different_j": m1} if "M1" in request.split(",") else {}
        plan = config("test", "transition", source="mcdhf", final_state="test",
                      multipoles=request.split(","), dump_angular_data=save, **options)
        execute(binary, work, plan, launcher, native=True)
        stdout = (work / (binary.name + ".stdout")).read_text()
        stderr = (work / (binary.name + ".stderr")).read_text()
        assert stdout.count("Angular data read from file:") == hits, stdout
        assert stderr.count("Rebuilding incompatible") == rebuilds, stderr
        assert not list(work.rglob("*.cache.part*"))
        return report.read_bytes()

    # One operator alone, then in a different order with a duplicate and a forbidden type.
    m1_lines = run("M1", 0)
    m1_files = sorted(work.rglob("*.m1.angular.cache"))
    assert len(m1_files) == ranks
    snapshots = {p: (p.read_bytes(), p.stat().st_mtime_ns) for p in m1_files}
    original = run("M1,E2", ranks)
    files = sorted(work.rglob("*.e2.angular.cache"))
    assert len(files) == ranks
    for op, paths in ((1, m1_files), (2, files)):
        for rank, path in enumerate(paths):
            subprocess.run([reader, path, str(op), str(rank if launcher else -1), str(ranks)], check=True)
    run("E2,E1,M1,E2", 2 * ranks)
    assert not list(work.rglob("*.e1.angular.cache"))
    with report.open(newline="") as stream:
        order = [row["transition_type"] for row in csv.DictReader(stream)]
    assert order == sorted(order) and set(order) == {"E2", "M1"}
    assert run("M1", ranks, save=False) == m1_lines
    assert run("M1,E2", 2 * ranks, save=False) == original
    assert snapshots == {p: (p.read_bytes(), p.stat().st_mtime_ns) for p in m1_files}

    shard = files[-1]
    raw = shard.read_bytes()
    peers = {p: p.stat().st_mtime_ns for p in m1_files + files[:-1]}
    shard.write_bytes(forbidden_group(raw))
    assert run("M1,E2", 2 * ranks - 1, rebuilds=1) == original
    assert shard.read_bytes() == raw and all(p.stat().st_mtime_ns == stamp for p, stamp in peers.items())
    shard.unlink()
    assert run("M1,E2", 2 * ranks - 1, save=False) == original
    assert not shard.exists()
    shard.write_bytes(raw)
    damaged = replace_i32(raw, 16, 216)
    shard.write_bytes(damaged)
    stamp = shard.stat().st_mtime_ns
    assert run("M1,E2", 2 * ranks - 1, rebuilds=1, save=False) == original
    assert shard.read_bytes() == damaged and shard.stat().st_mtime_ns == stamp
    assert run("M1,E2", 2 * ranks - 1, rebuilds=1) == original
    assert shard.read_bytes() == raw

    if launcher:
        # Each rank hits one type and rebuilds the other, in opposite order.
        m1_files[0].unlink()
        files[1].unlink()
        untouched = [m1_files[1], files[0]]
        stamps = [p.stat().st_mtime_ns for p in untouched]
        assert run("M1,E2", 2) == original
        assert stamps == [p.stat().st_mtime_ns for p in untouched]
        assert run("M1,E2", 4) == original
        other = files[0].stat().st_mtime_ns
        # Change the first owned even row to the preceding odd row, in bounds and still ordered.
        group = next(gs[0][0] for _, _, gs in directories(raw)[2:] if gs)
        row, = struct.unpack_from("<i", raw, group + 8)
        assert row >= 2 and row % 2 == 0
        shard.write_bytes(replace_i32(raw, group + 8, row - 1))
        assert run("M1,E2", 3, rebuilds=1) == original
        assert files[0].stat().st_mtime_ns == other and shard.read_bytes() == raw
        shard.unlink()
        assert run("M1,E2", 3) == original
        assert files[0].stat().st_mtime_ns == other and shard.read_bytes() == raw
    else:
        for case, bad in corruptions(raw):
            shard.write_bytes(bad)
            assert run("M1,E2", 1, rebuilds=1) == original, case
            assert shard.read_bytes() == raw, case
        # Structural validation cannot detect an arbitrary finite weight change.
        group = next(gs[0][0] for _, _, gs in directories(raw) if gs)
        bit = group + 16
        changed = raw[:bit] + bytes([raw[bit] ^ 1]) + raw[bit + 1:]
        shard.write_bytes(changed)
        run("M1,E2", 2)
        assert shard.read_bytes() == changed != raw
        shard.write_bytes(raw)
    stamp = shard.stat().st_mtime_ns
    run("M1,E2", ranks, rebuilds=ranks, m1=True)
    assert shard.read_bytes() == raw and shard.stat().st_mtime_ns == stamp


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("binary", type=Path)
    parser.add_argument("--reader", type=Path, required=True)
    parser.add_argument("--mpiexec")
    parser.add_argument("--limited", type=Path)
    args = parser.parse_args()
    with tempfile.TemporaryDirectory(prefix="transition-cache-") as tmp:
        launcher = [args.mpiexec, "-n", "2"] if args.mpiexec else []
        if args.limited:
            failed_write(Path(tmp), args.binary.resolve(), launcher, args.limited.resolve())
        else:
            regression(Path(tmp), args.binary.resolve(), args.reader.resolve(), launcher)
            if not launcher:
                with tempfile.TemporaryDirectory(prefix="transition-failure-") as other:
                    failed_write(Path(other), args.binary.resolve(), [], None)
