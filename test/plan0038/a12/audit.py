"""Read-only, bounded-memory A12 checks for same-layout CI jobs."""

from __future__ import annotations

import hashlib
import json
import os
import re
import shutil
import struct
import sys
import tomllib
from collections import Counter
from contextlib import ExitStack
from pathlib import Path
from typing import Any

SUITE = Path(__file__).resolve().parents[3]
PACKAGE = SUITE.parent
sys.path.insert(0, str(SUITE / "scripts"))
from compare_rci_runs import Mix, shards, solver_shifts

Row = dict[str, Any]


def check(ok: object, message: object) -> None:
    if not ok:
        raise ValueError(message)


def sha(path: Path) -> str:
    with path.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def save(path: Path, data: object) -> None:
    tmp = path.with_suffix(".partial")
    tmp.write_text(json.dumps(data, indent=2, allow_nan=False) + "\n")
    tmp.replace(path)


def header(folder: Path) -> Row:
    return tomllib.loads((folder / "test_header.toml").read_text())


def matrix(folder: Path, ranks: int, mpi: bool, deep: bool) -> Row:
    meta = header(folder)
    blocks = meta["block_info"]["blocks"]
    mixfile = folder / "test.cimix"
    files = sorted(folder.rglob("*.restart"))
    check(len(files) == ranks, "missing restart shards")
    with ExitStack() as stack:
        mix = Mix(mixfile, stack)
        check(
            mix.basis.sha256 == meta["csf_sha256"] == sha(folder / "test_desc.parquet"),
            "basis identity",
        )
        check(len(mix.blocks) == len(blocks), "MIX block count")
        for i, (b, t) in enumerate(zip(mix.blocks, blocks, strict=True)):
            check(
                (b.two_j, b.parity, b.rows) == (t["two_j"], t["parity"], t["length"]),
                "MIX block order",
            )
            mix.batch(i, 0, len(b.roots))
        shifts = solver_shifts(folder / "test.cisum", mix.blocks)
        group = shards(files, mix, stack)
        check(len({s.settings for s in group}) == 1, "rank-dependent settings")
        digests = []
        for s in group:
            check(
                s.mpi == mpi and s.breit and s.sms and not s.first_order,
                "layout or options",
            )
            stream = s.stream
            offset = stream.tell()
            stream.seek(0)
            head = stream.read(offset)
            # Only the MPI launch nonce changes. Compare every other byte.
            h = hashlib.sha256(head[:92] + head[108:])
            if deep:
                s.file_hash = h
                for i, b in enumerate(mix.blocks):
                    s.begin(i, b.rows)
                    for row in range(s.rank + 1, b.rows + 1, ranks):
                        s.read_matrix_row(row)
                check(not stream.read(1), "trailing matrix data")
            else:
                while chunk := stream.read(4 << 20):
                    h.update(chunk)
            digests.append(h.hexdigest())
        save(
            folder / "generation.json",
            {
                "id": group[0].generation.hex(),
                "deep": deep,
                "bytes": sum(x.stat().st_size for x in files),
                "entries": sum(s.entries for s in group) if deep else None,
            },
        )
        return {
            "shards": digests,
            "mix": sha(mixfile),
            "settings": group[0].settings,
            "energies": [x.tolist() for x in mix.energies],
            "shifts": shifts.tobytes().hex(),
        }


def metrics(folder: Path, log: str, ranks: int, traversal: str) -> Row:
    def records(prefix: str) -> list[Row]:
        return [
            json.loads(x.split(prefix, 1)[1]) for x in log.splitlines() if prefix in x
        ]

    stages = records("CI_METRIC ")
    ledger = records("CI_WORKSPACE ")
    save(folder / "metrics.json", {"stages": stages, "workspace": ledger})
    check(
        sorted(x["rank"] for x in ledger) == list(range(ranks))
        and all(x["live"] == 0 and x["peak"] <= x["ceiling"] for x in ledger),
        "incomplete or over-budget workspace",
    )
    check(
        {x["rank"] for x in stages if x["stage"] == "assembly"} == set(range(ranks)),
        "missing assembly metrics",
    )
    out = {
        k: sum(x[k] for x in stages)
        for k in (
            "cpu_ns",
            "device_read",
            "device_write",
            "logical_read",
            "logical_write",
            "checked_bytes",
            "skipped_bytes",
            "ranges",
            "decoded",
            "window_slices",
        )
    }
    out["rss_peak_kib"] = max(x["rss_peak_kib"] for x in stages)
    out["workspace_peak"] = max(x["peak"] for x in ledger)
    out["assembly_ns"] = max(
        sum(x["wall_ns"] for x in stages if x["rank"] == r and x["stage"] == "assembly")
        for r in range(ranks)
    )
    out["assembly_cpu_ns"] = sum(
        x["cpu_ns"] for x in stages if x["stage"] == "assembly"
    )
    out["critical_measured_ns"] = max(
        sum(x["wall_ns"] for x in stages if x["rank"] == r) for r in range(ranks)
    )
    lengths = header(folder)["block_info"]["block_lengths"]
    counts: Counter[str] = Counter()
    seen = set()
    for line in log.splitlines():
        if "CI_A11 block=" not in line:
            continue
        item = {k: int(v) for k, v in re.findall(r"(\w+)=(\d+)", line)}
        key = (item["block"], item["rank"])
        check(key not in seen, "duplicate coverage record")
        seen.add(key)
        check(("pairwise=T" in line) == (traversal == "pairwise"), "traversal mismatch")
        counts.update({k: v for k, v in item.items() if k not in ("block", "rank")})
    check(
        seen == {(i + 1, r) for i in range(len(lengths)) for r in range(ranks)},
        "missing CI_A11 rank/block",
    )
    total = sum(n * (n + 1) // 2 for n in lengths)
    check(
        counts["matrix"] + counts["pairs"] + counts["direct"] == total
        and counts["retries"] == 0,
        "coverage",
    )
    if traversal == "pairwise":
        check(counts["visits"] == total, "reference visits")
    out["counts"] = dict(counts)
    out["restored"] = log.count("CI radial Slater/Breit1/Breit2 hits T T T")
    out["imports"] = [
        sum(map(int, col))
        for col in zip(*re.findall(r" T=(\d+) V=(\d+) Breit=(\d+)", log))
    ]
    out["mapped_rows"] = sum(map(int, re.findall(r" mapped_rows=(\d+)", log)))
    return out


def catalog(root: Path, verify: bool = False) -> Row:
    manifest = (root / "CURRENT").read_bytes()
    check(hashlib.sha256(manifest[32:]).digest() == manifest[:32], "catalog SHA")
    entries = json.loads(manifest[32:])
    check(entries, "empty catalog")
    for key, (path, size, digest) in entries.items():
        f = root / path
        check(
            f.resolve().is_relative_to(root.resolve())
            and not f.is_symlink()
            and f.stat().st_size == size,
            "missing cache member",
        )
        if not verify:
            continue
        with f.open("rb") as stream:
            head = stream.read(80)
            check(
                head[:8] == b"CI-INV02" and head[8:40].hex() == Path(key).stem,
                "cache binding",
            )
            size = struct.unpack_from("<Q", head, 40)[0]
            pages = bytearray()
            while size > 0:
                chunk = stream.read(min(256 << 10, size))
                check(chunk, "page truncation")
                pages.extend(hashlib.sha256(chunk).digest())
                size -= len(chunk)
            check(
                stream.read() == pages and hashlib.sha256(pages).hexdigest() == digest,
                "page digest",
            )
    return entries


def sample(paths: list[Path], peaks: Row) -> None:
    used: Counter[str] = Counter()
    for path in paths:
        dev = str(path.stat().st_dev)
        free = shutil.disk_usage(path).free
        item = peaks.setdefault(
            dev, {"min_free": free, "peak_allocated": 0, "paths": []}
        )
        if str(path) not in item["paths"]:
            item["paths"].append(str(path))
        item["min_free"] = min(item["min_free"], free)
        for base, _, names in os.walk(path):
            for name in names:
                try:
                    used[dev] += (Path(base) / name).lstat().st_blocks * 512
                except FileNotFoundError:
                    pass
        item["peak_allocated"] = max(item["peak_allocated"], used[dev])


def evict(root: Path) -> Row:
    result: Row = {"requested": 0, "failed": []}
    for p in root.rglob("*"):
        if p.is_file() and not p.is_symlink():
            try:
                with p.open("rb") as f:
                    os.fsync(f.fileno())
                    os.posix_fadvise(f.fileno(), 0, 0, os.POSIX_FADV_DONTNEED)
                    result["requested"] += p.stat().st_size
            except OSError as error:
                result["failed"].append(str(error))
    return result


def memory_sample(report: Row) -> None:
    available = re.search(r"MemAvailable:\s*(\d+)", Path("/proc/meminfo").read_text())
    if available:
        n = int(available[1])
        report["node_min_available_kib"] = min(
            report.get("node_min_available_kib", n), n
        )
    for line in Path("/proc/self/cgroup").read_text().splitlines():
        if line.startswith("0::"):
            path = Path("/sys/fs/cgroup") / line[3:].lstrip("/") / "memory.current"
            try:
                value = int(path.read_text())
            except (OSError, ValueError):
                return
            report["sampled_driver_cgroup_peak"] = max(
                report.get("sampled_driver_cgroup_peak", 0), value
            )


def check_proofs(folder: Path, ranks: int, log: str) -> None:
    stats = re.findall(r"CI_PROOF bytes=(\d+) observed=(\d+) reread=(\d+)", log)
    sources = list(folder.glob("*.spin-angular"))
    check(len(sources) == len(stats) == ranks, "missing proof or production statistics")
    save(folder / "proof-stats.json", stats)
    for src in sources:
        proof = src.with_suffix(".ci-proof").read_bytes()
        body = proof[80:]
        check(
            proof[:8] == b"CI-INV01"
            and len(body) == struct.unpack_from("<Q", proof, 40)[0]
            and hashlib.sha256(body).digest() == proof[48:80],
            "proof header",
        )
        with src.open("rb") as stream:
            check(
                hashlib.sha256(b"ANG-CSFS-proof-v1" + stream.read(184)).digest()
                == proof[8:40],
                "proof binding",
            )
            stream.seek(0)
            blocks = bytearray(struct.pack("<Q", src.stat().st_size))
            while chunk := stream.read(1 << 20):
                blocks.extend(hashlib.sha256(chunk).digest())
        check(blocks == body, "post-patch shard digest")
