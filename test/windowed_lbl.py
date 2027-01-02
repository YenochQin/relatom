"""Real MPI LBL chains, using V3 split layers and the installed reader."""

from __future__ import annotations

import csv
import filecmp
import hashlib
import json
import os
import re
import shutil
import struct
import subprocess
import tomllib
from pathlib import Path

from compare_windowed import compare_shard, without_generation
from relatom_config import angular, diagnostic, write_config
from reuse_output import pair_counts
from test_angular_sparse_storage import (
    BLOCK,
    BLOCK_FIELDS,
    HEADER,
    HEADER_FIELDS,
    angular_data_files,
)


def block_table(path: Path) -> list[dict[str, int]]:
    with path.open("rb") as stream:
        header = dict(zip(HEADER_FIELDS, HEADER.unpack(stream.read(HEADER.size)), strict=True))
        return [dict(zip(BLOCK_FIELDS, BLOCK.unpack(stream.read(BLOCK.size)), strict=True))
                for _ in range(header["block_count"])]


def order_payload(shard: Path) -> bytes:
    """Validate the committed receipt independently and return generation-free records."""
    root = shard.parent / "ci-cache"
    data = (root / "CURRENT").read_bytes()
    assert hashlib.sha256(data[32:]).digest() == data[:32]
    with shard.open("rb") as stream:
        h = stream.read(184)
    key = hashlib.sha256(b"ci-order-v2" + h[:160] + h[168:]).hexdigest()
    name, size, checksum = json.loads(data[32:])["order/" + key + ".ci-order"]
    assert isinstance(name, str) and Path(name).parent == Path("order")
    raw = (root / name).read_bytes()
    assert len(raw) == size and raw[:8] == b"CI-INV02" and raw[8:40].hex() == key
    length = struct.unpack_from("<Q", raw, 40)[0]
    payload = raw[80 : 80 + length]
    page = 256 * 1024
    hashes = b"".join(
        hashlib.sha256(payload[i : i + page]).digest() for i in range(0, length, page)
    )
    assert hashes == raw[80 + length :] and hashlib.sha256(hashes).digest() == raw[
        48:80
    ] == bytes.fromhex(checksum)
    return payload


def check_chain(
    root: Path, binaries: Path, launcher: list[str], ranks: int, layers: Path, states: list[str],
    power: int, threads: int = 1, scf_config: str | None = None,
) -> None:
    """Compare each child to independent full runs at another width and at the requested width."""
    assert len(states) >= 2 and 1 <= power <= 23 and ranks > 0 and threads > 0
    root.mkdir()
    shards = [f"mpi_{rank:03d}.spin-angular" for rank in range(ranks)]
    template = root / "inputs"
    template.mkdir()
    for state in states:
        for suffix in ("_desc.parquet", "_header.toml"):
            shutil.copyfile(layers / (state + suffix), template / (state + suffix))
    if scf_config:
        assert tomllib.loads(scf_config)["conf"] == states[-1]
        for name in ("nucleus.nml", states[-1] + ".initial.wfn"):
            shutil.copyfile(layers / name, template / name)

    def launch(
        work: Path, state: str, k: int, reuse: bool, *, error: str | None = None, solver: bool = False,
    ) -> str:
        env = {key: value for key, value in os.environ.items() if not key.startswith("RELATOM_")}
        env.update({key: str(threads) for key in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS",
                                                 "MKL_NUM_THREADS", "BLIS_NUM_THREADS")})
        env.update(TMPDIR=str(work), PYTHONDONTWRITEBYTECODE="1")
        if solver:
            cmd = [*launcher, str(diagnostic(binaries / "mcdhf_mpi")), "--spin-angular-verify"]
            assert scf_config is not None
            (work / "relatom.toml").write_text(scf_config, encoding="utf-8")
            name = "scf"
        else:
            cmd = [*launcher, str(binaries / "spin-angular_mpi")]
            if reuse and not error:
                cmd = [*launcher, str(binaries / "diagnostics" / "spin-angular_mpi_diag"),
                       "--timings", str(work / f"{state}.csv")]
            text = angular(state, reuse=reuse, write_ci_order=True, shared_cache_root="ci-cache",
                           shared_cache_max_bytes=268435456)
            if k:
                text += f"window_power = {k}\n"
            write_config(work, text)
            name = state
        proc = subprocess.run(cmd, stdin=subprocess.DEVNULL, env=env, cwd=work, capture_output=True, text=True, timeout=240, check=False)
        (work / f"{name}.stdout").write_text(proc.stdout)
        (work / f"{name}.stderr").write_text(proc.stderr)
        log = proc.stdout + proc.stderr
        if error:
            assert proc.returncode and error in log and "SIGSEGV" not in log, (error, log)
            assert "Calculation Completed :" not in log, log
        else:
            assert proc.returncode == 0 and "Calculation Completed :" in log, log
        return log

    chain = shutil.copytree(template, root / "chain")
    launch(chain, states[0], power, False)
    # Test both layout mismatches and a failure inside an unpublished import.
    for case, k in (("order", power), ("width", 1 if power != 1 else 2), ("capacity", power),
                    ("threshold", power), ("corrupt", power)):
        work = shutil.copytree(chain, root / f"reject-{case}")
        error = "Incompatible LBL layout"
        if case == "order":
            error = "Global CSC is no longer supported"
            for name in shards:
                with (work / name).open("r+b") as stream:
                    stream.seek(84)
                    stream.write(struct.pack("<i", 1))
        elif case == "capacity":
            for name in shards:
                with (work / name).open("r+b") as stream:
                    stream.seek(80)
                    capacity, = struct.unpack("<i", stream.read(4))
                    stream.seek(80)
                    stream.write(struct.pack("<i", 1 if capacity != 1 else 2))
        elif case == "threshold":
            for name in shards:
                with (work / name).open("r+b") as stream:
                    stream.seek(168)
                    raw, = struct.unpack("<Q", stream.read(8))
                    stream.seek(168)
                    stream.write(struct.pack("<Q", raw ^ 1))
            error = "Incompatible rank, dimensions, radix or cutoff"
        elif case == "corrupt":
            path, block = next((work / name, b) for name in shards
                               for b in block_table(work / name) if b["group_count"])
            with path.open("r+b") as stream:
                stream.seek(100)
                kmax, = struct.unpack("<i", stream.read(4))
                stream.seek(block["directory_offset"] + 8 * (kmax + 3) + 4 * block["group_count"])
                stream.write(struct.pack("<i", 0))
            error = "Invalid slot"
        before = [(work / name).read_bytes() for name in shards]
        launch(work, states[1], k, True, error=error)
        assert all((work / name).read_bytes() == data for name, data in zip(shards, before, strict=True))

    def pairs(path: Path) -> int:
        return sum(b["csf_count"] * (b["csf_count"] + 1) // 2 for b in block_table(path))

    gap=shutil.copytree(chain,root/"missing-index")
    (gap/"ci-cache"/"CURRENT").rename(gap/"unpublished-catalog")
    for state in states[1:]:
        retained = pairs(chain / shards[0])
        records = sum(b["contribution_count"] for name in shards for b in block_table(chain / name))
        log = launch(chain, state, power, True)
        counts = pair_counts(log, "LBL")
        assert len(counts) == len(block_table(chain / shards[0])) * ranks, counts
        assert sum(c[0] for c in counts) == retained > 0
        assert sum(c[1] for c in counts) == pairs(chain / shards[0]) - retained
        copied = tail = 0
        timings = list(chain.glob(f"{state}*.csv"))
        assert len(timings) == ranks, timings
        for path in timings:
            with path.open(newline="") as stream:
                for row in csv.DictReader(stream):
                    if row["stage"] == "window_prefix_copy":
                        copied += int(row["records"])
                    elif row["stage"] == "window_prefix_tail":
                        tail += int(row["records"])
        assert copied + tail == records, (copied, tail, records)
        reference = shutil.copytree(template, root / f"reference-{state}")
        full = shutil.copytree(template, root / f"full-{state}")
        launch(reference, state, 1 if power == 20 else 0, False)
        launch(full, state, power, False)
        launch(gap,state,power,True)
        missing=0
        for name in shards:
            assert order_payload(full/name)==order_payload(chain/name), (state,name,"inherited order")
            assert without_generation(full/name)==without_generation(gap/name)
            missing+=len(order_payload(full/name))-len(order_payload(gap/name))
        assert missing>0,"unindexed parent acquired false coverage"
        for name in shards:
            compare_shard(reference / name, chain / name, power)
            assert without_generation(full / name) == without_generation(chain / name), (state, name)
        print(f"LBL {state} k={power} ranks={ranks} retained_pairs={retained} copied={copied} tail={tail}", flush=True)
        if state == states[-1] and scf_config:
            for work in (reference, full, chain):
                log = launch(work, state, 0, False, solver=True)
                assert re.findall(r"Iteration number\s+(\d+)", log) == ["1", "2"], log
            names = [f"{state}.mix", f"{state}.wfn"]
            names.extend(f"{rank:03d}/{state}.spin-angular.bits" for rank in range(ranks))
            for name in names:
                assert (reference / name).is_file(), name
                for candidate in (full, chain):
                    assert filecmp.cmp(reference / name, candidate / name, shallow=False), (name, candidate)
            print(f"LBL {state} SCF trace, mixing and orbital bytes agree", flush=True)

    if ranks > 1 and len(states) >= 3:
        # Model a stopped per-rank rename. Both generations are valid for the
        # same parent, so the basis, layout and payload cannot catch this mix.
        parent, child = states[-2:]
        previous = root / f"full-{parent}"
        new = shutil.copytree(template, root / "new-parent")
        # A completely absent parent falls back to a fresh calculation.
        log = launch(new, parent, power, True)
        assert log.count("No parent angular shards found") == 1, log
        last = shards[-1]
        assert without_generation(previous / last) == without_generation(new / last)
        assert (previous / last).read_bytes() != (new / last).read_bytes()
        for case, message in (("mixed", "inconsistent spin-angular shard"), ("missing", "incomplete set of parent angular shards")):
            work = shutil.copytree(new, root / f"reject-{case}")
            (work / last).rename(work / f"{last}.part")
            if case == "mixed":
                shutil.copyfile(previous / last, work / last)
            before = {p.name: p.read_bytes() for p in angular_data_files(work)}
            launch(work, child, power, True, error=message)
            assert before == {p.name: p.read_bytes() for p in angular_data_files(work)}

        retry = shutil.copytree(template, root / "rebuild")
        launch(retry, parent, power, False)
        retained = pairs(retry / shards[0])
        for name in shards:
            assert without_generation(previous / name) == without_generation(retry / name)
        counts = pair_counts(launch(retry, child, power, True), "LBL")
        assert sum(old for old, _ in counts) == retained > 0
        assert sum(added for _, added in counts) == pairs(retry / shards[0]) - retained
        for name in shards:
            assert without_generation(retry / name) == without_generation(chain / name)
        assert not list(retry.glob("*.spin-angular.part*"))
        print(f"LBL {parent} mixed/missing shards rejected, full rebuild and {child} reuse verified", flush=True)
