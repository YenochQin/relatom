"""Compare production windowed shards and two SCF iterations with global CSC."""

from __future__ import annotations

import argparse
import shutil
import struct
import tempfile
from pathlib import Path

from test_angular_sparse_storage import (
    BLOCK, BLOCK_FIELDS, HEADER, HEADER_FIELDS, align8, parse_file,
)
from test_rmcdhf_mcp_paths import ANSWERS, density_environment, execute, make_basis


def compare_shard(reference: Path, candidate: Path, power: int) -> None:
    """Decode independently and reconstruct each old group's exact contribution sequence."""
    original = parse_file(reference)
    data = candidate.read_bytes()
    header = dict(zip(HEADER_FIELDS, HEADER.unpack_from(data), strict=True))
    assert header["order_kind"] == 100 + power
    for key, value in original["header"].items():
        if key not in ("generation", "order_kind", "footer_start"):
            assert header[key] == value, key
    cursor = HEADER.size + header["block_count"] * BLOCK.size
    for number, ref in enumerate(original["blocks"]):
        entry = BLOCK.unpack_from(data, HEADER.size + number * BLOCK.size)
        block = dict(zip(BLOCK_FIELDS, entry, strict=True))
        for key in BLOCK_FIELDS[:8]:
            assert block[key] == ref[key], (number, key)
        assert cursor == block["sparse_offset"]
        columns = block["local_columns"] + 1
        assert list(struct.unpack_from(f"<{columns}i", data, cursor)) == ref["column_ends"]
        cursor += align8(4 * columns)
        assert cursor == block["data_offset"]
        tail = block["directory_offset"]
        channels = header["kmax"] + 3
        groups = block["group_count"]
        assert list(struct.unpack_from(f"<{channels}q", data, tail)) == ref["channel_offsets"]
        tail += 8 * channels
        assert list(struct.unpack_from(f"<{groups}i", data, tail)) == ref["labels"]
        slots = struct.unpack_from(f"<{groups}i", data, tail + 4 * groups)
        assert sorted(slots) == list(range(1, groups + 1))
        assert tail + 8 * groups == block["block_end"]
        indices = {slot: i for i, slot in enumerate(slots)}
        offsets = ref["group_offsets"][:-1]
        width = 1 << power
        for base in range(0, block["sparse_positions"], width):
            rows, records, local_groups, words = struct.unpack_from("<4i", data, cursor)
            cursor += 16
            assert rows == min(width, block["sparse_positions"] - base)
            assert list(struct.unpack_from(f"<{rows}i", data, cursor)) == ref["rows"][base:base + rows]
            cursor += align8(4 * rows)
            directory = iter(struct.unpack_from(f"<{words}I", data, cursor))
            cursor += align8(4 * words)
            expected: list[int] = []
            previous = -1
            for _ in range(local_groups):
                word = next(directory)
                group = indices[word & 0x1FFFFF]
                assert group > previous
                previous = group
                length = word >> 21 or next(directory)
                first = offsets[group]
                offsets[group] += length
                assert offsets[group] <= ref["group_offsets"][group + 1]
                expected.extend(range(first, offsets[group]))
            assert next(directory, None) is None and len(expected) == records
            for start in range(0, records, header["capacity"]):
                chunk = expected[start:start + header["capacity"]]
                values = cursor + align8(3 * len(chunk))
                for j, index in enumerate(chunk):
                    p = cursor + 3 * j
                    local = int.from_bytes(data[p:p + 3], "little")
                    assert local < rows and base + local + 1 == ref["positions"][index]
                    assert data[values + 8*j:values + 8*j + 8] == struct.pack("<d", ref["coefficients"][index])
                cursor = values + 8 * len(chunk)
        assert offsets == ref["group_offsets"][1:]
        assert cursor == block["directory_offset"]
        cursor = block["block_end"]
    assert cursor == header["footer_start"]
    assert struct.unpack_from("<qq8s", data, cursor) == (len(data), header["generation"], b"ANG-DONE")


def run(root: Path, binaries: Path, mpiexec: str | None) -> None:
    template = root / "inputs"
    make_basis(template)
    execute([str(binaries / "wfn-estimator")], template, "case\ny\n2\n*\n", name="orbitals")
    launcher = [mpiexec, "-n", "2"] if mpiexec else []
    suffix = "_mpi" if mpiexec else ""
    generator = [*launcher, str(binaries / f"spin-angular{suffix}")]
    solver = [*launcher, str(binaries / f"mcdhf{suffix}")]
    answers = "case\nn\nn\n" if mpiexec else "case\ny\n"
    shards = ["mpi_000.spin-angular", "mpi_001.spin-angular"] if mpiexec else ["case.spin-angular"]
    traces = ["000/case.spin-angular.bits", "001/case.spin-angular.bits"] if mpiexec else ["case.spin-angular.bits"]
    baseline: dict[str, bytes] = {}
    for power in (None, 1, 20):
        source = shutil.copytree(template, root / f"source-{power}")
        env = density_environment()
        env.pop("RELATOM_ANGULAR_WINDOW_POWER", None)
        env.pop("RELATOM_ANGULAR_SEAL", None)
        if power:
            env["RELATOM_ANGULAR_WINDOW_POWER"] = str(power)
        execute(generator, source, answers, name="angular", environment=env)
        if power:
            for shard in shards:
                compare_shard(root / "source-None" / shard, source / shard, power)
        for mode, budget in (("block", "64"), ("direct", "64"), ("block", "0")):
            # Zero table budget exercises the reporting callback in both replay paths.
            if mode == "direct" and power != 1:
                continue
            if budget == "0" and power == 20:
                continue
            work = shutil.copytree(source, root / f"solve-{power}-{mode}-{budget}")
            env = density_environment(mode, budget)
            env.pop("RELATOM_ANGULAR_WINDOW_POWER", None)
            batch = ["--spin-angular-read-batch=1"] if mpiexec and power == 1 else []
            log = execute([*solver, "--spin-angular-verify", *batch], work, ANSWERS, name="scf", environment=env)
            assert ("group table to on-demand replay" in log) == (budget == "0"), log
            for name in ["case.mix", "case.wfn", *traces]:
                content = (work / name).read_bytes()
                assert content and baseline.setdefault(name, content) == content, (power, mode, budget, name)
    if not mpiexec:
        work = shutil.copytree(root / "source-1", root / "corrupt")
        shard = work / shards[0]
        data = bytearray(shard.read_bytes())
        block = dict(zip(BLOCK_FIELDS, BLOCK.unpack_from(data, HEADER.size), strict=True))
        fields = dict(zip(HEADER_FIELDS, HEADER.unpack_from(data), strict=True))
        slot_offset = block["directory_offset"] + 8 * (fields["kmax"] + 3) + 4 * block["group_count"]
        assert block["group_count"] > 0
        struct.pack_into("<i", data, slot_offset, 0)
        shard.write_bytes(data)
        execute(solver, work, ANSWERS, name="rejected", failure="Invalid slot")


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("binaries", type=Path)
    parser.add_argument("--mpiexec")
    args = parser.parse_args()
    with tempfile.TemporaryDirectory(prefix="windowed-csc-") as folder:
        run(Path(folder), args.binaries.resolve(), args.mpiexec)
