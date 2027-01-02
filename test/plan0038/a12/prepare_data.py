"""Freeze Cd114 orbitals, Cd111/113 probes and controlled J=3 intersections offline."""

from __future__ import annotations

import hashlib
import json
import re
import shutil
import struct
import sys
import tomllib
from pathlib import Path

import pyarrow as pa
import pyarrow.parquet as pq


def sha(path: Path) -> str:
    with path.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def check_wave(path: Path, shells: list[str]) -> None:
    data = path.read_bytes()
    magic, nw, grid = struct.unpack_from("<8sii", data)
    assert magic == b"RAD--WFN" and nw == len(shells)
    size = 16 + 32 * nw + 8 * grid
    for i, label in enumerate(shells):
        n, k, length, zero = struct.unpack_from("<4i", data, 16 + 32 * i)
        assert 0 < length <= grid and zero == 0 and k
        lval = k if k > 0 else -k - 1
        assert str(n) + "spdfghiklm"[lval] + ("-" if k > 0 else "") == label, (
            label,
            n,
            k,
        )
        size += 16 * grid
    assert size == len(data), (path, size, len(data))


def seal(folder: Path, table: pa.Table, body: str) -> None:
    sub = folder / "test_desc.parquet"
    meta = dict(table.schema.metadata or {})
    assert meta[b"descriptor_version"] == b"3"
    meta[b"source_header_sha256"] = hashlib.sha256(body.encode()).hexdigest().encode()
    meta[b"source_header_filename"] = b"test_header.toml"
    pq.write_table(table.replace_schema_metadata(meta), sub, compression="zstd")
    assert pq.read_table(sub).equals(table)
    (folder / "test_header.toml").write_text(f'csf_sha256 = "{sha(sub)}"\n' + body)


def freeze(lbl: Path, single: Path, isotopes: Path, ni: Path, dest: Path) -> None:
    dest.mkdir(exist_ok=True)
    records = {}
    for isotope in (111, 113):
        shutil.copyfile(isotopes / f"Cd{isotope}/nucleus.nml", dest / f"{isotope}.nml")
    shutil.copyfile(lbl / "nucleus.nml", dest / "114.nml")
    (dest / "ni").mkdir(exist_ok=True)
    for name in ("test_header.toml", "test_desc.parquet", "test.wfn", "nucleus.nml"):
        shutil.copyfile(ni / name, dest / "ni" / name)
    sub = dest / "seed"
    sub.mkdir(exist_ok=True)
    src = pq.ParquetFile(ni / "test_desc.parquet").read()
    idx = [i for i, v in enumerate(src["sub6_occupation"].to_pylist()) if v == 0][:6]
    assert len(idx) == 6
    records["seed"] = {"ni_rows_zero_based": idx}
    body = (ni / "test_header.toml").read_text().split("\n", 1)[1]
    body = (
        body.replace("[53]", "[6]")
        .replace("= 53\n", "= 6\n")
        .replace("= 159\n", "= 18\n")
    )
    seal(sub, src.take(pa.array(idx)), body)
    for name in ("test.wfn", "nucleus.nml"):
        shutil.copyfile(ni / name, sub / name)
    for layer in [2, 3, 6]:
        name = f"srdt_ss3pf_e_as{layer}"
        full = lbl / (name + "_desc.parquet")
        header = lbl / (name + "_header.toml")
        meta = tomllib.loads(header.read_text())
        blocks = meta["block_info"]
        assert sha(full) == meta["csf_sha256"]
        source = pq.ParquetFile(full)
        assert source.metadata.num_rows == sum(blocks["block_lengths"])
        case = f"as{layer}"
        record = records[case] = {
            "full_descriptor": sha(full),
            "full_header": sha(header),
            "blocks": blocks["block_lengths"],
        }
        desc = full
        if layer == 6:
            desc = single / (name + "_j3_desc.parquet")
            header = single / (name + "_j3_header.toml")
            selected = tomllib.loads(header.read_text())
            block = blocks["blocks"][3]
            assert (
                selected["csf_info"] == meta["csf_info"]
                and sha(desc) == selected["csf_sha256"]
            )
            assert selected["block_info"]["blocks"] == [dict(block, start_row=0)]
            split = pq.ParquetFile(desc)
            assert split.schema_arrow.equals(source.schema_arrow)
            for start in range(0, len(source.schema.names), 12):
                columns = source.schema.names[start : start + 12]
                assert (
                    source.read(columns=columns, use_threads=False)
                    .slice(block["start_row"], block["length"])
                    .equals(split.read(columns=columns, use_threads=False))
                )
            record.update(selected=block, columns=len(source.schema.names))
        out = dest / case
        out.mkdir(exist_ok=True)
        for path, suffix in [
            (desc, "_desc.parquet"),
            (header, "_header.toml"),
            (lbl / (name + ".wfn"), ".wfn"),
        ]:
            shutil.copyfile(path, out / ("test" + suffix))
        shells = meta["csf_info"]["inactive_core"] + meta["csf_info"]["peel_subshells"]
        check_wave(out / "test.wfn", shells)
        log = lbl / f"log/as{layer}.3_mcdhf_mpi.stdout"
        reason = re.findall(
            r"SCF stop reason=both iteration=\d+ energy=passed", log.read_text()
        )
        assert len(reason) == 1
        record.update(
            wfn=sha(out / "test.wfn"),
            orbitals=len(shells),
            stop=reason[0],
            log=sha(log),
        )
        if layer != 3:
            continue
        shutil.copyfile(lbl / (name + ".initial.wfn"), out / "test.initial.wfn")
        check_wave(out / "test.initial.wfn", shells)
        block = blocks["blocks"][-1]
        assert block["two_j"] == 6 and block["parity"] == 1
        group = source.read().slice(block["start_row"], block["length"])
        ordered = list(range(0, 72000, 2)) + list(range(1, 72000, 2))
        for label, start, step in [
            ("parent", 0, 1),
            ("high", 3600, 1),
            ("low", 32400, 1),
            ("reverse", 3600, -1),
        ]:
            folder = dest / label
            folder.mkdir(exist_ok=True)
            rows = ordered[start : start + 36000][::step]
            table = group.take(pa.array(rows))
            # Same fully occupied shells are required to reuse Breit matrix elements.
            fixed = [
                i
                for i, x in enumerate(table.columns[:-2:4])
                if x.to_numpy().min() == x.to_numpy().max() > 0
            ]
            assert fixed == [0, 1, 2, 6, 7], (label, fixed)
            info = header.read_text().split("[block_info]")[0].split("\n", 1)[1]
            seal(
                folder,
                table,
                info
                + """[block_info]
block_count = 1
block_lengths = [36000]
[[block_info.blocks]]
two_j = 6
parity = 1
start_row = 0
length = 36000
[conversion_stats]
csf_count = 36000
total_lines = 108000
truncated_count = 0
""",
            )
            shutil.copyfile(out / "test.wfn", folder / "test.wfn")
            records[label] = {
                "as3_J3_order": "0:72000:2 then 1:72000:2",
                "offset": start,
                "count": 36000,
                "step": step,
                "common": 36000 - start,
            }
    (dest / "provenance.json").write_text(json.dumps(records, indent=2) + "\n")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable input assertions")
    freeze(*map(Path, sys.argv[1:]))
