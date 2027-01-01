"""Exercise the Final angular producer on Ni I without orbital or CI input."""

from __future__ import annotations

import shutil
import struct
import subprocess
import sys
from bisect import bisect_left
from decimal import localcontext
from pathlib import Path
from tempfile import TemporaryDirectory

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "scripts"))
from basis_reuse import Basis, digest
from native_fixture import descriptors
from ni_transfer import audit, fixture
from prepare_lbl_angular import source_identity
from relatom_config import angular
from spin_angular_compare import Dataset
from test_angular_sparse_storage import parse_file


def check_transfer(path: Path) -> tuple[float, float]:
    with localcontext() as ctx:
        ctx.prec = 80
        result = audit(path, None)
    assert (result["cutoff"], result["T"], result["V"], result["positions"]) == (
        1e-12,
        406,
        30506,
        1093,
    ), result
    data = parse_file(path)
    (block,) = data["blocks"]
    # The (2,1) rank-one exchange couples 4f and 6f through 5d. The
    # independently evaluated M=J reference is recorded in Plan 0038 N2.2.
    radix = data["header"]["radix"]
    label = ((9 * radix + 11) * radix + 11) * radix + 15
    first, last = block["channel_offsets"][2:4]
    group = block["labels"].index(label, first, last)
    start, end = block["group_offsets"][group : group + 2]
    (weight,) = (
        block["coefficients"][i]
        for i in range(start, end)
        if bisect_left(block["column_ends"], block["positions"][i]) == 2
        and block["rows"][block["positions"][i] - 1] == 1
    )
    reference = 7.237524964553181e-12
    truncated = 7.208804627392244e-12
    if abs(weight - reference) >= abs(truncated - reference):
        raise AssertionError(f"rank-one exchange did not improve on N14: {weight!r}")
    return weight, truncated


def check_prefix_source(path: Path, weight: float, truncated: float) -> None:
    header = path.with_name("test_header.toml")
    basis = Basis.read(
        header,
        {
            "header_sha256": digest(header),
            "descriptor_sha256": digest(path.with_name("test_desc.parquet")),
        },
    )
    source_identity(Dataset(path), basis)
    stale = path.with_name("legacy.spin-angular")
    # N14 has the same length and term counts as Final but different weights.
    # Reproduce one such difference without changing a directory or cutoff.
    current = path.read_bytes()
    raw = bytearray(current.replace(struct.pack("<d", weight), struct.pack("<d", truncated), 1))
    assert raw != current and len(raw) == len(current)
    struct.pack_into("<i", raw, 180, 1)
    stale.write_bytes(raw)
    try:
        source_identity(Dataset(stale), basis)
    except ValueError as exc:
        if "angular convention" not in str(exc):
            raise
    else:
        raise AssertionError("accepted old LBL numerical rules")
    raw = bytearray(path.read_bytes())
    struct.pack_into("<d", raw, 168, 1e-10)
    stale.write_bytes(raw)
    try:
        source_identity(Dataset(stale), basis)
    except ValueError as exc:
        if "unexpected angular cutoff" not in str(exc):
            raise
    else:
        raise AssertionError("accepted old LBL cutoff")


def main(exe: Path) -> None:
    data = Path(__file__).resolve().parents[2] / "data"
    for size in (1042, 53):
        with TemporaryDirectory(prefix=f"ni-final-{size}-") as temp:
            work = Path(temp)
            if size == 1042:
                for name in ("test_desc.parquet", "test_header.toml"):
                    shutil.copyfile(data / name, work / name)
            else:
                text = work / "test.c"
                text.write_text(fixture())
                descriptors(text)
            (work / "relatom.toml").write_text(angular("test"))
            subprocess.run(
                [str(exe)], cwd=work, check=True, timeout=60, stdin=subprocess.DEVNULL
            )
            path = work / "test.spin-angular"
            if size == 53:
                check_prefix_source(path, *check_transfer(path))
            else:
                groups = parse_file(path)
                assert groups["header"]["cutoff"] == 1e-12
                assert [b["csf_count"] for b in groups["blocks"]] == [
                    81,
                    172,
                    270,
                    265,
                    254,
                ]
                assert sum(b["contribution_count"] for b in groups["blocks"]) == 175107


if __name__ == "__main__":
    main(Path(sys.argv[1]).resolve())
