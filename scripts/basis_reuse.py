"""Bound CSF basis identities shared by the Suite cross-basis preparers."""

from __future__ import annotations

import hashlib
import json
import shutil
import subprocess
import tempfile
import tomllib
from dataclasses import dataclass
from itertools import chain
from pathlib import Path
from typing import Any


def require(condition: bool, message: str) -> None:
    if not condition:
        raise ValueError(message)


def digest(path: Path) -> str:
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


@dataclass
class Basis:
    identifier: str
    electrons: int
    core: list[str]
    peel: list[str]
    blocks: list[dict[str, int]]

    @classmethod
    def read(cls, header: Path, binding: dict[str, str]) -> Basis:
        raw = header.read_bytes()
        require(hashlib.sha256(raw).hexdigest() == binding["header_sha256"], f"stale header {header}")
        data = tomllib.loads(raw.decode())
        info = data["csf_info"]
        require(data["csf_sha256"] == binding["descriptor_sha256"], f"stale basis {header}")
        require("zero_order_counts" not in data["block_info"], f"zero-first basis {header}")
        return cls(
            data["csf_sha256"],
            info["electron_count"],
            info["inactive_core"],
            info["peel_subshells"],
            data["block_info"]["blocks"],
        )

    @property
    def max_rank(self) -> int:
        # The triangle rule bounds each Coulomb rank by (2j_a + 2j_c)/2.
        # New empty shells cannot enter an old CSF pair's angular coefficient.
        def two_j(shell: str) -> int:
            orbital_l = "spdfghiklmn".index(shell.rstrip("-")[-1])
            return 2 * orbital_l + (-1 if shell.endswith("-") else 1)

        return max(map(two_j, self.core + self.peel))


def checked_range(block: dict[str, Any], side: str, basis: Basis, seen: set[int]) -> int | None:
    entry = block[side]
    if entry is None:
        return None
    index = entry["block_index"]
    require(0 <= index < len(basis.blocks) and index not in seen, f"{side} invalid or duplicate block index")
    header = basis.blocks[index]
    require(all(entry[key] == header[key] for key in ("length", "start_row")), f"{side} block range mismatch")
    require(all(block[key] == header[key] for key in ("two_j", "parity")), f"{side} block symmetry mismatch")
    seen.add(index)
    return index


def checked_common_rows(rows: dict[str, Any], source_size: int, target_size: int) -> list[list[int]]:
    common = rows["common"]
    for side, size, unmatched in ((0, source_size, rows["removed"]), (1, target_size, rows["added"])):
        require(len(common) + len(unmatched) == size, "incomplete exact row mapping")
        seen = bytearray(size)
        for index in chain((pair[side] for pair in common), unmatched):
            require(0 <= index < size and not seen[index], "invalid or repeated CSF row index")
            seen[index] = 1
    return common


def match_descriptors(
    source: Path,
    source_header: Path,
    target: Path,
    target_header: Path,
    executable: str,
    work_parent: Path,
    blocks: list[str],
    manifest: Path | None = None,
) -> dict[str, Any]:
    resolved = shutil.which(executable)
    if resolved is None:
        raise FileNotFoundError(f"cannot find {executable}")
    command = [
        Path(resolved).resolve(),
        "match-csfs",
        source.resolve(),
        target.resolve(),
        "--source-header",
        source_header.resolve(),
        "--target-header",
        target_header.resolve(),
        "--json",
    ]
    if manifest is not None:
        require(not blocks, "explicit --block applies to exact matching only")
        command.extend(["--manifest", manifest.resolve()])
    for pair in blocks:
        command.extend(["--block", pair])
    # The native CLI writes a run log to its current working directory.
    with tempfile.TemporaryDirectory(dir=work_parent, prefix=".basis-match-") as work:
        return json.loads(subprocess.check_output(command, cwd=work))
