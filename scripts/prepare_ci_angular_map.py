"""Seal an ordered, single-J operand map without authorizing matrix totals."""

from __future__ import annotations

import argparse
import hashlib
import json
import os
import struct
import tempfile
from pathlib import Path

from basis_reuse import (
    Basis,
    checked_common_rows,
    checked_range,
    match_descriptors,
    require,
)


def prepare(args: argparse.Namespace) -> None:
    require(not args.output.exists(), "choose a fresh output directory")
    match = match_descriptors(
        args.source,
        args.source_header,
        args.target,
        args.target_header,
        args.rcsfs,
        args.output.parent,
        args.block,
        args.manifest,
    )
    source = Basis.read(args.source_header, match["source"])
    target = Basis.read(args.target_header, match["target"])
    require(
        len(source.blocks) == len(target.blocks) == len(match["blocks"]) == 1,
        "one common J and parity required",
    )
    require(
        match["format"] == "rcsfs.basis-match.v1"
        and match["index_base"] == 0
        and match["method"] in ("lbl_prefix", "exact"),
        "invalid basis match",
    )
    require(
        source.core == target.core
        and source.peel == target.peel
        and source.electrons == target.electrons,
        "CI snapshots require identical ordered shells and electron counts",
    )
    for side, basis in (("source", source), ("target", target)):
        require(
            checked_range(match["blocks"][0], side, basis, set()) == 0,
            "missing common block",
        )
    rows = match["blocks"][0]["rows"]
    old, new = source.blocks[0]["length"], target.blocks[0]["length"]
    require(0 < old <= 2147483647 and 0 < new <= 2147483647, "row number out of range")
    mapping = [0] * new
    if match["method"] == "lbl_prefix":
        require(
            rows["kind"] == "prefix" and rows["common_prefix_rows"] == old <= new,
            "bad prefix",
        )
        mapping[:old] = range(1, old + 1)
    else:
        require(rows["kind"] == "rows", "no verified intersection")
        for i, j in checked_common_rows(rows, old, new):
            mapping[j] = i + 1
    require(any(mapping), "empty intersection")
    embedding = match["orbitals"]
    require(embedding is not None, "ordered shell proof required")
    for side, basis in (("source", source), ("target", target)):
        indices = embedding[side + "_to_common"]
        common = embedding["common_peel"]
        require(
            indices == sorted(set(indices))
            and all(0 <= i < len(common) for i in indices)
            and [common[i] for i in indices] == basis.peel,
            "incompatible shell order",
        )
    orbitals = list(range(1, 1 + len(source.core) + len(source.peel)))
    require(0 < args.source_ranks <= old, "invalid source layout")
    with tempfile.TemporaryDirectory(dir=args.output.parent, prefix=".ci-map-") as tmp:
        stage = Path(tmp) / "map"
        stage.mkdir()
        path = stage / "ci-map.bin"
        with path.open("wb") as out:
            out.write(
                struct.pack(
                    "<8s64s64sii",
                    b"CI-MAP02",
                    source.identifier.encode(),
                    target.identifier.encode(),
                    old,
                    new,
                )
            )
            for i in range(0, new, 65536):
                values = mapping[i : i + 65536]
                out.write(struct.pack(f"<{len(values)}i", *values))
            out.write(
                struct.pack(
                    f"<{2 + len(orbitals)}i",
                    args.source_ranks,
                    len(orbitals),
                    *orbitals,
                )
            )
        with path.open("rb") as stream:
            sha = hashlib.file_digest(stream, "sha256").hexdigest()
        path.with_suffix(".sha256").write_text(sha + "\n")
        (stage / "binding.json").write_text(
            json.dumps({**match, "map_sha256": sha}, indent=2) + "\n"
        )
        stage.rename(args.output)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("source", "source-header", "target", "target-header", "output"):
        parser.add_argument("--" + name, type=Path, required=True)
    parser.add_argument("--source-ranks", type=int, required=True)
    parser.add_argument("--manifest", type=Path)
    parser.add_argument("--block", action="append", default=[])
    parser.add_argument("--rcsfs", default=os.getenv("RCSFS_TEST_CLI", "rcsfs"))
    prepare(parser.parse_args())


if __name__ == "__main__":
    main()
