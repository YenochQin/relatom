"""Report or prune unreferenced Plan 0038 cache objects under an exclusive lease."""

from __future__ import annotations

import argparse
import fcntl
import hashlib
import json
import re
from pathlib import Path

HEX = r"[0-9a-f]{64}"


def inventory(root: Path, prune: bool = False) -> dict[str, object]:
    lease = root / ".lease"
    if root.is_symlink() or lease.is_symlink() or not lease.is_file():
        raise ValueError("expected an initialized cache with a regular lease")
    with lease.open("rb") as lock:
        fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        current = root / "CURRENT"
        keep = set()
        if current.is_symlink():
            raise ValueError("unsafe catalog path")
        if current.exists():
            if not current.is_file() or current.stat().st_size > 64 << 20:
                raise ValueError("invalid catalog")
            data = current.read_bytes()
            if hashlib.sha256(data[32:]).digest() != data[:32]:
                raise ValueError("cannot prune a damaged catalog")
            for key, (name, size, checksum) in json.loads(data[32:]).items():
                group, item = key.split("/", 1)
                if group not in {
                    "pairs",
                    "angular",
                    "tables",
                    "order",
                } or not re.fullmatch(HEX + r"\.(bin|ci-order)", item):
                    raise ValueError("unexpected object key")
                if not re.fullmatch(group + "/" + HEX + "-" + re.escape(item), name):
                    raise ValueError("object name mismatch")
                path = root / name
                if (
                    path.parent.is_symlink()
                    or path.is_symlink()
                    or not path.is_file()
                    or path.stat().st_size != size
                ):
                    raise ValueError(f"incomplete active cache at {path}")
                with path.open("rb") as stream:
                    header = stream.read(80)
                if (
                    header[8:40].hex() != item.split(".")[0]
                    or header[48:80].hex() != checksum
                ):
                    raise ValueError(f"invalid object identity at {path}")
                keep.add(path)
        stale = []
        for group in ("pairs", "angular", "tables", "order", "stage"):
            folder = root / group
            if folder.is_symlink():
                raise ValueError(f"unsafe directory {folder}")
            if not folder.exists():
                continue
            pattern = (
                HEX + r"\.(?:[0-9]+(?:\.reserve)?|ready)(?:\.part)?"
                if group == "stage"
                else (
                    rf"(?:{HEX}-{HEX}\.(?:ci-order|bin)|{HEX}\.(?:ci-order|bin)\.part)"
                )
            )
            for path in folder.iterdir():
                if (
                    path not in keep
                    and re.fullmatch(pattern, path.name)
                    and not path.is_symlink()
                    and path.is_file()
                ):
                    stale.append(path)
        report = {
            "active": len(keep),
            "unreferenced": [str(p.relative_to(root)) for p in sorted(stale)],
            "allocated_bytes": sum(p.stat().st_blocks * 512 for p in stale),
            "prune": prune,
        }
        if prune:
            for p in stale:
                p.unlink()
        return report


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path)
    parser.add_argument(
        "--prune",
        action="store_true",
        help="delete only unreferenced immutable and staged files",
    )
    args = parser.parse_args()
    print(json.dumps(inventory(args.root, args.prune), indent=2))


if __name__ == "__main__":
    main()
