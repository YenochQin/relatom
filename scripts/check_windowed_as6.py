"""Compare a Cd AS6 run directory or a returned report to the frozen job 177 evidence."""

from __future__ import annotations

import argparse
import hashlib
import json
import re
import tarfile
from pathlib import Path, PurePosixPath
from typing import Any

REFERENCE = Path(__file__).with_name("windowed_as6_177.json")


def read_report(source: Path, names: set[str]) -> dict[str, bytes]:
    """Read selected regular members without extracting paths from the archive."""
    if source.is_dir():
        return {name: (source / name).read_bytes() for name in names}
    selected: dict[str, bytes] = {}
    roots: set[PurePosixPath] = set()
    with tarfile.open(source, "r:*") as report:
        for member in report:
            path = PurePosixPath(member.name)
            if path.parent.name != "run" or path.name not in names:
                continue
            if not member.isfile() or member.size > 32 * 1024 * 1024 or path.name in selected:
                raise ValueError(f"Invalid or duplicated report member {path}")
            roots.add(path.parent)
            stream = report.extractfile(member)
            if stream is None:
                raise ValueError(f"Cannot read {path}")
            with stream:
                selected[path.name] = stream.read()
    if len(roots) != 1 or selected.keys() != names:
        raise ValueError(f"Expected one run directory with {sorted(names)}, found {sorted(selected)}")
    return selected


def digest(path: Path) -> str:
    value = hashlib.sha256()
    with path.open("rb") as stream:
        for chunk in iter(lambda: stream.read(1024 * 1024), b""):
            value.update(chunk)
    return value.hexdigest()


def compare(source: Path, scf_only: bool, require_files: bool, *, check_threads: bool = True) -> list[str]:
    reference = json.loads(REFERENCE.read_bytes())
    names = {"files.json", "shards.json", "scf.json", "scf.stdout"}
    if not scf_only:
        names.add("angular.json")
    report = read_report(source, names)
    mismatches: list[str] = []

    def check(name: str, actual: Any, expected: Any) -> None:
        if isinstance(expected, dict) and isinstance(actual, dict):
            for key, value in expected.items():
                check(f"{name}.{key}", actual.get(key), value)
        elif type(expected) is not type(actual) or actual != expected:
            mismatches.append(f"{name} expected {expected!r}, got {actual!r}")

    observed_files = json.loads(report["files.json"])
    # Historical reports retain the original transcript digest. New runs
    # must match its independently frozen TOML translation instead.
    expected_files = dict(reference["files"])
    for name in ("relatom.toml", "config.toml"):
        if name in observed_files["sha256"]:
            digests = dict(reference["files"]["sha256"])
            del digests["scf.in"]
            digests[name] = reference["config_sha256"]
            expected_files["sha256"] = digests
            break
    if not check_threads:
        expected_files.pop("threads")
    check("files", observed_files, expected_files)
    shards = json.loads(report["shards.json"])
    check("shards", shards, reference["shards"])
    if not scf_only:
        check("generation", shards, reference["generation"])
        check("angular", json.loads(report["angular.json"]), {"returncode": 0})
    check("scf", json.loads(report["scf.json"]), {"returncode": 0})
    stdout = report["scf.stdout"]
    begin = stdout.index(b"[Self-consistent field iterations]")
    end = stdout.index(b"[Output]", begin)
    section = stdout[begin:end]
    check("iterations", [int(n) for n in re.findall(rb"Iteration number\s+(\d+)", section)],
          list(range(1, reference["iterations"] + 1)))
    check("convergence", b"Converged after 34 iterations (both)" in section, True)
    check("completion", b"Calculation Completed :" in stdout[end:], True)
    check("scf_section_sha256", hashlib.sha256(section).hexdigest(), reference["scf_section_sha256"])
    verified = 0
    for name, expected in reference["files"]["sha256"].items():
        path = source / name
        if source.is_dir() and path.is_file():
            check(f"sha256({name})", digest(path), expected)
            verified += 1
        elif require_files:
            mismatches.append(f"Missing {name} for direct comparison")
    print(f"Recomputed {verified} of 5 file digests. The report supplies the other digests.")
    return mismatches


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source", type=Path, help="report.tar.gz, window-case-* or its run directory")
    parser.add_argument("--scf-only", action="store_true", help="existing shards, omit generation counters")
    parser.add_argument("--require-files", action="store_true", help="also require all five original files")
    parser.add_argument("--ignore-threads", action="store_true", help="compare numerical results across thread counts")
    args = parser.parse_args()
    source = args.source / "run" if (args.source / "run").is_dir() else args.source
    try:
        errors = compare(source, args.scf_only, args.require_files, check_threads=not args.ignore_threads)
    except (OSError, ValueError, tarfile.TarError) as exc:
        parser.exit(2, f"Incomplete or invalid report {source}  {exc}\n")
    if errors:
        parser.exit(1, "\n".join(errors) + "\n")
    scope = "SCF and shard metadata" if args.scf_only else "generation counters, shard metadata and SCF"
    if args.ignore_threads:
        scope += " excluding threads per rank"
    print(f"Job 177 matches for {scope}. Intermediate H and Q traces are outside this check.")


if __name__ == "__main__":
    main()
