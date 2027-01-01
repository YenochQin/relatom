"""Run one MCDHF-only Cd AS6 comparison using job 177's original, read-only angular shards."""
from __future__ import annotations

import argparse
import hashlib
import json
import os
import platform
import shutil
import struct
import subprocess
import sys
import tarfile
import tempfile
import time
import tomllib
import traceback
from pathlib import Path
from typing import Any

from analyze_as6_potential import summarize
from check_windowed_as6 import REFERENCE, compare, digest

ROOT = Path(__file__).resolve().parents[1]
BUILD = ROOT / "temp/tests/build"
HEADER = struct.Struct("<8s64s8i8qd2i")
BLOCK = struct.Struct("<2i10q")
FOOTER = struct.Struct("<2q8s")
REF = json.loads(REFERENCE.read_bytes())
STATE = REF["files"]["state"]
RANKS = REF["files"]["ranks"]
THREAD_KEYS = ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "BLIS_NUM_THREADS")


def save(path: Path, value: object) -> None:
    path.write_text(json.dumps(value, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")


def require_file(path: Path) -> Path:
    if not path.is_file() or not os.access(path, os.R_OK) or path.stat().st_size == 0:
        raise ValueError(f"Missing, unreadable or empty file {path}")
    return path.resolve(strict=True)


def inspect_shards(source: Path) -> tuple[dict[str, Any], list[dict[str, Any]]]:
    """Read headers, block tables and footers only. A full payload pass is deliberately avoided."""
    expected = REF["shards"]
    saved = REF["saved_run"]
    common = None
    size = body = groups = contributions = 0
    shards: list[dict[str, Any]] = []
    for rank in range(RANKS):
        name = f"mpi_{rank:03d}.spin-angular"
        path = require_file(source / name)
        with path.open("rb") as stream:
            stat = os.fstat(stream.fileno())
            raw = stream.read(HEADER.size)
            (magic, basis, hs, bs, capacity, order, owner, ranks, radix, kmax, generation, blocks, csfs, orbitals,
             electrons, core, table, footer, cutoff, flags, convention) = HEADER.unpack(raw)
            if (magic != b"ANG-CSFS" or hs != HEADER.size or bs != BLOCK.size or owner != rank
                    or table != HEADER.size or ranks != RANKS or blocks != expected["blocks"]
                    or generation != saved["generation_id"] or orbitals != saved["orbital_count"]
                    or csfs != sum(saved["block_csf_counts"]) or footer != stat.st_size - FOOTER.size):
                raise ValueError(f"Unexpected job 177 header, rank, generation or length in {path}")
            identity = (basis, capacity, order, radix, kmax, electrons, core, cutoff, flags, convention)
            if common is None:
                common = identity
            elif identity != common:
                raise ValueError(f"Inconsistent shard set at rank {rank}")
            offset = table + blocks * bs
            directory = stream.read(blocks * bs)
            if len(directory) != blocks * bs:
                raise ValueError(f"Short block table in {path}")
            for i, block in enumerate(BLOCK.iter_unpack(directory)):
                two_j, parity, count, limit, local, positions, keys, records, sparse, data, index, end = block
                if (count != saved["block_csf_counts"][i] or two_j != 2 * i or parity != 1 or limit != 0
                        or local != (count + ranks - 1 - rank) // ranks or min(keys, positions, records) < 0
                        or data != sparse + ((local + 2) // 2) * 8
                        or end - index != 8 * (kmax + 3 + keys)
                        or sparse != offset or not sparse <= data <= index <= end <= footer):
                    raise ValueError(f"Invalid block {i+1} in {path}")
                offset = end
                body += end - sparse
                groups += keys
                contributions += records
            stream.seek(footer)
            tail = stream.read(FOOTER.size)
            if offset != footer or FOOTER.unpack(tail) != (stat.st_size, generation, b"ANG-DONE"):
                raise ValueError(f"Incomplete or mixed shard {path}")
            size += stat.st_size
            shards.append({"name": name, "path": str(path), "device": stat.st_dev, "inode": stat.st_ino,
                           "bytes": stat.st_size, "mtime_ns": stat.st_mtime_ns,
                           "metadata_sha256": hashlib.sha256(raw + directory + tail).hexdigest()})
    summary = {
        "ranks": ranks, "blocks": blocks, "order_kind": order, "segment_capacity": capacity,
        "interaction_flags": flags, "angular_convention": convention, "basis_sha256": basis.decode("ascii"),
        "groups": groups, "contributions": contributions, "file_bytes": size, "body_bytes": body,
        "generation": generation,
    }
    changed = {k: (v, summary[k]) for k, v in expected.items() if v != summary[k]}
    if changed:
        raise ValueError(f"Job 177 shard differences {changed}")
    return summary, shards


def check_inputs(inputs: Path, scf_input: Path) -> dict[str, Path]:
    paths = {"relatom.toml": require_file(scf_input)}
    if digest(paths["relatom.toml"]) != REF["config_sha256"]:
        raise ValueError(f"Input differs from the frozen job 177 TOML: {scf_input}")
    for name in ("nucleus.nml", f"{STATE}.initial.wfn", f"{STATE}_desc.parquet", f"{STATE}_header.toml"):
        paths[name] = require_file(inputs / name)
    for name in ("nucleus.nml", f"{STATE}.initial.wfn"):
        if digest(paths[name]) != REF["files"]["sha256"][name]:
            raise ValueError(f"Input differs from job 177 {paths[name]}")
    basis = REF["shards"]["basis_sha256"]
    if digest(paths[f"{STATE}_desc.parquet"]) != basis:
        raise ValueError("Descriptor differs from the job 177 basis")
    with paths[f"{STATE}_header.toml"].open("rb") as stream:
        if stream.readline(256) != f'csf_sha256 = "{basis}"\n'.encode():
            raise ValueError("Wrong V3 descriptor header")
    return paths


def arguments() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__, allow_abbrev=False)
    parser.add_argument("--shards", type=Path, required=True, help="original job 177 run directory")
    parser.add_argument("--inputs", type=Path, help="input directory, defaults to --shards")
    parser.add_argument("--config", type=Path, default=REFERENCE.with_suffix(".toml"),
                        help="frozen job 177 relatom.toml (defaults to the supplied reference)")
    parser.add_argument("--workspace", type=Path, default=ROOT, help="new runs go under this directory's temp/tests")
    parser.add_argument("--binary", type=Path, help="explicit mcdhf_mpi_diag path for a standalone build")
    parser.add_argument("--launcher", default=os.getenv("MPIEXEC", "mpiexec"))
    parser.add_argument("--launcher-arg", action="append", default=[])
    parser.add_argument("--ranks", type=int, default=os.getenv("SLURM_NTASKS", str(RANKS)))
    parser.add_argument("--threads", type=int, default=os.getenv("SLURM_CPUS_PER_TASK", "1"))
    parser.add_argument("--mode", choices=("scan", "lookup", "bitmap", "both"), default="both")
    parser.add_argument("--profile", choices=("counts", "first", "timing"), default="first")
    parser.add_argument("--check-only", action="store_true", help="inspect the inputs and shard metadata without MPI")
    args = parser.parse_args()
    if not args.check_only and args.ranks != RANKS:
        parser.error(f"Job 177 has {RANKS} rank-local shards. Use exactly {RANKS} MPI processes.")
    if args.threads <= 0:
        parser.error("Expected positive threads per rank")
    if not args.check_only and args.threads != REF["files"]["threads"]:
        print("Threads per rank differ from job 177. Results will be marked as a separate layout.", flush=True)
    if "SLURM_JOB_ID" in os.environ and not args.check_only:
        if (args.ranks != int(os.environ.get("SLURM_NTASKS", "0"))
                or args.threads != int(os.environ.get("SLURM_CPUS_PER_TASK", "1"))):
            parser.error("The requested layout conflicts with the Slurm allocation")
    return args


def launch(work: Path, args: argparse.Namespace, binary: Path) -> None:
    launcher = shutil.which(args.launcher)
    if launcher is None:
        raise ValueError(f"MPI launcher not found {args.launcher}")
    cmd = [str(Path(launcher).absolute()), *args.launcher_arg, "-n", str(args.ranks)]
    if Path(launcher).name == "srun":
        cmd.extend(["--kill-on-bad-exit=1", "--cpus-per-task", str(args.threads)])
    # Preserve the archived input. Only the run copy carries the scratch root.
    frozen = (work / "relatom.toml").read_text(encoding="utf-8")
    variant = work / "profile.toml"
    variant.write_text(
        'mpi_tmp = "."\n' + frozen + f'\npotential_index = "{args.mode}"\nspin_angular_trace = true\n',
        encoding="utf-8",
    )
    expected = tomllib.loads(frozen)
    expected["mpi_tmp"] = "."
    expected["mcdhf"].update(potential_index=args.mode, spin_angular_trace=True)
    if tomllib.loads(variant.read_text(encoding="utf-8")) != expected:
        raise ValueError("Unexpected changes to frozen SCF settings")
    cmd.extend([str(binary), "-c", variant.name])
    env = {k: v for k, v in os.environ.items() if not k.startswith("RELATOM_")}
    settings = {k: str(args.threads) for k in THREAD_KEYS}
    settings.update(RELATOM_MEMORY_REPORT="detail",
                    RELATOM_POTENTIAL_PROFILE=args.profile)
    (work / "tmp").mkdir()
    env.update(settings, TMPDIR=str(work / "tmp"), PYTHONDONTWRITEBYTECODE="1")
    record = {"command": cmd, "settings": settings, "binary_sha256": digest(binary),
              "potential_index": args.mode, "profile_config_sha256": digest(variant),
              "node": platform.node(), "system": platform.platform(),
              "ranks": args.ranks, "threads": args.threads,
              "same_layout": args.threads == REF["files"]["threads"],
              "job_id": os.getenv("SLURM_JOB_ID"), "started_unix": time.time()}
    save(work / "launch.json", record)
    print(f"Launching only mcdhf_mpi_diag, {args.ranks} ranks x {args.threads} threads, mode={args.mode}", flush=True)
    print(f"SCF output {work / 'scf.stdout'}", flush=True)
    with (work / "scf.stdout").open("wb") as out, \
            (work / "scf.stderr").open("wb") as err:
        start = time.monotonic()
        result = subprocess.run(cmd, cwd=work, env=env, stdin=subprocess.DEVNULL, stdout=out, stderr=err, check=False)
        elapsed = time.monotonic() - start
    save(work / "scf.json", {**record, "returncode": result.returncode, "seconds": elapsed})
    if result.returncode:
        raise RuntimeError(f"MCDHF exit {result.returncode}, see {work / 'scf.stderr'}")
    print(f"MCDHF elapsed {elapsed:.3f} s", flush=True)


def archive_logs(base: Path, status: str) -> None:
    (base / "STATUS").write_text(status + "\n", encoding="utf-8")
    dest = base / "report.tar.gz"
    with tarfile.open(dest, "w:gz") as archive:
        for path in sorted(base.rglob("*")):
            if path.is_symlink() or not path.is_file():
                continue
            if path.suffix in {".json", ".csv", ".stdout", ".stderr", ".toml"} or path.name in {"failure.txt", "STATUS"}:
                archive.add(path, arcname=str(path.relative_to(base.parent)), recursive=False)
        for name in ("MANIFEST.sha256", "SOURCE.txt"):
            if (ROOT / name).is_file():
                archive.add(ROOT / name, arcname=f"{base.name}/{name}")
    print(f"{status} | report {dest}", flush=True)


def run(args: argparse.Namespace, base: Path, source: Path) -> None:
    work = base / "run"
    work.mkdir()
    if len(os.fsencode(work)) > 880:
        raise ValueError("Use a shorter workspace for the Fortran runtime paths")
    binary = require_file((args.binary or BUILD / "bin/diagnostics/mcdhf_mpi_diag").expanduser())
    if binary.name != "mcdhf_mpi_diag" or not os.access(binary, os.X_OK):
        raise ValueError(f"Expected an executable mcdhf_mpi_diag at {binary}")
    if args.binary is None:
        marker = require_file(BUILD / "BUILT.json")
        if json.loads(marker.read_bytes())["binary_sha256"] != digest(binary):
            raise ValueError("The mcdhf_mpi_diag executable differs from the package build record. Rebuild with build.py.")
        shutil.copyfile(marker, base / "build.json")
    inputs = (args.inputs or source).expanduser().resolve(strict=True)
    paths = check_inputs(inputs, args.config.expanduser())
    summary, shards = inspect_shards(source)
    save(work / "shards.json", summary)
    save(base / "shard_metadata.json", shards)
    for name, path in paths.items():
        shutil.copyfile(path, work / name)
    check_inputs(work, work / "relatom.toml")
    for entry in shards:
        (work / entry["name"]).symlink_to(entry["path"])
    print(f"Matched {RANKS} original shards, {summary['file_bytes']:,} B, generation {summary['generation']}", flush=True)
    try:
        launch(work, args, binary)
    finally:
        try:
            after = inspect_shards(source)
        except (OSError, ValueError, struct.error) as exc:
            save(base / "source_check.json", {"metadata_unchanged": False, "error": str(exc)})
            raise
        unchanged = after == (summary, shards)
        save(base / "source_check.json", {"metadata_unchanged": unchanged, "full_payload_hashed": False})
        if not unchanged:
            raise RuntimeError("Original shard metadata changed during this run")
    require_file(work / f"{STATE}.rmcdhf.summary")
    names = ["relatom.toml", *(name for name in REF["files"]["sha256"] if name != "scf.in")]
    files = {"state": STATE, "mpi": True, "ranks": args.ranks, "threads": args.threads,
             "sha256": {name: digest(require_file(work / name)) for name in names}}
    save(work / "files.json", files)
    same_layout = args.threads == REF["files"]["threads"]
    differences = compare(work, scf_only=True, require_files=True, check_threads=same_layout)
    save(work / "baseline_177.json", {"status": "FAILED" if differences else "PASS", "scf_only": True,
                                      "same_layout": same_layout,
                                      "differences": differences})
    metrics = summarize(work)
    if differences or metrics["issues"]:
        raise RuntimeError("\n".join([*differences, *metrics["issues"]]))
    print("Matched job 177 SCF section, both convergence criteria, all file digests and index coverage.", flush=True)


def main() -> None:
    args = arguments()
    source = args.shards.expanduser().resolve()
    if args.check_only:
        try:
            inputs = (args.inputs or source).expanduser().resolve(strict=True)
            check_inputs(inputs, args.config.expanduser())
            summary, _ = inspect_shards(source)
        except (OSError, ValueError, struct.error) as exc:
            sys.exit(f"Job 177 input check failed. No solver launched. {exc}")
        print(json.dumps(summary, indent=2))
        print("Job 177 input and metadata checks passed. No solver launched. No payload scan.")
        return
    root = (args.workspace.expanduser() / "temp/tests").resolve()
    if root.is_relative_to(source):
        sys.exit("Choose a workspace outside the original run directory")
    root.mkdir(parents=True, exist_ok=True)
    base = Path(tempfile.mkdtemp(prefix=f"as6-p2-{args.mode}-", dir=root))
    print(f"Output {base}", flush=True)
    status = "FAILED"
    try:
        run(args, base, source)
        status = "PASS_AS6_P2_" + args.mode.upper()
        if args.threads != REF["files"]["threads"]:
            status += "_OTHER_THREADS"
    except (Exception, KeyboardInterrupt):
        (base / "failure.txt").write_text(traceback.format_exc(), encoding="utf-8")
        raise
    finally:
        archive_logs(base, status)


if __name__ == "__main__":
    main()
