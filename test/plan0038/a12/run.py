"""Manual single-node Plan 0038 A12 acceptance. Default only inspects inputs."""

from __future__ import annotations

import argparse
import fcntl
import hashlib
import json
import os
import platform
import shutil
import subprocess
import sys
import tarfile
import time
import traceback
from pathlib import Path

from audit import PACKAGE, Row, check, header, save, sha
from campaigns import archive, benchmark, properties, scf, sparse
from driver import DATA, GIB, Run, build
from transactions import transactions

STAGES = [
    "preflight",
    "build",
    "production",
    "pilot",
    "ci",
    "sparse",
    "scf",
    "properties",
    "transactions",
    "archive",
    "raw",
    "as6",
    "as6-reuse",
    "collect",
]


def arguments() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--stage", choices=STAGES, default="preflight")
    parser.add_argument("--work", type=Path, default=PACKAGE / "work")
    parser.add_argument("--cache-root", type=Path)
    parser.add_argument(
        "--reader",
        type=Path,
        default=Path(
            os.environ.get("RUST_READER_LIB", PACKAGE / "lib/libcsf_descriptor.a")
        ),
    )
    parser.add_argument("--workflows-root", type=Path)
    parser.add_argument(
        "--ranks", type=int, default=int(os.getenv("SLURM_NTASKS", "1"))
    )
    parser.add_argument(
        "--threads", type=int, default=int(os.getenv("SLURM_CPUS_PER_TASK", "1"))
    )
    parser.add_argument("--jobs", type=int, default=4)
    parser.add_argument("--repeats", type=int, default=2)
    parser.add_argument(
        "--launcher",
        default=os.getenv(
            "A12_LAUNCHER", "srun" if os.getenv("SLURM_JOB_ID") else "mpiexec"
        ),
    )
    parser.add_argument("--cache-gib", type=float, default=128)
    parser.add_argument("--sample", type=float, default=3)
    parser.add_argument(
        "--keep",
        action="store_true",
        help="also retain verified duplicate restart shards",
    )
    parser.add_argument("--probe", action=argparse.BooleanOptionalAction, default=True)
    a = parser.parse_args()
    a.work = a.work.resolve()
    a.cache_root = a.cache_root.resolve() if a.cache_root else a.work / "cache"
    if a.workflows_root:
        a.workflows_root = a.workflows_root.resolve()
    check(
        min(a.ranks, a.threads, a.jobs, a.repeats, a.sample) > 0
        and 0 < a.cache_gib * GIB < 2**63,
        "invalid layout, timing or budget",
    )
    return a


def inspect(a: argparse.Namespace) -> Row:
    check(
        sys.byteorder == "little" and sys.platform == "linux",
        "Linux little-endian required",
    )
    for line in (PACKAGE / "SHA256SUMS").read_text().splitlines():
        h, name = line.split("  ", 1)
        check(sha(PACKAGE / name) == h, "package changed: " + name)
    check(a.reader.is_file(), f"missing reader {a.reader}")
    check(os.access(PACKAGE / "lib/rcsfs", os.X_OK), "missing rcsfs executable")
    sizes = {}
    for p in sorted(DATA.glob("*/test_header.toml")):
        info = header(p.parent)
        check(sha(p.parent / "test_desc.parquet") == info["csf_sha256"], p)
        cli = subprocess.run(
            [
                str(PACKAGE / "lib/rcsfs"),
                "info",
                str(p.parent / "test_desc.parquet"),
                "--json",
            ],
            cwd=a.work / "tmp",
            capture_output=True,
            check=False,
        )
        check(cli.returncode == 0, cli.stderr.decode(errors="replace"))
        desc = json.loads(cli.stdout)
        attrs = desc["key_value_metadata"]
        check(
            attrs["descriptor_version"] == "3"
            and attrs["source_header_sha256"]
            == hashlib.sha256(p.read_bytes().split(b"\n", 1)[1]).hexdigest(),
            f"{p}: descriptor binding",
        )
        lengths = info["block_info"]["block_lengths"]
        check(sum(lengths) == desc["num_rows"], "descriptor counts")
        n = sum(lengths)
        sizes[p.parent.name] = {
            "blocks": lengths,
            "visitable": sum(x * (x + 1) // 2 for x in lengths),
            "restart_bound_gib": (
                a.ranks * (1 << 20)
                + sum(6 * x * (x + 1) + 12 * x + 16 * a.ranks for x in lengths)
            )
            / GIB,
            "order_guard_gib": (16 * n * (n + 1) + a.ranks * (2 << 20)) / GIB,
        }
    devices = {
        str(p): {"device": p.stat().st_dev, "free_gib": shutil.disk_usage(p).free / GIB}
        for p in [a.work, a.cache_root]
    }
    return {
        "stage": a.stage,
        "host": platform.node(),
        "repeats": a.repeats,
        "sample_s": a.sample,
        "keep": a.keep,
        "build_jobs": a.jobs,
        "platform": platform.platform(),
        "python": sys.version,
        "devices": devices,
        "inputs": sizes,
        "reader": str(a.reader.resolve()),
        "reader_sha": sha(a.reader),
        "slurm": {
            k: os.getenv(k)
            for k in [
                "SLURM_JOB_ID",
                "SLURM_NTASKS",
                "SLURM_CPUS_PER_TASK",
                "SLURM_JOB_NUM_NODES",
                "SLURM_MEM_PER_NODE",
            ]
        },
        "layout": layout(a),
    }


def layout(a: argparse.Namespace) -> Row:
    return {
        "ranks": a.ranks,
        "threads": a.threads,
        "launcher": a.launcher,
        "cache_root": str(a.cache_root),
        "cache_gib": a.cache_gib,
        "probe": a.probe,
        "suite": sha(PACKAGE / "SHA256SUMS"),
    }


def collect(work: Path) -> None:
    summary = []
    for path in sorted((work / "runs").glob("*/pass.json")):
        row = json.loads(path.read_text())
        summary.append(
            {k: v for k, v in row.items() if k not in ("identity", "retained", "steps")}
        )
    failures = [str(p.relative_to(work)) for p in work.glob("runs/*/*/failure.json")]
    pending = []
    for p in work.glob("runs/*/*"):
        if p.is_dir() and not (p / "failure.json").exists():
            done = p.parent / "pass.json"
            if not done.exists() or json.loads(done.read_text())["dir"] != str(p):
                pending.append(str(p.relative_to(work)))
    save(
        work / "summary.json",
        {"passed_steps": summary, "failures": failures, "incomplete": pending},
    )
    bundle = work / "a12-results.tar.gz"
    tmp = bundle.with_suffix(".part")
    with tarfile.open(tmp, "w:gz", compresslevel=3) as tar:
        for root in [work, work / "runs", work / "history"]:
            for p in root.iterdir() if root == work else root.rglob("*"):
                if (
                    root == work
                    and p.name
                    not in ("summary.json", "build.json", "build.log", "layout.json")
                    and not p.name.endswith("-cost.json")
                ):
                    continue
                if not p.is_file() or p.is_symlink():
                    continue
                if p.suffix not in (
                    ".json",
                    ".log",
                    ".toml",
                    ".nml",
                    ".cisum",
                    ".cihyperfine",
                    ".off-diagonal",
                    ".isotope-shift",
                    ".cifi",
                    ".stdout",
                    ".summary",
                    ".sha256",
                    ".txt",
                    ".mix",
                    ".wfn",
                    ".cimix",
                ):
                    continue
                if (
                    p.suffix in (".wfn", ".mix", ".cimix")
                    and (p.parent / "generation.json").exists()
                    and not json.loads((p.parent / "generation.json").read_text())[
                        "deep"
                    ]
                ):
                    continue
                tar.add(p, arcname=str(p.relative_to(work)), recursive=False)
    tmp.replace(bundle)
    print("Results", work, "\nReturn", bundle, flush=True)


def campaign(run: Run, status: Row) -> None:
    a = run.a
    todo = (
        ["transactions", "pilot", "ci", "properties", "sparse", "scf", "archive"]
        if a.stage == "production"
        else [a.stage]
    )

    def task(key: str) -> None:
        if key == "transactions":
            transactions(run)
        elif key == "pilot":
            benchmark(run, "as2", ["all"], "pilot", a.repeats)
        elif key == "ci":
            benchmark(run, "as3", ["radial", "pairs"], "ci", a.repeats)
        elif key == "raw":
            benchmark(run, "as3", ["all"], "raw", a.repeats)
        elif key == "properties":
            base = run.ci("as3-113", "as3", 113)
            first = run.ci(
                "ci-0-radial-write", "as3", 111, run.ci("as3-111", "as3", 111), "radial"
            )
            trial = run.ci("ci-0-radial-warm", "as3", 113, base, "radial", first)
            properties(run, base, trial)
        elif key == "sparse":
            sparse(run)
        elif key == "scf":
            scf(run)
        elif key == "archive":
            check(a.workflows_root, "supply --workflows-root for archive")
            archive(run, run.ci("as3-111", "as3", 111), run.ci("as3-113", "as3", 113))
        elif key == "as6":
            run.ci("as6-111", "as6", 111)
        elif key == "as6-reuse":
            one = run.ci("as6-111", "as6", 111)
            two = run.ci("as6-113", "as6", 113)
            first = run.ci("as6-save", "as6", 111, one, "radial")
            for label in ("evict", "warm"):
                row = run.ci(
                    "as6-" + label,
                    "as6",
                    113,
                    two,
                    "radial",
                    first,
                    cold=label == "evict",
                )
                from campaigns import amortize

                save(
                    run.work / f"as6-{label}-cost.json", amortize(one, two, first, row)
                )
        else:
            raise ValueError(key)

    for key in todo:
        if key == "archive" and not a.workflows_root and a.stage == "production":
            status[key] = "pending --workflows-root"
            continue
        try:
            task(key)
            status[key] = "passed"
        except Exception as exc:
            traceback.print_exc()
            status[key] = repr(exc)
            if (
                a.stage != "production"
                or isinstance(exc, OSError)
                or shutil.disk_usage(a.work).free < GIB
            ):
                raise
    check(
        all(v == "passed" or v.startswith("pending") for v in status.values()), status
    )


def main() -> None:
    a = arguments()
    work = a.work
    check(
        work != PACKAGE
        and work != a.cache_root
        and not work.is_relative_to(a.cache_root),
        "use a private work and separate cache directory",
    )
    if a.stage == "collect":
        check((work / "history").is_dir(), "unknown workspace")
    work.mkdir(exist_ok=True, parents=True)
    check(
        (work / ".a12").exists() or not any(work.iterdir()),
        "choose a new empty --work directory",
    )
    (work / ".a12").touch(exist_ok=True)
    with (work / ".lock").open("a") as lock:
        fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        if a.stage == "collect":
            collect(work)
            return
        a.cache_root.mkdir(exist_ok=True, parents=True)
        (work / "tmp").mkdir(exist_ok=True)
        os.environ.update(
            TMPDIR=str(work / "tmp"),
            OMP_NUM_THREADS=str(a.threads),
            OPENBLAS_NUM_THREADS="1",
            MKL_NUM_THREADS="1",
            BLIS_NUM_THREADS="1",
            PYTHONDONTWRITEBYTECODE="1",
        )
        for name in list(os.environ):
            if name.startswith("RELATOM_CI_"):
                del os.environ[name]
        hist = work / "history" / str(time.time_ns())
        hist.mkdir(parents=True)
        status: Row = {}
        try:
            metadata = inspect(a)
            save(hist / "preflight.json", metadata)
            print(json.dumps(metadata, indent=2), flush=True)
            if a.stage == "preflight":
                return
            build(a, work)
            if a.stage == "build":
                return
            check(
                int(os.getenv("SLURM_JOB_NUM_NODES", "1")) == 1, "single node required"
            )
            check(
                shutil.which(a.launcher.split()[0]) or a.stage == "transactions",
                "MPI launcher unavailable",
            )
            stamp = work / "layout.json"
            if stamp.exists():
                check(
                    json.loads(stamp.read_text()) == layout(a),
                    "changed layout or source, use a new --work",
                )
            else:
                save(stamp, layout(a))
            campaign(Run(a), status)
            print(status)
        except BaseException:
            (hist / "error.txt").write_text(traceback.format_exc())
            raise
        finally:
            save(hist / "status.json", status)
            if a.stage != "preflight":
                collect(work)


if __name__ == "__main__":
    main()
