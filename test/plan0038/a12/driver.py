"""Single-node A12 launch, audit and incremental checkpoints."""

from __future__ import annotations

import argparse
import json
import os
import re
import shlex
import shutil
import subprocess
import time
from collections.abc import Callable
from pathlib import Path

from audit import (
    PACKAGE,
    SUITE,
    Row,
    catalog,
    check,
    evict,
    matrix,
    memory_sample,
    metrics,
    sample,
    save,
    sha,
)

DATA = PACKAGE / "data"
HERE = Path(__file__).resolve().parent
TARGETS = [
    "ci-solver",
    "ci-solver_mpi",
    "spin-angular_mpi",
    "mcdhf_mpi",
    "hyperfine_mpi",
    "isotope_mpi",
    "isotope-line-shift",
]
LEVELS = ["1-2", "1-2", "1-2", "1"]
PREFIX = 'conf = "test"\nmpi_tmp = "."\n'
GIB = 1 << 30


def install(folder: Path, case: str, isotope: int, wave: Path | None = None) -> None:
    src = DATA / case
    for name in ("test_desc.parquet", "test_header.toml"):
        shutil.copyfile(src / name, folder / name)
    shutil.copyfile(wave or src / "test.wfn", folder / "test.wfn")
    shutil.copyfile(
        DATA / f"{isotope}.nml" if isotope else src / "nucleus.nml",
        folder / "nucleus.nml",
    )


def config(
    case: str,
    root: Path | None = None,
    parts: str = "off",
    write: bool = False,
    limit: int = 0,
    extra: str = "",
) -> str:
    ls = (
        LEVELS if case in ("as2", "as3") else ["1-5" if case in ("ni", "seed") else "1"]
    )
    policy = ("read_write" if write else "read") if parts != "off" else "off"
    text = (
        PREFIX
        + f"""[ci-solver]
restart = false
levels_by_block = {json.dumps(ls)}
self_energy = true
self_energy_max_n = {3 if case in ("ni", "seed") else 6}
breit = true
vacuum_polarization = true
transverse_photon_frequency_scale = 1e-6
normal_mass_shift = true
specific_mass_shift = true
shared_cache = "{policy}"
"""
    )
    if "angular_source =" not in extra:
        text += 'angular_source = "off"\n'
    if parts != "off":
        text += f'shared_cache_parts = "{parts}"\n'
    if root:
        text += f"shared_cache_root = {json.dumps(str(root))}\n"
    if write:
        text += f"shared_cache_max_bytes = {limit}\n"
    return text + extra


def build(a: argparse.Namespace, work: Path) -> None:
    reader = a.reader.resolve()
    check(reader.is_file(), f"missing prebuilt reader {reader}")
    fc = shutil.which(os.environ.get("FC", "gfortran"))
    check(fc, "missing gfortran")
    os.environ.update(FC=fc, OMPI_FC=fc)
    for cmd in (fc, "mpifort"):
        check(
            subprocess.check_output([cmd, "-dumpfullversion"], text=True).startswith(
                "16."
            ),
            f"GNU Fortran 16 required: {cmd}",
        )
    b = work / "build"
    settings = {
        "reader": str(reader),
        "sha256": sha(reader),
        "FC": fc,
        "suite": str(SUITE),
        "manifest": sha(PACKAGE / "SHA256SUMS"),
    }
    stamp = work / "build.json"
    if stamp.exists():
        prior = json.loads(stamp.read_text())
        check(
            prior["settings"] == settings,
            "changed source, compiler or reader, use fresh --work",
        )
        for path, h in prior["outputs"].items():
            check(sha(work / path) == h, path)
        return
    commands = [
        [
            "cmake",
            "-S",
            str(SUITE),
            "-B",
            str(b),
            "-DCMAKE_BUILD_TYPE=Release",
            "-DGRASP_FORTRAN_PROFILE=f2018-release",
            "-DGRASP_BUILD_SERIAL_APPS=ON",
            "-DGRASP_ENABLE_MPI=ON",
            "-DBUILD_TESTING=OFF",
            "-DRELATOM_BUILD_DIAGNOSTICS=OFF",
            "-DGRASP_JJ2LSJ_OPENMP=ON",
            f"-DCMAKE_Fortran_COMPILER={fc}",
            f"-DRUST_READER_LIB={reader}",
        ],
        ["cmake", "--build", str(b), "--parallel", str(a.jobs), "--target", *TARGETS],
    ]
    for name, cc in [("probe", "mpicc"), ("faults", "cc")]:
        commands.append(
            [
                cc,
                "-O2",
                "-shared",
                "-fPIC",
                str(HERE / (name + ".c")),
                "-o",
                str(work / (name + ".so")),
                "-ldl",
            ]
        )
    log = work / "build.log"
    with log.open("a") as f:
        for command in commands:
            print(shlex.join(command), file=f, flush=True)
            status = subprocess.run(
                command, cwd=work, stdout=f, stderr=subprocess.STDOUT, check=False
            )
            check(status.returncode == 0, f"build failed with {reader}, see {log}")
    save(
        stamp,
        {
            "settings": settings,
            "outputs": {
                p: sha(work / p)
                for p in ["build/bin/" + x for x in TARGETS] + ["probe.so", "faults.so"]
            },
        },
    )


class Run:
    def __init__(self, a: argparse.Namespace):
        self.session = time.time_ns()
        self.a = a
        self.work = a.work
        self.cache = a.cache_root
        self.bin = self.work / "build/bin"
        self.limit = int(a.cache_gib * GIB)
        self.ranks = a.ranks
        self.launch = shlex.split(a.launcher) + ["-n", str(a.ranks)]
        self.results = self.work / "runs"
        self.results.mkdir(exist_ok=True)

    def step(self, label: str, fn: Callable[[Path], Row]) -> Row:
        base = self.results / label
        base.mkdir(exist_ok=True)
        done = base / "pass.json"
        if done.exists():
            result = json.loads(done.read_text())
            for name, h in result["retained"].items():
                check(sha(Path(result["dir"]) / name) == h, f"changed {label}/{name}")
            if "catalog" in result:
                check(
                    sha(Path(result["cache"]) / "CURRENT") == result["catalog"],
                    "changed cache",
                )
            print("resume", label, flush=True)
            return result
        path = base / str(time.time_ns())
        path.mkdir()
        print("running", path, flush=True)
        try:
            result = fn(path)
            result.update(
                label=label,
                dir=str(path),
                retained={
                    p.name: sha(p)
                    for p in path.iterdir()
                    if p.is_file()
                    and p.suffix
                    in (
                        ".cimix",
                        ".cisum",
                        ".mix",
                        ".wfn",
                        ".toml",
                        ".nml",
                        ".parquet",
                        ".cifi",
                        ".cihyperfine",
                        ".off-diagonal",
                        ".isotope-shift",
                    )
                },
            )
            save(done, result)
            return result
        except BaseException as exc:
            save(path / "failure.json", {"error": repr(exc)})
            raise

    def launch_app(
        self,
        d: Path,
        app: str,
        text: str,
        cache: Path | None = None,
        mode: str = "sparse",
    ) -> tuple[str, Row]:
        serial = app == "isotope-line-shift"
        name = app if serial else app + "_mpi"
        (d / "relatom.toml").write_text(text)
        (d / (name + ".toml")).write_text(text)
        cmd = [] if serial else self.launch.copy()
        if not serial and self.a.probe:
            cmd.extend(["env", "LD_PRELOAD=" + str(self.work / "probe.so")])
        cmd.append(str(self.bin / name))
        paths = [d] + ([cache] if cache else [])
        peaks: Row = {}
        sample(paths, peaks)
        log = d / (name + ".log")
        meta: Row = {
            "command": cmd,
            "mounts": peaks,
            "node_start": os.uname().nodename,
            "session": self.session,
            "start_ns": time.time_ns(),
        }
        record = d / (name + ".json")
        memory_sample(meta)
        save(record, meta)
        env = dict(os.environ, RELATOM_CI_METRICS="1", RELATOM_CI_TRAVERSAL=mode)
        with log.open("wb") as f:
            start = time.monotonic()
            with subprocess.Popen(
                cmd,
                cwd=d,
                env=env,
                stdin=subprocess.DEVNULL,
                stdout=f,
                stderr=subprocess.STDOUT,
            ) as proc:
                try:
                    while True:
                        try:
                            proc.wait(timeout=self.a.sample)
                            break
                        except subprocess.TimeoutExpired:
                            sample(paths, peaks)
                            memory_sample(meta)
                except BaseException:
                    proc.terminate()
                    raise
                meta.update(exit=proc.returncode, seconds=time.monotonic() - start)
        sample(paths, peaks)
        output = log.read_text(errors="replace")
        reports = re.findall(
            r"A12_MPI pid=(\d+) op=(\w+) calls=(\d+) bytes=(\d+) ns=(\d+)", output
        )
        meta["transport"] = {
            op: {
                "calls": sum(int(r[2]) for r in reports if r[1] == op),
                "bytes": sum(int(r[3]) for r in reports if r[1] == op),
                "ns": sum(int(r[4]) for r in reports if r[1] == op),
            }
            for op in sorted({r[1] for r in reports})
        }
        meta["transport_processes"] = len({r[0] for r in reports})
        meta["transport_observed_all_ranks"] = (
            not serial and meta["transport_processes"] == self.ranks
        )
        save(record, meta)
        check(meta["exit"] == 0 and "Calculation Completed" in output, log)
        return output, meta

    def ci(
        self,
        label: str,
        case: str,
        isotope: int,
        ref: Row | None = None,
        parts: str = "off",
        source: Row | None = None,
        extra: str = "",
        mode: str = "sparse",
        cold: bool = False,
        wave: Path | None = None,
    ) -> Row:
        def run(d: Path) -> Row:
            install(d, case, isotope, wave)
            cache = None
            write = parts != "off" and source is None
            if write:
                cache = self.cache / (label + "-" + d.name)
                cache.mkdir()
            if source:
                cache = Path(source["cache"])
                if cold:
                    save(d / "evict.json", evict(cache))
            text = config(case, cache, parts, write, self.limit, extra)
            log, row = self.launch_app(d, "ci-solver", text, cache, mode)
            row["identity"] = matrix(d, self.ranks, True, ref is None)
            save(d / "identity.json", row["identity"])
            if ref:
                check(
                    row["identity"] == ref["identity"],
                    f"matrix/MIX/shift mismatch vs {ref['label']}",
                )
            row.update(metrics(d, log, self.ranks, mode))
            row["wall_outside_metrics_s"] = (
                row["seconds"] - row["critical_measured_ns"] / 1e9
            )
            if cache:
                check(
                    (cache / "CURRENT").is_file(),
                    "missing cache publication, check disk/budget in log",
                )
                row.update(cache=str(cache), catalog=sha(cache / "CURRENT"))
                entries = catalog(cache)
                row["cache_bytes"] = sum(v[1] for v in entries.values())
                expected = {
                    "radial": {"tables"},
                    "pairs": {"pairs"},
                    "all": {"tables", "pairs", "angular"},
                }[parts]
                check(
                    expected <= {k.split("/")[0] for k in entries}, "incomplete cache"
                )
                if write:
                    check("CI commit generation=" in log, "no publication")
                else:
                    if "tables" in expected:
                        check(row["restored"] == self.ranks, "incomplete radial reuse")
                    if (
                        "pairs" in expected
                        and "reuse_matrix" not in extra
                        and case != "reverse"
                    ):
                        check(row["counts"]["pairs"] > 0, "missing pair reuse")
                    if "angular" in expected:
                        check(
                            len(row["imports"]) == 3 and row["imports"][2] > 0,
                            "no Breit import",
                        )
                    check(row["catalog"] == source["catalog"], "read changed source")
            row.update(
                case=case,
                isotope=isotope,
                mode=mode,
                reference=ref["label"] if ref else None,
            )
            if ref and not self.a.keep and "save_matrix_source" not in extra:
                for p in d.rglob("*.restart"):
                    p.unlink()
            return row

        return self.step(label, run)
