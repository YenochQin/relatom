"""Manual, isolated A7 acceptance on the two frozen Ni I cases. No scheduler submission."""

from __future__ import annotations

import argparse
import json
import os
import re
import shlex
import shutil
import struct
import subprocess
import sys
import time
from pathlib import Path
from statistics import median
from typing import Any

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "scripts"))
from ci_capacity import measure
from compare_rci_runs import compare

PROPERTIES = (
    "test.cihyperfine",
    "test.cihyperfine.off-diagonal",
    "test.ci.isotope-shift",
    "test.test.cifi",
)
OFF = 'angular_source = "off"\nshared_cache = "off"\n'
LIMIT = 256 * 1024 * 1024


def check(condition: bool, context: object) -> None:
    if not condition:
        raise ValueError(str(context))


def files(folder: Path) -> list[Path]:
    return sorted(folder.rglob("*.restart"))


def same(a: Path, b: Path, names: tuple[str, ...]) -> None:
    for name in names:
        check(
            (a / name).read_bytes() == (b / name).read_bytes(),
            f"{name} differs: {a} vs {b}",
        )


def compare_ci(a: Path, b: Path, report: Path) -> None:
    comparison = compare(
        a / "test.cimix",
        b / "test.cimix",
        files(a),
        files(b),
        batch=2,
        shifts=[a / "test.cisum", b / "test.cisum"],
    )
    report.write_text(json.dumps(comparison, indent=2, allow_nan=False))
    check(comparison["bitwise_equal"], report)
    same(a, b, ("test.cimix",))
    for x, y in zip(files(a), files(b), strict=True):
        left, right = x.read_bytes(), y.read_bytes()
        check(
            left[:92] == right[:92] and left[108:] == right[108:],
            f"restart differs {x} vs {y}",
        )


def edit_nucleus(text: str, variant: str) -> str:
    changes = {
        "A": {},
        "B": {"nuclear_mass_u": "60.0"},
        "C": {"fermi_half_density_radius_fm": "4.20"},
        "D": {"nuclear_mass_u": "60.0", "fermi_half_density_radius_fm": "4.20"},
        "moment": {"nuclear_magnetic_dipole_moment": "1.1"},
    }
    for key, value in changes[variant].items():
        text, k = re.subn(
            r"(?m)^(\s*" + key + r"\s*=\s*)[^,\s]+", r"\g<1>" + value, text
        )
        check(k == 1, key)
    return text


class Run:
    def __init__(self, args: argparse.Namespace, n: str, mpi: bool, scf: bool) -> None:
        self.args = args
        self.n = n
        self.mpi = mpi
        self.scf = scf
        self.ranks = args.ranks if mpi else 1
        self.mode = ("mpi" if mpi else "") + ("scf" if scf else "" if mpi else "fixed")
        self.ref = Path(args.reference) / n / self.mode
        self.root = Path(args.output) / n / self.mode
        self.root.mkdir(parents=True)
        self.cache = self.root / "persistent"
        self.times: dict[str, list[float]] = {}
        self.errors: list[str] = []
        self.wave = self.ref / "test.wfn"

    def folder(self, name: str, nucleus: str = "A") -> Path:
        d = self.root / name
        d.mkdir()
        for f in ("test_desc.parquet", "test_header.toml", "test.c"):
            shutil.copyfile(self.ref / f, d / f)
        (d / "nucleus.nml").write_text(
            edit_nucleus((self.ref / "nucleus.nml").read_text(), nucleus)
        )
        shutil.copyfile(self.wave, d / "test.wfn")
        return d

    def app(
        self,
        d: Path,
        app: str,
        extra: str = "",
        *,
        diag: bool = False,
        negative: bool = False,
    ) -> str:
        mpi = self.mpi and app != "isotope-line-shift"
        name = app + ("_mpi" if mpi else "")
        exe = (
            self.args.bin
            / ("diagnostics" if diag else "")
            / (name + ("_diag" if diag else ""))
        )
        config = self.ref / (name + ".toml")
        if not config.exists():
            config = (
                self.args.reference
                / self.n
                / ("mpiscf" if mpi else "scf")
                / (name + ".toml")
            )
        text = config.read_text().rstrip() + "\n" + extra
        (d / "relatom.toml").write_text(text)
        (d / (name + ".toml")).write_text(text)
        cmd = [*shlex.split(self.args.launcher), "-n", str(self.ranks)] if mpi else []
        env = dict(os.environ)
        env.pop("RELATOM_CI_ROW_COUNTS", None)
        if diag:
            env["RELATOM_CI_ROW_COUNTS"] = "1"
        log = d / (name + ".log")
        print(f"{self.n} {self.mode} {d.name} {exe.name}", flush=True)
        start = time.perf_counter()
        with log.open("wb") as out:
            status = subprocess.run(
                [*cmd, str(exe)],
                cwd=d,
                env=env,
                stdin=subprocess.DEVNULL,
                stdout=out,
                stderr=subprocess.STDOUT,
                timeout=self.args.timeout,
                check=False,
            )
        elapsed = time.perf_counter() - start
        self.times.setdefault(d.name + "/" + name, []).append(elapsed)
        result = log.read_text(errors="replace")
        if negative:
            check(
                status.returncode != 0
                and "Calculation Completed" not in result
                and not files(d),
                log,
            )
        else:
            check(status.returncode == 0 and "Calculation Completed" in result, log)
        return result

    def properties(self, d: Path) -> None:
        for app in ("hyperfine", "isotope", "isotope-line-shift"):
            self.app(d, app)

    def configuration(
        self,
        source: Path | None = None,
        policy: str = "off",
        parts: str = "pairs",
        limit: int = LIMIT,
    ) -> str:
        text = (
            'angular_source = "off"\n'
            if source is None
            else 'angular_source = "explicit"\nangular_source_path = '
            + json.dumps(str(source))
            + "\n"
        )
        text += f'shared_cache = "{policy}"\n'
        if policy != "off":
            text += f'shared_cache_parts = "{parts}"\n'
        if policy == "read_write":
            text += f"shared_cache_max_bytes = {limit}\n"
        if source or policy != "off":
            text += "shared_cache_root = " + json.dumps(str(self.cache)) + "\n"
        return text

    def ci(
        self,
        name: str,
        settings: str,
        ref: Path | None = None,
        nucleus: str = "A",
        *,
        diag: bool = False,
    ) -> tuple[Path, str]:
        d = self.folder(name, nucleus)
        log = self.app(d, "ci-solver", settings, diag=diag)
        if ref:
            compare_ci(ref, d, d / "comparison.json")
        return d, log

    def source(self, ordered: bool) -> Path:
        folder = self.folder("indexed" if ordered else "plain")
        option = (
            (
                "write_ci_order = true\nshared_cache_root = "
                + json.dumps(str(self.cache))
                + f"\nshared_cache_max_bytes = {LIMIT}\n"
            )
            if ordered
            else ""
        )
        self.app(folder, "spin-angular", option)
        check(
            len(list(folder.glob("*.ci-proof"))) == self.ranks, "missing angular proof"
        )
        return folder

    def scf_chain(self, d: Path) -> None:
        shutil.copyfile(self.ref / "test.initial.wfn", d / "test.initial.wfn")
        (d / "test.wfn").unlink()
        log = self.app(d, "mcdhf")
        check("SCF stop reason=both" in log, "SCF did not reach both")
        self.wave = d / "test.wfn"

    def cell(self) -> None:
        plain = self.source(False)
        source = self.source(True)
        if self.scf:
            self.scf_chain(plain)
            self.scf_chain(source)
            same(plain, source, ("test.wfn", "test.mix"))
        base, log = self.ci("cold-1", OFF)
        check("CI import rank=" not in log, "cold run accessed a source")
        self.ci("cold-2", OFF, base)
        self.properties(base)
        if self.args.n3 and (not self.mpi or self.ranks == 2):
            try:
                compare_ci(self.ref, base, base / "n3.json")
                if self.scf:
                    same(self.ref, source, ("test.wfn", "test.mix"))
                if self.mode != "mpi":
                    same(self.ref, base, PROPERTIES)
            except (
                ValueError,
                RuntimeError,
                OSError,
                subprocess.SubprocessError,
                struct.error,
            ) as e:
                self.errors.append(f"N3: {e}")
        diag, log = self.ci("counts", OFF, base, diag=True)
        logs = []
        for rank in range(self.ranks):
            f = diag / f"rank-{rank}.rows"
            f.write_text(
                "".join(
                    line + "\n"
                    for line in log.splitlines()
                    if line.startswith(("CI_ROW_V1 ", "CI_BLOCK_V1 "))
                    and line.split()[2] == str(rank)
                )
            )
            logs.append(f)
        summary = measure(diag / "test.cimix", files(diag), logs)
        (diag / "capacity.json").write_text(json.dumps(summary, indent=2))
        for label, d in [("plain", plain), ("indexed", source)]:
            target, log = self.ci("import-" + label, self.configuration(d), base)
            check(log.count("CI import rank=") == self.ranks, "missing import counters")
            matches = re.findall(r" T=(\d+) V=(\d+) Breit=(\d+)", log)
            check(len(matches) == self.ranks, "missing channel evidence")
            actual = [sum(map(int, items)) for items in zip(*matches, strict=True)]
            expected = [406, 30506, 0] if self.n == "53" else [0, 175107, 0]
            if label == "plain":
                expected[1] = 0
            check(actual == expected, (actual, expected))
            if label == "indexed":
                self.properties(target)
                same(base, target, PROPERTIES)
        self.ci("save", self.configuration(None, "read_write", "all"), base)
        check(
            len(list(self.cache.glob("pairs/*.bin"))) == self.ranks,
            "missing sealed pair files",
        )
        for parts in ("pairs", "angular", "radial", "all"):
            _, log = self.ci(
                "replay-" + parts, self.configuration(None, "read", parts), base
            )
            for item in (
                ("pairs", "angular", "tables")
                if parts == "all"
                else (("tables" if parts == "radial" else parts),)
            ):
                check(f"CI verified {item} " in log, f"missing hit for {item}")
            if parts == "radial":
                check(
                    len(
                        re.findall(r"CI radial Slater/Breit1/Breit2 hits +T +T +T", log)
                    )
                    == self.ranks,
                    log[-1500:],
                )
        if self.args.extended:
            self.extended(base, source)
        if self.errors:
            raise RuntimeError(self.errors)

    def extended(self, base: Path, source: Path) -> None:
        for isotope in ("B", "C", "D", "moment"):
            ref, _ = self.ci(isotope + "-cold", OFF, nucleus=isotope)
            trial, log = self.ci(
                isotope + "-reuse",
                self.configuration(source, "read", "all"),
                ref,
                isotope,
            )
            check(
                "CI verified pairs " in log and "CI verified tables " in log,
                log[-1300:],
            )
            self.properties(ref)
            self.properties(trial)
            same(ref, trial, PROPERTIES)
        self.ci("return-A", self.configuration(None, "read", "pairs"), base)
        # Verify bounded auto-discovery, including an alias of the same root.
        automatic = self.folder("auto")

        def copy_set(src: Path, dst: Path) -> None:
            dst.mkdir(exist_ok=True)
            for f in src.iterdir():
                if f.name.endswith((".spin-angular", ".ci-proof")):
                    shutil.copyfile(f, dst / f.name)

        settings = (
            'angular_source = "auto"\nshared_cache = "off"\nshared_cache_root = '
            + json.dumps(str(self.cache))
            + "\n"
        )
        copy_set(source, automatic / "mpi_tmp" if self.mpi else automatic)
        log = self.app(automatic, "ci-solver", settings)
        check("CI angular candidate" in log, "auto source not selected")
        compare_ci(base, automatic, automatic / "comparison.json")
        if self.mpi:
            conflict = self.folder("conflicting-roots")
            copy_set(self.root / "plain", conflict)
            copy_set(source, conflict / "mpi_tmp")
            self.app(conflict, "ci-solver", settings, negative=True)
            alias = self.folder("alias")
            copy_set(source, alias)
            (alias / "mpi_tmp").symlink_to(".", target_is_directory=True)
            self.app(alias, "ci-solver", settings)
            compare_ci(base, alias, alias / "comparison.json")
        # A missing index must not disqualify a complete, verified scalar shard.
        main_only = self.root / "main-only"
        copy_set(source, main_only)
        plain = self.configuration(main_only).replace(
            json.dumps(str(self.cache)), json.dumps(str(self.root / "missing-index"))
        )
        _, log = self.ci("order-gap", plain, base)
        check("index=false" in log, "order gap did not fall back to scalar coverage")
        for variant in ("missing", "corrupt", "old"):
            broken = self.root / ("angular-" + variant)
            broken.mkdir()
            for p in source.iterdir():
                if p.name.endswith((".spin-angular", ".ci-proof")):
                    shutil.copyfile(p, broken / p.name)
            shard = next(broken.glob("*.spin-angular"))
            if variant == "missing":
                shard.unlink()
            else:
                with shard.open("r+b") as f:
                    f.seek(180 if variant == "old" else 500)
                    byte = f.read(1)
                    f.seek(-1, 1)
                    f.write(bytes([byte[0] ^ 1]))
            self.app(
                self.folder("reject-" + variant),
                "ci-solver",
                self.configuration(broken),
                negative=True,
            )
        # A corrupted optional file must never turn a fallback into a claimed hit.
        damaged = self.root / "damaged-cache"
        shutil.copytree(self.cache, damaged)
        victim = next(damaged.glob("pairs/*.bin"))
        with victim.open("r+b") as f:
            f.seek(-1, 2)
            byte = f.read(1)
            f.seek(-1, 2)
            f.write(bytes([byte[0] ^ 1]))
        original = self.cache
        self.cache = damaged
        _, report = self.ci(
            "pair-checksum", self.configuration(None, "read", "pairs"), base
        )
        check("CI rejected" in report, "cache mutation not detected")
        self.cache = original
        old = self.cache
        self.cache = self.root / "no-budget"
        self.ci("no-write", self.configuration(None, "read_write", limit=0), base)
        check(not list(self.cache.rglob("*.bin")), "write without budget")
        self.cache = old
        for cycle in range(self.args.repeats):
            for kind in ("cold", "pairs") if cycle % 2 == 0 else ("pairs", "cold"):
                self.ci(
                    f"timed-{cycle}-{kind}",
                    OFF
                    if kind == "cold"
                    else self.configuration(None, "read", "pairs"),
                    base,
                )
        samples = {}
        for kind in ("cold", "pairs"):
            values = [
                times[0]
                for key, times in self.times.items()
                if key.startswith("timed-") and ("-" + kind + "/") in key
            ]
            samples[kind] = {
                "range": [min(values), max(values)],
                "median_s": median(values),
                "samples": values,
            }
        (self.root / "timing.json").write_text(json.dumps(samples, indent=2))


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--bin", type=Path, required=True)
    ap.add_argument("--reference", type=Path, required=True)
    ap.add_argument("--output", type=Path, required=True)
    ap.add_argument("--mode", choices=("serial", "mpi", "both"), default="both")
    ap.add_argument(
        "--cases", nargs="+", choices=("53", "1042"), default=["53", "1042"]
    )
    ap.add_argument("--ranks", type=int, default=2)
    ap.add_argument("--threads", type=int, default=1)
    ap.add_argument("--launcher", default="mpiexec")
    ap.add_argument("--timeout", type=int, default=600)
    ap.add_argument("--repeats", type=int, default=3)
    ap.add_argument("--extended", action="store_true")
    ap.add_argument("--n3", action=argparse.BooleanOptionalAction, default=True)
    args = ap.parse_args()
    for name in ("bin", "output", "reference"):
        setattr(args, name, getattr(args, name).resolve())
    check(
        min(args.ranks, args.threads, args.timeout, args.repeats) > 0,
        "positive counts required",
    )
    check(
        args.mode == "serial"
        or args.ranks <= min(map(int, args.cases))
        and args.ranks <= 81,
        "too many ranks for block",
    )
    args.output.mkdir(parents=True, exist_ok=False)
    for k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
        os.environ[k] = str(args.threads)
    result: dict[str, Any] = {}
    for n in args.cases:
        for parallel in [False, True] if args.mode == "both" else [args.mode == "mpi"]:
            for scf in [False, True]:
                cell = Run(args, n, parallel, scf)
                label = f"{n}/{cell.mode}"
                try:
                    cell.cell()
                    result[label] = "PASS"
                except (
                    ValueError,
                    RuntimeError,
                    OSError,
                    subprocess.SubprocessError,
                    struct.error,
                ) as exc:
                    result[label] = f"FAIL: {exc}"
                    print(label, result[label], file=sys.stderr)
                (cell.root / "wall.json").write_text(json.dumps(cell.times, indent=2))
                (args.output / "summary.json").write_text(json.dumps(result, indent=2))
    if not all(status == "PASS" for status in result.values()):
        raise SystemExit(1)


if __name__ == "__main__":
    main()
