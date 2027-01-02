"""Manual, isolated Plan 0038 acceptance on the two frozen Ni I cases. No scheduler submission."""

from __future__ import annotations

import argparse
import fcntl
import hashlib
import json
import math
import os
import re
import shlex
import shutil
import struct
import subprocess
import sys
import time
import tomllib
import traceback
from collections.abc import Callable
from pathlib import Path
from statistics import median
from typing import Any

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "scripts"))
from ci_cache_maintenance import inventory
from ci_capacity import measure
from compare_rci_runs import compare
from verify_rci_restart_matrix import RestartRecords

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
        with x.open("rb") as left, y.open("rb") as right:
            check(left.read(92) == right.read(92), f"restart header differs {x} vs {y}")
            left.seek(108)
            right.seek(108)
            check(
                hashlib.file_digest(left, "sha256").digest()
                == hashlib.file_digest(right, "sha256").digest(),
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


def verify_proof(shard: Path) -> None:
    proof = shard.with_suffix(".ci-proof").read_bytes()
    layout = proof[80:]
    check(
        proof[:8] == b"CI-INV01"
        and len(layout) == struct.unpack_from("<Q", proof, 40)[0],
        "receipt length",
    )
    check(hashlib.sha256(layout).digest() == proof[48:80], "receipt digest")
    with shard.open("rb") as stream:
        header = stream.read(184)
        check(
            proof[8:40] == hashlib.sha256(b"ANG-CSFS-proof-v1" + header).digest(),
            "receipt binding",
        )
        stream.seek(0)
        expected = bytearray(struct.pack("<Q", shard.stat().st_size))
        while chunk := stream.read(1 << 20):
            expected.extend(hashlib.sha256(chunk).digest())
    check(layout == expected, f"post-patch proof mismatch: {shard}")


def validate_catalog(root: Path) -> None:
    manifest = (root / "CURRENT").read_bytes()
    check(hashlib.sha256(manifest[32:]).digest() == manifest[:32], "catalog digest")
    inventory(root)
    for key, (name, size, signature) in json.loads(manifest[32:]).items():
        with (root / name).open("rb") as stream:
            head = stream.read(80)
            check(
                head[:8] == b"CI-INV02" and head[8:40].hex() == Path(key).stem,
                "page format",
            )
            length = struct.unpack_from("<Q", head, 40)[0]
            hashes = bytearray()
            while length:
                n = min(length, 256 * 1024)
                chunk = stream.read(n)
                check(len(chunk) == n, "truncated cache page")
                hashes.extend(hashlib.sha256(chunk).digest())
                length -= n
            check(
                stream.read() == hashes and stream.tell() == size, "page index mismatch"
            )
            check(hashlib.sha256(hashes).hexdigest() == signature, "page index digest")


def installed(folder: Path, ranks: int, mpi: bool) -> tuple[str, str, str]:
    """Hash the grid and all installed orbitals, plus separate 1s P/Q slices."""
    paths = files(folder)
    check(len(paths) == ranks, folder)
    hashes = set()
    for path in paths:
        with path.open("rb") as stream:
            header = stream.read(156)
            check(header[:8] == (b"RCI-MPI3" if mpi else b"RCI-SER3"), path)
            nw, nb = struct.unpack_from("<ii", header, 80)
            nuclear, _, radial = RestartRecords(path, stream).read_settings(
                nb, nw, check_finite=True
            )
            count = struct.unpack_from("<i", nuclear, 16)[0]
            points = struct.unpack_from("<i", nuclear, 20 + 8 * count)[0]
            start = 24 * (points + 11)
            tail = struct.unpack_from("<i", radial, start + 24)[0]
            start += 28
            split = start + 8 * tail
            hashes.add(
                (
                    hashlib.sha256(radial).hexdigest(),
                    hashlib.sha256(radial[start:split]).hexdigest(),
                    hashlib.sha256(radial[split : split + 8 * tail]).hexdigest(),
                )
            )
    check(len(hashes) == 1, f"inconsistent installed orbitals: {folder}")
    return hashes.pop()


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
        self.prefix = "test"
        self.input_text = ""
        if args.input:
            self.ref = args.input.resolve(strict=True)
            config = self.ref / ("ci-solver_mpi.toml" if mpi else "ci-solver.toml")
            self.input_text = config.read_text()
            table = tomllib.loads(self.input_text)
            self.prefix = table["conf"]
            check(
                re.fullmatch(r"[a-zA-Z0-9_-]+", self.prefix) is not None,
                "invalid input conf",
            )
            check(
                table.get("mpi_tmp", ".") == "."
                and set(table) <= {"conf", "mpi_tmp", "ci-solver"},
                "use a standalone local CI configuration",
            )
            settings = table["ci-solver"]
            check(
                not settings.get("restart")
                and not settings.get("zero_first")
                and not any(
                    k.startswith(
                        (
                            "shared_cache",
                            "angular_",
                            "reuse_matrix",
                            "save_matrix_source",
                        )
                    )
                    for k in settings
                ),
                "provide a cold full CI input",
            )
            self.wave = self.ref / (self.prefix + ".wfn")
            self.input_text, num = re.subn(
                r"(?m)^conf\s*=.*$", 'conf = "test"', self.input_text
            )
            check(num == 1, "expected one top-level conf")
            check(
                tomllib.loads(self.input_text + '\nshared_cache="off"')["ci-solver"][
                    "shared_cache"
                ]
                == "off",
                "ci-solver must be the last TOML table",
            )

    def folder(self, name: str, nucleus: str = "A") -> Path:
        d = self.root / name
        d.mkdir()
        for suffix in ("_desc.parquet", "_header.toml"):
            shutil.copyfile(self.ref / (self.prefix + suffix), d / ("test" + suffix))
        if (self.ref / (self.prefix + ".c")).exists():
            shutil.copyfile(self.ref / (self.prefix + ".c"), d / "test.c")
        (d / "nucleus.nml").write_text(
            edit_nucleus(
                (self.ref / "nucleus.nml").read_text(),
                "A" if nucleus == "target" else nucleus,
            )
        )
        if self.args.target_nucleus and nucleus == "target":
            shutil.copyfile(self.args.target_nucleus, d / "nucleus.nml")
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
        controls: dict[str, str] | None = None,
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
        text = (self.input_text or config.read_text()).rstrip() + "\n" + extra
        if d.name.startswith("freq-"):
            text, num = re.subn(
                r"(?m)^transverse_photon_frequency_scale\s*=.*$",
                "transverse_photon_frequency_scale = 0.5",
                text,
            )
            check(num == 1, "missing frequency control")
        (d / "relatom.toml").write_text(text)
        (d / (name + ".toml")).write_text(text)
        cmd = [*shlex.split(self.args.launcher), "-n", str(self.ranks)] if mpi else []
        env = dict(os.environ)
        env.pop("RELATOM_CI_ROW_COUNTS", None)
        if app in ("ci-solver", "spin-angular") and not diag:
            env["RELATOM_CI_METRICS"] = "1"
        env.update(controls or {})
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
        metrics = [
            json.loads(line.split("CI_METRIC ", 1)[1])
            for line in result.splitlines()
            if "CI_METRIC " in line
        ]
        if metrics:
            (d / "stages.json").write_text(json.dumps(metrics, indent=2))
        if not negative and app in ("ci-solver", "spin-angular") and not diag:
            ledger = [
                json.loads(line.split("CI_WORKSPACE ", 1)[1])
                for line in result.splitlines()
                if "CI_WORKSPACE " in line
            ]
            (d / "workspace.json").write_text(json.dumps(ledger, indent=2))
            check(
                len(ledger) == self.ranks
                and {x["rank"] for x in ledger} == set(range(self.ranks))
                and all(x["live"] == 0 and x["peak"] <= x["ceiling"] for x in ledger),
                f"workspace accounting {d}",
            )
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
        log = self.app(folder, "spin-angular", option)
        proof_stats = re.findall(
            r"CI_PROOF bytes=(\d+) observed=(\d+) reread=(\d+)", log
        )
        check(len(proof_stats) == self.ranks, "missing shard accounting")
        (folder / "proof-stats.json").write_text(json.dumps(proof_stats))
        for shard in folder.glob("*.spin-angular"):
            verify_proof(shard)
        check(
            sum(int(x[2]) for x in proof_stats) < sum(int(x[0]) for x in proof_stats),
            "full shard reread",
        )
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
            self.section("controls", lambda: self.extended(base, source))
            self.section("faults", lambda: self.faults(base))
            self.section("resources", lambda: self.resources(base, source))
            self.section("page-integrity", lambda: self.pages(base))
            self.section("legacy-read", lambda: self.legacy(base))
            self.section("frequency", self.frequency)
            self.section("probe-P", lambda: self.probe(base, 1))
            self.section("probe-Q", lambda: self.probe(base, 2))
            self.section("benchmark", lambda: self.benchmark(base))
            if self.args.workflows_root:
                self.section("archive", lambda: self.archive_check(base))
        if self.errors:
            raise RuntimeError(self.errors)

    def section(self, name: str, operation: Callable[[], None]) -> None:
        original = self.wave, self.cache
        status = "PASS"
        try:
            operation()
        except (
            ValueError,
            RuntimeError,
            OSError,
            subprocess.SubprocessError,
            struct.error,
            KeyError,
            IndexError,
        ) as exc:
            status = f"FAIL: {exc}"
            self.errors.append(f"{name}: {exc}")
            (self.root / f"{name}-failure.log").write_text(traceback.format_exc())
        finally:
            self.wave, self.cache = original
        with (self.root / "sections.jsonl").open("a") as stream:
            print(json.dumps({"section": name, "status": status}), file=stream)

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

    def davidson(self) -> None:
        expected = (
            "in memory"
            if self.args.solver_branch == "memory"
            else ("stored on disc" if self.mpi else "on disk")
        )
        ref, _ = self.ci("cold", OFF)
        for tag, settings in (
            ("repeat", OFF),
            ("save", self.configuration(None, "read_write", "all")),
            ("replay", self.configuration(None, "read", "all")),
        ):
            _, log = self.ci(tag, settings, ref)
            check(expected in log, f"missing {expected} branch in {tag}")
            if tag == "replay":
                check(
                    "CI verified pairs " in log and "CI verified tables " in log,
                    "no replay",
                )

    def faults(self, base: Path) -> None:
        old = self.cache
        self.cache = self.root / "too-small"
        self.ci(
            "too-small",
            self.configuration(None, "read_write", "all", 4096 * self.ranks),
            base,
        )
        check(not (self.cache / "CURRENT").exists(), "partial publication")
        self.cache = self.root / "busy"
        (self.cache / "pairs").mkdir(parents=True)
        held = next(old.glob("pairs/*.lock"))
        with (self.cache / "pairs" / held.name).open("wb") as lock:
            fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
            self.ci(
                "busy-writer", self.configuration(None, "read_write", "pairs"), base
            )
            check(
                not (self.cache / "CURRENT").exists(),
                "contended rank published a partial set",
            )
        self.ci("retry-writer", self.configuration(None, "read_write", "pairs"), base)
        check((self.cache / "CURRENT").is_file(), "writer retry did not publish")
        fake = self.cache / "stage" / ("a" * 64 + ".0.part")
        fake.write_bytes(b"abandoned")
        with (self.cache / ".lease").open("rb") as reader:
            fcntl.flock(reader, fcntl.LOCK_SH)
            try:
                inventory(self.cache, True)
            except BlockingIOError:
                pass
            else:
                raise ValueError("maintenance ignored active reader")
        check(fake.is_file(), "active reader lost a file")
        foreign = self.cache / "unrelated"
        foreign.write_bytes(b"preserve")
        report = inventory(self.cache, True)
        check(
            not fake.exists() and foreign.read_bytes() == b"preserve", "unsafe cleanup"
        )
        (self.root / "cleanup.json").write_text(json.dumps(report, indent=2))
        self.ci("after-prune", self.configuration(None, "read", "pairs"), base)
        partial = shutil.copytree(self.cache, self.root / "partial")
        next(partial.glob("pairs/*.bin")).unlink()
        self.cache = partial
        _, log = self.ci(
            "partial-batch", self.configuration(None, "read", "pairs"), base
        )
        check("CI verified pairs" not in log, "partial batch admitted")
        self.cache = old
        before = (old / "CURRENT").read_bytes()
        self.ci(
            "over-limit", self.configuration(None, "read_write", "radial", 4096), base
        )
        check((old / "CURRENT").read_bytes() == before, "changed prior generation")
        damaged = self.root / "truncated-catalog-cache"
        shutil.copytree(old, damaged)
        (damaged / "CURRENT").write_bytes(before[:-1])
        self.cache = damaged
        _, log = self.ci("bad-catalog", self.configuration(None, "read", "all"), base)
        check(
            "CI verified " not in log and "bad catalog digest" in log,
            "catalog rejection not confirmed",
        )
        self.cache = old

    def resources(self, base: Path, source: Path) -> None:
        for name, controls in (
            ("no-memory", {"RELATOM_CI_BUFFER_BYTES": "0"}),
            ("disk-guard", {"RELATOM_CI_DISK_RESERVE_BYTES": str(2**63 - 1)}),
            ("limited", {"RELATOM_CI_BUFFER_BYTES": str(16 << 20)}),
        ):
            self.cache = self.root / (name + "-cache")
            folder = self.folder(name)
            log = self.app(
                folder,
                "ci-solver",
                self.configuration(None, "read_write", "radial"),
                controls=controls,
            )
            compare_ci(base, folder, folder / "comparison.json")
            ledger = json.loads((folder / "workspace.json").read_text())
            if name == "limited":
                check(
                    (self.cache / "CURRENT").exists()
                    and all(0 < x["peak"] <= 16 << 20 for x in ledger),
                    "bounded publication",
                )
                limited = self.folder("limited-replay")
                result = self.app(
                    limited,
                    "ci-solver",
                    self.configuration(None, "read", "radial"),
                    controls=controls,
                )
                compare_ci(base, limited, limited / "comparison.json")
                check(
                    result.count("CI radial Slater/Breit1/Breit2 hits T T T")
                    == self.ranks,
                    "bounded table restore",
                )
            else:
                check(not (self.cache / "CURRENT").exists(), "unsafe publication")
                if name == "no-memory":
                    check(
                        all(x["refusals"] > 0 and x["peak"] == 0 for x in ledger),
                        "budget refusal not exercised",
                    )
                else:
                    check("CI disk budget" in log, "missing reservation refusal")
        self.cache = self.root / "persistent"
        folder = self.folder("sliced-import")
        log = self.app(
            folder,
            "ci-solver",
            self.configuration(source),
            controls={"RELATOM_CI_WINDOW_TERMS": "4096"},
        )
        compare_ci(base, folder, folder / "comparison.json")
        stages = json.loads((folder / "stages.json").read_text())
        if self.ranks <= 2:
            check(
                sum(x["window_slices"] for x in stages) > 0,
                "missing window segmentation",
            )
        check("index=true" in log, "sliced import has no order evidence")

    def legacy(self, base: Path) -> None:
        # Encode authenticated INV01 objects with the current dependency
        # keys. No object from a different executable is authorized.
        source = self.cache
        self.cache = self.root / "legacy-inv01"
        self.cache.mkdir()
        (self.cache / ".lease").touch()
        manifest = (source / "CURRENT").read_bytes()
        check(
            hashlib.sha256(manifest[32:]).digest() == manifest[:32], "untrusted catalog"
        )
        entries = json.loads(manifest[32:])
        keep = {}
        for key, (name, _, _) in entries.items():
            if not key.startswith(("tables/", "pairs/")):
                continue
            data = (source / name).read_bytes()
            length = struct.unpack_from("<Q", data, 40)[0]
            digest = hashlib.sha256(data[80 : 80 + length]).digest()
            path = self.cache / name
            path.parent.mkdir(exist_ok=True)
            path.write_bytes(b"CI-INV01" + data[8:48] + digest + data[80 : 80 + length])
            keep[key] = [name, 80 + length, digest.hex()]
        payload = json.dumps(keep, sort_keys=True).encode()
        (self.cache / "CURRENT").write_bytes(hashlib.sha256(payload).digest() + payload)
        _, log = self.ci("legacy-replay", self.configuration(None, "read", "all"), base)
        check(
            log.count("CI verified pairs ") == self.ranks
            and log.count("CI radial Slater/Breit1/Breit2 hits T T T") == self.ranks,
            "INV01 fallback did not restore the original tables",
        )

    def pages(self, base: Path) -> None:
        validate_catalog(self.cache)
        # A valid directory with a damaged, subsequently consumed page must
        # fail before publishing. Corrupt only a private copy.
        original = self.cache
        self.cache = self.root / "damaged-page-cache"
        shutil.copytree(original, self.cache)
        victim = max(self.cache.glob("angular/*.bin"), key=lambda f: f.stat().st_size)
        with victim.open("r+b") as f:
            header = f.read(80)
            length = struct.unpack_from("<Q", header, 40)[0]
            check(
                header[:8] == b"CI-INV02" and length > 8,
                "expected paged angular payload",
            )
            f.seek(80 + min(length - 1, 262144 + 7))
            old = f.read(1)
            f.seek(-1, 1)
            f.write(bytes([old[0] ^ 1]))
        folder = self.folder("reject-page")
        log = self.app(
            folder,
            "ci-solver",
            self.configuration(None, "read", "angular"),
            negative=length > 262144,
        )
        check("changed cache page" in log, "missing page failure evidence")
        if length > 262144:
            check(not (folder / "test.cimix").exists(), "damaged page published MIX")
        else:
            compare_ci(base, folder, folder / "comparison.json")
        self.cache = original
        self.ci(
            "after-page-rejection", self.configuration(None, "read", "angular"), base
        )

    def frequency(self) -> None:
        ref, _ = self.ci("freq-cold", OFF)
        _, log = self.ci("freq-reuse", self.configuration(None, "read", "radial"), ref)
        check(
            len(re.findall(r"CI radial Slater/Breit1/Breit2 hits +T +F +F", log))
            == self.ranks,
            "frequency invalidation",
        )

    def probe(self, base: Path, component: int) -> None:
        original = self.wave.read_bytes()
        sig, n, width, principal, kappa, points = struct.unpack_from("<8s5i", original)
        check(
            sig == b"RAD--WFN"
            and (principal, kappa) == (1, -1)
            and 4 <= points <= width,
            "invalid first orbital",
        )
        reference = installed(base, self.ranks, self.mpi)
        label = "PQ"[component - 1]
        evidence: list[dict[str, Any]] = []
        for j, (delta, bit) in enumerate(((0, 0), (1, 0), (-1, 0), (0, 5))):
            node = points // 2 + delta
            offset = 16 + 32 * n + 8 * (component * width + node)
            raw = bytearray(original)
            raw[offset] ^= 1 << bit
            tag = (
                f"bit-{component}"
                if j == 0
                else f"bit-{component}-node-{node + 1}-{bit}"
            )
            self.wave = self.root / (tag + ".wfn")
            self.wave.write_bytes(raw)
            ref, _ = self.ci(tag + "-cold", OFF)
            current = installed(ref, self.ranks, self.mpi)
            trial, log = self.ci(
                tag + "-reuse", self.configuration(None, "read", "radial"), ref
            )
            check(
                current == installed(trial, self.ranks, self.mpi),
                "installed WFN differs between runs",
            )
            hits = log.count("CI verified tables ")
            changed = current != reference
            effective = current[component] != reference[component]
            evidence.append(
                {
                    "case": tag,
                    "node": node + 1,
                    "byte": offset,
                    "bit": bit,
                    "reference": reference,
                    "installed": current,
                    "changed": changed,
                    "component_changed": effective,
                    "verified_tables": hits,
                }
            )
            (self.root / f"probe-{label}.json").write_text(
                json.dumps(evidence, indent=2)
            )
            if changed:
                check(
                    hits == 0
                    and log.count("CI radial Slater/Breit1/Breit2 hits F F F")
                    == self.ranks,
                    f"changed installed {label} admitted",
                )
            else:
                check(
                    log.count("CI radial Slater/Breit1/Breit2 hits T T T")
                    == self.ranks,
                    "unchanged installed orbitals unexpectedly missed",
                )
            if effective:
                return
        raise ValueError(f"no effective {label} change in any probe")

    def archive_check(self, base: Path) -> None:
        helper = (
            self.args.workflows_root / "relatom_script_generator/ci_generation.py"
        ).resolve(strict=True)
        work = self.root / "in-place"
        work.mkdir()

        def call(action: str, success: bool = True) -> None:
            with (work / "archive.log").open("ab") as stream:
                proc = subprocess.run(
                    [sys.executable, str(helper), action, "test", "run"],
                    cwd=work,
                    stdout=stream,
                    stderr=subprocess.STDOUT,
                    timeout=self.args.timeout,
                    check=False,
                )
            check((proc.returncode == 0) == success, work / "archive.log")

        call("check")
        for source in (base, self.root / "D-reuse", base):
            call("check")
            for name in (
                "test.wfn",
                "test.cimix",
                "test.cisum",
                "test_desc.parquet",
                "test_header.toml",
                "nucleus.nml",
                "relatom.toml",
            ):
                shutil.copyfile(source / name, work / name)
            call("save")
        call("check")
        check(
            len(list((work / "ci-generations/test").glob("*/manifest.json"))) == 3,
            "missing archived generation",
        )
        (work / "test.cimix").write_bytes(b"unexpected replacement")
        call("check", False)

    def benchmark(self, base: Path) -> None:
        # Each first write gets an independent, empty root. All strategies
        # share identical target settings; comparison time is excluded.
        target = (
            "target" if self.args.target_nucleus else ("A" if self.args.input else "D")
        )
        other, _ = self.ci("benchmark-target", OFF, nucleus=target)
        previous = self.cache
        strategies = ["radial", "pairs", "all"]
        samples: dict[str, list[float]] = {}
        runs = []
        for cycle in range(self.args.repeats):
            kinds = ["cold", *strategies]
            kinds = kinds[cycle % 4 :] + kinds[: cycle % 4]
            for phase in ("first", "replay"):
                for kind in kinds if phase == "first" else reversed(kinds):
                    self.cache = self.root / f"snapshot-{cycle}-{kind}"
                    policy = "read_write" if phase == "first" else "read"
                    settings = (
                        OFF
                        if kind == "cold"
                        else self.configuration(
                            None, policy, kind, self.args.cache_bytes
                        )
                    )
                    name = f"timed-{cycle}-{phase}-{kind}"
                    folder, log = self.ci(
                        name,
                        settings,
                        base if phase == "first" else other,
                        "A" if phase == "first" else target,
                    )
                    seconds = next(
                        v[0] for k, v in self.times.items() if k.startswith(name + "/")
                    )
                    stages = json.loads((folder / "stages.json").read_text())
                    check(
                        {x["rank"] for x in stages if x["stage"] == "assembly"}
                        == set(range(self.ranks)),
                        "incomplete assembly metrics",
                    )
                    item = {
                        "run": name,
                        "seconds": seconds,
                        "bytes": sum(
                            p.stat().st_size
                            for p in self.cache.rglob("*")
                            if p.is_file()
                        ),
                        "peak_kib": max(x["rss_peak_kib"] for x in stages),
                        "stages": {
                            key: sum(x[key] for x in stages)
                            for key in (
                                "cpu_ns",
                                "logical_read",
                                "logical_write",
                                "device_read",
                                "device_write",
                                "ranges",
                                "checked_bytes",
                                "skipped_bytes",
                                "decoded",
                            )
                        },
                        "work": [
                            line
                            for line in log.splitlines()
                            if "CI_WORK" in line
                            or "CI added" in line
                            or "CI import" in line
                        ],
                    }
                    runs.append(item)
                    (self.root / "trials.json").write_text(json.dumps(runs, indent=2))
                    if kind != "cold":
                        if phase == "first":
                            check(
                                "CI commit generation=" in log,
                                f"{name}: missing commit or insufficient --cache-bytes",
                            )
                        else:
                            for group in (
                                ["tables", "pairs", "angular"]
                                if kind == "all"
                                else ["tables" if kind == "radial" else kind]
                            ):
                                check(
                                    f"CI verified {group} " in log,
                                    f"{name}: missing {group} hit",
                                )
                    samples.setdefault(phase + "-" + kind, []).append(seconds)
        self.cache = previous
        med = {k: median(v) for k, v in samples.items()}
        summary: dict[str, Any] = {
            k: {"median_s": med[k], "range": [min(v), max(v)], "samples": v}
            for k, v in samples.items()
        }
        for kind in strategies:
            extra = med["first-" + kind] - med["first-cold"]
            saved = med["replay-cold"] - med["replay-" + kind]
            summary[kind] = {
                "first_extra_s": extra,
                "saved_per_target_s": saved,
                "replay_ratio": med["replay-" + kind] / med["replay-cold"],
                "strict_break_even_total": max(2, math.floor(extra / saved) + 2)
                if saved > 0
                else None,
            }
        (self.root / "timing.json").write_text(json.dumps(summary, indent=2))


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--bin", type=Path, required=True)
    ap.add_argument("--reference", type=Path, required=True)
    ap.add_argument("--output", type=Path, required=True)
    ap.add_argument("--mode", choices=("serial", "mpi", "both"), default="both")
    ap.add_argument(
        "--cases", nargs="+", choices=("53", "1042"), default=["53", "1042"]
    )
    ap.add_argument("--solver-branch", choices=("memory", "disk"))
    ap.add_argument("--workflows-root", type=Path)
    ap.add_argument("--input", type=Path, help="external CI benchmark directory")
    ap.add_argument("--target-nucleus", type=Path)
    ap.add_argument("--cache-bytes", type=int, default=LIMIT)
    ap.add_argument("--ranks", type=int, default=int(os.getenv("SLURM_NTASKS", "2")))
    ap.add_argument(
        "--threads", type=int, default=int(os.getenv("SLURM_CPUS_PER_TASK", "1"))
    )
    ap.add_argument(
        "--launcher", default="srun" if os.getenv("SLURM_JOB_ID") else "mpiexec"
    )
    ap.add_argument("--timeout", type=int, default=600)
    ap.add_argument("--repeats", type=int, default=3)
    ap.add_argument("--extended", action="store_true")
    ap.add_argument("--n3", action=argparse.BooleanOptionalAction, default=True)
    args = ap.parse_args()
    if args.workflows_root and (args.input or not args.extended):
        ap.error("--workflows-root requires the built-in --extended suite")
    for name in ("bin", "output", "reference"):
        setattr(args, name, getattr(args, name).resolve())
    check(
        min(args.ranks, args.threads, args.timeout, args.repeats) > 0,
        "positive counts required",
    )
    check(
        args.input is not None
        or args.mode == "serial"
        or args.ranks <= min(map(int, args.cases))
        and args.ranks <= 81,
        "too many ranks for block",
    )
    args.output.mkdir(parents=True, exist_ok=False)
    for k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
        os.environ[k] = str(args.threads)
    result: dict[str, Any] = {}
    if args.target_nucleus and not args.input:
        ap.error("--target-nucleus requires --input")
    if not 0 < args.cache_bytes < 2**63:
        ap.error("invalid cache budget")
    for n in ["external"] if args.input else args.cases:
        for parallel in [False, True] if args.mode == "both" else [args.mode == "mpi"]:
            for scf in [False] if args.input or args.solver_branch else [False, True]:
                cell = Run(args, n, parallel, scf)
                label = f"{n}/{cell.mode}"
                try:
                    if args.solver_branch:
                        cell.davidson()
                    elif args.input:
                        base, _ = cell.ci("reference", OFF)
                        cell.benchmark(base)
                    else:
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
