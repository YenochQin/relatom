"""Directed, single-J CI overlap tests. All fixtures live under the selected work root."""

from __future__ import annotations

import argparse
import hashlib
import json
import os
import re
import shutil
import struct
import subprocess
import sys
import traceback
from contextlib import ExitStack
from pathlib import Path
from statistics import median
from typing import Any

from accept_reuse import (
    LIMIT,
    OFF,
    PROPERTIES,
    Run,
    check,
    compare_ci,
    files,
    same,
    validate_catalog,
    verify_proof,
)
from compare_rci_runs import Mix, shards

SCRIPTS = Path(__file__).resolve().parents[2] / "scripts"


def stats(log: str, prefix: str, ranks: int) -> dict[str, int]:
    rows = [
        dict(re.findall(r"(\w+)=(\d+)", line.split(prefix, 1)[1]))
        for line in log.splitlines()
        if prefix in line
    ]
    check(
        len(rows) == ranks and {int(r["rank"]) for r in rows} == set(range(ranks)),
        prefix,
    )
    return {
        k: sum(int(r[k]) for r in rows) for k in rows[0] if k not in ("rank", "block")
    }


def stored_columns(source: Path) -> set[tuple[int, int]]:
    result = set()
    with ExitStack() as stack:
        mix = Mix(source / "test.cimix", stack)
        group = shards(files(source), mix, stack)
        n = mix.blocks[0].rows
        for r, part in enumerate(group):
            part.begin(0, n)
            for i in range(r + 1, n + 1, len(group)):
                columns, _, _ = part.read_matrix_row(i)
                result.update((i, int(j)) for j in columns)
    return result


class Overlap(Run):
    def command(self, folder: Path, cmd: list[str], name: str) -> None:
        with (folder / f"{name}.log").open("wb") as log:
            subprocess.run(
                cmd,
                stdin=subprocess.DEVNULL,
                stdout=log,
                stderr=subprocess.STDOUT,
                cwd=folder,
                timeout=self.args.timeout,
                check=True,
            )

    def basis(self, label: str, order: list[int]) -> Path:
        # Preserve the original orbital tables, phases and three-line CSFs.
        folder = self.root / label
        folder.mkdir()
        data = (self.ref / "test.c").read_text().splitlines(keepends=True)
        check(
            len(data) == 5 + 3 * 53 and len(set(order)) == len(order), "53 CSF fixture"
        )
        (folder / "test.c").write_text(
            "".join(data[:5])
            + "".join("".join(data[5 + 3 * i : 8 + 3 * i]) for i in order)
        )
        self.command(
            folder,
            [os.environ["RCSFS_TEST_CLI"], "convert", "test.c", "test_desc.parquet"],
            "convert",
        )
        return folder

    def install(self, name: str, basis: Path, nucleus: str = "A") -> Path:
        folder = self.folder(name, nucleus)
        for f in ("test.c", "test_desc.parquet", "test_header.toml"):
            shutil.copyfile(basis / f, folder / f)
        return folder

    def prepare(
        self,
        source: Path,
        target: Path,
        old: list[int],
        new: list[int],
        suffix: str = "",
    ) -> tuple[Path, dict[str, int]]:
        package = self.root / (target.name + suffix + "-package")
        self.command(
            target,
            [
                sys.executable,
                str(SCRIPTS / "prepare_rci_matrix.py"),
                "--rcsfs",
                os.environ["RCSFS_TEST_CLI"],
                "--source",
                str(source / "test_desc.parquet"),
                "--source-header",
                str(source / "test_header.toml"),
                "--target",
                str(target / "test_desc.parquet"),
                "--target-header",
                str(target / "test_header.toml"),
                "--source-restart",
                *map(str, files(source)),
                "--output",
                str(package),
            ],
            "prepare" + suffix,
        )
        ids = [old.index(i) + 1 if i in old else 0 for i in new]
        mapping = (package / "ci-map.bin").read_bytes()
        check(
            list(struct.unpack_from(f"<{len(ids)}i", mapping, 144)) == ids,
            "wrong directed map",
        )
        stored = stored_columns(source)
        # Deliberately enumerate the tiny reference only in this independent oracle.
        reverse = [(j, i) for row, i in enumerate(ids) if i for j in ids[:row] if j > i]
        m = sum(i != 0 for i in ids)
        summary = {
            "common": m,
            "common_pairs": m * (m + 1) // 2,
            "flipped": len(reverse),
            "reversed_present": sum(pair in stored for pair in reverse),
            "reversed_absent": sum(pair not in stored for pair in reverse),
            "total": len(ids) * (len(ids) + 1) // 2,
        }
        summary["matrix"] = summary["common_pairs"] - len(reverse) - int(ids[0] > 0)
        (target / ("oracle" + suffix + ".json")).write_text(
            json.dumps({"target_to_source": ids, **summary}, indent=2)
        )
        return package, summary

    def solve(
        self,
        label: str,
        basis: Path,
        nucleus: str,
        options: str,
        mode: str,
        ref: Path | None = None,
    ) -> tuple[Path, dict[str, Any]]:
        folder = self.install(label, basis, nucleus)
        log = self.app(
            folder, "ci-solver", options, controls={"RELATOM_CI_TRAVERSAL": mode}
        )
        if ref:
            compare_ci(ref, folder, folder / "comparison.json")
        counts = stats(log, "CI_A11 block=", self.ranks)
        evidence: dict[str, Any] = {"mode": mode, "counts": counts}
        for tag in ("IO", "RAW"):
            if f"CI_A11_{tag} " in log:
                evidence[tag] = stats(log, f"CI_A11_{tag} ", self.ranks)
        stages = json.loads((folder / "stages.json").read_text())
        evidence["assembly_ns"] = max(
            sum(
                x["wall_ns"]
                for x in stages
                if x["rank"] == rank and x["stage"] == "assembly"
            )
            for rank in range(self.ranks)
        )
        evidence["decoded"] = sum(x["decoded"] for x in stages)
        evidence["ranges"] = sum(x["ranges"] for x in stages)
        evidence["logical_read"] = sum(x["logical_read"] for x in stages)
        evidence["peak_kib"] = max(x["rss_peak_kib"] for x in stages)
        evidence["workspace_peak"] = max(x["workspace"]["peak"] for x in stages)
        evidence["seconds"] = next(
            v[0] for key, v in self.times.items() if key.startswith(label + "/")
        )
        (folder / "traversal.json").write_text(json.dumps(evidence, indent=2))
        return folder, evidence

    def exercise(
        self,
        tag: str,
        target: Path,
        oracle: dict[str, int],
        nucleus: str,
        ref: Path,
        options: str,
        *,
        matrix: bool = False,
        mapped: bool = False,
        snapshot: bool = False,
        properties: bool = False,
        repeats: int = 1,
    ) -> None:
        records = []
        for cycle in range(repeats):
            outputs = {}
            for mode in (
                ("pairwise", "sparse") if cycle % 2 == 0 else ("sparse", "pairwise")
            ):
                folder, item = self.solve(
                    f"{tag}-{cycle}-{mode}", target, nucleus, options, mode, ref
                )
                outputs[mode] = folder
                counts = item["counts"]
                check(
                    counts["matrix"] + counts["pairs"] + counts["direct"]
                    == oracle["total"],
                    (tag, "partition", counts),
                )
                check(counts["retries"] == 0, (tag, "cursor", counts))
                check(
                    counts["matrix"] == (oracle["matrix"] if matrix else 0),
                    (tag, "matrix coverage", counts),
                )
                check(counts["diagonal"] >= 1, (tag, "first Breit diagonal", counts))
                if mode == "pairwise":
                    check(
                        counts["visits"] == oracle["total"],
                        (tag, "reference traversal", counts),
                    )
                elif matrix:
                    check(
                        counts["spans"] > 0 and counts["visits"] < oracle["total"],
                        (tag, "range traversal", counts),
                    )
                if matrix or mapped:
                    check(
                        counts["matrix_flipped" if matrix else "flipped"]
                        == oracle["flipped"],
                        (tag, "orientation", counts, oracle),
                    )
                if mapped:
                    check(
                        counts["mapped"] > 0 and item["IO"]["mapped_rows"] > 0,
                        (tag, "mapped invariants", item),
                    )
                if snapshot:
                    check(
                        item["RAW"]["raw_breit"] > 0,
                        (tag, "raw cache not consumed", item),
                    )
                if matrix and mode == "sparse" and tag == "overlap":
                    check(
                        item["IO"]["redundant_rows"] == oracle["common"] - 1,
                        (tag, "duplicate source read", item),
                    )
                if tag == "moved" and snapshot:
                    check(item["RAW"]["guarded"] >= 2, (tag, "Breit relocation", item))
                if tag == "target-cache":
                    check(counts["pairs"] > 0, (tag, "target pair coverage", counts))
                if tag == "changed" and mode == "sparse":
                    check(
                        "RCI recompute block"
                        in next(folder.glob("ci-solver*.log")).read_text(),
                        "stale physical header",
                    )
                if properties and cycle == 0 and mode == "sparse":
                    self.properties(folder)
                    same(ref, folder, PROPERTIES)
                records.append(item)
            reference_counts, selected_counts = (
                records[-2]["counts"],
                records[-1]["counts"],
            )
            for field in (
                "matrix",
                "pairs",
                "mapped",
                "direct",
                "diagonal",
                "flipped",
                "zeros",
            ):
                check(
                    reference_counts[field] == selected_counts[field],
                    (tag, field, "traversal disagreement"),
                )
            compare_ci(
                outputs["pairwise"],
                outputs["sparse"],
                outputs["sparse"] / "pairwise.json",
            )
        summary = {}
        for mode in ("pairwise", "sparse"):
            rows = [r for r in records if r["mode"] == mode]
            summary[mode] = {
                f: median(x[f] for x in rows)
                for f in (
                    "seconds",
                    "assembly_ns",
                    "decoded",
                    "ranges",
                    "logical_read",
                    "peak_kib",
                    "workspace_peak",
                )
            }
            summary[mode]["counts"] = rows[0]["counts"]
        if tag == "overlap":
            check(
                summary["sparse"]["decoded"] < summary["pairwise"]["decoded"],
                "covered angles decoded again",
            )
        (self.root / f"{tag}-timing.json").write_text(
            json.dumps({"summary": summary, "runs": records}, indent=2)
        )

    def run_overlap(self) -> None:
        old = [i for i in range(53) if i not in (9, 18, 27, 34, 45)]
        order = [0, 3, 1, 2] + [i for i in range(4, 53) if i not in (8, 11, 17, 43)]
        order[12:27] = reversed(order[12:27])
        moved = [3, 1, 0, 2] + [
            i for i in reversed(range(4, 53)) if i not in (8, 11, 17, 43)
        ]
        check(self.ranks <= len(old), "too many ranks for the source")
        check(len(moved) == len(order), "target sizes")
        parent = self.basis("parent", old)
        target = self.basis("target", order)
        second = self.basis("relocated", moved)
        indexed = self.install("angular", parent)
        self.app(
            indexed,
            "spin-angular",
            "write_ci_order = true\nshared_cache_root = "
            + json.dumps(str(self.cache))
            + f"\nshared_cache_max_bytes = {self.args.cache_bytes}\n",
        )
        for f in indexed.glob("*.spin-angular"):
            verify_proof(f)
        source = self.install("parent-save", parent)
        self.app(
            source,
            "ci-solver",
            self.configuration(None, "read_write", "all", self.args.cache_bytes)
            + "save_matrix_source = true\n",
        )
        validate_catalog(self.cache)
        package, oracle = self.prepare(source, target, old, order)
        relocated, other = self.prepare(source, second, old, moved)
        check(
            other["reversed_present"] > 0 and other["reversed_absent"] > 0,
            "missing reversal controls",
        )
        # Independent cold solves for the target basis and both physical heads.
        refs = {}
        for tag, basis, nucleus in (
            ("same", target, "A"),
            ("changed", target, "D"),
            ("moved", second, "D"),
        ):
            ref, info = self.solve(tag + "-cold", basis, nucleus, OFF, "pairwise")
            self.solve(tag + "-repeat", basis, nucleus, OFF, "sparse", ref)
            check(
                info["counts"]["direct"] == oracle["total"], "incomplete cold triangle"
            )
            refs[tag] = ref
        self.properties(refs["changed"])
        same_physics = "reuse_matrix = " + json.dumps(str(package)) + "\n"
        combined = self.configuration(indexed, "read", "all") + same_physics
        self.section(
            "matrix",
            lambda: self.exercise(
                "matrix",
                target,
                oracle,
                "A",
                refs["same"],
                OFF + same_physics,
                matrix=True,
            ),
        )
        self.section(
            "overlap",
            lambda: self.exercise(
                "overlap",
                target,
                oracle,
                "A",
                refs["same"],
                combined,
                matrix=True,
                repeats=self.args.repeats,
            ),
        )
        self.section(
            "changed",
            lambda: self.exercise(
                "changed",
                target,
                oracle,
                "D",
                refs["changed"],
                combined,
                mapped=True,
                snapshot=True,
                properties=True,
                repeats=self.args.repeats,
            ),
        )
        auto = self.configuration(None, "read", "all").replace(
            'angular_source = "off"', 'angular_source = "auto"'
        )
        self.section(
            "cache-only",
            lambda: self.exercise(
                "cache-only",
                target,
                oracle,
                "D",
                refs["changed"],
                auto + same_physics,
                mapped=True,
                snapshot=True,
            ),
        )
        self.section(
            "moved",
            lambda: self.exercise(
                "moved",
                second,
                other,
                "D",
                refs["moved"],
                self.configuration(None, "read", "all")
                + "angular_map = "
                + json.dumps(str(relocated))
                + "\n",
                mapped=True,
                snapshot=True,
            ),
        )

        # All common rows are now a contiguous, reordered target prefix.
        # Source deletions still leave a discrete source intersection.
        def prefix_fixture() -> None:
            common = [i for i in order if i in old]
            new = common + [i for i in order if i not in old]
            basis = self.basis("prefix-target", new)
            pkg, proof = self.prepare(source, basis, old, new)
            check(
                proof["common"] == len(common) and proof["flipped"] > 0,
                "prefix coverage",
            )
            ref, _ = self.solve("prefix-cold", basis, "A", OFF, "pairwise")
            self.solve("prefix-repeat", basis, "A", OFF, "sparse", ref)
            self.exercise(
                "prefix",
                basis,
                proof,
                "A",
                ref,
                self.configuration(indexed, "read", "all")
                + "reuse_matrix = "
                + json.dumps(str(pkg))
                + "\n",
                matrix=True,
            )

        self.section("prefix", prefix_fixture)

        # The first source authorizes a common matrix over one subset.
        # The second has a different set and order. Both must contribute.
        def independent() -> None:
            ids = [
                i
                for i in range(53)
                if (i % 2 == 0 and not 29 <= i <= 38) or i in (1, 9, 27)
            ]
            basis = self.basis("alternate-parent", ids)
            seed, _ = self.solve(
                "alternate-save",
                basis,
                "A",
                OFF + "save_matrix_source = true\n",
                "sparse",
            )
            matrix_dir, proof = self.prepare(seed, target, ids, order, "-alternate")
            settings = (
                self.configuration(indexed, "read", "all")
                + "reuse_matrix = "
                + json.dumps(str(matrix_dir))
                + "\nangular_map = "
                + json.dumps(str(package))
                + "\n"
            )
            self.exercise(
                "independent",
                target,
                proof,
                "A",
                refs["same"],
                settings,
                matrix=True,
                mapped=True,
                snapshot=True,
            )

        self.section("independent", independent)

        def malformed() -> None:
            bad = self.root / "invalid-map"
            bad.mkdir()
            path = bad / "ci-map.bin"
            data = bytearray((package / path.name).read_bytes())
            struct.pack_into("<i", data, 144, len(old) + 1)
            path.write_bytes(data)
            path.with_suffix(".sha256").write_text(
                hashlib.sha256(data).hexdigest() + "\n"
            )
            opts = (
                self.configuration(indexed, "read", "all")
                + "angular_map = "
                + json.dumps(str(bad))
                + "\n"
            )
            out = self.install("reject-map", target)
            log = self.app(out, "ci-solver", opts, negative=True)
            check(
                "invalid mapped CSF" in log and not (out / "test.cimix").exists(),
                "invalid mapping was not rejected",
            )

        self.section("reject-map", malformed)

        # Main shards alone do not certify the complete V stream. Use a
        # different root with only the CI batch, leaving original files intact.
        def gaps() -> None:
            previous = self.cache
            self.cache = self.root / "no-index"
            shutil.copytree(
                previous, self.cache, ignore=shutil.ignore_patterns("*.ci-order")
            )
            self.exercise(
                "no-index",
                target,
                oracle,
                "D",
                refs["changed"],
                self.configuration(indexed, "read", "all") + same_physics,
                mapped=True,
                snapshot=True,
            )
            for path in self.root.glob("no-index-0-*/traversal.json"):
                check(
                    json.loads(path.read_text())["RAW"]["raw_v"] > 0,
                    "missing V gap fill",
                )

        self.section("no-index", gaps)

        def exact() -> None:
            self.cache = self.root / "target-persistent"
            self.solve(
                "target-save",
                target,
                "A",
                self.configuration(None, "read_write", "all", self.args.cache_bytes),
                "sparse",
                refs["same"],
            )
            self.exercise(
                "target-cache",
                target,
                oracle,
                "A",
                refs["same"],
                self.configuration(indexed, "read", "all") + same_physics,
                matrix=True,
            )

        self.section("target-cache", exact)
        if self.errors:
            raise RuntimeError(self.errors)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("bin", "reference", "output"):
        parser.add_argument("--" + name, type=Path, required=True)
    parser.add_argument(
        "--ranks", type=int, default=int(os.getenv("SLURM_NTASKS", "2"))
    )
    parser.add_argument(
        "--threads", type=int, default=int(os.getenv("SLURM_CPUS_PER_TASK", "1"))
    )
    parser.add_argument(
        "--launcher", default="srun" if os.getenv("SLURM_JOB_ID") else "mpiexec"
    )
    parser.add_argument("--timeout", type=int, default=600)
    parser.add_argument("--repeats", type=int, default=3)
    parser.add_argument("--mode", choices=("serial", "mpi", "both"), default="both")
    parser.add_argument("--cache-bytes", type=int, default=LIMIT)
    parser.add_argument("--n3", action=argparse.BooleanOptionalAction, default=True)
    args = parser.parse_args()
    check(
        min(args.timeout, args.threads, args.ranks, args.repeats) > 0, "invalid counts"
    )
    check(0 < args.cache_bytes < 2**63, "invalid --cache-bytes")
    args.input = args.target_nucleus = None
    args.output = args.output.resolve()
    args.output.mkdir(parents=True)
    for key in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
        os.environ[key] = str(args.threads)
    status = {}
    for mpi in [False, True] if args.mode == "both" else [args.mode == "mpi"]:
        trial = Overlap(args, "53", mpi, False)
        try:
            trial.run_overlap()
            status[trial.mode] = "PASS"
        except (
            RuntimeError,
            OSError,
            ValueError,
            subprocess.SubprocessError,
            KeyError,
            struct.error,
            IndexError,
        ) as exc:
            (trial.root / "failure.log").write_text(traceback.format_exc())
            status[trial.mode] = f"FAIL {exc}"
            print(status[trial.mode], file=sys.stderr)
        (trial.root / "wall.json").write_text(json.dumps(trial.times, indent=2))
        (args.output / "summary.json").write_text(json.dumps(status, indent=2))
    raise SystemExit(int(any(s != "PASS" for s in status.values())))


if __name__ == "__main__":
    main()
