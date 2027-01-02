"""Bounded campaigns with independent target baselines, including failed attempts."""

from __future__ import annotations

import json
import math
import re
import shutil
import struct
import subprocess
import sys
import time
from pathlib import Path

from audit import PACKAGE, SUITE, Row, catalog, check, check_proofs, save, sha
from driver import DATA, LEVELS, PREFIX, Run, install


def amortize(a: Row, b: Row, w: Row, h: Row) -> Row:
    premium = w["seconds"] - a["seconds"]
    saved = b["seconds"] - h["seconds"]
    paired = saved - premium
    return {
        "first_extra_s": premium,
        "saved_per_target_s": saved,
        "two_job_net_s": paired,
        "strict_total_runs": max(2, math.floor(premium / saved) + 2)
        if saved > 0
        else None,
        "device_reads_observed": h["device_read"] > 0,
        "device_read": h["device_read"],
        "device_write": h["device_write"],
        "source_bytes": w["cache_bytes"],
        "replay": h["label"],
        "same_session": len({x["session"] for x in (a, b, w, h)}) == 1,
        "same_node": len({x["node_start"] for x in (a, b, w, h)}) == 1,
    }


def benchmark(
    run: Run, case: str, parts: list[str], tag: str, cycles: int
) -> tuple[Row, Row, Row]:
    a = run.ci(case + "-111", case, 111)
    b = run.ci(case + "-113", case, 113)
    check(
        a["identity"]["settings"] != b["identity"]["settings"],
        "unchanged nuclear input",
    )
    rows = []
    for i in range(cycles):
        base = f"{tag}-{i}-"
        order = ["off", *parts]
        start = i % len(order)
        order = order[start:] + order[:start]
        first = {}
        for p in order:
            first[p] = run.ci(base + p + "-write", case, 111, a, p)
        for temp in ["evict", "warm"]:
            replay = {}
            for p in reversed(order) if temp == "evict" else order:
                replay[p] = run.ci(
                    base + p + "-" + temp,
                    case,
                    113,
                    b,
                    p,
                    first[p] if p != "off" else None,
                    cold=temp == "evict",
                )
            for p in parts:
                entry = amortize(first["off"], replay["off"], first[p], replay[p])
                rows.append(dict(cycle=i, policy=p, condition=temp, **entry))
                save(run.work / (tag + "-cost.json"), rows)
        if i == 0:
            selected = replay[parts[0]]
    return a, b, selected


def sparse(run: Run) -> None:
    parent = run.ci(
        "map-source", "parent", 111, parts="pairs", extra="save_matrix_source = true\n"
    )
    src = Path(parent["dir"])
    pairs = []
    for case in ("high", "low", "reverse"):
        target = DATA / case

        def prepare(d: Path, target: Path = target, case: str = case) -> Row:
            args = [
                "--rcsfs",
                str(PACKAGE / "lib/rcsfs"),
                "--source",
                str(src / "test_desc.parquet"),
                "--source-header",
                str(src / "test_header.toml"),
                "--target",
                str(target / "test_desc.parquet"),
                "--target-header",
                str(target / "test_header.toml"),
            ]
            start = time.monotonic()
            for script, out, flags in [
                ("prepare_ci_angular_map", "map", ["--source-ranks", str(run.ranks)]),
                (
                    "prepare_rci_matrix",
                    "matrix",
                    ["--source-restart", *map(str, sorted(src.rglob("*.restart")))],
                ),
            ]:
                with (d / (script + ".log")).open("w") as f:
                    subprocess.run(
                        [
                            sys.executable,
                            str(SUITE / "scripts" / (script + ".py")),
                            *args,
                            *flags,
                            "--output",
                            str(d / out),
                        ],
                        check=True,
                        cwd=d,
                        stdout=f,
                        stderr=subprocess.STDOUT,
                    )
            old = {"high": 3600, "low": 32400, "reverse": 3600}[case]
            ids = [i + 1 if i < 36000 else 0 for i in range(old, old + 36000)]
            if case == "reverse":
                ids.reverse()
            for key in ["matrix", "map"]:
                blob = (d / key / "ci-map.bin").read_bytes()
                check(
                    list(struct.unpack_from("<36000i", blob, 144)) == ids,
                    "directed map",
                )
            n = 36000 - old
            flip = n * (n - 1) // 2 if case == "reverse" else 0
            return {
                "seconds": time.monotonic() - start,
                "common": n,
                "flipped": flip,
                "matrix": n * (n + 1) // 2 - flip - int(ids[0] > 0),
            }

        prep = run.step(case + "-prepare", prepare)
        for isotope in [111, 113]:
            prefix = f"{case}-{isotope}"
            cold = run.ci(prefix + "-cold", case, isotope, mode="pairwise")
            extra = "angular_map = " + json.dumps(prep["dir"] + "/map") + "\n"
            if isotope == 111:
                extra += "reuse_matrix = " + json.dumps(prep["dir"] + "/matrix") + "\n"
            for cycle in range(run.a.repeats):
                result = {}
                for mode in (
                    ["sparse", "pairwise"] if cycle % 2 else ["pairwise", "sparse"]
                ):
                    row = run.ci(
                        f"{prefix}-{cycle}-{mode}",
                        case,
                        isotope,
                        cold,
                        "pairs",
                        parent,
                        extra,
                        mode,
                    )
                    c = row["counts"]
                    if isotope == 111:
                        check(
                            c["matrix"] == prep["matrix"]
                            and c["matrix_flipped"] == prep["flipped"],
                            (prefix, c, prep),
                        )
                    else:
                        check(
                            c["matrix"] == 0
                            and row["mapped_rows"] == prep["common"]
                            and (
                                c["mapped"] == 0
                                if case == "reverse"
                                else c["mapped"] > 0
                            )
                            and c["flipped"] == prep["flipped"],
                            (prefix, c, prep),
                        )
                    result[mode] = row
                ref, trial = result["pairwise"], result["sparse"]
                pairs.append(
                    {
                        "case": case,
                        "isotope": isotope,
                        "cycle": cycle,
                        "same_session": ref["session"] == trial["session"],
                        "assembly_cpu_saved_s": (
                            ref["assembly_cpu_ns"] - trial["assembly_cpu_ns"]
                        )
                        / 1e9,
                        "wall_saved_s": ref["seconds"] - trial["seconds"],
                        "assembly_saved_s": (ref["assembly_ns"] - trial["assembly_ns"])
                        / 1e9,
                        "visits_saved": ref["counts"]["visits"]
                        - trial["counts"]["visits"],
                        "same_node": ref["node_start"] == trial["node_start"],
                    }
                )
                save(run.work / "sparse-cost.json", pairs)


def scf(run: Run) -> None:
    def execute(d: Path) -> Row:
        install(d, "as3", 114)
        (d / "test.wfn").unlink()
        shutil.copyfile(DATA / "as3/test.initial.wfn", d / "test.initial.wfn")
        cache = run.cache / ("order-" + d.name)
        cache.mkdir()
        text = PREFIX + "[spin-angular]\nzero_first = false\nreuse = false\n"
        if indexed:
            text += f"write_ci_order = true\nshared_cache_root = {json.dumps(str(cache))}\nshared_cache_max_bytes = {run.limit}\n"
        log, ang = run.launch_app(d, "spin-angular", text, cache)
        check_proofs(d, run.ranks, log)
        if indexed:
            check(
                sum(k.startswith("order/") for k in catalog(cache)) == run.ranks,
                "CI order publication",
            )
        text = (
            PREFIX
            + f"""[mcdhf]
levels_by_block = {json.dumps(LEVELS)}
varied_orbitals = "8s,7p,7p-,7d,7d-,6f,6f-,6g,6g-,6h,6h-"
level_weighting = "standard"
spectroscopic_orbitals = []
max_iterations = 1000
"""
        )
        log, job = run.launch_app(d, "mcdhf", text)
        reason = re.findall(
            r"SCF stop reason=both iteration=([0-9]+) energy=passed", log
        )
        check(len(reason) == 1, "SCF not converged")
        return {
            "angular": ang,
            "scf": job,
            "cache": str(cache),
            "identity": [reason[0], sha(d / "test.wfn"), sha(d / "test.mix")],
        }

    indexed = False
    plain = run.step("scf-plain", execute)
    indexed = True
    ordered = run.step("scf-index", execute)
    check(plain["identity"] == ordered["identity"], "SCF iterations/WFN/MIX mismatch")
    wave = Path(ordered["dir"]) / "test.wfn"
    cold = run.ci("scf-ci-cold", "as3", 113, wave=wave)
    for name, source in [("plain", plain), ("index", ordered)]:
        extra = (
            'angular_source = "explicit"\nangular_source_path = '
            + json.dumps(source["dir"])
            + "\nshared_cache_root = "
            + json.dumps(source["cache"])
            + "\n"
        )
        row = run.ci("scf-ci-" + name, "as3", 113, cold, extra=extra, wave=wave)
        check(row["imports"] and sum(row["imports"]) > 0, "no angular import")
        if name == "index":
            check(row["imports"][1] > 0, "no CI-order V")


def properties(run: Run, base: Row, trial: Row) -> None:
    def execute(d: Path) -> Row:
        src = Path(row["dir"])
        install(d, row["case"], row["isotope"], src / "test.wfn")
        shutil.copyfile(src / "test.cimix", d / "test.cimix")
        jobs = {}
        for app, extra in [
            ("hyperfine", ""),
            ("isotope", "higher_order_field_shift = true\n"),
            (
                "isotope-line-shift",
                """lower_state = "test"
fitted_factors = true
units = "GHz"
mass_1_u = 112.87807627465601
mass_2_u = 110.877851964656
delta_r2_fm2 = 0.1534
""",
            ),
        ]:
            _, jobs[app] = run.launch_app(
                d, app, PREFIX + f'[{app}]\nsource = "ci"\n' + extra
            )
        reports = {}
        for f in (
            "test.cihyperfine",
            "test.cihyperfine.off-diagonal",
            "test.ci.isotope-shift",
            "test.test.cifi",
        ):
            text = (d / f).read_text()
            check(
                text.strip()
                and not re.search(r"\b(?:NaN|Infinity)\b", text, re.IGNORECASE),
                f,
            )
            reports[f] = sha(d / f)
        return {"jobs": jobs, "reports": reports}

    hashes = []
    for row in (base, trial):
        hashes.append(run.step("props-" + row["label"], execute)["reports"])
    check(hashes[0] == hashes[1], "downstream reports differ")


def archive(run: Run, first: Row, second: Row) -> None:
    helper = run.a.workflows_root / "relatom_script_generator/ci_generation.py"

    def exercise(d: Path) -> Row:
        check(
            sha(helper)
            == "ad942ecb7b5b2988816e0c178d0e381d16f5966b985547e511b2bb1ffc0be783",
            "expected Workflows 4a4edb5 ci_generation.py",
        )

        def call(action: str, ok: bool = True) -> None:
            with (d / "archive.log").open("a") as log:
                result = subprocess.run(
                    [sys.executable, str(helper), action, "test", "run"],
                    check=False,
                    cwd=d,
                    stdout=log,
                    stderr=subprocess.STDOUT,
                )
            check((result.returncode == 0) == ok, action)

        for row in [first, second, first]:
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
                shutil.copyfile(Path(row["dir"]) / name, d / name)
            call("save")
        call("check")
        manifests = list((d / "ci-generations/test").glob("*/manifest.json"))
        check(len(manifests) == 3, "incomplete Workflows generations")
        for p in manifests:
            check(
                all(
                    sha(p.parent / k) == v for k, v in json.loads(p.read_text()).items()
                ),
                "generation changed",
            )
        (d / "test.cimix").write_bytes(b"negative control")
        call("check", False)
        return {"generations": 3, "helper": sha(helper)}

    run.step("archive", exercise)
