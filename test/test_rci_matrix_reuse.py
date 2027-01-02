"""Compare cross-basis Dirac-Coulomb assembly, independent target solves and restart handoff."""

from __future__ import annotations

import argparse
import hashlib
import itertools
import json
import os
import re
import shutil
import struct
import subprocess
import sys
import tempfile
from collections.abc import Mapping
from pathlib import Path
from typing import Any

import numpy as np
from mixing_stream import read_stream
from rci_stream import records
from relatom_config import angular, ci, estimate
from reuse_output import pair_counts
from test_csf_descriptors import Record, Shell, write_fixture
from test_rmcdhf_mcp_paths import execute

SUITE = Path(__file__).resolve().parents[1]
CUTOFF = 1e-10


def matrices(work: Path, sizes: list[int]) -> tuple[list[np.ndarray], list[np.ndarray], list[float]]:
    values = [np.zeros((n, n)) for n in sizes]
    shifts = [0.0] * len(sizes)
    pattern = [np.zeros((n, n), dtype=bool) for n in sizes]
    for path in work.rglob("case.rci*.restart"):
        data = records(path)
        assert data[0] == (b"RCI-MPI3" if ".rank" in path.name else b"RCI-SER3")
        _, electrons, csfs, orbitals, blocks, _, _ = struct.unpack("<64s5i16s", data[1])
        assert electrons > 0 and csfs == sum(sizes) and blocks == len(sizes)
        index = 8 + 2 * orbitals
        for b, n in enumerate(sizes):
            count, cutoff, rank, ranks = struct.unpack("<4i", data[index])
            assert n == count and n == cutoff
            index += 1
            for row in range(rank, n, ranks):
                payload = data[index]
                index += 1
                entries, shift = struct.unpack_from("<id", payload)
                if row == 0:
                    shifts[b] = shift
                assert np.isfinite(shift) and shift == (shifts[b] if rank == 0 else 0)
                assert len(payload) == 12 + 12 * entries
                vals = np.frombuffer(payload, "<f8", entries, 12)
                cols = np.frombuffer(payload, "<i4", entries, 12 + 8 * entries) - 1
                assert cols[-1] == row and (cols >= 0).all() and (np.diff(cols) > 0).all()
                values[b][row, cols] = values[b][cols, row] = vals
                pattern[b][row, cols] = pattern[b][cols, row] = True
        assert index == len(data)
    assert all(block.diagonal().all() for block in pattern)
    for matrix, shift in zip(values, shifts, strict=True):
        matrix[np.diag_indices_from(matrix)] += shift
    return values, pattern, shifts


def compare_runs(cold: Path, reused: Path, *, degenerate: bool = False) -> dict[str, float]:
    left = read_stream(cold / "case.cimix", cold / "case_desc.parquet")
    right = read_stream(reused / "case.cimix", reused / "case_desc.parquet")
    sizes = [b.csf_count for b in left]
    h1, p1, shift1 = matrices(cold, sizes)
    h2, p2, shift2 = matrices(reused, sizes)
    maxima = dict.fromkeys(("matrix", "energy", "vector", "residual", "gram", "projector"), 0.0)
    maxima["block_shift"] = float(np.max(np.abs(np.subtract(shift1, shift2))))
    assert maxima["block_shift"] <= CUTOFF, maxima
    details = []
    for a, b, matrix, other, pattern, other_pattern in zip(left, right, h1, h2, p1, p2, strict=True):
        assert (a.two_j, a.parity, a.roots) == (b.two_j, b.parity, b.roots)
        assert np.array_equal(pattern, other_pattern)
        assert matrix.tobytes() == other.tobytes(), "directed reuse changed a matrix bit"
        va, vb = [np.frombuffer(block.coefficients, "<f8").reshape(-1, block.csf_count) for block in (a, b)]
        assert all(np.isfinite(data).all() for data in (matrix, other, va, vb, a.energies, b.energies))
        overlap = va @ vb.T
        order = list(
            max(
                itertools.permutations(range(len(a.roots))),
                key=lambda perm: sum(abs(overlap[i, j]) for i, j in enumerate(perm)),
            )
        )
        vb = vb[order]
        ea, eb = np.array(a.energies), np.array(b.energies)[order]
        maxima["matrix"] = max(maxima["matrix"], float(np.max(np.abs(matrix - other))))
        maxima["energy"] = max(maxima["energy"], float(np.max(np.abs(ea - eb))))
        if degenerate:
            assert len(ea) == 2 and abs(ea[0] - ea[1]) <= CUTOFF
            maxima["projector"] = max(maxima["projector"], float(np.linalg.norm(va.T @ va - vb.T @ vb, 2)))
        else:
            phases = np.where(np.diag(va @ vb.T) < 0, -1, 1)
            maxima["vector"] = max(maxima["vector"], float(np.max(np.abs(va - phases[:, None] * vb))))
        delta = np.abs(matrix - other)
        worst = tuple(int(index) + 1 for index in np.unravel_index(np.argmax(delta), delta.shape))
        detail = {
            "full_block_shift_ha": shift1[len(details)],
            "reuse_block_shift_ha": shift2[len(details)],
            "two_j": a.two_j,
            "parity": a.parity,
            "source_roots": a.roots,
            "matched_roots": [b.roots[i] for i in order],
            "full_energies_ha": ea.tolist(),
            "reuse_energies_ha": eb.tolist(),
            "max_matrix_delta_ha": float(delta.max()),
            "target_position": worst if delta.max() else None,
        }
        for name, h, v, e in (("full", matrix, va, ea), ("reuse", other, vb, eb)):
            residuals = np.linalg.norm(v @ h - e[:, None] * v, axis=1) / (
                (np.linalg.norm(h) + np.abs(e)) * np.linalg.norm(v, axis=1)
            )
            detail[name + "_residuals"] = residuals.tolist()
            maxima["residual"] = max(maxima["residual"], float(max(residuals)))
            maxima["gram"] = max(maxima["gram"], float(np.max(np.abs(v @ v.T - np.eye(len(e))))))
        details.append(detail)
    (reused / "comparison.json").write_text(json.dumps(details, indent=2) + "\n")
    assert all(np.isfinite(list(maxima.values())))
    assert maxima["matrix"] <= CUTOFF and maxima["energy"] <= CUTOFF and maxima["vector"] <= 1e-8, maxima
    assert maxima["residual"] <= 1e-10 and maxima["gram"] <= 1e-12 and maxima["projector"] <= 1e-8, maxima
    return maxima


def run(root: Path, args: argparse.Namespace) -> None:
    rcsfs = os.environ.get("RCSFS_TEST_CLI") or shutil.which("rcsfs")
    assert rcsfs
    root = root.resolve()
    peel = ["1s", "2s", "3s", "4s", "5s", "2p-", "3p-"]
    even = [Record((Shell(f"{n}s", 2),), 0) for n in range(1, 6)]
    odd = [Record((Shell(f"{n}s", 1, 1, 1), Shell("2p-", 1, 1, 1)), 2, -1) for n in range(1, 6)]
    pool = write_fixture(root / "pool", [], peel, [even, odd])[0]
    old = write_fixture(
        root / "old", [], peel, [[even[i] for i in [0, 1, 2, 3]], [odd[i] for i in [1, 2, 3, 4]]]
    )[0]
    new = write_fixture(
        root / "new", [], peel, [[odd[i] for i in [2, 0, 4, 3]], [even[i] for i in [3, 0, 4, 2]]]
    )[0]

    def install(work: Path, basis: Path) -> None:
        work.mkdir()
        shutil.copyfile(basis, work / "case_desc.parquet")
        shutil.copyfile(
            basis.with_name(basis.name.replace("_desc.parquet", "_header.toml")), work / "case_header.toml"
        )
        shutil.copyfile(SUITE / "data/nucleus.nml", work / "nucleus.nml")

    radial = root / "radial"
    install(radial, pool)
    execute([str(args.binaries / "wfn-estimator")], radial, estimate(), name="estimate")

    def solve(
        name: str,
        basis: Path,
        ranks: int,
        options: Mapping[str, Any],
        *,
        wave: Path | None = None,
        flags: Mapping[str, Any] | None = None,
        roots: tuple[str, ...] = ("1-2", "1-2"),
        restart: bool = False,
        nuclear_mass: float | None = None,
    ) -> tuple[Path, str]:
        work = root / name
        if not restart:
            install(work, basis)
            shutil.copyfile(wave or radial / "case.initial.wfn", work / "case.wfn")
            if nuclear_mass is not None:
                isotope = work / "nucleus.nml"
                text = isotope.read_text()
                text, n = re.subn(
                    r"(nuclear_mass_u = )[^\n]+", lambda m: m[1] + str(nuclear_mass), text
                )
                assert n == 1
                isotope.write_text(text)

        cmd = (
            [args.mpiexec, args.numproc_flag, str(ranks), str(args.binaries / "ci-solver_mpi")]
            if ranks
            else [str(args.binaries / "ci-solver")]
        )
        settings = ci(levels=roots, restart=restart, **options, **(flags or {}))
        log = execute(cmd, work, settings, name="resume" if restart else "ci")
        return work, log

    def prep(
        name: str, source: Path, old_basis: Path, target: Path, *extra: str,
        negative: str = "", source_header: Path | None = None, target_header: Path | None = None,
    ) -> Path:
        package = root / name
        files = sorted(source.rglob("case.rci*.restart"))
        cmd = [
            sys.executable,
            str(SUITE / "scripts/prepare_rci_matrix.py"),
            "--rcsfs",
            str(rcsfs),
            "--source",
            str(old_basis),
            "--source-header",
            str(source_header or old_basis.with_name(old_basis.name.replace("_desc.parquet", "_header.toml"))),
            "--target",
            str(target),
            "--target-header",
            str(target_header or target.with_name(target.name.replace("_desc.parquet", "_header.toml"))),
            "--source-restart",
            *map(str, files),
            "--output",
            str(package),
            *extra,
        ]
        attempt = subprocess.run(cmd, text=True, capture_output=True, check=False)
        (root / (name + ".log")).write_text(attempt.stdout + attempt.stderr)
        if negative:
            assert attempt.returncode and negative in attempt.stderr and not package.exists(), attempt.stderr
        else:
            assert attempt.returncode == 0, attempt.stderr
        return package

    def counts(log: str, expected: tuple[int, int]) -> None:
        observed = pair_counts(log, "RCI")
        assert observed and tuple(sum(map(int, col)) for col in zip(*observed)) == expected, (expected, log)

    report = {}
    # Equal successive limits give distinct bound headers but the same ordered orbitals.
    subprocess.run(
        [rcsfs, "csfs-split", old, "--header", old.with_name("csfs_header.toml"),
         "--prefix", "as", "--space", "1=5s,3p", "--space", "2=5s,3p"],
        cwd=root, check=True,
    )
    first, second = root / "as1_desc.parquet", root / "as2_desc.parquet"
    saved, _ = solve("lbl-source", first, 0, {"save_matrix_source": True})
    retained = prep("lbl-package", saved, first, second)
    restored, log = solve("lbl-target", second, 0, {"reuse_matrix": str(retained)})
    counts(log, (20, 0))
    report["lbl"] = compare_runs(saved, restored)
    cold, _ = solve("full", new, 0, {})
    # Only j=1/2 orbitals: first-group Breit integrals can still request k=2.
    padded = write_fixture(
        root / "padded-basis",
        [],
        [*peel, "2p"],
        [[odd[i] for i in (2, 0, 4, 3)], [even[i] for i in (3, 0, 4, 2)]],
    )[0]
    template = root / "padded-orbitals"
    install(template, padded)
    execute([str(args.binaries / "wfn-estimator")], template, estimate(), name="estimate")
    same_wave = template / "case.initial.wfn"
    upper, _ = solve("upper-breit-rank", new, 0, {}, flags={"breit": True}, wave=same_wave)
    spectator, _ = solve("spectator-breit", padded, 0, {}, flags={"breit": True}, wave=same_wave)
    report["upper-rank"] = compare_runs(spectator, upper)
    for source_ranks, target_ranks in ((0, 0), (2, 4)):
        source, _ = solve(f"source-{source_ranks}", old, source_ranks, {"save_matrix_source": True})
        package = prep(f"package-{source_ranks}", source, old, new)
        opts = {"reuse_matrix": "../" + package.name, "save_matrix_source": True}
        target, log = solve(f"reuse-{target_ranks}", new, target_ranks, opts)
        counts(log, (9, 11))
        baseline = cold if not target_ranks else solve(f"full-{target_ranks}", new, target_ranks, {})[0]
        report[f"subset-{target_ranks}"] = compare_runs(baseline, target)
        solve(target.name, new, target_ranks, {}, restart=True)
        report[f"restart-{target_ranks}"] = compare_runs(baseline, target)
        if not source_ranks:
            chained = prep("chained-package", target, new, old)
            chained_target, log = solve("chained-reuse", old, 0, {"reuse_matrix": str(chained)})
            counts(log, (9, 11))
            report["chained"] = compare_runs(source, chained_target)
        if source_ranks:
            mixed = shutil.copytree(source, root / "mixed")
            second, _ = solve("second-generation", old, source_ranks, {"save_matrix_source": True})
            for f in (second / "001").glob("case.rci.*"):
                shutil.copyfile(f, mixed / "001" / f.name)
            prep("bad-mixed", mixed, old, new, negative="mixed-generation")
            # Matching receipt generations alone cannot authenticate shards from different native MPI jobs.
            donor_receipt = next((mixed / "001").glob("*.restart.source"))
            lines = donor_receipt.read_text().splitlines()
            generation = next((mixed / "000").glob("*.restart.source")).read_text().splitlines()[2].split()[2]
            rank, ranks, _ = lines[2].split()
            lines[2] = f"{rank} {ranks} {generation}"
            donor_receipt.write_text("\n".join(lines) + "\n")
            prep("bad-native-run", mixed, old, new, negative="shards belong to different runs")
            verified = subprocess.run(
                [sys.executable, str(SUITE / "scripts/prepare_rci_matrix.py"), "verify-source",
                 "--source", str(old), "--mixing", str(mixed / "case.cimix"), "--source-restart",
                 *map(str, sorted(mixed.rglob("*.restart")))], text=True, capture_output=True, check=False,
            )
            assert verified.returncode and "shards belong to different runs" in verified.stderr, verified.stderr
            for f in (mixed / "001").glob("*.restart"):
                f.unlink()
            prep("bad-missing", mixed, old, new, negative="missing")
        else:
            same = prep("identity", source, old, old)
            full, log = solve("identity-reuse", old, 0, {"reuse_matrix": str(same)})
            counts(log, (20, 0))
            report["identity"] = compare_runs(source, full)
            # A valid checksum cannot authorize an old or numerically incompatible package.
            for label, start, payload, why in (
                ("old-package", 0, b"GRCISUB1", "unsupported matrix package version"),
                ("wrong-policy", 168, struct.pack("<q", 13), "numerical identity"),
                ("wrong-internal", 176, struct.pack("<d", 1e-14), "numerical identity"),
            ):
                modified = shutil.copytree(same, root / label)
                for f in modified.glob("block-*.bin"):
                    data = bytearray(f.read_bytes())
                    data[start:start+8] = payload
                    f.write_bytes(data)
                    f.with_suffix(".sha256").write_text(hashlib.sha256(data).hexdigest() + "\n")
                rerun, output = solve(label+"-cold", old, 0, {"reuse_matrix": str(modified)})
                counts(output, (0, 20))
                assert why in output, output
                compare_runs(source, rerun)
            stale_source = shutil.copytree(source, root / "stale-source")
            receipt = stale_source / "case.rci.restart.source"
            original = receipt.read_text()
            receipt.write_text(original.replace("GRASP-RCI-DC-3", "GRASP-RCI-DC-2"))
            prep("old-receipt", stale_source, old, old, negative="incompatible completed")
            lines = original.splitlines()
            lines[5] = "0"*96
            receipt.write_text("\n".join(lines)+"\n")
            prep("wrong-receipt", stale_source, old, old, negative="numerical identity")
            for label, blocks, roots, wanted in (
                ("no-overlap", [[even[4]], [odd[0]]], ("1", "1"), (0, 2)),
                ("removed-block", [[even[4], even[1], even[0]]], ("1-2",), (2, 4)),
            ):
                basis = write_fixture(root / (label + "-basis"), [], peel, blocks)[0]
                pkg = prep(label + "-package", source, old, basis)
                recovered, log = solve(label + "-reuse", basis, 0, {"reuse_matrix": str(pkg)}, roots=roots)
                counts(log, wanted)
                reference, _ = solve(label + "-cold", basis, 0, {}, roots=roots)
                report[label] = compare_runs(reference, recovered)

            stale, log = solve("stale", old, 0, opts)
            counts(log, (0, 20))
            report["stale"] = compare_runs(source, stale)
            broken = shutil.copytree(package, root / "damaged-package")
            with (broken / "block-1.bin").open("ab") as stream:
                stream.write(b"x")
            fallback, log = solve("partial-fallback", new, 0, {"reuse_matrix": str(broken)})
            counts(log, (4, 16))
            report["damaged"] = compare_runs(cold, fallback)
            bad = shutil.copytree(source, root / "bad-checksum")
            with (bad / "case.rci.restart").open("ab") as stream:
                stream.write(b"x")
            prep("bad-restart", bad, old, new, negative="trailing restart")
            corr, log = solve("corrections", new, 0, opts, flags={"normal_mass_shift": True})
            counts(log, (0, 20))
            assert list(corr.glob("*.settings")) and "corrections differ" in log
            correction_full, _ = solve("corrections-full", new, 0, {}, flags={"normal_mass_shift": True})
            report["correction_fallback"] = compare_runs(correction_full, corr)
            # An on-disk orbital phase change reaches the effective interpolated P and Q.
            raw = bytearray((radial / "case.initial.wfn").read_bytes())
            n, npts = struct.unpack_from("<2i", raw, 8)
            assert n == len(peel)
            start = 16 + n * 32 + npts * 8
            components = np.frombuffer(raw, dtype="<f8", count=2 * npts, offset=start)
            components *= -1
            (origin,) = struct.unpack_from("<d", raw, 40)
            struct.pack_into("<d", raw, 40, -origin)
            changed = root / "phase.wfn"
            changed.write_bytes(raw)
            fallback, log = solve("phase", new, 0, opts, wave=changed)
            counts(log, (0, 20))
            assert "radial orbitals" in log
            changed_cold, _ = solve("phase-full", new, 0, {}, wave=changed)
            report["phase"] = compare_runs(changed_cold, fallback)

    # An algebraic degeneracy control. Two disjoint four-electron configurations differ by
    # four replacements. s and p- shells both have j=1/2 and are angularly orthogonal.
    # Equal large components in the two kappa sectors and Q=0 give equal diagonals.
    labels = ["1s", "2s", "3s", "4s", "5s", "6s", "2p-", "3p-"]
    configs = [Record((Shell(labels[i], 2), Shell(labels[i + 1], 2)), 0) for i in (0, 6, 2, 4)]
    prior_basis = write_fixture(root / "cluster-old-basis", [], labels, [[configs[i] for i in (2, 0, 1)]])[0]
    next_basis = write_fixture(root / "cluster-new-basis", [], labels, [[configs[i] for i in (1, 3, 0, 2)]])[0]
    template = root / "cluster-orbitals"
    install(template, next_basis)
    execute([str(args.binaries / "wfn-estimator")], template, estimate(), name="estimate")
    raw = bytearray((template / "case.initial.wfn").read_bytes())
    count, points = struct.unpack_from("<ii", raw, 8)
    assert count == len(labels)
    data_start = 16 + 32 * count + points * 8
    stride = 16 * points
    for i in range(count):
        raw[data_start + stride * i + points * 8 : data_start + stride * (i + 1)] = bytes(points * 8)
    for src, dst in ((0, 6), (1, 7)):
        # Keep the target n and kappa; copy the radial extent, energy, origin, and both components.
        raw[16 + 32 * dst + 8 : 16 + 32 * (dst + 1)] = raw[16 + 32 * src + 8 : 16 + 32 * (src + 1)]
        raw[data_start + stride * dst : data_start + stride * (dst + 1)] = raw[
            data_start + stride * src : data_start + stride * (src + 1)
        ]
    wave = template / "cluster.wfn"
    wave.write_bytes(raw)
    source, _ = solve("cluster-source", prior_basis, 0, {"save_matrix_source": True}, wave=wave, roots=("1-2",))
    pkg = prep("cluster-package", source, prior_basis, next_basis)
    cand, log = solve("cluster-target", next_basis, 0, {"reuse_matrix": str(pkg)}, wave=wave, roots=("1-2",))
    counts(log, (3, 7))
    reference, _ = solve("cluster-full", next_basis, 0, {}, wave=wave, roots=("1-2",))
    report["degenerate"] = compare_runs(reference, cand, degenerate=True)
    for work in (reference, cand):
        section = (
            (work / "case.cisum")
            .read_text()
            .split("Weights of major contributors to ASF:", 1)[1]
            .split("Self Energy", 1)[0]
        )
        indices = re.findall(r"^\s*((?:\d+[ \t]+){3}\d+)[ \t]*$", section, re.MULTILINE)
        assert len(indices) == 2 and all(sorted(map(int, row.split())) == [1, 2, 3, 4] for row in indices), (
            section
        )

    # Independent angular mapping. Same shells admit invariant values,
    # added empty shells admit only ordered operands, including reversed-row gaps.
    for label, old_peel in (("embed", peel[:4]), ("reorder", peel)):
        parent = write_fixture(root / f"{label}-parent", [], old_peel, [even[:4]])[0]
        child = write_fixture(
            root / f"{label}-child", [], peel, [[even[i] for i in (0, 3, 1, 2, 4)]]
        )[0]
        storage = root / f"{label}-cache"
        source_dir = root / f"{label}-shards"
        install(source_dir, parent)
        execute(
            [
                args.mpiexec,
                args.numproc_flag,
                "2",
                str(args.binaries / "spin-angular_mpi"),
            ],
            source_dir,
            angular(
                write_ci_order=True,
                shared_cache_root=str(storage),
                shared_cache_max_bytes=67108864,
            ),
            name="source",
        )
        mapping = root / f"{label}-map"
        subprocess.run(
            [
                sys.executable,
                str(SUITE / "scripts/prepare_ci_angular_map.py"),
                "--source",
                str(parent),
                "--source-header",
                str(parent.with_name("csfs_header.toml")),
                "--target",
                str(child),
                "--target-header",
                str(child.with_name("csfs_header.toml")),
                "--output",
                str(mapping),
                "--source-ranks",
                "2",
                "--rcsfs",
                str(rcsfs),
            ],
            check=True,
            cwd=root,
        )
        assert struct.unpack_from(
            "<5i", (mapping / "ci-map.bin").read_bytes(), 144
        ) == (1, 4, 2, 3, 0)
        opts = {
            "angular_source": "explicit",
            "angular_source_path": str(source_dir),
            "shared_cache_root": str(storage),
            "angular_map": str(mapping),
            "shared_cache": "read",
            "shared_cache_parts": "all",
        }
        if label == "reorder":
            solve(
                label + "-save",
                parent,
                2,
                {
                    "angular_source": "off",
                    "shared_cache": "read_write",
                    "shared_cache_parts": "all",
                    "shared_cache_max_bytes": 67108864,
                    "shared_cache_root": str(storage),
                },
                roots=("1-2",),
            )
        ranks = 2 if label == "reorder" else 1
        cold, _ = solve(
            label + "-cold",
            child,
            ranks,
            {"angular_source": "off", "shared_cache": "off"},
            roots=("1-2",),
        )
        candidate, log = solve(label + "-mapped", child, ranks, opts, roots=("1-2",))
        compare_runs(cold, candidate)
        assert (candidate / "case.cimix").read_bytes() == (
            cold / "case.cimix"
        ).read_bytes()
        assert "index=true" in log and "CI import rank=" in log, log
        if label == "reorder":
            assert (
                sum(
                    map(
                        int, re.findall(r"CI mapped invariant rank=\d+ hits=(\d+)", log)
                    )
                )
                > 0
            ), log
            assert "CI radial Slater/Breit1/Breit2 hits T" in log, log
        else:
            assert sum(map(int, re.findall(r" V=(\d+) Breit=", log))) > 0, log

    # Seven 0+ Ni I CSFs and the matching physical orbitals shipped with the Suite.
    ni = root / "ni"
    ni.mkdir()
    with (SUITE / "data/test.c").open() as text:
        header = [next(text) for _ in range(5)]
        states = ["".join(next(text) for _ in range(3)) for _ in range(7)]
    for label, order in (("prior", [0, 1, 3, 4, 6]), ("next", [6, 2, 0, 5, 1, 4]), ("closed", [0])):
        text = ni / (label + ".c")
        text.write_text("".join(header) + "".join(states[i] for i in order))
        subprocess.run([rcsfs, "convert", text, label + "_desc.parquet"], cwd=ni, check=True)
    prior = ni / "prior_desc.parquet"
    following = ni / "next_desc.parquet"
    ni_wave = SUITE / "data/test.wfn"
    source, _ = solve("ni-source", prior, 2, {"save_matrix_source": True}, wave=ni_wave, roots=("1-2",))
    pkg = prep("ni-package", source, prior, following)
    ni_opts = {"reuse_matrix": str(pkg)}
    target, log = solve("ni-target", following, 2, ni_opts, wave=ni_wave, roots=("1-2",))
    counts(log, (7, 14))
    full, _ = solve("ni-full", following, 2, {}, wave=ni_wave, roots=("1-2",))
    report["ni"] = compare_runs(full, target)
    # The first target row was last in the source. Screened missing
    # columns are no more reusable than nonzero columns across a reversal.
    row_map = (pkg / "ci-map.bin").read_bytes()
    assert struct.unpack_from("<6i", row_map, 144) == (5, 0, 1, 0, 2, 4)
    for defect, rowmap in (("repeat", (5,0,1,0,1,4)), ("bounds",(6,0,1,0,2,4))):
        broken=shutil.copytree(pkg,root / ("bad-map-" + defect))
        payload=broken / "block-1.bin"
        raw=bytearray(payload.read_bytes())
        struct.pack_into("<6i",raw,280,*rowmap)
        payload.write_bytes(raw)
        payload.with_suffix(".sha256").write_text(hashlib.sha256(raw).hexdigest()+"\n")
        again, log=solve("map-"+defect,following,2,{"reuse_matrix":str(broken)},wave=ni_wave,roots=("1-2",))
        counts(log,(0,21))
        compare_runs(full,again)
    production = {"breit": True, "vacuum_polarization": True, "self_energy": True, "self_energy_max_n": 5}
    with_mass = dict(production, transverse_photon_frequency_scale=1e-6, normal_mass_shift=True,
                     specific_mass_shift=True, self_energy_max_n=3)
    for label, src_ranks, dst_ranks, flags in (
        ("production-serial", 0, 0, production),
        ("production-mpi", 2, 4, production),
        ("all-corrections", 0, 2, with_mass),
    ):
        sealed, _ = solve(
            label + "-source",
            prior,
            src_ranks,
            {"save_matrix_source": True},
            wave=ni_wave,
            flags=flags,
            roots=("1-2",),
        )
        package = prep(label + "-package", sealed, prior, following)
        opts = {"reuse_matrix": str(package), "save_matrix_source": True}
        target, log = solve(
            label + "-target", following, dst_ranks, opts, wave=ni_wave, flags=flags, roots=("1-2",)
        )
        counts(log, (6, 15))
        reference, _ = solve(
            label + "-full", following, dst_ranks, {}, wave=ni_wave, flags=flags, roots=("1-2",)
        )
        report[label] = compare_runs(reference, target)
        assert abs(matrices(target, [6])[2][0]) > CUTOFF
        if label == "production-serial":
            for option, changed_flags, diagnostic in (
                ("self-limit", dict(production, self_energy_max_n=3), "self-energy cutoff"),
                ("self-off", {"breit": True, "vacuum_polarization": True}, "correction flags"),
                ("frequency", dict(production, transverse_photon_frequency_scale=1e-6), "settings differ"),
                ("vacuum-off", dict(production, vacuum_polarization=False), "correction flags"),
                ("mass-on", dict(production, normal_mass_shift=True), "correction flags"),
            ):
                fallback, log = solve(
                    option, following, 0, opts, wave=ni_wave, flags=changed_flags, roots=("1-2",)
                )
                counts(log, (0, 21))
                assert diagnostic in log, log
                full, _ = solve(
                    option + "-full", following, 0, {}, wave=ni_wave, flags=changed_flags, roots=("1-2",)
                )
                report[option] = compare_runs(full, fallback)
                if option == "frequency":
                    verify = [sys.executable, str(SUITE / "scripts/prepare_rci_matrix.py"), "verify-source",
                              "--source", str(following), "--source-restart", str(target / "case.rci.restart"), "--mixing"]
                    subprocess.run([*verify, str(target / "case.cimix")], check=True)
                    mixed = subprocess.run([*verify, str(full / "case.cimix")], text=True, capture_output=True, check=False)
                    assert mixed.returncode and "mixing checksum mismatch" in mixed.stderr, mixed.stderr
            altered = shutil.copytree(package, root / "altered-self-energy")
            blockfile = altered / "block-1.bin"
            data = bytearray(blockfile.read_bytes())
            orbitals = struct.unpack("<64s5i16s", records(sealed / "case.rci.restart")[1])[3]
            offset = struct.calcsize("<8s64s64s2d2i48s64s2i") + orbitals
            (value,) = struct.unpack_from("<d", data, offset)
            struct.pack_into("<d", data, offset, value + 0.1)
            blockfile.write_bytes(data)
            blockfile.with_suffix(".sha256").write_text(hashlib.sha256(data).hexdigest() + "\n")
            fallback, log = solve(
                "orbital-se-guard",
                following,
                0,
                {"reuse_matrix": str(altered)},
                wave=ni_wave,
                flags=production,
                roots=("1-2",),
            )
            counts(log, (0, 21))
            assert "effective orbital self-energy differs" in log
            report["orbital-se-guard"] = compare_runs(reference, fallback)
            corrupt = shutil.copytree(sealed, root / "bad-settings")
            with (corrupt / "case.rci.restart.settings").open("ab") as stream:
                stream.write(b"x")
            prep("rejected-settings", corrupt, prior, following, negative="settings checksum")
        if label == "all-corrections":
            fallback, log = solve(
                "changed-mass", following, 0, opts, wave=ni_wave, flags=flags, roots=("1-2",), nuclear_mass=60.0
            )
            counts(log, (0, 21))
            full, _ = solve(
                "changed-mass-full",
                following,
                0,
                {},
                wave=ni_wave,
                flags=flags,
                roots=("1-2",),
                nuclear_mass=60.0,
            )
            report["changed-mass"] = compare_runs(full, fallback)
        if label == "production-mpi":
            # Independently resume the *target* and also use it as a corrected source on a new layout.
            resumed = shutil.copytree(target, root / "production-resume")
            cmd = [args.mpiexec, args.numproc_flag, str(dst_ranks), str(args.binaries / "ci-solver_mpi")]
            execute(cmd, resumed, ci(restart=True, self_energy=True), name="restart")
            report["production-restart"] = compare_runs(reference, resumed)
            reverse = prep("production-reverse", target, following, prior)
            chained, log = solve(
                "production-chained",
                prior,
                2,
                {"reuse_matrix": str(reverse)},
                wave=ni_wave,
                flags=flags,
                roots=("1-2",),
            )
            counts(log, (6, 9))
            report["production-chained"] = compare_runs(sealed, chained)

    # Same operator and wavefunctions, but 4s is full only throughout the old singleton block.
    singleton = ni / "closed_desc.parquet"
    sealed, _ = solve(
        "ni-closed-source", singleton, 0, {"save_matrix_source": True}, wave=ni_wave, flags=production, roots=("1",)
    )
    closed_package = prep("ni-closed-package", sealed, singleton, following)
    corrected, log = solve(
        "ni-breit-guard",
        following,
        2,
        {"reuse_matrix": str(closed_package)},
        wave=ni_wave,
        flags=production,
        roots=("1-2",),
    )
    counts(log, (0, 21))
    assert "Breit common full-shell classification differs" in log
    reference, _ = solve("ni-breit-cold", following, 2, {}, wave=ni_wave, flags=production, roots=("1-2",))
    report["changed-full-shells"] = compare_runs(reference, corrected)
    assert (reference / "case.cimix").read_bytes() == (corrected / "case.cimix").read_bytes()
    for file in reference.rglob("*.restart"):
        left = records(file)
        right = records(corrected / file.relative_to(reference))
        # Independent MPI runs have distinct 128-bit IDs in the basis identity.
        assert left[0] == right[0] == b"RCI-MPI3"
        assert left[1][:84] == right[1][:84]
        assert left[1][84:] != right[1][84:]
        assert left[2:] == right[2:]

    # The same guard applies to mapped invariant pairs and signed raw
    # Breit records. The one common source row has a different full shell.
    directory = root / "full-shell-cache"
    shared = {"shared_cache_root": str(directory), "shared_cache_parts": "all"}
    source, _ = solve(
        "shell-seed",
        singleton,
        0,
        {
            **shared,
            "angular_source": "off",
            "shared_cache": "read_write",
            "shared_cache_max_bytes": 67108864,
            "save_matrix_source": True,
        },
        wave=ni_wave,
        flags=production,
        roots=("1",),
    )
    shell_map = prep("shell-map", source, singleton, following)
    serial_ref, _ = solve(
        "shell-independent",
        following,
        0,
        {"shared_cache": "off", "angular_source": "off"},
        wave=ni_wave,
        flags=production,
        roots=("1-2",),
    )
    candidate, log = solve(
        "shell-guard",
        following,
        0,
        {
            **shared,
            "shared_cache": "read",
            "angular_source": "auto",
            "reuse_matrix": str(shell_map),
        },
        wave=ni_wave,
        flags=production,
        roots=("1-2",),
    )
    assert "shell_rejected=1" in log and "guarded=1" in log, log
    assert "Breit common full-shell classification differs" in log, log
    report["mapped-shell-guard"] = compare_runs(serial_ref, candidate)
    assert (serial_ref / "case.cimix").read_bytes() == (
        candidate / "case.cimix"
    ).read_bytes()

    # Only the even block loses its common full shell. The odd block still reuses five pairs.
    mixed_basis = write_fixture(
        root / "mixed-core-basis", [], peel, [[even[0]], [odd[i] for i in (1, 2, 3, 4)]]
    )[0]
    mixed_source, _ = solve(
        "mixed-core-source", mixed_basis, 0, {"save_matrix_source": True}, flags=production, roots=("1", "1-2")
    )
    package = prep("mixed-core-package", mixed_source, mixed_basis, new)
    candidate, log = solve("mixed-core-target", new, 2, {"reuse_matrix": str(package)}, flags=production)
    counts(log, (4, 16))
    assert "RCI recompute block 2: Breit common full-shell classification differs" in log
    full, _ = solve("mixed-core-full", new, 2, {}, flags=production)
    report["mixed-core"] = compare_runs(full, candidate)

    if args.ml:
        from ml_CSFs_selection_scripts.ml_csf_choosing.ml_module.csf_datasets import (
            write_selection,
        )

        pool = root / "mlpool_desc.parquet"
        subprocess.run([rcsfs, "convert", str(root / "pool/rcsf.inp"), pool.name], cwd=root, check=True)
        sampled = []
        for label, indices in (("previous", [0, 1, 2, 3, 6, 7, 8, 9]), ("next", [0, 2, 3, 4, 5, 7, 8, 9])):
            desc = root / (label + "_desc.parquet")
            npy = root / (label + "-sampled.npy")
            write_selection(pool, indices, desc, indices_output=npy)
            sampled.append((desc, npy))
        (prev, idx1), (following, idx2) = sampled
        source, _ = solve("ml-source", prev, 0, {"save_matrix_source": True})
        extra = ["--pool", str(pool), "--source-indices", str(idx1), "--target-indices", str(idx2)]
        # Keep only Parquet files in this directory. Both headers must follow the explicit CLI arguments.
        data = root / "sampled-descriptors"
        data.mkdir()
        for path in (prev, following):
            (data / path.name).symlink_to(path)
        package = prep(
            "ml-package", source, data / prev.name, data / following.name, *extra,
            source_header=root / "previous_header.toml", target_header=root / "next_header.toml",
        )
        target, log = solve("ml-target", following, 2, {"reuse_matrix": str(package)})
        counts(log, (12, 8))
        reference, _ = solve("ml-full", following, 2, {})
        report["ml"] = compare_runs(reference, target)
        sealed, _ = solve("ml-corrected-source", prev, 0, {"save_matrix_source": True}, flags=production)
        package = prep("ml-corrected-package", sealed, prev, following, *extra)
        target, log = solve(
            "ml-corrected-target", following, 2, {"reuse_matrix": str(package)}, flags=production
        )
        reference, _ = solve("ml-corrected-full", following, 2, {}, flags=production)
        report["ml-corrected"] = compare_runs(reference, target)
        counts(log, (11, 9))
        with idx2.open("ab") as stream:
            stream.write(b"x")
        prep("ml-stale", source, prev, following, *extra, negative="checksum")
    (root / "results.json").write_text(json.dumps(report, indent=2) + "\n")
    print(json.dumps(report))


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("binaries", type=Path)
    parser.add_argument("--mpiexec", required=True)
    parser.add_argument("--numproc-flag", default="-n")
    parser.add_argument("--ml", action="store_true")
    parser.add_argument("--work", type=Path)
    args = parser.parse_args()
    args.binaries = args.binaries.resolve()
    if args.work:
        args.work.mkdir()
        run(args.work, args)
    else:
        with tempfile.TemporaryDirectory(prefix="rci-cross-basis-") as folder:
            run(Path(folder), args)
