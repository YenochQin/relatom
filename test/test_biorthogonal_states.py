"""Exercise biorthogonal transforms on one- and two-electron states with a known radial rotation."""

from __future__ import annotations

import argparse
import fcntl
import json
import math
import os
import shutil
import struct
import subprocess
import tempfile
from itertools import zip_longest
from pathlib import Path

from relatom_config import config, diagnostic, report_values, write_config

from mixing_stream import Block, read_stream, write_stream
from native_fixture import descriptors, write_radial_stream
from rmcdhf.compare_rwfn import Orbital, read_radial_stream

H = 0.05
RNT = 2e-6
GRID = [RNT * math.expm1(H * i) for i in range(590)]
CASES = {
    "forward": ((1, 2), (1, 2)),
    "reverse": ((2, 1), (2, 1)),
    "extra_left": ((1, 2), (1,)),
    "extra_right": ((1,), (1, 2)),
    "mismatch": ((1, 2), (2, 1)),
    "unordered": ((2, 1, 3), (2, 1, 3)),
    "singular": ((1, 2), (1, 2)),
    "missing_initial": ((1, 2), (1, 2)),
    "missing_final": ((1, 2), (1, 2)),
}
ISOTOPE = (
    "&isodata\n"
    "    nuclear_charge = 1\n    nuclear_mass_number = 1\n"
    "    fermi_diffuseness_fm = 0.5233875553\n    fermi_half_density_radius_fm = 1\n"
    "    nuclear_mass_u = 1\n    nuclear_spin = 0.5\n"
    "    nuclear_magnetic_dipole_moment = 1\n    nuclear_electric_quadrupole_moment = 0\n/\n"
)


def orbital_values(n: int, right: bool, singular: bool, r: float) -> float:
    a = 2 * math.exp(-r)
    b = (2 - r) * math.exp(-r / 2) / math.sqrt(8)
    if right:
        a, b = 0.8 * a + 0.6 * b, -0.6 * a + 0.8 * b
    if n == 3:
        return 2 * (27 - 18 * r + 2 * r * r) * math.exp(-r / 3) / (81 * math.sqrt(3))
    return a if n == 1 or singular else b


def state(
    work: Path,
    name: str,
    order: tuple[int, ...],
    singular: bool,
    *,
    swap_csfs: bool = False,
    omit_radial_orbital: int | None = None,
) -> None:
    csf = work / f"{name}.c"
    csf.write_text(
        "Core subshells:\n\nPeel subshells:\n"
        + " ".join(f"{n:3d}s" for n in order)
        + "\nCSF(s):\n"
        + "".join(
            f"  {n}s ( 1)\n      1/2\n       1/2+\n"
            for n in (order[::-1] if swap_csfs else order)
        )
    )
    descriptors(csf)
    csf.unlink()
    right = name == "right"
    rows = []
    for n in order:
        if n == omit_radial_orbital:
            continue
        origin = orbital_values(n, right, singular, 0.0) / math.hypot(1, 0.05)
        p = [
            r * orbital_values(n, right, singular, r) / math.hypot(1, 0.05)
            for r in GRID
        ]
        rows.append((n, -1, 0.5 / n**2, origin, p, [0.05 * v for v in p]))
    write_radial_stream(work / f"{name}.wfn", GRID, rows)
    coeff = [1.0] if len(order) == 1 else [0.8, 0.6, 0.0][: len(order)]
    block = Block(1, 1, len(order), [1], [-0.5], struct.pack(f"<{len(order)}d", *coeff))
    write_stream(
        work / f"{name}.mix", 1, len(order), [block], work / f"{name}_desc.parquet"
    )


def overlap(a: Orbital, b: Orbital) -> float:
    # Trapezoidal rule in the uniform log-grid coordinate. Both endpoint terms vanish.
    size = min(len(a.r), len(b.r))
    assert a.r[:size] == b.r[:size]
    return H * math.fsum(
        (r + RNT) * (pa * pb + qa * qb)
        for r, pa, pb, qa, qb in zip(a.r, a.p, b.p, a.q, b.q)
    )


def expansion(
    basis: dict[tuple[int, int], Orbital],
    order: tuple[int, ...],
    vector: tuple[float, ...],
    component: str,
) -> list[float]:
    parts = [getattr(basis[n, -1], component) for n in order]
    return [
        math.fsum(c * v for c, v in zip(vector, row, strict=True))
        for row in zip_longest(*parts, fillvalue=0.0)
    ]


def check_result(
    work: Path, orders: tuple[tuple[int, ...], tuple[int, ...]]
) -> dict[str, float]:
    outputs = []
    coefficients = []
    state_error = 0.0
    origin_error = 0.0
    pair = work / "biorth/left/right/mcdhf"
    assert (pair / "manifest").is_file()
    for stem, side, order in zip(("left", "right"), ("initial", "final"), orders, strict=True):
        original = read_radial_stream(work / f"{stem}.wfn")
        result = read_radial_stream(pair / f"{side}.biorth.wfn")
        assert set(original) == set(result) == {(n, -1) for n in order}
        outputs.append([result[n, -1] for n in order])
        vectors = []
        for mixing_path in (work / f"{stem}.mix", pair / f"{side}.biorth.mix"):
            (block,) = read_stream(
                mixing_path, work / f"{stem}_desc.parquet"
            )
            assert (
                block.two_j,
                block.parity,
                block.csf_count,
                block.roots,
                block.energies,
            ) == (1, 1, len(order), [1], [-0.5])
            vectors.append(struct.unpack(f"<{len(order)}d", block.coefficients))
            assert all(math.isfinite(c) for c in vectors[-1])
        coefficients.append((vectors[0], vectors[1]))
        # A one-electron CSF is the orbital itself, so CI compensation must preserve its spinor.
        for n in order:
            a, b = original[n, -1], result[n, -1]
            assert all(
                math.isfinite(v)
                for orb in (a, b)
                for values in (orb.p, orb.q, orb.r)
                for v in values
            )
            assert all(
                math.isclose(r, s, rel_tol=1e-12, abs_tol=1e-18)
                for r, s in zip(a.r, b.r)
            )
        original_origin = math.fsum(c * original[n, -1].origin for c, n in zip(vectors[0], order, strict=True))
        rotated_origin = math.fsum(c * result[n, -1].origin for c, n in zip(vectors[1], order, strict=True))
        origin_error = max(origin_error, abs(original_origin - rotated_origin))
        for component in ("p", "q"):
            before = expansion(original, order, vectors[0], component)
            after = expansion(result, order, vectors[1], component)
            state_error = max(
                state_error,
                max(abs(x - y) for x, y in zip_longest(before, after, fillvalue=0.0)),
            )
    gram_error = max(
        abs(overlap(a, b) - int(i == j))
        for i, a in enumerate(outputs[0])
        for j, b in enumerate(outputs[1])
    )
    # Evaluate the identity operator between the two physical states.
    rotation = ((0.8, -0.6), (0.6, 0.8))
    expected = math.fsum(
        coefficients[0][0][i] * rotation[a - 1][b - 1] * coefficients[1][0][j]
        for i, a in enumerate(orders[0])
        for j, b in enumerate(orders[1])
    )
    transformed = math.fsum(
        coefficients[0][1][i] * overlap(a, b) * coefficients[1][1][j]
        for i, a in enumerate(outputs[0])
        for j, b in enumerate(outputs[1])
    )
    return {
        "overlap_error": gram_error,
        "spinor_error": state_error,
        "origin_error": origin_error,
        "matrix_element_error": abs(expected - transformed),
    }


def biorth(final: str = "right", source: str = "mcdhf", **options: object) -> str:
    return config("left", "biorthtransform", final_state=final, source=source, **options)


def execute(
    work: Path,
    binary: Path,
    launcher: list[str],
    settings: str | None = None,
    tag: str = "output",
    profile: str = "",
) -> tuple[int, str]:
    write_config(work, settings or biorth())
    run = subprocess.run(
        [*launcher, str(diagnostic(binary) if profile else binary)],
        check=False,
        cwd=work,
        stdin=subprocess.DEVNULL,
        text=True,
        capture_output=True,
        timeout=45,
        env=os.environ
        | {"RELATOM_BIORTH_PROFILE": profile}
        | {"OMP_NUM_THREADS": "1", "OPENBLAS_NUM_THREADS": "1"},
    )
    log = run.stdout + run.stderr
    assert "Rebuilding incompatible" not in run.stdout and "Angular data read from file:" not in run.stderr, log
    (work / f"{tag}.log").write_text(log)
    (work / f"{tag}.exit").write_text(f"{run.returncode}\n")
    return run.returncode, log


def run_case(root: Path, label: str, binary: Path, launcher: list[str]) -> None:
    work = root / label
    work.mkdir()
    (work / "nucleus.nml").write_text(ISOTOPE)
    orders = CASES[label]
    for stem, order in zip(("left", "right"), orders, strict=True):
        missing = (label, stem) in (("missing_initial", "left"), ("missing_final", "right"))
        state(work, stem, order, label == "singular" and stem == "right", omit_radial_orbital=2 if missing else None)
    scratch_dirs = [work / rank for rank in ("000", "001")] if launcher else [work]
    for directory in scratch_dirs:
        directory.mkdir(exist_ok=True)
        (directory / "fort.81").write_bytes(b"existing calculation file")
    code, log = execute(work, binary, launcher)
    for directory in scratch_dirs:
        assert (directory / "fort.81").read_bytes() == b"existing calculation file"
    errors = {
        "mismatch": "initial and final orbital order must match",
        "unordered": "orbital order is neither normal nor reversed",
        "singular": "singular biorthogonal overlap matrix",
        "missing_initial": "missing required initial-state orbitals",
        "missing_final": "missing required final-state orbitals",
    }
    if label in errors:
        assert (
            code != 0
            and errors[label] in log.lower()
            and "Calculation Completed :" not in log
        ), (work, log)
        assert not list(work.rglob("manifest")), work
        if label.startswith("missing_"):
            assert "Overlap matrix before orbital rotations" not in log, (work, log)
    else:
        assert code == 0 and "Calculation Completed :" in log, (work, log)
        ordering = "Reverse" if label == "reverse" else "Normal"
        assert log.count("orbital ordering") == 1 and f"{ordering} orbital ordering" in log, log
        assert log.count("initial_orbital_count = ") == log.count("final_orbital_count   = ") == 1, (work, log)
        metrics = check_result(work, orders)
        print(label, metrics, flush=True)
        (work / "metrics.json").write_text(json.dumps(metrics) + "\n")
        assert all(math.isfinite(x) and x < 1e-10 for x in metrics.values()), (
            work,
            metrics,
        )


def check_rotated_support(root: Path, binary: Path, launcher: list[str]) -> None:
    # These inputs describe the same two orbitals. Only the recorded extent of
    # the zero-ended 2s differs. Its rotation mixes in the longer 1s tail.
    reference = root / "forward"
    results = {}
    short_points = 300
    for mode in ("short", "padded", "invalid"):
        work = root / f"support-{mode}"
        work.mkdir()
        for source in reference.iterdir():
            if source.suffix in (".nml", ".toml", ".parquet", ".mix"):
                shutil.copyfile(source, work / source.name)
        for stem in ("left", "right"):
            rows = []
            for orb in read_radial_stream(reference / f"{stem}.wfn").values():
                p, q = orb.p, orb.q
                if orb.n == 2:
                    # A smooth cutoff leaves a zero buffer before the shorter endpoint.
                    taper = [min(1.0, max(0.0, (275 - j) / 20)) for j in range(len(p))]
                    p = [v * w for v, w in zip(p, taper, strict=True)]
                    q = [v * w for v, w in zip(q, taper, strict=True)]
                    if mode == "short":
                        p, q = p[:short_points], q[:short_points]
                    elif mode == "invalid" and stem == "right":
                        p, q = p[:2], q[:2]
                rows.append((orb.n, orb.kappa, orb.energy, orb.origin, p, q))
            write_radial_stream(work / f"{stem}.wfn", GRID, rows)
        code, log = execute(work, binary, launcher)
        if mode == "invalid":
            assert code != 0 and "fewer than three supported target points" in log, log
            assert not list(work.rglob("manifest"))
            continue
        assert code == 0 and "Calculation Completed :" in log, (work, log)
        pair = work / "biorth/left/right/mcdhf"
        for side in ("initial", "final"):
            result = read_radial_stream(pair / f"{side}.biorth.wfn")
            for key, orbital in result.items():
                # For these analytic s orbitals P(r)/r is regular. Extrapolate
                # the first two nonzero samples to obtain P0 independently.
                r1, r2 = orbital.r[1:3]
                p1, p2 = orbital.p[1:3]
                origin = (r2 * p1 / r1 - r1 * p2 / r2) / (r2 - r1)
                assert math.isclose(orbital.origin, origin, rel_tol=1e-10, abs_tol=1e-12), (side, key, orbital.origin, origin)
            results[mode, side] = result
    for side in ("initial", "final"):
        short, padded = results["short", side], results["padded", side]
        for key, orbital in short.items():
            control = padded[key]
            assert orbital.r == control.r and orbital.origin == control.origin, (side, key)
            assert orbital.p == control.p and orbital.q == control.q, (side, key)
        assert any(short[2, -1].p[short_points:]) and any(short[2, -1].q[short_points:]), side


def check_scalar_transfers(root: Path, binary: Path, launcher: list[str]) -> None:
    """Exercise both directions of the singlet transfer and a triplet without transfers."""
    work = root / "scalar"
    work.mkdir()
    (work / "nucleus.nml").write_text(ISOTOPE)
    for stem in ("left", "right"):
        shutil.copyfile(root / "forward" / f"{stem}.wfn", work / f"{stem}.wfn")
        csf = work / f"{stem}.c"
        csf.write_text(
            "Core subshells:\n\nPeel subshells:\n  1s   2s\nCSF(s):\n"
            "  1s ( 2)\n\n         0+\n"
            "  1s ( 1)  2s ( 1)\n      1/2      1/2\n                  0+\n"
            "  2s ( 2)\n\n         0+\n *\n"
            "  1s ( 1)  2s ( 1)\n      1/2      1/2\n                  1+\n"
        )
        descriptors(csf)
        blocks = [
            Block(0, 1, 3, [1], [-1.0], struct.pack("<3d", 0.48, 0.64, 0.6)),
            Block(2, 1, 1, [1], [-0.8], struct.pack("<d", 1.0)),
        ]
        write_stream(work / f"{stem}.mix", 2, 2, blocks, work / f"{stem}_desc.parquet")

    code, log = execute(work, binary, launcher, profile="trace")
    assert code == 0, log
    fields = [line.split() for line in log.splitlines() if line.startswith("BIO_")]
    records = [row for row in fields if row[0] == "BIO_RECORD"]
    assert len(records) == 8
    for side in ("1", "2"):
        pairs = [row[8] for row in records if row[1] == side]
        assert len(set(pairs)) == 2 and all(pairs.count(key) == 2 for key in pairs)
        assert {(row[6], row[7]) for row in records if row[1] == side} == {
            ("1", "2"), ("2", "1"), ("2", "3"), ("3", "2")
        }
    for row in records:
        assert row[3] == "1" and row[6] != row[7], row
        weight = struct.unpack(">d", bytes.fromhex(row[-1]))[0]
        assert math.isclose(weight, math.sqrt(2), rel_tol=2e-15), row
    # Block two has a single row (global index 4), and no allowed transfer.
    rows = [r for r in fields if r[0] == "BIO_OCCUPATION" and r[1] == "1" and r[3] == "2"]
    assert len(rows) == 2 and all(r[6:8] == ["4", "1"] for r in rows), rows
    factor = next(r[-1] for r in rows if r[5] == "1")
    assert factor != "3FF0000000000000"
    occupied = [r for r in fields if r[:3] == ["BIO_VECTOR", "occupied", "1"] and r[4:7] == ["2", "1", "1"]]
    assert len(occupied) == (2 if launcher else 1) and all(r[-1] == factor for r in occupied)
    code, warm = execute(work, binary, launcher, tag="reuse", profile="trace")
    assert code == 0 and "BIO_GENERATE " not in warm, warm
    assert sorted(line for line in log.splitlines() if line.startswith("BIO_VECTOR ")) == sorted(
        line for line in warm.splitlines() if line.startswith("BIO_VECTOR ")
    )


def check_streams(work: Path, reader: Path | None, ranks: int, blocks: int, selected: int, count: int) -> None:
    if reader is None:
        return
    for side, stem in enumerate(("left", "right"), 1):
        caches = sorted(work.rglob(f"{stem}.biorth.angular.cache"))
        assert len(caches) == ranks
        total = 0
        for rank, cache in enumerate(caches):
            result = subprocess.check_output([reader, cache], text=True)
            *identity, contributions = map(int, result.split())
            assert identity == [side, ranks, rank, blocks, selected], result
            total += contributions
        assert total == count


def check_caches(root: Path, binary: Path, launcher: list[str], reader: Path | None) -> None:
    work = root / "forward"

    def repeat(tag: str, settings: str | None = None, profile: str = "") -> str:
        code, log = execute(work, binary, launcher, settings, tag, profile)
        assert code == 0 and "Calculation Completed :" in log, (tag, log)
        return log

    pair = work / "biorth/left/right/mcdhf"
    expected = {p: p.read_bytes() for p in pair.glob("*.biorth.*")}
    ranks = 2 if launcher else 1
    same = repeat("same", biorth("left"))
    assert "Use the original orbital and mixing files." in same and "[Output]" not in same
    assert "Transformation of all J symmetries?" not in same
    warm = repeat("warm", profile="1")
    assert "Angular data read from file:" not in warm.split("[Biorthogonal transformation]")[0]
    assert "Initial cache" not in warm and "Final cache" not in warm
    assert warm.count("BIO_CACHE ") == warm.count("BIO_TRANSFORM ") == 2 * ranks, warm
    tables = [line.split() for line in warm.splitlines() if line.startswith("BIO_TABLE ")]
    assert len(tables) == 2 * ranks
    assert all(list(map(int, row[3:6])) == [2 // ranks, 2, 4 // ranks] for row in tables)
    assert "BIO_GENERATE " not in warm and "BIO_REPLAY " not in warm, warm
    assert warm.count("Angular data read from file:") == 2 * ranks, warm
    if launcher:
        for rank in range(ranks):
            assert warm.count(f"Rank {rank}: Angular data read from file:") == 2, warm
    donor = root / "donor"
    donor.mkdir()
    (donor / "nucleus.nml").write_text(ISOTOPE)
    for stem in ("left", "right"):
        state(donor, stem, (1, 2), False, swap_csfs=(stem == "left"))
    code, log = execute(donor, binary, launcher)
    assert code == 0 and "Calculation Completed :" in log, log
    caches = sorted(work.rglob("left.biorth.angular.cache"))
    assert len(caches) == ranks
    # Replace a single shard with angular data for a different CSF row order.
    cache = caches[-1]
    orphan = cache.with_name(cache.name + ".part.cols")
    # Never remove a live writer's staging file, even on a cache hit.
    with cache.with_name(cache.name + ".lock").open("r+b") as lock:
        fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        orphan.write_bytes(b"active writer")
        preserved = cache.read_bytes()
        code, log = execute(work, binary, launcher, tag="busy")
        assert code != 0 and "Cannot lock stream" in log, log
        assert orphan.read_bytes() == b"active writer" and cache.read_bytes() == preserved
    orphan.write_bytes(b"interrupted")
    cache.unlink()
    missing = repeat("missing-shard", profile="trace")
    listing = missing.split("[Output]")[1]
    assert "Initial cache" in listing and "Final cache" not in listing
    if launcher:
        assert "    Shards written  1 / 2" in listing
    assert missing.count("Angular data read from file:") == 2 * ranks - 1, missing
    assert missing.count("BIO_GENERATE ") == 1 and cache.is_file(), missing
    assert missing.count("BIO_RECORD ") == 2 // ranks, missing
    assert "BIO_OCCUPATION " in missing and "BIO_VECTOR combined " in missing, missing
    if launcher:
        assert "BIO_VECTOR local " in missing and "BIO_VECTOR occupied " in missing, missing
    assert all(path.read_bytes() == data for path, data in expected.items())
    assert not orphan.exists()
    orphan.write_bytes(b"interrupted")
    assert repeat("orphan-hit").count("Angular data read from file:") == 2 * ranks
    assert not orphan.exists()
    intact = cache.read_bytes()
    assert intact[:8] == b"BIO-COL2"
    assert intact[116:148] == struct.pack("<2q2d", 2, 15, 0.0, 1e-12)
    fields = struct.unpack_from("<11i", intact, 72)
    assert fields[:3] == (1, 0, 0)
    radix = fields[3]
    assert fields[4:] == (2, 2, ranks, ranks - 1, 1, 1, -1)
    assert struct.unpack_from("<q", intact, len(intact) - 8)[0] == len(intact)
    # One block, one group, aligned labels and offsets, then three columns.
    block, group = struct.unpack_from("<qq", intact, len(intact) - 40)
    assert (block, group) == (152, 160)
    offset = group + 16
    first = (offset + 4 * (2 // ranks) + 7) & ~7
    assert len(intact) == first + 8 + (2 // ranks) * (8 + 16) + 40
    for tag, damaged in (
        ("pre-n3", b"BIO-COLS" + intact[8:116] + intact[148:]),
        ("old-policy", intact[:124] + struct.pack("<q", 13) + intact[132:]),
        ("no-skip", intact[:124] + struct.pack("<q", 14) + intact[132:]),
        ("internal", intact[:132] + struct.pack("<d", 1e-14) + intact[140:]),
        ("negative-zero", intact[:132] + struct.pack("<d", -0.0) + intact[140:]),
        ("old-final", intact[:140] + struct.pack("<d", 1e-10) + intact[148:]),
        ("old-layout", b"BIO-TRAN" + intact[8:]),
        ("bad-count", intact[:group+8] + struct.pack("<q", 2**62) + intact[group+16:]),
        ("bad-start", intact[:first] + struct.pack("<q", 1) + intact[first+8:]),
        ("bad-end", intact[:first+8] + struct.pack("<q", 0) + intact[first+16:]),
        ("bad-weight", intact[:-48] + struct.pack("<d", float("nan")) + intact[-40:]),
        ("wrong-offset", intact[:-32] + struct.pack("<q", 136) + intact[-24:]),
        ("wrong-endian", intact[:72] + intact[72:76][::-1] + intact[76:]),
        ("trailing-data", intact + b"x"),
        ("bad-size", intact[:-8] + struct.pack("<q", len(intact) + 1)),
    ):
        cache.write_bytes(damaged)
        if reader is not None:
            invalid = subprocess.run([reader, cache], capture_output=True, timeout=10, check=False)
            assert invalid.returncode == 1, (tag, invalid)
        assert repeat(tag).count("Rebuilding incompatible") == 1
        assert cache.read_bytes() == intact
    right = cache.with_name("right.biorth.angular.cache")
    current = right.read_bytes()
    right.write_bytes(b"BIO-COLS" + current[8:116] + current[148:])
    assert repeat("old-final-side").count("Rebuilding incompatible") == 1
    assert right.read_bytes() == current and cache.read_bytes() == intact
    assert all(path.read_bytes() == data for path, data in expected.items())
    label = struct.unpack_from("<i", intact, offset)[0]
    assert divmod(label, radix) in {(1, 2), (2, 1)}
    with cache.open("r+b") as stream:
        stream.seek(offset)
        stream.write(struct.pack("<i", radix + 1))
    assert repeat("illegal-diagonal").count("Rebuilding incompatible") == 1
    assert cache.read_bytes() == intact
    assert not list(work.rglob("*.angular.cache.part.*"))
    assert all(path.read_bytes() == data for path, data in expected.items())
    shutil.copyfile(donor / cache.relative_to(work), cache)
    assert repeat("wrong-basis").count("Rebuilding incompatible") == 1
    assert all(path.read_bytes() == data for path, data in expected.items())
    cache.write_bytes(cache.read_bytes()[:-8])
    assert repeat("truncated").count("Rebuilding incompatible") == 1
    assert all(path.read_bytes() == data for path, data in expected.items())
    with cache.open("r+b") as stream:
        stream.seek(88)  # Total CSF count in the fixed prefix.
        stream.write(struct.pack("<i", 0))
    assert repeat("wrong-header").count("Rebuilding incompatible") == 1
    if launcher:
        shutil.copyfile(caches[0], caches[1])
        rebuilt = repeat("wrong-rank")
        assert rebuilt.count("Rebuilding incompatible") == 1 and "Rank 1: Rebuilding incompatible" in rebuilt, rebuilt
        assert all(
            path.read_bytes() == data for path, data in expected.items()
        )
        # A valid shard from a different publication must invalidate the whole side.
        previous = caches[0].read_bytes()[-24:-8]
        other = bytearray(caches[1].read_bytes())
        assert other[-24:-8] == previous
        other[-24] ^= 1
        caches[1].write_bytes(other)
        mixed = repeat("mixed-generations", profile="1")
        assert mixed.count("Rebuilding mixed biorthogonal cache generations") == 1, mixed
        assert mixed.count("BIO_GENERATE ") == ranks, mixed
        assert mixed.count("Angular data read from file:") == ranks, mixed
        current = caches[0].read_bytes()[-24:-8]
        assert current != previous and caches[1].read_bytes()[-24:-8] == current
        assert repeat("repaired").count("Angular data read from file:") == 2 * ranks
        assert all(path.read_bytes() == data for path, data in expected.items())
    # A request for just J=1/2 uses the same block but a different selection key.
    restricted = repeat("restricted", biorth(initial_two_j=[1], final_two_j=[1]))
    assert restricted.count("Rebuilding incompatible") == 2 * ranks
    questions, selected = restricted.split("[configurations]")
    assert "Give the J symmetries" not in questions
    values = report_values(restricted)
    assert values["initial_two_j"] == values["final_two_j"] == [1]
    assert all(path.read_bytes() == data for path, data in expected.items())
    check_streams(work, reader, ranks, 1, 1, 2)
    for stem in ("left", "right"):
        shutil.copyfile(work / f"{stem}.mix", work / f"{stem}.cimix")
    assert (
        repeat("ci", biorth(source="ci")).count("Rebuilding incompatible")
        == 2 * ranks
    )
    ci_pair = pair.with_name("ci")
    assert (ci_pair / "manifest").is_file()
    for side in ("initial", "final"):
        assert (ci_pair / f"{side}.biorth.cimix").read_bytes() == expected[pair / f"{side}.biorth.mix"]
    assert all(path.read_bytes() == data for path, data in expected.items())
    for cache in work.rglob("*.biorth.angular.cache"):
        cache.unlink()
    scratch = repeat("scratch", biorth(dump_angular_data=False), profile="replay")
    assert "Initial cache" not in scratch and "Final cache" not in scratch
    assert scratch.count("BIO_REPLAY ") == scratch.count("BIO_GROUP ") == 2 * ranks, scratch
    generation = [line.split() for line in scratch.splitlines() if line.startswith("BIO_GENERATE ")]
    assert len(generation) == 2 * ranks, scratch
    for fields in generation:
        assert list(map(int, fields[4:8])) == [4, 4 // ranks, 2 // ranks, 2 // ranks], fields
        assert len(fields) == 14 and all(float(value) >= 0 for value in fields[8:]), fields
    assert not list(work.rglob("*.biorth.angular.cache"))
    assert all(path.read_bytes() == data for path, data in expected.items())
    for side in ("initial", "final"):
        selection = {"initial_two_j": [1], "final_two_j": [1]}
        selection[side + "_two_j"] = list(range(41))
        code, log = execute(work, binary, launcher, biorth(**selection), "bad-j-" + side)
        assert code != 0 and "too many symmetries" in log, log


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("binary", type=Path)
    parser.add_argument("--mpiexec")
    parser.add_argument("--reader", type=Path)
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()
    launcher = [args.mpiexec, "-n", "2"] if args.mpiexec else []
    with tempfile.TemporaryDirectory(prefix="bio-") as tmp:
        work = args.output.resolve() if args.output else Path(tmp)
        work.mkdir(exist_ok=True)
        invalid = work / "invalid-state"
        invalid.mkdir()
        (invalid / "nucleus.nml").write_text(ISOTOPE)
        code, log = execute(invalid, args.binary.resolve(), launcher, biorth("../right"))
        assert code != 0 and "final_state" in log, log
        assert "Name of state:" not in log, log
        assert not (invalid / "biorth").exists()
        for label in CASES:
            run_case(work, label, args.binary.resolve(), launcher)
        check_rotated_support(work, args.binary.resolve(), launcher)
        check_scalar_transfers(work, args.binary.resolve(), launcher)
        check_streams(work / "scalar", args.reader, 2 if launcher else 1, 2, -1, 4)
        check_caches(work, args.binary.resolve(), launcher, args.reader)


if __name__ == "__main__":
    main()
