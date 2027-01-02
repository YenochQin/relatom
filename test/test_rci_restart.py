"""Exercise the serial and MPI RCI restart entry points with writer-generated files."""

from __future__ import annotations

import argparse
import math
import os
import re
import shutil
import struct
import subprocess
import tempfile
from hashlib import sha256
from importlib.util import find_spec
from pathlib import Path

from mixing_stream import read_stream
from native_fixture import descriptors
from rci_stream import records, write_records
from relatom_config import check_report, ci, estimate, report_values, write_config
from test_csf_descriptors import Record, Shell, text_record

RESTART_BASIS = struct.Struct("<64s5i16s")


def compare_roots(cold: Path, resumed: Path) -> None:
    before, = read_stream(cold / "case.cimix", cold / "case_desc.parquet")
    after, = read_stream(resumed / "case.cimix", resumed / "case_desc.parquet")
    assert (before.two_j, before.parity, before.csf_count, before.roots) == (0, 1, 4, [1, 2])
    assert (after.two_j, after.parity, after.csf_count, after.roots) == (0, 1, 4, [1, 2])
    assert all(math.isclose(a, b, rel_tol=0.0, abs_tol=1e-10) for a, b in zip(before.energies, after.energies, strict=True))
    for start in (0, 32):
        initial = struct.unpack_from("<4d", before.coefficients, start)
        continued = struct.unpack_from("<4d", after.coefficients, start)
        phase = math.copysign(1.0, sum(a * b for a, b in zip(initial, continued, strict=True)))
        assert max(abs(a - phase * b) for a, b in zip(initial, continued, strict=True)) <= 1e-8


def check_eigenpairs(work: Path, files: list[Path]) -> tuple[float, float]:
    block, = read_stream(work / "case.cimix", work / "case_desc.parquet")
    order = block.csf_count
    matrix = [[0.0] * order for _ in range(order)]
    seen_rows: set[int] = set()
    for file in files:
        shard = records(work / file)
        orbitals = RESTART_BASIS.unpack(shard[1])[3]
        matrix_header = 8 + 2 * orbitals
        csfs, _, rank, ranks = struct.unpack("<4i", shard[matrix_header])
        assert csfs == order and ranks == len(files)
        rows = range(rank, order, ranks)
        for row, payload in zip(rows, shard[matrix_header + 1 :], strict=True):
            assert row not in seen_rows
            seen_rows.add(row)
            entries, core_shift = struct.unpack_from("<id", payload)
            assert core_shift == 0.0, "fixture uses the unshifted Coulomb matrix"
            values = struct.unpack_from(f"<{entries}d", payload, 12)
            partners = struct.unpack_from(f"<{entries}i", payload, 12 + 8 * entries)
            assert partners[-1] == row + 1
            for partner, value in zip(partners, values, strict=True):
                assert 1 <= partner <= row + 1 and math.isfinite(value)
                matrix[row][partner - 1] = matrix[partner - 1][row] = value
    assert seen_rows == set(range(order))

    vectors = [struct.unpack_from(f"<{order}d", block.coefficients, 8 * order * i)
               for i in range(len(block.roots))]
    matrix_norm = math.hypot(*(value for row in matrix for value in row))
    residuals = []
    for vector, energy in zip(vectors, block.energies, strict=True):
        residual = math.hypot(*(math.fsum(a * b for a, b in zip(row, vector, strict=True)) - energy * component
                                for row, component in zip(matrix, vector, strict=True)))
        residuals.append(residual / ((matrix_norm + abs(energy)) * math.hypot(*vector)))
    gram_error = max(
        abs(math.fsum(a * b for a, b in zip(left, right, strict=True)) - (i == j))
        for i, left in enumerate(vectors) for j, right in enumerate(vectors)
    )
    assert max(residuals) <= 1e-10 and gram_error <= 1e-12, (work, residuals, gram_error)
    return max(residuals), gram_error


def exercise(root: Path, estimator: Path, rci: Path, launcher: list[str], ranks: int) -> None:
    data = Path(__file__).resolve().parents[1] / "data"
    cold = root / "cold"
    cold.mkdir()
    shutil.copyfile(data / "nucleus.nml", cold / "nucleus.nml")
    basis = cold / "case.c"
    basis_header = "Core subshells:\n\nPeel subshells:\n  1s   2s   3s   4s\nCSF(s):\n"
    csf_rows = [text_record(Record((Shell(f"{n}s", 2),), 0)) for n in range(1, 5)]
    basis.write_text(basis_header + "".join(csf_rows))
    descriptors(basis)
    basis_id = sha256((cold / "case_desc.parquet").read_bytes()).hexdigest().encode("ascii")
    failures = []

    def run(command: list[str], work: Path, settings: str, diagnostic: tuple[str, ...] = ()) -> str:
        write_config(work, settings)
        try:
            result = subprocess.run(
                command, check=False, cwd=work, stdin=subprocess.DEVNULL, capture_output=True, text=True, timeout=8 if diagnostic else 45,
                env=os.environ | {"OMP_NUM_THREADS": "1", "OPENBLAS_NUM_THREADS": "1"},
            )
        except subprocess.TimeoutExpired as error:
            (work / "stdout.log").write_bytes(error.stdout or b"")
            (work / "stderr.log").write_bytes(error.stderr or b"")
            failures.append(f"{work.name}: timed out instead of reporting {diagnostic}")
            return ""
        (work / "stdout.log").write_text(result.stdout)
        (work / "stderr.log").write_text(result.stderr)
        output = result.stdout + result.stderr
        complete = "Calculation Completed :" in output
        if diagnostic:
            if not (result.returncode != 0 and not complete and all(part in output for part in diagnostic)):
                failures.append(f"{work.name}: exit={result.returncode}, expected {diagnostic}; see {work}")
        elif result.returncode != 0 or not complete:
            raise RuntimeError(f"{work.name}: exit={result.returncode}; see {work}\n{output}")
        elif str(rci) in command:
            check_report(result.stdout, settings, "ci-solver")
            assert not list(work.rglob("*.ci-solver.log"))
            begin = "==== BEGIN CI block 1/1 | J/parity=0+ | CSFs=4 | roots=2 "
            end = "---- END CI block 1/1 | J/parity=0+ "
            assert output.count(begin) == output.count(end) == 1, output
            assert output.index(begin) < output.index("Entering QED") < output.index(end) < output.index("[Output]"), output
        return output

    run([str(estimator)], cold, estimate())
    shutil.copyfile(cold / "case.initial.wfn", cold / "case.wfn")
    command = [*launcher, str(rci)]
    output = run(command, cold, ci())
    if launcher:
        assert "Hamiltonian block 1: CSF 1/4 (rank 0)" in output, output
        for rank in range(1, ranks):
            assert f"Hamiltonian block 1: CSF {rank + 1}/4 (rank {rank})" not in output, output
        assert "rows read from restart file" not in output, output
        assert "rows read from restart file" not in (cold / "case.cisum").read_text()
    files = sorted(path.relative_to(cold) for path in cold.rglob("case.rci*.restart"))
    expected = (
        [f"{rank:03d}/case.rci.rank{rank:03d}.restart" for rank in range(ranks)]
        if launcher else ["case.rci.restart"]
    )
    assert [path.as_posix() for path in files] == expected, files
    run_ids = set()
    for file in files:
        signature, identity, *_ = records(cold / file)
        digest, electrons, csfs, orbitals, blocks, cutoff, run_id = RESTART_BASIS.unpack(identity)
        assert signature == (b"RCI-MPI3" if launcher else b"RCI-SER3")
        assert (electrons, csfs, orbitals, blocks, cutoff, digest) == (2, 4, 4, 1, -1, basis_id)
        assert any(run_id) == bool(launcher)
        run_ids.add(run_id)
    assert len(run_ids) == 1
    # The offline verifier reads little-endian CI restart streams and uses NumPy for matrix rows.
    if find_spec("numpy") is not None:
        from verify_rci_restart_matrix import Restart, read_mixing

        basis = read_mixing(cold / "case.cimix").basis
        for path in files:
            with (cold / path).open("rb") as stream:
                reader = Restart(cold / path, stream, basis, ranks, mpi=bool(launcher))
                for row in range(reader.rank + 1, basis.csfs + 1, ranks):
                    reader.read_row(row)
                assert not stream.read(1)
    # Cold requests must be resolved before the restart header and receipt.
    if not launcher or ranks == 2:
        static = shutil.copytree(cold, root / "static-nucleus")
        nucleus = static / "nucleus.nml"
        text, replacements = re.subn(r"(?im)^(\s*nuclear_mass_u\s*=\s*)[^,\s]+", r"\g<1>0.0", nucleus.read_text())
        assert replacements == 1
        nucleus.write_text(text)
        log = run(command, static, ci(normal_mass_shift=True, specific_mass_shift=True, save_matrix_source=True))
        actual = report_values(log)
        for key in ("normal_mass_shift", "specific_mass_shift"):
            assert actual[key] is True and actual["effective_" + key] is False
        for file in files:
            rows = records(static / file)
            assert struct.unpack_from("<d", rows[3], 8)[0] == 0.0
            assert struct.unpack_from("<ii", rows[6], len(rows[6]) - 8) == (0, 0)
            assert (static / (str(file) + ".source")).read_text().splitlines()[0] == "GRASP-RCI-DC-3"
        before = (static / "case.cimix").read_bytes()
        run(command, static, ci(restart=True))
        assert (static / "case.cimix").read_bytes() == before
        # Inconsistent legacy metadata must not authorize appending new rows.
        for file in files:
            rows = records(static / file)
            rows[6] = rows[6][:-8] + struct.pack("<ii", 1, 0)
            write_records(static / file, rows[:-1])
        static_partial = [(static / f).read_bytes() for f in files]
        run(command, static, ci(restart=True), ("saved mass shifts require positive nuclear mass",))
        assert static_partial == [(static / f).read_bytes() for f in files]

    restart_config = ci(restart=True)
    warm = root / "warm"
    shutil.copytree(cold, warm)
    (warm / "case.cimix").unlink()
    output = run(command, warm, restart_config)
    assert check_report(output, restart_config, "ci-solver")["restart"] is True
    assert "  Restart " not in output.split("[Output]")[1]
    assert output.count("rows read from restart file") == ranks, output
    if launcher:
        assert "Hamiltonian block 1: CSF " not in output, output
        assert (warm / "case.cisum").read_text().count("rows read from restart file") == 1
        for rank in range(ranks):
            assigned = len(range(rank, 4, ranks))
            assert f"Rank {rank}: {assigned} (total {assigned}) rows read from restart file" in output, output
    compare_roots(cold, warm)
    assert all((cold / file).read_bytes() == (warm / file).read_bytes() for file in files)

    # A complete header followed by a clean EOF is a valid unfinished shard.
    partial = root / "partial"
    shutil.copytree(cold, partial)
    (partial / "case.cimix").unlink()
    # Leave rank 0 complete in multi-rank tests. Exercise one or several workers.
    missing_ranks = (1, 3) if ranks == 4 else (ranks - 1,)
    orbital_count = RESTART_BASIS.unpack(records(partial / files[-1])[1])[3]
    matrix_header = 8 + 2 * orbital_count
    for rank in missing_ranks:
        path = partial / files[rank]
        write_records(path, records(path)[:matrix_header])
    output = run(command, partial, restart_config)
    updated = output.split("[Output]")[1]
    assert "  Restart " in updated and ".restart" in updated
    if ranks > 1:
        assert f"Updated shards    {len(missing_ranks)} / {ranks}" in updated
    if launcher:
        for rank in range(ranks):
            assigned = len(range(rank, 4, ranks))
            saved = 0 if rank in missing_ranks else assigned
            assert f"Rank {rank}: {saved} (total {assigned}) rows read from restart file" in output, output
            progress = f"Hamiltonian block 1: CSF {rank + 1}/4 (rank {rank})"
            assert (progress in output) == (rank in missing_ranks), output
        assert all((cold / file).read_bytes() == (partial / file).read_bytes() for file in files)
    compare_roots(cold, partial)
    checks = [check_eigenpairs(work, files) for work in (cold, warm, partial)]
    print(f"{rci.name}/{ranks}: both roots reproduced; max normalized residual "
          f"{max(value[0] for value in checks):.3e}, max orthogonality error "
          f"{max(value[1] for value in checks):.3e}", flush=True)

    if ranks <= 2:
        # Keep rows computed with n <= 2, then rebuild the higher-n diagonals.
        qed = root / "qed"
        shutil.copytree(cold, qed)
        saved = run(command, qed, ci(self_energy=True, self_energy_max_n=2, save_matrix_source=True))
        listing = saved.split("[Output]")[1].replace("\n" + " " * 20, "")
        for suffix in (".source", ".settings"):
            assert ".restart" + suffix in listing
            assert all((qed / (str(file) + suffix)).stat().st_size > 0 for file in files)
        resumed = root / "qed-partial"
        shutil.copytree(qed, resumed)
        for file in files:
            rows = records(resumed / file)
            write_records(resumed / file, rows[:matrix_header + 2])
        output = run(command, resumed, ci(restart=True, self_energy=True))
        assert "self_energy_max_n" not in output.split("[configurations]")[1].split("[Configuration interaction]")[0]
        assert "Matrix receipt" not in output and "Matrix settings" not in output
        if launcher:
            assert f"Hamiltonian block 1: CSF {ranks + 1}/4 (rank 0)" in output, output
            if ranks == 2:
                assert "Hamiltonian block 1: CSF 4/4 (rank 1)" not in output, output
        compare_roots(qed, resumed)
        assert all((qed / file).read_bytes() == (resumed / file).read_bytes() for file in files)
        original_mix = (resumed / "case.cimix").read_bytes()
        run(command, resumed, restart_config, ("ci-solver.self_energy", "restart setting differs"))
        assert (resumed / "case.cimix").read_bytes() == original_mix

        if ranks == 2:
            changed = shutil.copytree(qed, root / "mixed-light-speeds")
            shard = changed / files[1]
            rows = records(shard)
            rows[6] = struct.pack("<d", 137.0) + rows[6][8:]
            write_records(shard, rows)
            run(command, changed, ci(restart=True, self_energy=True), ("Relativistic parameters differ across ranks",))
            assert (changed / "case.cimix").read_bytes() == (qed / "case.cimix").read_bytes()

            # Both ranks enable self-energy and share a run ID, but disagree on the precise n cutoff.
            changed = shutil.copytree(qed, root / "mixed-cutoffs")
            shard = changed / files[1]
            rows = records(shard)
            rows[1] = rows[1][:80] + struct.pack("<i", 3) + rows[1][84:]
            write_records(shard, rows)
            run(command, changed, ci(restart=True, self_energy=True), ("self-energy cutoff differs across shards",))
            assert (changed / "case.cimix").read_bytes() == (qed / "case.cimix").read_bytes()

            # Same descriptor and rank layout, different Hamiltonian.
            donor = root / "mass-shift"
            shutil.copytree(cold, donor)
            run(command, donor, ci(normal_mass_shift=True))
            mixed = root / "mixed-runs"
            shutil.copytree(cold, mixed)
            shutil.copyfile(donor / files[1], mixed / files[1])
            run(command, mixed, restart_config, ("RCI restart shards belong to different runs",))
            assert (mixed / "case.cimix").read_bytes() == (cold / "case.cimix").read_bytes()
            for file, source in zip(files, (cold, donor), strict=True):
                assert (mixed / file).read_bytes() == (source / file).read_bytes()

    reordered = root / "reordered-basis"
    shutil.copytree(cold, reordered)
    (reordered / "case_desc.parquet").unlink()
    (reordered / "case_header.toml").unlink()
    (reordered / "case.c").write_text(basis_header + "".join([csf_rows[1], csf_rows[0], *csf_rows[2:]]))
    descriptors(reordered / "case.c")
    reordered_id = sha256((reordered / "case_desc.parquet").read_bytes()).hexdigest().encode("ascii")
    assert reordered_id != basis_id
    run(command, reordered, restart_config,
        ("RCI restart basis digest differs from the current CSF basis", "Input file:", "case.rci.", "Input I/O failure"))
    assert (reordered / "case.cimix").read_bytes() == (cold / "case.cimix").read_bytes()
    assert all((reordered / file).read_bytes() == (cold / file).read_bytes() for file in files)

    cases = [
        ("missing", "cannot open restart file", None, b""),
        ("signature", "restart signature", 0, b"wrong-magi"),
        ("short-current-signature", "restart signature", 0, b"RCI-MPI" if launcher else b"RCI-SER"),
        ("wrong-layout", "restart signature", 0, b"RCI-SER3" if launcher else b"RCI-MPI3"),
        ("pre-n3", "restart signature", 0, b"RCI-DIST" if launcher else b"RCI-SERL"),
        ("pre-n3-partial", "restart signature", 0, b"RCI-DIST" if launcher else b"RCI-SERL"),
        ("short-rules", "restart numerical identity", 2, b""),
        ("internal-cutoff", "numerical identity mismatch", 2, struct.pack("<d", 1e-14)),
        ("no-skip", "numerical identity mismatch", 2, struct.pack("<q", 14)),
        ("inclusive-boundary", "numerical identity mismatch", 2, struct.pack("<q", 13)),
        ("matrix-cutoff", "numerical identity mismatch", 2, struct.pack("<d", 1e-6)),
        ("previous-stream", "restart signature", 0, b"CI-RST-M" if launcher else b"CI-RST-S"),
        ("zero-c", "invalid speed of light", 6, struct.pack("<d", 0.0)),
        ("nan-c", "invalid speed of light", 6, struct.pack("<d", float("nan"))),
        ("invalid-flag", "invalid Hamiltonian flags", 6, struct.pack("<i", -1)),
        ("legacy-stream", "restart signature", 0, b"ci-restart"),
        ("legacy-framed", "restart signature", 0, struct.pack("<i10si", 10, b"ci-restart", 10)),
        ("cutoff", "invalid self-energy cutoff", 1, struct.pack("<i", 9)),
        ("truncated-basis", "restart basis identity", 1, b""),
        ("short-basis-digest", "RCI restart basis identity", 1, basis_id[:-1]),
        ("invalid-basis-digest", "invalid CSF basis digest", 1, b"?" * len(basis_id)),
        ("wrong-basis-digest", "basis digest differs", 1, reordered_id),
        ("nuclear-count", "nuclear model parameter count", 4, struct.pack("<i", 3)),
        ("negative-grid", "radial point count", 5, struct.pack("<i", -1)),
        ("oversize-grid", "radial point count", 5, struct.pack("<i", 591)),
        ("truncated-grid", "nuclear potential", 5, struct.pack("<i", 1)),
        ("truncated-header", "radial grid", 7, b""),
        ("orbital-tail", "radial point count for orbital 1", 8, struct.pack("<i", 591)),
        ("block-header", "matrix block header", matrix_header, b"\x04"),
        ("matrix-count", "matrix row entry count", matrix_header + 1, struct.pack("<i", 0)),
        ("matrix-row", "matrix row,", matrix_header + 1, struct.pack("<i", 1)),
    ]
    for failed_rank, file in enumerate(files if not launcher or ranks == 2 else []):
        for label, diagnostic, index, payload in cases:
            bad = root / f"bad{failed_rank}-{label}"
            shutil.copytree(cold, bad)
            path = bad / file
            if index is None:
                path.unlink()
            else:
                rows = records(path)
                if label in ("truncated-basis", "short-basis-digest"):
                    rows = [rows[0], payload]
                elif label in ("short-current-signature", "matrix-row", "truncated-grid", "block-header"):
                    rows = rows[:index] + [payload]
                elif label in ("pre-n3", "pre-n3-partial"):
                    rows[0] = payload
                    del rows[2]
                    if label == "pre-n3-partial":
                        rows.pop()
                elif label in ("no-skip", "inclusive-boundary"):
                    rows[2] = rows[2][:8] + payload + rows[2][16:]
                elif label == "matrix-cutoff":
                    rows[2] = rows[2][:-8] + payload
                elif label == "short-rules":
                    rows = rows[:2]
                elif label == "internal-cutoff":
                    rows[2] = rows[2][:16] + payload + rows[2][24:]
                elif label == "cutoff":
                    rows[index] = rows[index][:80] + payload + rows[index][84:]
                elif index == 1:
                    rows[index] = payload + rows[index][64:]
                elif label in ("zero-c", "nan-c"):
                    rows[index] = payload + rows[index][8:]
                elif label == "invalid-flag":
                    rows[index] = rows[index][:8] + payload + rows[index][12:]
                elif label == "orbital-tail":
                    rows[index] = rows[index][:-4] + payload
                elif label in ("nuclear-count", "negative-grid", "oversize-grid", "matrix-count"):
                    rows[index] = payload + rows[index][4:]
                elif label == "truncated-header":
                    rows = rows[:index]
                else:
                    rows[index] = payload
                write_records(path, rows)
            original = path.read_bytes() if path.exists() else None
            run(command, bad, restart_config, (diagnostic, file.name, "Input I/O failure"))
            if original is not None:
                assert path.read_bytes() == original, label
            for other in files:
                if other != file:
                    assert (bad / other).read_bytes() == (cold / other).read_bytes(), other
    if failures:
        raise RuntimeError("\n".join(failures))
    print(f"{rci.name}/{ranks}: reordered CSF basis rejected", flush=True)
    if not launcher or ranks == 2:
        print(f"{rci.name}/{ranks}: malformed records and missing shards rejected", flush=True)


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--rwfnestimate", type=Path, required=True)
    parser.add_argument("--rci", type=Path, required=True)
    parser.add_argument("--mpiexec", type=Path)
    parser.add_argument("--numproc-flag", default="-n")
    parser.add_argument("--ranks", type=int, default=1)
    parser.add_argument("--work-dir", type=Path)
    args = parser.parse_args()
    if args.ranks not in (1, 2, 4) or (args.ranks != 1 and args.mpiexec is None):
        parser.error("Choose 1, 2 or 4 ranks and supply an MPI launcher for MPI runs")
    launcher = [str(args.mpiexec.resolve()), args.numproc_flag, str(args.ranks)] if args.mpiexec else []
    if args.work_dir:
        args.work_dir.mkdir()
        exercise(args.work_dir.resolve(), args.rwfnestimate.resolve(), args.rci.resolve(), launcher, args.ranks)
    else:
        with tempfile.TemporaryDirectory(prefix="rci-res-") as temporary:
            exercise(Path(temporary), args.rwfnestimate.resolve(), args.rci.resolve(), launcher, args.ranks)


if __name__ == "__main__":
    main()
