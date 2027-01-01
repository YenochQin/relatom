"""Exercise the LSJ handoff with synthetic states. Keep every consumer's input for replay."""
from __future__ import annotations

import argparse
import csv
from itertools import product
from pathlib import Path
import shutil
import struct
import subprocess
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from mixing_stream import Block, write_stream
from native_fixture import descriptors
from relatom_config import check_report, config, write_config
from ris4.isotope_line_shift_units import LOWER, UPPER, line_input, ris4_report
import test_radiative_transitions as transitions
from test_state_workflow import CSF


def run(work: Path, binary: Path, *args: str, plan: str = "", tag: str = "") -> None:
    log = work / (tag or binary.name)
    if plan:
        write_config(work, plan)
        log.with_suffix(".toml").write_text(plan)
    result = subprocess.run([binary, *args], cwd=work, stdin=subprocess.DEVNULL,
                            text=True, capture_output=True, timeout=45)
    log.with_suffix(".stdout").write_text(result.stdout)
    log.with_suffix(".stderr").write_text(result.stderr)
    assert result.returncode == 0, (log, result.stderr)
    if binary.name == "energy-levels":
        assert "[Output]" in result.stdout and "Date and Time:" in result.stdout, log
    else:
        assert result.stdout.count("Calculation Completed :") == 1, log
        if binary.name == "jj2lsj_omp":
            check_report(result.stdout, plan, "jj2lsj")


def convert(bins: Path, work: Path, name: str, source: str) -> dict[tuple[int, str, str], str]:
    run(work, bins / "jj2lsj_omp", tag=f"jj-{name}",
        plan=config(name, "jj2lsj", source=source, unique_labeling=False))
    lines = (work / f"{name}.{source}.lsj.labels").read_text().splitlines()
    labels = {}
    for i, line in enumerate(lines):
        if not line[:3].strip().isdigit():
            continue
        root, j, parity = line.split()[:3]
        key = int(root), j, parity
        assert key not in labels
        labels[key] = lines[i + 1][36:].strip()
    assert labels
    return labels


def closed_shells(work: Path, name: str, source: str, roots: list[int], energies: list[float],
                  text: str = CSF) -> str:
    # Use the state workflow's two-column basis and optionally add the third CSF.
    n = max(roots)
    if n == 3:
        text = text.replace("  1s   2s", "  1s   2s   3s") + "  3s ( 2)\n\n         0+\n"
    csf = work / f"{name}.c"
    csf.write_text(text)
    descriptors(csf)
    values = [float(i == r) for r in roots for i in range(1, n + 1)]
    block = Block(0, 1, n, roots, energies, struct.pack(f"<{len(values)}d", *values))
    mix = name + (".mix" if source == "mcdhf" else ".cimix")
    write_stream(work / mix, 2, n, [block], work / f"{name}_desc.parquet")
    return mix


def state_names(bins: Path, work: Path, source: str) -> None:
    work.mkdir()
    (work / "nucleus.nml").write_text(transitions.ISOTOPE)
    short = "N_3s"
    long = short.ljust(127, "_")
    for name in (short, long):
        closed_shells(work, name, source, [1, 2], [-9.0, -8.0], CSF.replace("2s", "3s"))
        labels = convert(bins, work, name, source)
        assert labels == {(1, "0", "+"): "1s(2)_1S", (2, "0", "+"): "3s(2)_1S"}
    suffix = f".{source}.lsj.labels"
    assert (work / (short + suffix)).read_bytes() == (work / (long + suffix)).read_bytes()


def level_pairs(bins: Path, work: Path, source: str, roots: list[int]) -> list[str]:
    work.mkdir()
    (work / "nucleus.nml").write_text(transitions.ISOTOPE)
    files = []
    expected = {}
    for name, levels in (("upper", UPPER), ("lower", LOWER)):
        files.append(closed_shells(work, name, source, roots, [level.energy for level in levels]))
        labels = convert(bins, work, name, source)
        assert labels == {(root, "0", "+"): f"{root}s(2)_1S" for root in roots}
        records = tuple(level._replace(number=root) for level, root in zip(levels, roots, strict=True))
        ris4_report(work / f"{name}.{source}.isotope-shift", records, fitted=True)
        for level in records:
            expected[level.energy] = (level.number, labels[level.number, "0", "+"])

    run(work, bins / "isotope-line-shift", plan=line_input(source=source, fitted=True))
    report = work / ("upper.lower.fi" if source == "mcdhf" else "upper.lower.cifi")
    mass = report.read_text().split("LINE MASS SHIFT PARAMETERS")[1].split("LINE FIELD SHIFT PARAMETERS")[0]
    pairs = [line.split()[:6] for line in mass.splitlines() if "_1S" in line]
    assert pairs == [[f"{u}s(2)_1S", "0", "+", f"{l}s(2)_1S", "0", "+"] for u, l in product(roots, repeat=2)], pairs

    run(work, bins / "energy-levels", "--output", "combined.level", *files)
    errors = []
    rows = [line.split() for line in (work / "combined.level").read_text().splitlines()
            if line.strip() and line.split()[0].isdigit()]
    assert [float(row[4]) for row in rows] == sorted(expected)
    for row in rows:
        root, label = expected[float(row[4])]
        assert row[1:4] == [str(root), "0", "+"]
        if row[7:] != [label]:
            errors.append(f"{source} Pos={root} E={row[4]} expected {label}, got {row[7:]}")
    print(source, roots, "isotope pairs", len(pairs), "energy labels", len(rows) - len(errors), "/", len(rows))
    return errors


def transition_pairs(bins: Path, work: Path, source: str) -> None:
    transitions.fixture(work, "strong")
    states = {}
    for role, name in (("f1", "left"), ("f2", "right")):
        if source == "ci":
            shutil.copyfile(work / f"{name}.mix", work / f"{name}.cimix")
        states[role] = convert(bins, work, name, source)
    run(work, bins / "biorthtransform", plan=config("left", "biorthtransform", source=source, final_state="right"))
    for phase in (False, True):
        binary = "transition_phase" if phase else "transition"
        plan = transitions.transition_config("left", "right", "E1", "M1", source=source)
        run(work, bins / binary, plan=plan)
        report = work / (f"left.right.{source}.transition" + (".phase.csv" if phase else ".csv"))
        transitions.read_lines(report, reverse=False, signed=phase)
        with report.open(newline="") as stream:
            rows = list(csv.DictReader(stream))

        def label(side: str, row: dict[str, str]) -> str:
            key = int(row[side + "_pos"]), row[side + "_j"], row[side + "_parity"]
            return states[row[side + "_file"]][key]

        actual = sorted((row["transition_type"], label("upper", row), label("lower", row)) for row in rows)
        assert actual == [("E1", "2p_2P", "1s_2S"), ("E1", "2p_2P", "2s_2S"), ("M1", "2p_2P", "2p_2P")], actual
        print(source, binary, len(rows), "matched lines")


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("bin_dir", type=Path)
    parser.add_argument("output", type=Path, help="new directory for disposable fixtures")
    parser.add_argument("--sparse-roots", action="store_true", help="only check the nonconsecutive-root handoff")
    args = parser.parse_args()
    args.output.mkdir(parents=True)
    bins = args.bin_dir.resolve()
    errors = []
    for source in ("mcdhf", "ci"):
        if args.sparse_roots:
            errors.extend(level_pairs(bins, args.output / source, source, [1, 3]))
        else:
            state_names(bins, args.output / f"names-{source}", source)
            errors.extend(level_pairs(bins, args.output / source, source, [1, 2]))
            transition_pairs(bins, args.output / f"lines-{source}", source)
    if errors:
        raise SystemExit("energy-levels label mismatch\n" + "\n".join(errors))


if __name__ == "__main__":
    main()
