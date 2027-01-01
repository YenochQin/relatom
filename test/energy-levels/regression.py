"""Check the installed-command contract with a GRASP case and small native mixing streams."""

import errno
import re
import shutil
import struct
import subprocess
import sys
from pathlib import Path
from tempfile import TemporaryDirectory
from unicodedata import east_asian_width

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from mixing_stream import Block, write_stream


def block(j_code: int, parity: int, positions: list[int], shift: float, offsets: list[float]) -> Block:
    csfs = max(positions)
    return Block(j_code - 1, parity, csfs, positions, [shift + offset for offset in offsets],
                 bytes(8 * csfs * len(positions)))


def label(ordinal: int, j: str, parity: str, energy: float, configuration: str) -> str:
    return (
        f"{ordinal:3d} {j:>4s}     {parity}        {energy:16.9f}     100.000%\n"
        f"       {1.0:12.8f}   {1.0:11.8f}   {configuration}\n"
    )


def run(binary: Path, *files: Path | str, stdin: str = "") -> subprocess.CompletedProcess[str]:
    result = subprocess.run([binary, *files], input=stdin, text=True, capture_output=True, check=False, timeout=5)
    if result.returncode:
        assert "[Output]" not in result.stdout and "[Results]" not in result.stdout
        result.stderr = result.stderr.replace("\n  ", "")
    return result


def table(stdout: str) -> str:
    assert stdout.count("[Input]") == stdout.count("[Results]") == 1 and "[Output]" not in stdout
    assert stdout.rfind("Name of state:") < stdout.index("[Input]") < stdout.index("[Results]")
    start = stdout.index("\n Energy levels for ...\n")
    end = stdout.index("\nDate and Time:", start)
    for line in stdout.splitlines():
        assert sum(2 if east_asian_width(char) in "FW" else 1 for char in line) <= 80, line
    return stdout[start:end].replace("\n  | ", "")


def logical_paths(output: str, *paths: Path) -> str:
    """Reassemble only wrapped paths, retaining all characters including blanks."""
    for path in sorted(paths, key=lambda item: -len(str(item))):
        pattern = r"(?:\n(?: {20})?)?".join(map(re.escape, str(path)))
        output = re.sub(pattern, lambda _, name=str(path): name, output)
    return output


def rows(result: subprocess.CompletedProcess[str]) -> list[list[str]]:
    assert result.returncode == 0 and not result.stderr, result.stderr
    lines = table(result.stdout).splitlines()
    assert lines[:2] == ["", " Energy levels for ..."], result.stdout
    heading = next(i for i, line in enumerate(lines) if "No Pos  J " in line)
    assert "(a.u.)" in lines[heading + 1] and lines[heading + 1].count("(cm^-1)") == 2
    assert lines[heading + 2].startswith("-----") and lines[-1].startswith("-----")
    return [line.split() for line in lines[heading + 3 : -1]]


def check_real_fixture(binary: Path, data: Path, work: Path) -> None:
    mixing = work / "test.mix"
    labels = mixing.with_suffix(".mcdhf.lsj.labels")
    shutil.copyfile(data / "test.mix", mixing)
    shutil.copyfile(data / "test.lsj.lbl", labels)
    result = run(binary, mixing)
    real = rows(result)
    timestamps = r"\d{4}-\d{2}-\d{2} \d{2}:\d{2}:\d{2}\.\d{3} [+-]\d{4}"
    version = result.stdout.splitlines()[3]
    assert re.fullmatch(r"    RelAtom \d+\.\d+\.\d+ \([^()]+\)", version), version
    startup = (f"\nenergy-levels\n\n{version}\n    List sorted energy levels, excitation energies and intervals.\n\nInput files\n"
               f"  Mixing            {mixing}\n  Level labels      Matching .lsj.labels files (optional)\n" + "=" * 80 + "\n")
    mixing_summary = (f"  Mixing file       {mixing}\n"
                      "    symmetry_block_count = 5\n    csf_count            = 1042\n"
                      "    orbital_count        = 16\n    electron_count       = 28\n"
                      f"  Level labels      {labels}\n")
    completion = rf"\nDate and Time: {timestamps}\n"
    report = startup + "\n[Input]\n" + mixing_summary + "\n[Results]\n" + table(result.stdout)
    assert re.fullmatch(re.escape(report) + completion, logical_paths(result.stdout, mixing, labels)), result.stdout
    combined = subprocess.run(
        [binary, mixing], stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True, check=True, timeout=5
    ).stdout
    assert re.fullmatch(re.escape(report) + completion, logical_paths(combined, mixing, labels)), combined
    exported = work / "export with spaces.level"
    export = run(binary, mixing, "--output", exported)
    assert export.returncode == 0 and not export.stderr, export
    assert "[Output]\n  Energy levels     " + str(exported) in logical_paths(export.stdout, exported)
    assert "[Results]" not in export.stdout and "No Pos  J " not in export.stdout
    assert export.stdout.index("[Input]") < export.stdout.index("[Output]") < export.stdout.index("Date and Time:")
    assert exported.read_text() == table(result.stdout)
    assert len(real) == 9
    expected = [line.split() for line in (data / "test.level").read_text().splitlines()
                if line.lstrip()[:1].isdigit()]
    assert real == expected
    wide = work / ("能级 结果 " + "路径" * 24 + ".mix")
    shutil.copyfile(mixing, wide)
    result = run(binary, wide)
    assert str(wide) in logical_paths(result.stdout, wide), result.stdout
    assert rows(result) == [row[:7] for row in real]
    # Command-line, interactive and derived label paths remain dynamically sized.
    deep = work
    for _ in range(2):
        deep = deep.joinpath(*(["long component with spaces"] * 20))
        try:
            deep.mkdir(parents=True)
            source = deep / "test.mix"
            companion = source.with_suffix(".mcdhf.lsj.labels")
            shutil.copyfile(mixing, source)
            shutil.copyfile(labels, companion)
        except OSError as exc:
            if exc.errno != errno.ENAMETOOLONG:
                raise
            print("Filesystem rejected long energy-levels path", deep)
            break
        assert rows(run(binary, source)) == real
        assert rows(run(binary, stdin=f"{source}\n\n")) == real
        target = deep / "result.level"
        assert run(binary, source, "--output", target).returncode == 0
        assert target.read_bytes() == exported.read_bytes()
        print(f"Verified mixing, labels and export paths (bytes): {len(bytes(source))}, "
              f"{len(bytes(companion))}, {len(bytes(target))}")
    unlabelled = work / "unlabelled.mix"
    shutil.copyfile(mixing, unlabelled)
    shutil.copyfile(data / "test.lsj.lbl", unlabelled.with_suffix(".lsj.lbl"))
    shutil.copyfile(data / "test.lsj.lbl", unlabelled.with_suffix(".mcdhf.lsj.labels.txt"))
    result = run(binary, stdin=f"{unlabelled}\n\n")
    assert "Configuration" not in result.stdout and "Name of state:" in result.stdout
    assert rows(result) == [row[:7] for row in real]
    assert rows(run(binary, stdin=str(unlabelled))) == [row[:7] for row in real]


def check_multiple_files(binary: Path, work: Path) -> None:
    mcdhf = work / ("MCDHF with spaces " + "x" * 76 + ".mix")
    rci = mcdhf.with_suffix(".cimix")
    write_stream(mcdhf, 1, 4, [block(4, -1, [3, 108], -2.0, [1.0, 1.0]), block(1, 1, [1], -2.0, [0.0])])
    write_stream(rci, 1, 4, [block(4, -1, [5], -1.0, [0.0])])
    label_header = " Pos   J   Parity      Energy Total      Comp. of ASF\n"
    long_label = "3s(2)." * 12 + "4s_2S"
    mcdhf.with_suffix(".lsj.lbl").write_text("stale label report", encoding="ascii")
    mcdhf.with_suffix(".mcdhf.lsj.labels").write_text(
        label_header
        + label(1, "3/2", "-", -1.0, long_label)
        + label(2, "3/2", "-", -1.0, "other_degenerate_root")
        + "\n"
        + label(1, "0", "+", 2.0, "opposite_sign"),
        encoding="ascii",
    )
    rci.with_suffix(".ci.lsj.labels").write_text(label_header + label(1, "3/2", "-", -1.0, "rci_root"), encoding="ascii")
    result = run(binary, mcdhf, rci)
    report = logical_paths(result.stdout, mcdhf, rci, mcdhf.with_suffix(".mcdhf.lsj.labels"))
    assert (f"  Mixing file       {mcdhf}\n"
            "    symmetry_block_count = 2\n    csf_count            = 109\n"
            "    orbital_count        = 4\n    electron_count       = 1\n"
            f"  Level labels      {mcdhf.with_suffix('.mcdhf.lsj.labels')}\n"
            f"  Mixing file       {rci}\n"
            "    symmetry_block_count = 1\n    csf_count            = 5\n"
            "    orbital_count        = 4\n    electron_count       = 1\n") in report, result.stdout
    exported = work / "combined.level"
    export = run(binary, "--output", exported, mcdhf, rci)
    assert export.returncode == 0 and not export.stderr
    assert "\n  | " in result.stdout and exported.read_text() == table(result.stdout)
    assert rows(result) == [
        ["1", "1", "0", "+", "-2.0000000", "0.00", "0.00"],
        ["2", "3", "3/2", "-", "-1.0000000", "219474.63", "219474.63", long_label],
        ["3", "108", "3/2", "-", "-1.0000000", "219474.63", ".00", "other_degenerate_root"],
        ["4", "5", "3/2", "-", "-1.0000000", "219474.63", "0.00", "rci_root"],
    ]


def check_physical_roots(binary: Path, work: Path) -> None:
    header = " Pos   J   Parity      Energy Total      Comp. of ASF\n"
    for extension, source in (("mix", "mcdhf"), ("cimix", "ci")):
        mixing = work / f"roots.{extension}"
        labels = work / f"roots.{source}.lsj.labels"
        # The second stored ASF is root 3. In the next block both roots are
        # degenerate and stored in reverse order, so energy cannot disambiguate.
        write_stream(mixing, 2, 4, [
            block(1, 1, [1, 3], -10.0, [0.0, 1.0]),
            block(3, -1, [2, 1], -8.0, [0.0, 0.0]),
        ])
        labels.write_text(
            header + label(3, "0", "+", -9.0, "third") + label(1, "0", "+", -10.0, "first")
            + label(1, "1", "-", -8.0, "odd_first") + label(2, "1", "-", -8.0, "odd_second"),
            encoding="ascii",
        )
        result = run(binary, mixing)
        assert [(row[1], row[7:]) for row in rows(result)] == [
            ("1", ["first"]), ("3", ["third"]), ("2", ["odd_second"]), ("1", ["odd_first"]),
        ]
        exported = work / f"roots.{source}.level"
        assert run(binary, "--output", exported, mixing).returncode == 0
        assert exported.read_text() == table(result.stdout)

        # Missing roots, mismatched energy and wrong parity must stay unlabelled.
        labels.write_text(
            header + label(2, "0", "+", -9.0, "not_stored") + label(3, "0", "+", -8.0, "wrong_energy")
            + label(2, "1", "+", -8.0, "wrong_parity") + label(1, "1", "-", -8.0, "selected"),
            encoding="ascii",
        )
        assert [row[7:] for row in rows(run(binary, mixing))] == [[], [], [], ["selected"]]


def check_rounding_boundary(binary: Path, work: Path) -> None:
    mixing = work / "boundary.mix"
    gap = 9_999_999.999 / (2 * 109737.31568508)
    write_stream(mixing, 1, 4, [block(1, 1, [1, 2], -100.0, [0.0, gap])])
    result = run(binary, mixing)
    assert rows(result)[1][5:] == ["10000000.00", "10000000.00"]
    exported = work / "boundary.level"
    assert run(binary, mixing, "--output", exported).returncode == 0
    assert exported.read_text() == table(result.stdout)


def check_output_conflicts(binary: Path, work: Path) -> None:
    state = work / "protected"
    scf = state.with_suffix(".mix")
    ci = work / "other state.cimix"
    write_stream(scf, 1, 4, [block(1, 1, [1], -2.0, [0.0])])
    write_stream(ci, 1, 4, [block(1, 1, [1], -1.0, [0.0])])
    scf_labels = scf.with_suffix(".mcdhf.lsj.labels")
    ci_labels = ci.with_suffix(".ci.lsj.labels")
    header = " Pos   J   Parity      Energy Total      Comp. of ASF\n"
    scf_labels.write_text(header + label(1, "0", "+", -2.0, "scf"))
    ci_labels.write_text(header + label(1, "0", "+", -1.0, "ci"))
    originals = {path: path.read_bytes() for path in (scf, ci, scf_labels, ci_labels)}
    linked_mix = work / "linked.level"
    linked_mix.symlink_to(scf.name)
    linked_labels = work / "linked.cilevel"
    linked_labels.hardlink_to(ci_labels)

    for inputs, target, stdin in (
        ([scf], scf, ""),
        ([state], linked_mix, ""),
        ([scf, ci], ci, ""),
        ([scf, ci], linked_labels, ""),
        ([], scf_labels, f"{state}\n\n"),
        ([], ci, f"{scf}\n{ci}\n\n"),
    ):
        result = run(binary, "--output", target, *inputs, stdin=stdin)
        assert result.returncode != 0 and "output would overwrite input" in result.stderr, result
        assert str(target) in result.stderr, result
        assert all(path.read_bytes() == expected for path, expected in originals.items())
    assert linked_mix.is_symlink() and linked_mix.samefile(scf)
    assert linked_labels.samefile(ci_labels)

    # Workflows may pre-create a temporary table or replace an earlier export.
    export = work / "previous.cilevel"
    export.write_text("old table\n" * 200)
    result = run(binary, ci, "--output", export)
    assert result.returncode == 0 and not result.stderr, result
    assert export.read_text() == table(run(binary, ci).stdout)


def check_invalid_files(binary: Path, data: Path, work: Path) -> None:
    bad = work / "invalid.cimix"
    write_stream(bad, 1, 4, [block(1, 1, [1], -1.0, [0.0])])
    valid = bad.read_bytes()
    invalid_row = bytearray(valid)
    struct.pack_into("<q", invalid_row, struct.calcsize("<8s5q64sq"), 0)
    for payload, error in (
        (b"", "Cannot read mixing stream signature"),
        (b"UNKNOWN!", "Expected CSF--MIX"),
        ((data / "test.m").read_bytes(), "Expected CSF--MIX"),
        (b"GRMIX001" + valid[8:], "Expected CSF--MIX"),
        (b"GRMIXTMP" + valid[8:], "Incomplete mixing stream"),
        (valid[:135], "Truncated mixing block directory or level table"),
        (invalid_row, "Invalid mixing block directory entry"),
        (valid[:-5], "Truncated mixing coefficient matrix"),
    ):
        bad.write_bytes(payload)
        result = run(binary, bad)
        assert result.returncode != 0 and error in result.stderr, result
        assert "No Pos  J " not in result.stdout
        assert "Date and Time:" not in result.stdout
    result = run(binary, work / "missing.cimix")
    assert result.returncode != 0 and "missing.cimix" in result.stderr, result
    help_result = run(binary, "--help")
    assert help_result.returncode == 0 and "Usage:" in help_result.stdout and not help_result.stderr
    missing_output = run(binary, "--output")
    assert missing_output.returncode != 0 and "--output requires a file path" in missing_output.stderr
    invalid_output = work / "missing directory" / "failed.level"
    failure = run(binary, data / "test.mix", "--output", invalid_output)
    assert "Error [Output]" in failure.stderr
    assert failure.returncode != 0 and str(invalid_output) in failure.stderr and not invalid_output.exists(), failure
    untouched = work / "untouched.level"
    untouched.write_text("previous export")
    failure = run(binary, bad, "--output", untouched)
    assert failure.returncode != 0 and untouched.read_text() == "previous export", failure


def check_degenerate_symmetries(binary: Path, work: Path) -> None:
    labelled = work / "symmetries.mix"
    unlabelled = work / "high-j.cimix"
    write_stream(labelled, 3, 8, [
        block(26, 1, [2], -2.0, [0.0]), block(26, -1, [3], -2.0, [0.0]),
        block(24, 1, [4], -2.0, [0.0]),
    ])
    write_stream(unlabelled, 3, 8, [block(102, 1, [1, 2], -2.0, [-0.25, 0.0])])
    labels = labelled.with_suffix(".mcdhf.lsj.labels")
    header = " Pos   J   Parity      Energy Total      Comp. of ASF\n"
    labels.write_text(header + label(1, "23/2", "+", -2.0, "lower_J")
                      + label(1, "25/2", "-", -2.0, "odd")
                      + label(1, "25/2", "+", -2.0, "even"), encoding="ascii")
    ground = ["1", "101/2", "+", "-2.2500000", ".00", ".00"]
    tied = [
        ["2", "25/2", "+", "-2.0000000", "54868.66", "even"],
        ["3", "25/2", "-", "-2.0000000", "54868.66", "odd"],
        ["4", "23/2", "+", "-2.0000000", "54868.66", "lower_J"],
    ]
    high = ["2", "101/2", "+", "-2.0000000", "54868.66"]
    for files, ordered in (((labelled, unlabelled), [*tied, high]), ((unlabelled, labelled), [high, *tied])):
        actual = rows(run(binary, *files))
        assert actual[0] == ["1", *ground]
        assert len(actual) == 5
        for number, (row, expected) in enumerate(zip(actual[1:], ordered, strict=True), start=2):
            assert [row[0], *row[1:6], *row[7:]] == [str(number), *expected]
            assert float(row[6]) == (54868.66 if number == 2 else 0)

    labels.write_text(header + label(1, "25/2", "+", -2.0, "even").splitlines()[0] + "\n", encoding="ascii")
    bad = run(binary, unlabelled, labelled)
    assert bad.returncode != 0 and labels.name in bad.stderr and "cannot read leading LSJ component" in bad.stderr
    assert "No Pos  J " not in bad.stdout


def check_state_selection(binary: Path, work: Path) -> None:
    state = work / "odd-AS_1"
    scf = state.with_suffix(".mix")
    ci = state.with_suffix(".cimix")
    write_stream(scf, 1, 4, [block(1, 1, [1], -2.0, [0.0])])
    scf_rows = rows(run(binary, scf))
    assert rows(run(binary, state)) == scf_rows
    write_stream(ci, 1, 4, [block(1, 1, [1], -3.0, [0.0])])
    ci_data = ci.read_bytes()
    ci_rows = rows(run(binary, ci))
    assert scf_rows != ci_rows
    for choice, expected in (("n", scf_rows), ("y", ci_rows)):
        result = run(binary, stdin=f"{state}\n{choice}\n\n")
        assert rows(result) == expected and "Mixing coefficients from a CI calc.?" in result.stdout, result
    ambiguous = run(binary, state)
    assert "Error [Input]" in ambiguous.stderr
    assert ambiguous.returncode != 0 and str(scf) in ambiguous.stderr and str(ci) in ambiguous.stderr
    scf.unlink()
    assert rows(run(binary, stdin=str(state))) == ci_rows
    dotted_state = work / "odd.AS1"
    dotted_file = work / "odd.AS1.cimix"
    dotted_file.write_bytes(ci_data)
    result = run(binary, dotted_state)
    assert result.returncode != 0 and "Invalid state name" in result.stderr, result
    assert rows(run(binary, dotted_file)) == ci_rows
    for old_suffix in (".m", ".cm"):
        archived = work / f"archived{old_suffix}"
        archived.write_bytes(ci_data)
        result = run(binary, archived)
        assert result.returncode != 0 and "Use a .mix or .cimix" in result.stderr, result
    result = run(binary, work / "archived")
    assert result.returncode != 0 and "cannot open mixing file" in result.stderr, result


def main() -> None:
    binary, data = (Path(arg).resolve() for arg in sys.argv[1:])
    with TemporaryDirectory(prefix="energy-levels-test-") as directory:
        work = Path(directory)
        check_real_fixture(binary, data, work)
        check_multiple_files(binary, work)
        check_physical_roots(binary, work)
        check_rounding_boundary(binary, work)
        check_output_conflicts(binary, work)
        check_degenerate_symmetries(binary, work)
        check_invalid_files(binary, data, work)
        check_state_selection(binary, work)


if __name__ == "__main__":
    main()
