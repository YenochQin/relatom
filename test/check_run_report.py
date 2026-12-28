"""Check the whole terminal template and separate shared and rank-local records."""

import re
import subprocess
import sys
from pathlib import Path
from unicodedata import east_asian_width

LONG_PATH = "folder with spaces/" + "轨道/" * 18 + "x" * 120 + ".wfn"
STAMP = r"\d{4}-\d\d-\d\d \d\d:\d\d:\d\d\.\d{3} [+-]\d{4}"


def check(probe: Path, mode: str, launcher: list[str]) -> None:
    run = subprocess.run(
        [*launcher, probe, mode],
        check=False,
        capture_output=True,
        encoding="utf-8",
        timeout=20,
    )
    assert run.returncode == (7 if mode == "fail" else 0), run
    for line in (run.stdout + run.stderr).splitlines():
        assert sum(2 if east_asian_width(c) in "FW" else 1 for c in line) <= 80, line

    # MPI may interleave ranks. Never sort a single rank's records or combine the two streams.
    stdout = run.stdout.splitlines()
    stderr = run.stderr.splitlines()
    if launcher:
        for rank in range(int(launcher[-1])):
            prefix = f"Rank {rank}: "
            progress = [line for line in stdout if line.startswith(prefix)]
            expected = [] if mode == "quiet" and rank else [prefix + "private progress"]
            assert progress == expected, run
            local = [
                line.removeprefix(prefix) for line in stderr if line.startswith(prefix)
            ]
            assert local[0] == "Warning [Checks] private warning", run
            assert local[1].rstrip() == "Error [Checks] private error", run
            assert (
                "".join(line.removeprefix("  ") for line in local[2:]) == "z" * 120
            ), run
        stdout = [line for line in stdout if not line.startswith("Rank ")]
        stderr = [line for line in stderr if not line.startswith("Rank ")]
        assert stdout.count("Participating nodes:") == 1, run

    assert stderr[0] == "Warning [Checks] shared warning", run
    if mode == "fail":
        assert (
            "\n".join(stderr[1:]).replace("\n  ", "")
            == "Error [Output] cannot publish " + LONG_PATH
        ), run
    elif launcher:
        assert stderr[1:] == ["Error [Checks] shared error"], run
    else:
        assert len(stderr) == 1, run

    assert run.stdout.count("RelAtom ") == 1, run
    assert re.fullmatch(r"    RelAtom \d+\.\d+\.\d+ \(([0-9a-f]{7}|unknown)\)", stdout[3]), run
    assert stdout[:5] == [
        "",
        "probe",
        "",
        stdout[3],
        "    Write nuclear parameters to nucleus.nml.",
    ], run
    assert re.fullmatch("Start Calculation: " + STAMP, stdout[5]), run
    assert stdout[6:9] == [
        "",
        "Input files",
        "  Input source      stdin (nuclear parameters)",
    ], run
    assert (
        stdout.count("=" * 80) == 1 and run.stdout.count("Start Calculation:") == 1
    ), run
    body = stdout[stdout.index("=" * 80) + 1 :]
    if mode != "fail":
        assert body[-3] == "" and re.fullmatch(
            "Calculation Completed : " + STAMP, body[-2]
        ), run
        assert re.fullmatch(r"Wall time: (\d+ seconds|unavailable)", body[-1]), run
        body = body[:-3]

    # Reassemble just the indented path fragments. Assert every other line including blank lines.
    expected = ["", "[Input]", "  State             sample"]
    for label in ("  轨道" + " " * 14, "  Orbitals" + " " * 10):
        if "Orbitals" in label and mode != "files":
            continue
        start = next(i for i, row in enumerate(body) if row.startswith(label))
        end = start + 1
        while end < len(body) and body[end].startswith(" " * 20):
            end += 1
        assert end > start + 1, run
        body[start:end] = [
            body[start] + "".join(row[20:] for row in body[start + 1 : end])
        ]

    expected.extend(
        [
            "  轨道" + " " * 14 + LONG_PATH,
            "  123456789012345678",
            " " * 20 + "v",
            "  Label over 18 columns",
            " " * 20 + "continued",
            "",
            "[Checks]",
        ]
    )
    if mode != "fail":
        expected.append("  Checked           yes")
    if mode not in ("empty", "fail", "export"):
        expected.extend(["", "[Results]", "  First row", "r" * 80, "  | " + "r" * 20])
    if mode == "export":
        expected.extend(["", "[Output]", "  Export            table.txt"])
    if mode == "files":
        expected.extend(
            [
                "",
                "[Output]",
                "  Orbitals          " + LONG_PATH,
                "  Verification      <rank>/verify.bits",
            ]
        )
    assert body == expected, run


if __name__ == "__main__":
    modes = (
        ("files", "quiet")
        if sys.argv[2:]
        else ("files", "table", "export", "empty", "fail")
    )
    for scenario in modes:
        check(Path(sys.argv[1]), scenario, sys.argv[2:])
