"""Exercise the serial MCP handoff with two equal-size, differently ordered CSF bases."""
from __future__ import annotations

import argparse
from pathlib import Path
import re
import shutil
import tempfile

from mixing_stream import read_stream
from test_rmcdhf_mcp_paths import ANSWERS, check_energy_resets, execute, make_basis


def run(root: Path, binaries: Path) -> None:
    original, reordered = root / "original", root / "reordered"
    for folder in (original, reordered):
        make_basis(folder, reversed_order=(folder == reordered))
        execute([str(binaries / "spin-angular")], folder, "case\ny\n", name="angular")
    execute([str(binaries / "wfn-estimator")], original, "case\ny\n2\n*\n", name="orbitals")
    command = [str(binaries / "mcdhf")]
    check_energy_resets(original, command)
    custom = shutil.copytree(original, root / "custom")
    log = execute(command, original, ANSWERS, name="valid")
    assert re.findall(r"Iteration number\s+(\d+)", log) == ["1", "2"], log
    assert "Self-consistent field did not converge within maximum_scf_iterations = 2" in log, log
    headings = [line for line in log.splitlines() if line.startswith("Orb.")]
    assert headings == ["Orb.      Energy_(Eh)  Meth  Origin_par.   SC_error   Norm_-_1  Damp Match  Last"] * 2, log
    assert "Sign reversals" not in log and "Radial nodes" not in log
    rows = [line for line in log.split(headings[0], 1)[1].splitlines() if line.startswith("1s ")]
    assert len(rows) >= 2, log
    for row in rows:
        assert len(row) == 80 and re.fullmatch(
            r"1s +-?\d\.\d{7}E[+-]\d{3} +\d+ +-?\d\.\d{3}E[+-]\d{3}"
            r"( +-?\d\.\d{2}E[+-]\d{3}){2} +\d\.\d{3} +\d+ +\d+", row
        ), row
        assert [field.end() for field in re.finditer(r"\S+", row)][1:] == [21, 27, 40, 51, 62, 68, 74, 80], row
    assert log.count("Columns: block index,   J/parity,    CSF count.") == 1
    blocks = read_stream(original / "case.mix", original / "case_desc.parquet")
    assert [(b.two_j, b.parity, b.csf_count, b.roots) for b in blocks] == [(0, 1, 4, [1]), (2, -1, 1, [1])]
    assert [f"{b.energies[0]:.9f}" for b in blocks] == ["-774.686229925", "-488.684316182"]
    saved = {name: (original / name).read_bytes() for name in ("case.mix", "case.wfn")}

    # Walk both optional menus, keeping the same physics and orbital update order.
    settings = "case\nn\nn\ny\nn\nn\nn\n" + ANSWERS.removeprefix("case\ny\n")
    settings += "y\n" + "n\n" * 8 + "1\n"
    options = execute(command, custom, settings, name="nondefault")
    prompts = options.split("Change the default speed", 1)[1].split("[Self-consistent field iterations]", 1)[0]
    assert all(len(line) <= 80 for line in prompts.splitlines()), prompts
    assert re.search(r"Default speed of light \(atomic units\) = \S+\nRevise the speed of light\? \(y/n\)", prompts)
    assert "Radial integration method 1 is used for subshells\n1s\n" in prompts, prompts
    assert "Orthonormalization order?" in options
    assert all((custom / name).read_bytes() == data for name, data in saved.items())

    def reject(folder: Path, message: str, location: str) -> None:
        log = execute(command, folder, ANSWERS, name="rejected", failure=message)
        assert location in log and "Iteration number" not in log and "Enter the atomic state function indices" not in log, log
        assert all((folder / name).read_bytes() == data for name, data in saved.items())

    work = shutil.copytree(original, root / "wrong-descriptors")
    for suffix in ("_desc.parquet", "_header.toml"):
        shutil.copyfile(reordered / f"case{suffix}", work / f"case{suffix}")
    reject(work, "basis identifier does not match", "case_desc.parquet")

    channels = sorted(original.glob("spin-angular.*"))
    assert [p.suffix for p in channels] == [".30", ".31", ".32", ".33"]
    for prefix in ("case.spin-angular", "case.mcp"):
        work = shutil.copytree(original, root / prefix)
        for channel in channels:
            (work / channel.name).rename(work / (prefix + channel.suffix))
        reject(work, "spin-angular input open", "spin-angular.30")

    for channel in channels:
        work = shutil.copytree(original, root / f"foreign-{channel.name}")
        shutil.copyfile(reordered / channel.name, work / channel.name)
        # A foreign structure header disagrees with the first coefficient channel.
        conflict = "spin-angular.31" if channel.suffix == ".30" else channel.name
        reject(work, "basis identifier differs from .30", f"Input file: {conflict}")

    work = shutil.copytree(original, root / "misnamed")
    shutil.copyfile(original / "spin-angular.32", work / "spin-angular.33")
    reject(work, "incorrect channel number", "Input file: spin-angular.33")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("binaries", type=Path)
    args = parser.parse_args()
    with tempfile.TemporaryDirectory(prefix="serial-mcp-") as directory:
        run(Path(directory), args.binaries.resolve())
