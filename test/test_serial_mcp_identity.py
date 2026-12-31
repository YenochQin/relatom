"""Exercise the serial MCP handoff with two equal-size, differently ordered CSF bases."""
from __future__ import annotations

import argparse
import subprocess
from pathlib import Path
import re
import shutil
import tempfile

from mixing_stream import read_stream
from test_angular_sparse_storage import angular_data_files
from test_rmcdhf_mcp_paths import ANSWERS, check_energy_resets, density_environment, execute, make_basis


def run(root: Path, binaries: Path, probe: Path | None = None) -> None:
    original, reordered = root / "original", root / "reordered"
    for folder in (original, reordered):
        make_basis(folder, reversed_order=(folder == reordered))
        execute([str(binaries / "spin-angular")], folder, "case\ny\n", name="angular")
    execute([str(binaries / "wfn-estimator")], original, "case\ny\n2\n*\n", name="orbitals")
    if probe:
        subprocess.run([probe], cwd=original, env=density_environment(budget="64"), check=True, timeout=30)
    command = [str(binaries / "mcdhf")]
    check_energy_resets(original, command)
    custom = shutil.copytree(original, root / "custom")
    log = execute(command, original, ANSWERS, name="valid")
    assert re.findall(r"Iteration number\s+(\d+)", log) == ["1", "2"], log
    assert "Self-consistent field did not converge within maximum_scf_iterations = 2" in log, log
    headings = [line for line in log.splitlines() if line.startswith("  Orb.")]
    assert headings == ["  Orb.      Energy (Eh) Meth  Origin par   SC error Norm error  Damp  Match/Last"] * 2, log
    assert "Sign reversals" not in log and "Radial nodes" not in log
    rows = [line for line in log.split(headings[0], 1)[1].splitlines() if line.startswith("  1s ")]
    assert len(rows) >= 2, log
    for row in rows:
        assert len(row) == 80 and re.fullmatch(
            r"  1s +-?\d\.\d{7}E[+-]\d{3} +\d+ +-?\d\.\d{3}E[+-]\d{3}"
            r"( +-?\d\.\d{2}E[+-]\d{3}){2} +\d\.\d{3} +\d+/\d+", row
        ), row
        assert [field.end() for field in re.finditer(r"\S+", row)][1:] == [23, 28, 40, 51, 62, 68, 80], row
    assert log.count("Columns: block index,   J/parity,    CSF count.") == 1
    assert log.count("  Initialization") == 1
    assert log.count("  SCF result") == 1 and "Iteration limit reached" in log
    assert log.count("Weights of major contributors to ASF:") == 1
    assert log.count("Generalised occupation numbers:") == 1
    assert re.findall(r"^Level 1 .*? +([12]) +([01][+-])$",log,re.M) == [("1","0+"),("2","1-")] * 3
    assert log.count("    Constraints") == 2
    assert "Include Lagrange multipliers between:" not in log
    blocks = read_stream(original / "case.mix", original / "case_desc.parquet")
    assert [(b.two_j, b.parity, b.csf_count, b.roots) for b in blocks] == [(0, 1, 4, [1]), (2, -1, 1, [1])]
    assert [f"{b.energies[0]:.9f}" for b in blocks] == ["-774.686229924", "-488.684316183"]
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

    # Re-enter the same basis in each policy with a fresh trace file.
    baseline = None
    for name, mode, budget in (("default", None, None), ("direct", "direct", "64"), ("replay", "block", "0")):
        work = shutil.copytree(original, root / name)
        log = execute([*command, "--spin-angular-verify"], work, ANSWERS, name="verify",
                      environment=density_environment(mode, budget))
        assert ("group table to on-demand replay" in log) == (budget == "0")
        assert all((work / filename).read_bytes() == data for filename, data in saved.items())
        trace = (work / "case.spin-angular.bits").read_bytes()
        if baseline is None:
            baseline = trace
        assert trace and trace == baseline

    def reject(folder: Path, message: str, location: str) -> None:
        log = execute(command, folder, ANSWERS, name="rejected", failure=message)
        assert location in log and "Iteration number" not in log and "Enter the atomic state function indices" not in log, log
        assert all((folder / name).read_bytes() == data for name, data in saved.items())

    work = shutil.copytree(original, root / "wrong-descriptors")
    for suffix in ("_desc.parquet", "_header.toml"):
        shutil.copyfile(reordered / f"case{suffix}", work / f"case{suffix}")
    reject(work, "basis identifier does not match", "case_desc.parquet")

    shard = original / "case.spin-angular"
    assert angular_data_files(original) == {shard}
    for prefix in ("other.spin-angular", "spin-angular.30", "case.mcp"):
        work = shutil.copytree(original, root / prefix)
        (work / shard.name).rename(work / prefix)
        reject(work, "Open case.spin-angular", "case.spin-angular")

    work = shutil.copytree(original, root / "foreign")
    shutil.copyfile(reordered / shard.name, work / shard.name)
    reject(work, "basis identifier does not match", "case_desc.parquet")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("binaries", type=Path)
    parser.add_argument("--probe", type=Path)
    args = parser.parse_args()
    with tempfile.TemporaryDirectory(prefix="serial-mcp-") as directory:
        run(Path(directory), args.binaries.resolve(), args.probe)
