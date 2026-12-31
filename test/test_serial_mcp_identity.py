"""Exercise the serial MCP handoff with two equal-size, differently ordered CSF bases."""
from __future__ import annotations

import argparse
import re
import shutil
import subprocess
import tempfile
from pathlib import Path

from angular_scf_case import angular_case, estimate_command
from mixing_stream import read_stream
from relatom_config import angular, check_report, diagnostic
from test_angular_sparse_storage import angular_data_files
from test_rmcdhf_mcp_paths import (
    check_energy_resets,
    density_environment,
    execute,
    make_basis,
)


def run(root: Path, binaries: Path, probe: Path | None = None) -> None:
    original, reordered = root / "original", root / "reordered"
    for folder in (original, reordered):
        make_basis(folder, reversed_order=(folder == reordered))
        execute([str(binaries / "spin-angular")], folder, angular(), name="angular")
    execute(estimate_command(binaries, original), original, name="orbitals")
    (original / "relatom.toml").write_text(angular_case(), encoding="utf-8")
    if probe:
        subprocess.run([probe], cwd=original, env=density_environment(budget="64"), check=True, timeout=30)
    command = [str(binaries / "mcdhf")]
    check_energy_resets(original, command)
    custom = shutil.copytree(original, root / "custom")
    log = execute(command, original, name="valid")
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
    assert re.findall(r"^Level 1 .*? +([12]) +([01][+-])$",log,re.MULTILINE) == [("1","0+"),("2","1-")] * 3
    assert log.count("    Constraints") == 2
    assert "Include Lagrange multipliers between:" not in log
    blocks = read_stream(original / "case.mix", original / "case_desc.parquet")
    assert [(b.two_j, b.parity, b.csf_count, b.roots) for b in blocks] == [(0, 1, 4, [1]), (2, -1, 1, [1])]
    assert [f"{b.energies[0]:.9f}" for b in blocks] == ["-774.686229924", "-488.684316183"]
    saved = {name: (original / name).read_bytes() for name in ("case.mix", "case.wfn")}

    # Select the same non-default path explicitly, keeping the original
    # energy, line-width, update-order and binary identity requirements.
    settings = angular_case() + "default_settings=false\northogonalization_order=1\n"
    (custom / "relatom.toml").write_text(settings, encoding="utf-8")
    options = execute(command, custom, name="nondefault")
    assert "Default settings?" not in options and "Orthonormalization order?" not in options
    assert "working_tolerance" in options and "varied_orbitals" in options
    assert re.findall(r"Iteration number\s+(\d+)", options) == ["1", "2"], options
    check_report(options, settings, "mcdhf")
    assert all((custom / name).read_bytes() == data for name, data in saved.items())

    # Re-enter the same basis in each policy with a fresh trace file.
    baseline = None
    for name, mode, budget in (("default", None, None), ("direct", "direct", "64"), ("replay", "block", "0")):
        work = shutil.copytree(original, root / name)
        settings = angular_case() + (f'density_mode="{mode}"\n' if mode else "")
        log = execute([str(diagnostic(command[0])), "--spin-angular-verify"], work, settings,
                      name="verify", environment=density_environment(budget))
        assert ("group table to on-demand replay" in log) == (budget == "0")
        assert all((work / filename).read_bytes() == data for filename, data in saved.items())
        trace = (work / "case.spin-angular.bits").read_bytes()
        if baseline is None:
            baseline = trace
        assert trace and trace == baseline

    def reject(folder: Path, message: str, location: str) -> None:
        log = execute(command, folder, name="rejected", failure=message)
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
