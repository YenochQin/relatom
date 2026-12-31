"""Check production source ownership in the configured application families."""

from __future__ import annotations

import json
import re
import sys
from collections import defaultdict
from pathlib import Path

SRC = Path(__file__).resolve().parents[1] / "src"
APPS = SRC / "apps"
LIBRARIES = {
    "mcdhf": "rmcdhf_common",
    "ci-solver": "rci_common",
    "spin-angular": "rangular_support",
    "biorthtransform": "biorthogonal_common",
    "transition": "transition_common",
}
SHARED_SOURCES = ("hyperfine", "gj", "isotope", "radial-density")


def check_boundaries(sources: dict[str, set[Path]]) -> None:
    """Check the real production compile graph for input and diagnostic leaks."""
    for target, files in sources.items():
        if target.startswith("test.") or target == "energy-levels":
            continue
        observed = target.endswith(("_observed", "_diag")) or target == "rangular_diagnostics"
        for path in files:
            if "diagnostics" in path.relative_to(SRC).parts:
                assert observed, (target, path)
            if path.suffix.lower() != ".f90":
                continue
            code = re.sub(r"(?m)!.*$", "", path.read_text()).lower()
            assert not re.search(r"(?im)^ *#.*(?:debug|diagnos|observed|profile)", code), path
            # Runtime responses and parameter selection belong to the TOML reader.
            assert not re.search(r"\bread\s*(?:\(\s*(?:\*|input_unit|5\b)|\*\s*,)", code), path
            assert not re.search(r"\b(?:read_yes_no|read_state_entry|resolve_mixing_file)\b", code), path
            if observed:
                continue
            assert not re.search(
                r"\buse\s+(?:debug_output_settings|debug_selection|memory_ledger|memory_comparison|"
                r"scf_diagnostics|scf_snapshot|jj2lsj_profile|ci_profile|angular_record_trace|"
                r"biorthogonal_profile|transition_traces|mpi_davidson_checks)\b",
                code,
            ), (target, path)
            if path.name not in {"config_file.f90", "config_options.f90"}:
                assert not re.search(r"\bcommand_argument_count\s*\(|\bget_command_argument\s*\(\s*[^0\s]", code), path


def check_layout(build: Path) -> None:
    features = json.loads((build / "f2018-features.json").read_text())
    targets = set((build / "f2018-targets.txt").read_text().splitlines())
    sources: dict[str, set[Path]] = defaultdict(set)
    for entry in json.loads((build / "compile_commands.json").read_text()):
        path = (Path(entry["directory"]) / entry["file"]).resolve()
        if not path.is_relative_to(SRC) or path.suffix.lower() not in {".f90", ".c"}:
            continue
        match = re.search(r"(?:^|/)CMakeFiles/([^/]+)\.dir/", entry["output"])
        assert match, entry
        sources[match[1]].add(path)

    check_boundaries(sources)
    if features["serial"] and features["mpi"]:
        # No retired procedure or test-only source may remain in src/. In
        # particular a standalone test must not keep a dead implementation alive.
        compiled = set().union(*(files for name, files in sources.items() if not name.startswith("test.")))
        expected = {p for p in SRC.rglob("*") if p.suffix.lower() == ".f90"}
        assert not expected - compiled, sorted(expected - compiled)
        assert not any("diagnostics" in p.parts for p in sources.get("energy-levels", set()))

    def check(target: str, expected: set[Path], enabled: bool = True) -> None:
        assert (target in targets) == enabled, target
        wanted = expected if enabled else set()
        assert sources[target] == wanted, (
            target,
            "missing",
            wanted - sources[target],
            "extra",
            sources[target] - wanted,
        )

    def files(folder: Path) -> set[Path]:
        assert folder.is_dir(), folder
        return {
            path for path in folder.iterdir() if path.suffix.lower() in {".f90", ".c"}
        }

    check("relatom_base", files(SRC / "lib/relatom_base"))
    assert targets.isdisjoint({"grasp_shared", "wavefunction_quality"})
    assert not (APPS / "transition_phase/rtransition_phase_main.f90").exists()
    for name in (*LIBRARIES, *SHARED_SOURCES):
        folder = APPS / name
        common, serial, mpi = (
            files(folder / mode) for mode in ("common", "serial", "mpi")
        )
        # Standalone line-shift calculations do not depend on either solver switch.
        assert files(folder) == (
            {folder / "isotope_line_shift_main.f90"} if name == "isotope" else set()
        )
        assert not list((APPS / f"{name}_mpi").glob("*.f90")), name
        if name == "ci-solver":
            collector = folder / "common/collect_breit_angular_coefficient.f90"
            common.remove(collector)
            check("rci_breit_collector", {collector})
        if name == "transition":
            main = folder / "serial/rtransition_main.f90"
            phase = folder / "serial/rtransition_phase_main.f90"
            check("transition_serial", serial - {main, phase}, features["serial"])
            check("transition_phase", {phase}, features["serial"])
            serial = {main}
        if name in LIBRARIES:
            check(LIBRARIES[name], common)
        else:
            if name == "gj":
                common.update(
                    APPS / "hyperfine/common" / f"{module}.f90"
                    for module in (
                        "read_hyperfine_options",
                        "read_mixing_blocks",
                        "hyperfine_one_electron_element",
                        "hyperfine_radial_integral",
                    )
                )
            serial.update(common)
            mpi.update(common)
        check(name, serial, features["serial"])
        check(f"{name}_mpi", mpi, features["mpi"])
    check("isotope-line-shift", {APPS / "isotope/isotope_line_shift_main.f90"})
    check(
        "wavefunction-quality", files(APPS / "wavefunction-quality"), features["serial"]
    )


if __name__ == "__main__":
    check_layout(Path(sys.argv[1]).resolve())
