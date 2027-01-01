"""Check native module ownership and silent argument forwarding in the actual build."""

from __future__ import annotations

import json
import re
import shlex
import sys
from collections import defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
APP = ROOT / "src/apps/spin-angular"
RUNTIME = APP / "runtime"
TOOLS = ROOT / "src/diagnostics/apps/spin-angular"
FORMAL = {
    "angular_runtime",
    "angular_mpi_runtime",
    "angular_primitives",
    "spin_angular_shared",
    "rangular_support",
    "spin-angular",
    "spin-angular_mpi",
}
OBSERVED = {"rangular_diagnostics", "spin-angular_diag", "spin-angular_mpi_diag"}


def statements(source: Path) -> str:
    code = re.sub(r"!.*", "", source.read_text().lower())
    return re.sub(r"&\s*\n\s*&?", "", code)


def sources_by_target(build: Path) -> dict[str, set[Path]]:
    sources: dict[str, set[Path]] = defaultdict(set)
    commands = json.loads((build / "compile_commands.json").read_text())
    for entry in commands:
        match = re.search(r"CMakeFiles/([^/]+)\.dir/", entry["output"])
        if not match:
            continue
        target = match[1]
        source = (Path(entry["directory"]) / entry["file"]).resolve()
        sources[target].add(source)
        if target not in FORMAL | OBSERVED | {"spin_angular", "breit_angular_support"}:
            continue
        if source.suffix.lower() != ".f90":
            continue
        # User-selected batch and segment capacities are identical in both builds.
        if source.name == "angular_staging_config.f90":
            continue
        assert source.is_relative_to(ROOT / "src"), source
        assert source.suffix == ".f90", source
        args = shlex.split(entry["command"])
        assert not any(re.match(r"-[DU]\w*ANGULAR", arg) for arg in args), source
        if (
            source.name != "mpi_runtime.f90"
        ):  # Open MPI transport, independent of diagnostics
            assert "-cpp" not in args, source
            assert not re.search(
                r"(?im)^\s*(#|include\s+)|!@\w+@", source.read_text()
            ), source
    return sources


def check_ownership(sources: dict[str, set[Path]]) -> set[Path]:
    production = set().union(*(sources.get(target, set()) for target in FORMAL))
    observed = set().union(*(sources.get(target, set()) for target in OBSERVED))
    assert not any(p.is_relative_to(TOOLS) for p in production)
    assert not any(p.is_relative_to(RUNTIME) for p in observed)
    assert not (APP / "diagnostics").exists()
    assert not list(APP.rglob("*.inc"))
    script = (TOOLS / "CMakeLists.txt").read_text()
    assert not re.search(
        r"(?i)configure_file\s*\(|file\s*\(\s*(read|write|generate)", script
    )
    support = sources["rangular_support"]
    tracing = sources["rangular_diagnostics"]
    for name in (
        "angular_generation",
        "angular_pairs",
        "angular_window_core",
        "angular_prefix_reader",
        "angular_sort_policy",
        "angular_file_output",
    ):
        assert APP / "common" / f"{name}.f90" in support & tracing, name
    for name in (
        "angular_pair_operations",
        "angular_sort_budget",
        "angular_output",
        "angular_columns",
        "angular_window_prefix",
        "angular_window_writer",
    ):
        assert APP / "common" / f"{name}.f90" in support - tracing, name
        assert TOOLS / "common" / f"{name}.f90" in tracing - support, name
    for program, driver, tool, run in (
        ("spin-angular", "rangular_main", "rangular_diag_main", "angular_serial_run"),
        (
            "spin-angular_mpi",
            "rangular_mpi_main",
            "rangular_mpi_diag_main",
            "angular_mpi_run",
        ),
    ):
        if program not in sources:
            continue
        native = sources[program]
        diagnostic = sources[f"{program}_diag"]
        variant = "mpi" if program.endswith("_mpi") else "serial"
        assert TOOLS / variant / f"{tool}.f90" in diagnostic
        assert f"{driver}.f90" in {p.name for p in native - diagnostic}
        assert f"{run}.f90" in {p.name for p in native & diagnostic}
    for library, runtime in (
        ("core", "angular_runtime"),
        ("mpi_module", "angular_mpi_runtime"),
    ):
        if runtime not in sources:
            continue
        for p in sources[runtime]:
            if (
                p.parent == RUNTIME
                and (
                    ROOT / "src/lib" / ("core" if library == "core" else "mpi") / p.name
                ).exists()
            ):
                assert p.name in {f.name for f in sources[library]}, p
    return production


def main(build: Path) -> None:
    sources = sources_by_target(build)
    production = check_ownership(sources)
    code = "\n".join(statements(p) for p in production if p.suffix == ".f90")
    expected = {
        "allocate_angular_buffer": "",
        "grow_angular_buffer": "retained_terms",
        "load_window_index": "file,b,block",
        "observed_room": "cache_workspace",
        "sample_memory": "data,identity",
        "group_headroom": "path,root_visible",
        "plan_channel_budget": "channels,local_ranks,rank,block_index,policy,limits,grant,columns",
        "put_coulomb": "terms,a,b,c,d,k,value,output_rank",
        "put_breit": "terms,k,a,b,c,d,code,value",
        "calculate_coulomb_pair": "column,row",
        "accumulate_shell_terms": "terms,bra_csf_index,ket_csf_index,output_rank",
    }
    if "angular_mpi_runtime" in sources:
        expected.update(
            allocate_shared_csf="csf_count,occupation_only",
            open_memory_domain="domain,policy,cap",
            coordinate_memory="domain,data,identity,request,result",
            plan_domain="table",
        )
    for name, args in expected.items():
        matches = re.findall(rf"\b(?:subroutine|function)\s+{name}\s*\(([^)]*)\)", code)
        assert matches and all(re.sub(r"\s+", "", m) == args for m in matches), (
            name,
            matches,
        )
    shared = sources["angular_runtime"] & sources["spin_angular"]
    shells = {p for p in shared if p.parent == ROOT / "src/lib/spin_angular"}
    assert len(shells) == 13, shells
    for path in shells:
        text = statements(path)
        if path.stem == "two_electron_shells":
            assert "prepare_csf_pair_quantum_numbers" in text
        else:
            assert "bra_csf_index" not in text and "ket_csf_index" not in text, path
        calls = re.findall(
            r"\bcall\s+(?:accumulate_\w+|put_coulomb|put_breit)\s*\(([^)]*)", text
        )
        assert calls and all(a.strip().startswith("terms,") for a in calls), path
    receiver = statements(RUNTIME / "two_electron_output.f90")
    assert not re.search(r"\b(bra|ket)\b", receiver)
    for forbidden in (
        "memory_ledger",
        "reader_storage",
        "trace_breit_angular_coefficient",
        "debug_output_settings",
        "report_comparison",
        "smaps_rollup",
        "memory_report_mode",
        "stage_clock",
        "record_stage",
        "angular_record_trace",
        "stream_write_metrics",
        "angular_lifetime",
        "angular_cache_statistics",
        "angular_block_profile",
        "coefficient_consumer",
        "report_snapshot",
        "resident_csf_bytes",
    ):
        assert forbidden not in code, forbidden


if __name__ == "__main__":
    main(Path(sys.argv[1]))
