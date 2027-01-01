"""Write the same typed, per-state TOML files used by production applications."""

from __future__ import annotations

import json
import math
import re
import tomllib
from pathlib import Path


def diagnostic(executable: str | Path) -> Path:
    """Select a non-installed tool in the same build as the production program."""
    path = Path(executable)
    return path.parent / "diagnostics" / f"{path.stem}_diag{path.suffix}"


def literal(value: object) -> str:
    if isinstance(value, dict):
        return "{ " + ", ".join(f"{key} = {literal(v)}" for key, v in value.items()) + " }"
    if isinstance(value, (tuple, list)):
        return "[" + ", ".join(map(literal, value)) + "]"
    if isinstance(value, Path):
        value = str(value)
    return json.dumps(value, ensure_ascii=False, allow_nan=False)


def config(state: str, program: str, *, mpi_tmp: str = ".", **settings: object) -> str:
    """Write a typed program table, including any inline source tables."""
    lines = [f"conf = {literal(state)}", f"mpi_tmp = {literal(mpi_tmp)}", f"[{program}]"]
    for key, value in settings.items():
        lines.append(f"{key} = {literal(value)}")
    return "\n".join(lines) + "\n"


def angular(
    state: str = "case", *, zero_first: bool = False, reuse: bool = False, **settings: object
) -> str:
    return config(state, "spin-angular", zero_first=zero_first, reuse=reuse, **settings)


def estimate(state: str = "case") -> str:
    return config(state, "wfn-estimator", new_add_method="thomas-fermi")


def ci(
    state: str = "case",
    *,
    levels: tuple[str, ...] = ("1-2",),
    restart: bool = False,
    self_energy: bool = False,
    **settings: object,
) -> str:
    if not restart:
        settings.setdefault("breit", False)
        settings.setdefault("vacuum_polarization", False)
    return config(
        state,
        "ci-solver",
        restart=restart,
        levels_by_block=levels,
        self_energy=self_energy,
        **settings,
    )


def write_config(work: Path, text: str) -> Path:
    path = work / "relatom.toml"
    path.write_text(text, encoding="utf-8")
    return path


def report_values(output: str) -> dict[str, object]:
    """Read only the aligned options, joining wrapped values as printed."""
    assert output.count("[configurations]") == 1 and "[Input]" not in output, output
    body = output.split("[configurations]\n", 1)[1].split("\n[", 1)[0]
    lines = body.splitlines()
    column = lines[0].index("=")
    entries: list[str] = []
    for line in lines:
        assert len(line) <= 80, line
        if not line:
            continue
        if line.startswith(" " * (column + 2)):
            entries[-1] += line[column + 2 :]
        else:
            assert re.match(r"^  [\w.]+ += ", line) and line.index("=") == column, line
            entries.append(line)
    return tomllib.loads("\n".join(entries))


def check_report(
    output: str, text: str, program: str, filename: str = "relatom.toml"
) -> dict[str, object]:
    assert "Name of state:" not in output and "(y/n)" not in output
    actual = report_values(output)
    plan = tomllib.loads(text)
    supplied = plan[program]
    if "mpi_tmp" in actual:
        assert actual["mpi_tmp"] == plan["mpi_tmp"], actual
    assert actual["toml_file"] == filename and actual["conf"] == plan["conf"], actual
    hidden = {
        "program",
        "header",
        "csf_descriptors",
        "reuse_cache_mib",
        "save_matrix_source",
        "reuse_matrix",
        "spin_angular_read_batch",
        "spin_angular_trace",
        "spin_angular_verify",
        "davidson",
        "radial_solver",
        "origin_tolerance",
        "block_symmetries",
        "csfs_by_block",
        "initial_wfn",
        "wfn",
    }
    assert not hidden.intersection(actual), actual
    if program == "mcdhf":
        assert actual["levels_by_block"] == supplied["levels_by_block"]
        assert actual["varied_orbitals"] == supplied["varied_orbitals"]
        assert actual["spectroscopic_orbitals"] == supplied.get(
            "spectroscopic_orbitals", []
        )
        assert actual["max_iterations"] == supplied.get("max_iterations", 100)
        if actual["default_settings"]:
            assert (
                not {
                    "grid",
                    "speed_of_light_au",
                    "working_tolerance",
                    "radial_methods",
                    "orthogonalization_order",
                }
                & actual.keys()
            )
        else:
            step = actual["grid"]["transformed_grid_step"]
            assert math.isclose(
                actual["working_tolerance"],
                supplied.get("working_tolerance", step**6),
                rel_tol=5e-12,
            )
        policy = {
            "multiplier_policy",
            "orbital_damping",
            "extra_updates",
            "radial_protection",
        }
        assert (policy & actual.keys()) == (
            policy if policy & supplied.keys() else set()
        )
        assert ("stopping_mode" in actual) == ("stopping_mode" in supplied or supplied.get("detailed_scf", False))
        assert ("correlation_phase" in actual) == ("correlation_phase" in supplied)
        if "level_weights" in supplied:
            weights = supplied["level_weights"]
            assert all(
                math.isclose(v, w / sum(weights), rel_tol=5e-12)
                for v, w in zip(actual["level_weights"], weights, strict=True)
            )
        else:
            assert "level_weights" not in actual
        if supplied["levels_by_block"] == ["1"]:
            assert "level_weighting" not in actual
        else:
            assert actual["level_weighting"] == supplied.get(
                "level_weighting", "standard"
            )
    elif program == "ci-solver":
        assert not {"grid", "working_tolerance"} & actual.keys()
        assert actual["levels_by_block"] == supplied["levels_by_block"]
        assert actual["self_energy"] == supplied["self_energy"]
        if supplied.get("restart"):
            assert set(actual) - {"mpi_tmp"} == {
                "toml_file",
                "conf",
                "default_settings",
                "restart",
                "self_energy",
                "levels_by_block",
            }
        else:
            assert actual["breit"] == supplied["breit"]
            assert ("transverse_photon_frequency_scale" in actual) == supplied["breit"]
            assert actual["vacuum_polarization"] == supplied["vacuum_polarization"]
    elif program == "spin-angular":
        assert actual["zero_first"] == supplied.get("zero_first", False)
    elif program == "nucleus":
        assert supplied.items() <= actual.items()
    return actual
