"""Verify imported sources against the reviewed upstream and rename snapshots.

This check is independent of the external grasp checkout and never executes SCF.
It protects SOLVE/IMPROV/SCF/orthogonalization and the other imported routines from
silently reverting to the older orbopt implementation.
"""

from __future__ import annotations

from collections import Counter
import hashlib
import json
import re
from pathlib import Path
import sys


APP_SYMBOLS_SNAPSHOT = Path("docs/reference/rmcdhf_app_symbols_snapshot.json")
APP_MODULES_SNAPSHOT = Path("docs/reference/rmcdhf_app_modules_snapshot.json")
SEMANTIC_NAMES_SNAPSHOT = Path("docs/reference/rmcdhf_semantic_names_snapshot.json")
AUDITED_NAMES_SNAPSHOT = Path("docs/reference/rmcdhf_audited_names_snapshot.json")
DIAGNOSTIC_LABELS_SNAPSHOT = Path("docs/reference/rmcdhf_diagnostic_labels_snapshot.json")
V3_J_LABELS_SNAPSHOT = Path("docs/reference/rmcdhf_v3_j_labels_snapshot.json")
APP_COMMENTS_SNAPSHOT = Path("docs/reference/rmcdhf_app_comments_snapshot.json")
MPI_RUN_LOGGING_SNAPSHOT = Path("docs/reference/rmcdhf_mpi_run_logging_snapshot.json")
MPI_MCP_IO_SNAPSHOT = Path("docs/reference/rmcdhf_mpi_mcp_io_snapshot.json")
RUN_TIMER_SNAPSHOT = Path("docs/reference/rmcdhf_run_timer_snapshot.json")
REQUIRED_ASF_ROOTS_SNAPSHOT = Path("docs/reference/rmcdhf_required_asf_roots_snapshot.json")
RADIAL_STREAM_SNAPSHOT = Path("docs/reference/rmcdhf_radial_stream_snapshot.json")
MIXING_STREAM_SNAPSHOT = Path("docs/reference/rmcdhf_mixing_stream_snapshot.json")
MPI_F08_SNAPSHOT = Path("docs/reference/rmcdhf_mpi_f08_snapshot.json")
SPARSE_STORAGE_SNAPSHOT = Path("docs/reference/rmcdhf_sparse_storage_snapshot.json")
BASIS_OWNERSHIP_SNAPSHOT = Path("docs/reference/rmcdhf_basis_ownership_snapshot.json")
HOST_MEMORY_SNAPSHOT = Path("docs/reference/rmcdhf_optional_host_memory_snapshot.json")
STATE_INPUT_SNAPSHOT = Path("docs/reference/rmcdhf_required_state_input_snapshot.json")
NAMED_MCP_SNAPSHOT = Path("docs/reference/rmcdhf_named_mcp_snapshot.json")
COULOMB_INITIALIZATION_SNAPSHOT = Path("docs/reference/rmcdhf_coulomb_initialization_snapshot.json")
SHARED_PROCEDURES_SNAPSHOT = Path("docs/reference/rmcdhf_shared_procedures_snapshot.json")
SERIAL_MCP_IDENTITY_SNAPSHOT = Path("docs/reference/rmcdhf_serial_mcp_identity_snapshot.json")
MCP_COLUMN_BOUNDS_SNAPSHOT = Path("docs/reference/rmcdhf_mcp_column_bounds_snapshot.json")
CI_ROOT_PHASE_SNAPSHOT = Path("docs/reference/rmcdhf_ci_root_phase_snapshot.json")
READ_BATCH_SNAPSHOT = Path("docs/reference/rmcdhf_read_batch_snapshot.json")
SPIN_ANGULAR_NAMES_SNAPSHOT = Path("docs/reference/rmcdhf_spin_angular_names_snapshot.json")
BATCH_LIMIT_SNAPSHOT = Path("docs/reference/rmcdhf_read_batch_limit_snapshot.json")
BATCH_DEFAULT_SNAPSHOT = Path("docs/reference/rmcdhf_read_batch_default_snapshot.json")
FROZEN_MULTIPLIER_SNAPSHOT = Path("docs/reference/rmcdhf_frozen_multiplier_snapshot.json")
NUCLEUS_DATA_SNAPSHOT = Path("docs/reference/rmcdhf_nucleus_data_snapshot.json")
VARIATION_STEP_SNAPSHOT = Path("docs/reference/rmcdhf_variation_step_snapshot.json")

APP_COMMENT_CLEANUP_SNAPSHOT = Path("docs/reference/rmcdhf_app_comment_cleanup_snapshot.json")
APP_LOCAL_NAMES_SNAPSHOT = Path("docs/reference/rmcdhf_app_local_names_snapshot.json")
SHARED_COMMENT_CLEANUP_SNAPSHOT = Path("docs/reference/rmcdhf_shared_comment_cleanup_snapshot.json")
SHARED_VARIABLE_IMPORTS_SNAPSHOT = Path("docs/reference/rmcdhf_shared_variable_imports_snapshot.json")
MPI_MODULE_TARGET_SNAPSHOT = Path("docs/reference/rmcdhf_mpi_module_target_snapshot.json")
TERMINAL_OUTPUT_SNAPSHOT = Path("docs/reference/rmcdhf_terminal_output_snapshot.json")
COMMON_VARIABLE_NAMES_SNAPSHOT = Path("docs/reference/rmcdhf_common_variable_names_snapshot.json")
UNUSED_PROCEDURES_SNAPSHOT = Path("docs/reference/rmcdhf_unused_procedures_snapshot.json")
NATIVE_ARRAY_STORAGE_SNAPSHOT = Path("docs/reference/rmcdhf_native_array_storage_snapshot.json")
RADIAL_ORBITAL_SETS_SNAPSHOT = Path("docs/reference/rmcdhf_radial_orbital_sets_snapshot.json")
OUTPUT_LABELS_SNAPSHOT = Path("docs/reference/rmcdhf_output_labels_snapshot.json")
NATIVE_IO_SNAPSHOT = Path("docs/reference/rmcdhf_native_io_snapshot.json")
INTEGRATED_NAMES_SNAPSHOT = Path("docs/reference/rmcdhf_integrated_names_snapshot.json")
SCIENTIFIC_OUTPUT_SNAPSHOT = Path("docs/reference/rmcdhf_scientific_output_snapshot.json")
MPI_RANK_SCRATCH_SNAPSHOT = Path("docs/reference/rmcdhf_mpi_rank_scratch_snapshot.json")
STANDARD_OUTPUT_ROUTING_SNAPSHOT = Path("docs/reference/rmcdhf_standard_output_routing_snapshot.json")
PATH_LENGTH_SNAPSHOT = Path("docs/reference/rmcdhf_path_length_snapshot.json")
MPI_OUTPUT_SNAPSHOT = Path("docs/reference/rmcdhf_mpi_output_snapshot.json")
COMPILER_IMPORTS_SNAPSHOT = Path("docs/reference/rmcdhf_compiler_imports_snapshot.json")
DIMENSIONS_SNAPSHOT = Path("docs/reference/rmcdhf_solver_dimensions_snapshot.json")
DAMPING_SNAPSHOT = Path("docs/reference/rmcdhf_ci_damping_snapshot.json")
SCF_LIFECYCLE_SNAPSHOT = Path("docs/reference/rmcdhf_scf_lifecycle_snapshot.json")
SCF_STOPPING_SNAPSHOT = Path("docs/reference/rmcdhf_scf_stopping_snapshot.json")
SCF_RELEASE_SNAPSHOT = Path("docs/reference/rmcdhf_scf_release_snapshot.json")
SCF_POLICY_SNAPSHOT = Path("docs/reference/rmcdhf_scf_policy_snapshot.json")
RADIAL_GUARD_SNAPSHOT = Path("docs/reference/rmcdhf_radial_guard_snapshot.json")
DAVIDSON_OPTIONS_SNAPSHOT = Path("docs/reference/rmcdhf_davidson_options_snapshot.json")
SCF_REPLAY_SNAPSHOT = Path("docs/reference/rmcdhf_scf_snapshot_replay.json")
JOINT_STOPPING_SNAPSHOT = Path("docs/reference/rmcdhf_joint_stopping_snapshot.json")
SCF_DIALOGUE_SNAPSHOT = Path("docs/reference/rmcdhf_scf_dialogue_snapshot.json")
WARM_START_SNAPSHOT = Path("docs/reference/rmcdhf_warm_start_snapshot.json")
MPI_DAVIDSON_SNAPSHOT = Path("docs/reference/rmcdhf_mpi_davidson_snapshot.json")
PORTABILITY_SNAPSHOT = Path("docs/reference/rmcdhf_f2018_source_portability_snapshot.json")
STDOUT_ADJUSTMENTS_SNAPSHOT = Path("docs/reference/rmcdhf_program_stdout_adjustments_snapshot.json")


ACTIVE_SOLVERS = ("rmcdhf", "rmcdhf_mpi")


def read_snapshot(path: Path) -> dict:
    """Select the active solvers from manifests whose on-disk hashes are checked separately."""
    snapshot = json.loads(path.read_text())
    for field in ("files", "added", "removed", "merged_interfaces"):
        if field in snapshot:
            snapshot[field] = {
                name: record for name, record in snapshot[field].items()
                if Path(name).parts[2] in ACTIVE_SOLVERS
            }
    return snapshot


def current_source_path(root: Path, recorded_path: str) -> Path:
    """Locate a source recorded under an earlier Suite directory name."""
    path = Path(recorded_path)
    directories = {
        Path("src/apps/rmcdhf"): Path("src/apps/mcdhf"),
        Path("src/apps/rmcdhf_mpi"): Path("src/apps/mcdhf_mpi"),
        Path("src/lib/rmcdhf_common"): Path("src/lib/mcdhf_common"),
    }
    return root / directories.get(path.parent, path.parent) / path.name


def suite_source_path(root: Path, upstream_path: str, renamed_paths: dict[str, str]) -> Path:
    # Historical snapshot keys keep the original source directory and filenames.
    return current_source_path(root, renamed_paths.get(upstream_path, upstream_path.replace("src/appl/", "src/apps/", 1)))


def reverse_reviewed_edits(text: str, path: Path, edits: list[dict[str, str | int]]) -> str:
    for edit in reversed(edits):
        before, after, count = edit["before"], edit["after"], edit["count"]
        assert isinstance(before, str) and isinstance(after, str) and isinstance(count, int)
        pattern = "(?m)^" + re.escape(after)
        assert len(re.findall(pattern, text)) == count, f"Reviewed edit missing or ambiguous: {path}"
        text = re.sub(pattern, lambda _: before, text)
    return text


def main(root: Path) -> None:
    upstream_path = root / "docs/reference/rmcdhf_upstream_snapshot.json"
    compatibility_path = root / "docs/reference/rmcdhf_f2018_compatibility.json"
    manifest = read_snapshot(upstream_path)
    expected = manifest["files"]
    compatibility = read_snapshot(compatibility_path)["files"]
    assert set(compatibility).issubset(expected), "F2018 edits must refer to imported files"
    # The lowercase snapshot pins the exact result for every imported Fortran file.
    lowercase_path = root / "docs/reference/rmcdhf_lowercase_snapshot.json"
    lowercase = read_snapshot(lowercase_path)
    assert lowercase["schema_version"] == 1, "Unknown lowercase snapshot schema"
    assert hashlib.sha256(upstream_path.read_bytes()).hexdigest() == lowercase["upstream_manifest_sha256"], \
        "Upstream manifest changed; review lowercase provenance"
    assert hashlib.sha256(compatibility_path.read_bytes()).hexdigest() == lowercase["f2018_compatibility_sha256"], \
        "F2018 edits changed; review lowercase provenance"
    assert set(lowercase["files"]) == {name for name in expected if name.endswith(".f90")}, \
        "Lowercase snapshot must cover exactly the imported Fortran files"
    renamed_path = root / "docs/reference/rmcdhf_variable_rename_snapshot.json"
    renamed = read_snapshot(renamed_path)
    assert renamed["schema_version"] == 1, "Unknown variable-rename snapshot schema"
    assert hashlib.sha256(lowercase_path.read_bytes()).hexdigest() == renamed["previous_manifest_sha256"], \
        "Lowercase snapshot changed; review variable-rename provenance"
    assert renamed["files"].keys() == lowercase["files"].keys(), "Variable-rename snapshot coverage changed"
    for name, record in renamed["files"].items():
        assert record["before_suite_sha256"] == lowercase["files"][name]["after_suite_sha256"], \
            f"Variable-rename snapshot has a different predecessor: {name}"
    safety_path = root / "docs/reference/rmcdhf_input_safety_snapshot.json"
    safety = read_snapshot(safety_path)
    assert safety["schema_version"] == 1, "Unknown input-safety snapshot schema"
    assert hashlib.sha256(renamed_path.read_bytes()).hexdigest() == safety["previous_manifest_sha256"], \
        "Variable-rename snapshot changed; review input-safety provenance"
    assert set(safety["files"]).issubset(renamed["files"]), "Input-safety snapshot contains unrelated files"
    for name, record in safety["files"].items():
        assert record["before_suite_sha256"] == renamed["files"][name]["after_suite_sha256"], \
            f"Input-safety snapshot has a different predecessor: {name}"
    declarations = read_snapshot(root / "docs/reference/rmcdhf_declarations_snapshot.json")
    assert declarations["schema_version"] == 1, "Unknown declaration snapshot schema"
    assert hashlib.sha256(safety_path.read_bytes()).hexdigest() == declarations["previous_manifest_sha256"], \
        "Input-safety snapshot changed; review declaration provenance"
    prior_fortran = renamed["files"] | safety["files"]
    assert set(declarations["files"]).issubset(prior_fortran), "Declaration snapshot contains unrelated files"
    for name, record in declarations["files"].items():
        assert record["before_suite_sha256"] == prior_fortran[name]["after_suite_sha256"], \
            f"Declaration snapshot has a different predecessor: {name}"
    reviewed_fortran = prior_fortran | declarations["files"]
    numeric_path = root / "docs/reference/rmcdhf_numeric_kind_snapshot.json"
    numeric = read_snapshot(numeric_path)
    assert numeric["schema_version"] == 1, "Unknown numeric-kind snapshot schema"
    assert hashlib.sha256((root / "docs/reference/rmcdhf_declarations_snapshot.json").read_bytes()).hexdigest() == \
        numeric["previous_manifest_sha256"], "Declaration snapshot changed; review numeric-kind provenance"
    numeric_scope = {"src/appl/rmcdhf/scf.f90", "src/appl/rmcdhf_mpi/scfmpi.f90"}
    assert set(numeric["files"]) == numeric_scope, "Numeric-kind snapshot coverage changed"
    for name, record in numeric["files"].items():
        assert record["before_suite_sha256"] == reviewed_fortran[name]["after_suite_sha256"], \
            f"Numeric-kind snapshot has a different predecessor: {name}"
    reviewed_fortran |= numeric["files"]
    spacing = read_snapshot(root / "docs/reference/rmcdhf_spacing_snapshot.json")
    assert spacing["schema_version"] == 1, "Unknown spacing snapshot schema"
    assert hashlib.sha256(numeric_path.read_bytes()).hexdigest() == spacing["previous_manifest_sha256"], \
        "Numeric-kind snapshot changed; review spacing provenance"
    assert set(spacing["files"]).issubset(reviewed_fortran), "Spacing snapshot contains unrelated files"
    for name, record in spacing["files"].items():
        assert record["before_suite_sha256"] == reviewed_fortran[name]["after_suite_sha256"], \
            f"Spacing snapshot has a different predecessor: {name}"
    reviewed_fortran |= spacing["files"]
    quote_end = read_snapshot(root / "docs/reference/rmcdhf_quote_end_snapshot.json")
    assert quote_end["schema_version"] == 1, "Unknown quote/end snapshot schema"
    assert hashlib.sha256((root / "docs/reference/rmcdhf_spacing_snapshot.json").read_bytes()).hexdigest() == \
        quote_end["previous_manifest_sha256"], "Spacing snapshot changed; review quote/end provenance"
    assert set(quote_end["files"]).issubset(reviewed_fortran), "Quote/end snapshot contains unrelated files"
    for name, record in quote_end["files"].items():
        assert record["before_suite_sha256"] == reviewed_fortran[name]["after_suite_sha256"], \
            f"Quote/end snapshot has a different predecessor: {name}"
    reviewed_fortran |= quote_end["files"]
    decimal = read_snapshot(root / "docs/reference/rmcdhf_decimal_snapshot.json")
    assert decimal["schema_version"] == 1, "Unknown decimal snapshot schema"
    assert hashlib.sha256((root / "docs/reference/rmcdhf_quote_end_snapshot.json").read_bytes()).hexdigest() == \
        decimal["previous_manifest_sha256"], "Quote/end snapshot changed; review decimal provenance"
    assert set(decimal["files"]).issubset(reviewed_fortran), "Decimal snapshot contains unrelated files"
    for name, record in decimal["files"].items():
        assert record["before_suite_sha256"] == reviewed_fortran[name]["after_suite_sha256"], \
            f"Decimal snapshot has a different predecessor: {name}"
    reviewed_fortran |= decimal["files"]
    parser_style = read_snapshot(root / "docs/reference/rmcdhf_parser_style_snapshot.json")
    assert parser_style["schema_version"] == 1, "Unknown parser-style snapshot schema"
    assert hashlib.sha256((root / "docs/reference/rmcdhf_decimal_snapshot.json").read_bytes()).hexdigest() == \
        parser_style["previous_manifest_sha256"], "Decimal snapshot changed; review parser-style provenance"
    assert set(parser_style["files"]).issubset(reviewed_fortran), "Parser-style snapshot contains unrelated files"
    for name, record in parser_style["files"].items():
        assert record["before_suite_sha256"] == reviewed_fortran[name]["after_suite_sha256"], \
            f"Parser-style snapshot has a different predecessor: {name}"
    reviewed_fortran |= parser_style["files"]
    operator_style = read_snapshot(root / "docs/reference/rmcdhf_operator_style_snapshot.json")
    assert operator_style["schema_version"] == 1, "Unknown operator-style snapshot schema"
    assert hashlib.sha256((root / "docs/reference/rmcdhf_parser_style_snapshot.json").read_bytes()).hexdigest() == \
        operator_style["previous_manifest_sha256"], "Parser-style snapshot changed; review operator-style provenance"
    assert set(operator_style["files"]).issubset(reviewed_fortran), "Operator-style snapshot contains unrelated files"
    for name, record in operator_style["files"].items():
        assert record["before_suite_sha256"] == reviewed_fortran[name]["after_suite_sha256"], \
            f"Operator-style snapshot has a different predecessor: {name}"
    reviewed_fortran |= operator_style["files"]
    use_only = read_snapshot(root / "docs/reference/rmcdhf_use_only_snapshot.json")
    assert use_only["schema_version"] == 1, "Unknown USE ONLY snapshot schema"
    assert hashlib.sha256((root / "docs/reference/rmcdhf_operator_style_snapshot.json").read_bytes()).hexdigest() == \
        use_only["previous_manifest_sha256"], "Operator-style snapshot changed; review USE ONLY provenance"
    assert set(use_only["files"]).issubset(reviewed_fortran), "USE ONLY snapshot contains unrelated files"
    for name, record in use_only["files"].items():
        assert record["before_suite_sha256"] == reviewed_fortran[name]["after_suite_sha256"], \
            f"USE ONLY snapshot has a different predecessor: {name}"
    reviewed_fortran |= use_only["files"]
    use_state = read_snapshot(root / "docs/reference/rmcdhf_use_only_state_snapshot.json")
    assert use_state["schema_version"] == 1, "Unknown state USE ONLY snapshot schema"
    assert hashlib.sha256((root / "docs/reference/rmcdhf_use_only_snapshot.json").read_bytes()).hexdigest() == \
        use_state["previous_manifest_sha256"], "USE ONLY snapshot changed; review state import provenance"
    assert set(use_state["files"]).issubset(reviewed_fortran), "State USE ONLY snapshot contains unrelated files"
    for name, record in use_state["files"].items():
        assert record["before_suite_sha256"] == reviewed_fortran[name]["after_suite_sha256"], \
            f"State USE ONLY snapshot has a different predecessor: {name}"
    reviewed_fortran |= use_state["files"]
    use_state2 = read_snapshot(root / "docs/reference/rmcdhf_use_only_state2_snapshot.json")
    assert use_state2["schema_version"] == 1, "Unknown state2 USE ONLY snapshot schema"
    assert hashlib.sha256((root / "docs/reference/rmcdhf_use_only_state_snapshot.json").read_bytes()).hexdigest() == \
        use_state2["previous_manifest_sha256"], "State USE ONLY snapshot changed; review state2 import provenance"
    assert set(use_state2["files"]).issubset(reviewed_fortran), "State2 USE ONLY snapshot contains unrelated files"
    for name, record in use_state2["files"].items():
        assert record["before_suite_sha256"] == reviewed_fortran[name]["after_suite_sha256"], \
            f"State2 USE ONLY snapshot has a different predecessor: {name}"
    reviewed_fortran |= use_state2["files"]
    use_state3 = read_snapshot(root / "docs/reference/rmcdhf_use_only_state3_snapshot.json")
    assert use_state3["schema_version"] == 1, "Unknown state3 USE ONLY snapshot schema"
    assert hashlib.sha256((root / "docs/reference/rmcdhf_use_only_state2_snapshot.json").read_bytes()).hexdigest() == \
        use_state3["previous_manifest_sha256"], "State2 USE ONLY snapshot changed; review state3 import provenance"
    assert set(use_state3["files"]).issubset(reviewed_fortran), "State3 USE ONLY snapshot contains unrelated files"
    for name, record in use_state3["files"].items():
        assert record["before_suite_sha256"] == reviewed_fortran[name]["after_suite_sha256"], \
            f"State3 USE ONLY snapshot has a different predecessor: {name}"
    reviewed_fortran |= use_state3["files"]
    use_debug = read_snapshot(root / "docs/reference/rmcdhf_use_only_debug_snapshot.json")
    assert use_debug["schema_version"] == 1
    assert hashlib.sha256((root / "docs/reference/rmcdhf_use_only_state3_snapshot.json").read_bytes()).hexdigest() == use_debug["previous_manifest_sha256"]
    assert set(use_debug["files"]).issubset(reviewed_fortran)
    for name, record in use_debug["files"].items():
        assert record["before_suite_sha256"] == reviewed_fortran[name]["after_suite_sha256"], name
    reviewed_fortran |= use_debug["files"]
    use_state4 = read_snapshot(root / "docs/reference/rmcdhf_use_only_state4_snapshot.json")
    assert use_state4["schema_version"] == 1
    assert hashlib.sha256((root / "docs/reference/rmcdhf_use_only_debug_snapshot.json").read_bytes()).hexdigest() == use_state4["previous_manifest_sha256"]
    assert set(use_state4["files"]).issubset(reviewed_fortran)
    for name, record in use_state4["files"].items():
        assert record["before_suite_sha256"] == reviewed_fortran[name]["after_suite_sha256"], name
    reviewed_fortran |= use_state4["files"]
    use_pack = read_snapshot(root / "docs/reference/rmcdhf_use_only_pack_snapshot.json")
    assert use_pack["schema_version"] == 1
    assert hashlib.sha256((root / "docs/reference/rmcdhf_use_only_state4_snapshot.json").read_bytes()).hexdigest() == use_pack["previous_manifest_sha256"]
    assert set(use_pack["files"]).issubset(reviewed_fortran)
    for name, record in use_pack["files"].items():
        assert record["before_suite_sha256"] == reviewed_fortran[name]["after_suite_sha256"], name
    reviewed_fortran |= use_pack["files"]
    use_pos = read_snapshot(root / "docs/reference/rmcdhf_use_only_pos_snapshot.json")
    assert use_pos["schema_version"] == 1
    assert hashlib.sha256((root / "docs/reference/rmcdhf_use_only_pack_snapshot.json").read_bytes()).hexdigest() == use_pos["previous_manifest_sha256"]
    assert set(use_pos["files"]).issubset(reviewed_fortran)
    for name, record in use_pos["files"].items():
        assert record["before_suite_sha256"] == reviewed_fortran[name]["after_suite_sha256"], name
    reviewed_fortran |= use_pos["files"]
    use_eigv = read_snapshot(root / "docs/reference/rmcdhf_use_only_eigv_snapshot.json")
    assert use_eigv["schema_version"] == 1
    assert hashlib.sha256((root / "docs/reference/rmcdhf_use_only_pos_snapshot.json").read_bytes()).hexdigest() == use_eigv["previous_manifest_sha256"]
    assert set(use_eigv["files"]).issubset(reviewed_fortran)
    for name, record in use_eigv["files"].items():
        assert record["before_suite_sha256"] == reviewed_fortran[name]["after_suite_sha256"], name
    reviewed_fortran |= use_eigv["files"]
    use_radial = read_snapshot(root / "docs/reference/rmcdhf_use_only_radial_snapshot.json")
    assert use_radial["schema_version"] == 1
    assert hashlib.sha256((root / "docs/reference/rmcdhf_use_only_eigv_snapshot.json").read_bytes()).hexdigest() == use_radial["previous_manifest_sha256"]
    assert set(use_radial["files"]).issubset(reviewed_fortran)
    for name, record in use_radial["files"].items():
        assert record["before_suite_sha256"] == reviewed_fortran[name]["after_suite_sha256"], name
    reviewed_fortran |= use_radial["files"]
    use_scf = read_snapshot(root / "docs/reference/rmcdhf_use_only_scf_snapshot.json")
    assert use_scf["schema_version"] == 1
    assert hashlib.sha256((root / "docs/reference/rmcdhf_use_only_radial_snapshot.json").read_bytes()).hexdigest() == use_scf["previous_manifest_sha256"]
    assert set(use_scf["files"]).issubset(reviewed_fortran)
    for name, record in use_scf["files"].items():
        assert record["before_suite_sha256"] == reviewed_fortran[name]["after_suite_sha256"], name
    reviewed_fortran |= use_scf["files"]
    use_memory = read_snapshot(root / "docs/reference/rmcdhf_use_only_memory_snapshot.json")
    assert use_memory["schema_version"] == 1
    assert hashlib.sha256((root / "docs/reference/rmcdhf_use_only_scf_snapshot.json").read_bytes()).hexdigest() == use_memory["previous_manifest_sha256"]
    assert set(use_memory["files"]).issubset(reviewed_fortran)
    for name, record in use_memory["files"].items():
        assert record["before_suite_sha256"] == reviewed_fortran[name]["after_suite_sha256"], name
    reviewed_fortran |= use_memory["files"]
    use_def_orb = read_snapshot(root / "docs/reference/rmcdhf_use_only_def_orb_snapshot.json")
    assert use_def_orb["schema_version"] == 1
    assert hashlib.sha256((root / "docs/reference/rmcdhf_use_only_memory_snapshot.json").read_bytes()).hexdigest() == use_def_orb["previous_manifest_sha256"]
    assert set(use_def_orb["files"]).issubset(reviewed_fortran)
    for name, record in use_def_orb["files"].items():
        assert record["before_suite_sha256"] == reviewed_fortran[name]["after_suite_sha256"], name
    reviewed_fortran |= use_def_orb["files"]
    use_orb_label = read_snapshot(root / "docs/reference/rmcdhf_use_only_orb_label_snapshot.json")
    assert use_orb_label["schema_version"] == 1
    assert hashlib.sha256((root / "docs/reference/rmcdhf_use_only_def_orb_snapshot.json").read_bytes()).hexdigest() == use_orb_label["previous_manifest_sha256"]
    assert set(use_orb_label["files"]).issubset(reviewed_fortran)
    for name, record in use_orb_label["files"].items():
        assert record["before_suite_sha256"] == reviewed_fortran[name]["after_suite_sha256"], name
    reviewed_fortran |= use_orb_label["files"]
    use_mpi = read_snapshot(root / "docs/reference/rmcdhf_use_only_mpi_snapshot.json")
    assert use_mpi["schema_version"] == 1
    assert hashlib.sha256((root / "docs/reference/rmcdhf_use_only_orb_label_snapshot.json").read_bytes()).hexdigest() == use_mpi["previous_manifest_sha256"]
    assert set(use_mpi["files"]).issubset(reviewed_fortran)
    for name, record in use_mpi["files"].items():
        assert record["before_suite_sha256"] == reviewed_fortran[name]["after_suite_sha256"], name
    reviewed_fortran |= use_mpi["files"]
    migration_path = root / "docs/reference/rmcdhf_descriptor_snapshot.json"
    migration = read_snapshot(migration_path)
    assert migration["schema_version"] == 1
    assert hashlib.sha256((root / "docs/reference/rmcdhf_use_only_mpi_snapshot.json").read_bytes()).hexdigest() == migration["previous_manifest_sha256"]
    for name, record in migration["removed"].items():
        assert name in expected
        assert record["before_suite_sha256"] == reviewed_fortran[name]["after_suite_sha256"]
        assert not current_source_path(root, name).exists(), f"Retired text loader restored: {name}"
        del expected[name]
    for name, record in migration["files"].items():
        assert name in expected
        if name in reviewed_fortran:
            assert record["before_suite_sha256"] == reviewed_fortran[name]["after_suite_sha256"]
    reviewed_files = reviewed_fortran | migration["files"]
    csf_queries_path = root / "docs/reference/rmcdhf_csf_queries_snapshot.json"
    csf_queries = read_snapshot(csf_queries_path)
    assert csf_queries["schema_version"] == 1, "Unknown CSF queries snapshot schema"
    assert hashlib.sha256(migration_path.read_bytes()).hexdigest() == csf_queries["previous_manifest_sha256"], \
        "Descriptor snapshot changed; review CSF queries provenance"
    assert set(csf_queries["files"]).issubset(expected.keys() & reviewed_fortran.keys())
    for name, record in csf_queries["files"].items():
        assert record["before_suite_sha256"] == reviewed_files[name]["after_suite_sha256"], \
            f"CSF queries snapshot has a different predecessor: {name}"
    reviewed_files |= csf_queries["files"]
    kind_cleanup_path = root / "docs/reference/rmcdhf_kind_alias_cleanup_snapshot.json"
    kind_cleanup = read_snapshot(kind_cleanup_path)
    assert kind_cleanup["schema_version"] == 1, "Unknown kind alias cleanup snapshot schema"
    assert hashlib.sha256(csf_queries_path.read_bytes()).hexdigest() == kind_cleanup["previous_manifest_sha256"], \
        "CSF queries snapshot changed; review kind alias cleanup provenance"
    assert set(kind_cleanup["files"]).issubset(expected.keys() & reviewed_fortran.keys())
    for name, record in kind_cleanup["files"].items():
        assert record["before_suite_sha256"] == reviewed_files[name]["after_suite_sha256"], \
            f"Kind alias cleanup snapshot has a different predecessor: {name}"
    reviewed_files |= kind_cleanup["files"]
    davidson_naming_path = root / "docs/reference/rmcdhf_davidson_naming_snapshot.json"
    davidson_naming = read_snapshot(davidson_naming_path)
    assert davidson_naming["schema_version"] == 1, "Unknown Davidson naming snapshot schema"
    assert hashlib.sha256(kind_cleanup_path.read_bytes()).hexdigest() == davidson_naming["previous_manifest_sha256"], \
        "Kind alias cleanup snapshot changed; review Davidson naming provenance"
    assert set(davidson_naming["files"]).issubset(expected)
    for name, record in davidson_naming["files"].items():
        if name in reviewed_files:
            previous_digest = reviewed_files[name]["after_suite_sha256"]
        else:
            # These build files matched upstream byte for byte before renaming.
            previous_digest = expected[name]["sha256"]
        assert record["before_suite_sha256"] == previous_digest, \
            f"Davidson naming snapshot has a different predecessor: {name}"
    reviewed_files |= davidson_naming["files"]
    core_naming_path = root / "docs/reference/rmcdhf_core_names_snapshot.json"
    core_naming = read_snapshot(core_naming_path)
    assert core_naming["schema_version"] == 1, "Unknown GRASP core naming snapshot schema"
    assert hashlib.sha256(davidson_naming_path.read_bytes()).hexdigest() == core_naming["previous_manifest_sha256"], \
        "Davidson naming snapshot changed; review GRASP core naming provenance"
    assert set(core_naming["files"]).issubset(expected)
    for name, record in core_naming["files"].items():
        if name in reviewed_files:
            previous_digest = reviewed_files[name]["after_suite_sha256"]
        else:
            previous_digest = expected[name]["sha256"]
        assert record["before_suite_sha256"] == previous_digest, \
            f"GRASP core naming snapshot has a different predecessor: {name}"
    reviewed_files |= core_naming["files"]
    shared_naming_path = root / "docs/reference/rmcdhf_grasp_shared_naming_snapshot.json"
    shared_naming = read_snapshot(shared_naming_path)
    assert shared_naming["schema_version"] == 1, "Unknown GRASP shared naming snapshot schema"
    assert hashlib.sha256(core_naming_path.read_bytes()).hexdigest() == shared_naming["previous_manifest_sha256"], \
        "Core naming snapshot changed; review GRASP shared naming provenance"
    assert set(shared_naming["files"]).issubset(expected.keys() & reviewed_files.keys())
    for name, record in shared_naming["files"].items():
        assert record["before_suite_sha256"] == reviewed_files[name]["after_suite_sha256"], \
            f"GRASP shared naming snapshot has a different predecessor: {name}"
    reviewed_files |= shared_naming["files"]
    mpi_naming_path = root / "docs/reference/rmcdhf_grasp_mpi_naming_snapshot.json"
    mpi_naming = read_snapshot(mpi_naming_path)
    assert mpi_naming["schema_version"] == 1, "Unknown GRASP MPI naming snapshot schema"
    assert hashlib.sha256(shared_naming_path.read_bytes()).hexdigest() == mpi_naming["previous_manifest_sha256"], \
        "Shared naming snapshot changed; review GRASP MPI naming provenance"
    assert set(mpi_naming["files"]).issubset(expected.keys() & reviewed_files.keys())
    inline_path = root / "docs/reference/rmcdhf_inline_output_formats_snapshot.json"
    inline_formats = read_snapshot(inline_path)
    assert inline_formats["schema_version"] == 1, "Unknown inline output formats snapshot schema"
    assert hashlib.sha256(mpi_naming_path.read_bytes()).hexdigest() == inline_formats["previous_manifest_sha256"], \
        "GRASP MPI naming snapshot changed; review inline output format provenance"
    assert set(inline_formats["files"]).issubset(expected.keys() & reviewed_files.keys())
    for name, record in inline_formats["files"].items():
        assert record["before_suite_sha256"] == reviewed_files[name]["after_suite_sha256"], \
            f"Inline output format snapshot has a different predecessor: {name}"
    reviewed_files |= inline_formats["files"]
    io_units_path = root / "docs/reference/rmcdhf_io_units_snapshot.json"
    io_units = read_snapshot(io_units_path)
    assert io_units["schema_version"] == 1, "Unknown I/O unit snapshot schema"
    assert hashlib.sha256(inline_path.read_bytes()).hexdigest() == io_units["previous_manifest_sha256"], \
        "Inline output formats snapshot changed; review I/O unit provenance"
    assert set(io_units["files"]).issubset(expected.keys() & reviewed_files.keys())
    for name, record in io_units["files"].items():
        assert record["before_suite_sha256"] == reviewed_files[name]["after_suite_sha256"], \
            f"I/O unit snapshot has a different predecessor: {name}"
    state_files_path = root / "docs/reference/rmcdhf_state_files_snapshot.json"
    state_files = read_snapshot(state_files_path)
    assert state_files["schema_version"] == 1
    assert hashlib.sha256(io_units_path.read_bytes()).hexdigest() == state_files["previous_manifest_sha256"], \
        "I/O unit snapshot changed; review state-name provenance"
    for name, record in state_files["files"].items():
        assert record["before_suite_sha256"] == io_units["files"][name]["after_suite_sha256"], name
    reviewed_io = io_units["files"] | state_files["files"]
    app_names_path = root / "docs/reference/rmcdhf_app_variable_names_snapshot.json"
    app_names = read_snapshot(app_names_path)
    assert app_names["schema_version"] == 1, "Unknown app variable names snapshot schema"
    assert hashlib.sha256(state_files_path.read_bytes()).hexdigest() == app_names["previous_manifest_sha256"], \
        "State-name snapshot changed; review app variable naming provenance"
    previous = reviewed_files | reviewed_io
    assert set(app_names["files"]).issubset(name for name in previous if name.endswith(".f90"))
    for name, record in app_names["files"].items():
        assert record["before_suite_sha256"] == previous[name]["after_suite_sha256"], \
            f"App variable names snapshot has a different predecessor: {name}"
    reviewed_migration = reviewed_io | app_names["files"]
    app_symbols_path = root / APP_SYMBOLS_SNAPSHOT
    app_symbols = read_snapshot(app_symbols_path)
    assert app_symbols["schema_version"] == 1, "Unknown app symbols snapshot schema"
    assert hashlib.sha256(app_names_path.read_bytes()).hexdigest() == app_symbols["previous_manifest_sha256"], \
        "App variable names snapshot changed; review app symbol naming provenance"
    assert app_symbols["files"].keys() <= expected.keys()
    renamed_paths = {}
    previous = reviewed_files | reviewed_migration
    for name, record in app_symbols["files"].items():
        prior = previous[name]["after_suite_sha256"] if name in previous else expected[name]["sha256"]
        assert record["before_suite_sha256"] == prior, f"App symbols snapshot has a different predecessor: {name}"
        suite_path = Path(record["suite_path"])
        previous_path = Path(name.replace("src/appl/", "src/apps/", 1))
        assert suite_path.parent == previous_path.parent, f"Unexpected app sources directory: {name}"
        renamed_paths[name] = suite_path.as_posix()
    reviewed_migration |= app_symbols["files"]

    app_style_path = root / "docs/reference/rmcdhf_app_source_style_snapshot.json"
    app_style = read_snapshot(app_style_path)
    assert app_style["schema_version"] == 1, "Unknown app source style snapshot schema"
    assert hashlib.sha256(app_symbols_path.read_bytes()).hexdigest() == app_style["previous_manifest_sha256"], \
        "App symbols snapshot changed; review app source style provenance"
    assert set(app_style["files"]).issubset(
        name for name in app_symbols["files"] if name.endswith(".f90")
    )
    for name, record in app_style["files"].items():
        assert record["before_suite_sha256"] == app_symbols["files"][name]["after_suite_sha256"], \
            f"App source style snapshot has a different predecessor: {name}"
    reviewed_migration |= app_style["files"]

    app_modules = read_snapshot(root / APP_MODULES_SNAPSHOT)
    assert app_modules["schema_version"] == 1, "Unknown app modules snapshot schema"
    assert hashlib.sha256(app_style_path.read_bytes()).hexdigest() == app_modules["previous_manifest_sha256"], \
        "App source style snapshot changed; review app module provenance"
    merged_interfaces = app_modules["merged_interfaces"]
    assert merged_interfaces.keys() <= expected.keys()
    assert set(merged_interfaces.values()) <= app_modules["files"].keys()
    assert app_modules["files"].keys() <= expected.keys() - merged_interfaces.keys()
    for interface, implementation in merged_interfaces.items():
        former = Path(renamed_paths[interface])
        retained = Path(renamed_paths[implementation])
        assert former.name.endswith("_interface.f90") and former.parent == retained.parent, interface
    for name, record in app_modules["files"].items():
        assert record["before_suite_sha256"] == reviewed_migration[name]["after_suite_sha256"], \
            f"App modules snapshot has a different predecessor: {name}"
    reviewed_migration |= app_modules["files"]
    expected = {name: record for name, record in expected.items() if name not in merged_interfaces}

    semantic_names = read_snapshot(root / SEMANTIC_NAMES_SNAPSHOT)
    assert semantic_names["schema_version"] == 1, "Unknown semantic names snapshot schema"
    assert semantic_names["previous_manifest_sha256"] == hashlib.sha256((root / APP_MODULES_SNAPSHOT).read_bytes()).hexdigest(), \
        "App modules snapshot changed; review semantic naming provenance"
    previous = reviewed_files | reviewed_migration
    for name, record in semantic_names["files"].items():
        assert name in expected and name.endswith(".f90") and name in previous, name
        assert record["before_suite_sha256"] == previous[name]["after_suite_sha256"], \
            f"Semantic names snapshot has a different predecessor: {name}"
    reviewed_migration |= semantic_names["files"]

    audited_names = read_snapshot(root / AUDITED_NAMES_SNAPSHOT)
    assert audited_names["schema_version"] == 1, "Unknown audited names snapshot schema"
    assert audited_names["previous_manifest_sha256"] == hashlib.sha256((root / SEMANTIC_NAMES_SNAPSHOT).read_bytes()).hexdigest(), \
        "Semantic names snapshot changed; review audited naming provenance"
    previous = reviewed_files | reviewed_migration
    for name, record in audited_names["files"].items():
        assert name in expected and name in previous, name
        assert record["before_suite_sha256"] == previous[name]["after_suite_sha256"], \
            f"Audited names snapshot has a different predecessor: {name}"
        if "suite_path" in record:
            former = suite_source_path(root, name, renamed_paths)
            updated = current_source_path(root, record["suite_path"])
            assert former.parent == updated.parent and former.suffix == updated.suffix == ".f90", record["suite_path"]
            renamed_paths[name] = record["suite_path"]
    reviewed_migration |= audited_names["files"]

    mcp_snapshot = read_snapshot(root / MPI_MCP_IO_SNAPSHOT)
    added = {}
    predecessor = AUDITED_NAMES_SNAPSHOT
    for snapshot in (DIAGNOSTIC_LABELS_SNAPSHOT, V3_J_LABELS_SNAPSHOT, APP_COMMENTS_SNAPSHOT, MPI_RUN_LOGGING_SNAPSHOT,
                     MPI_MCP_IO_SNAPSHOT, RUN_TIMER_SNAPSHOT, REQUIRED_ASF_ROOTS_SNAPSHOT,
                     RADIAL_STREAM_SNAPSHOT, MIXING_STREAM_SNAPSHOT, MPI_F08_SNAPSHOT, SPARSE_STORAGE_SNAPSHOT,
                     BASIS_OWNERSHIP_SNAPSHOT, HOST_MEMORY_SNAPSHOT, STATE_INPUT_SNAPSHOT, NAMED_MCP_SNAPSHOT,
                     COULOMB_INITIALIZATION_SNAPSHOT):
        app_update = read_snapshot(root / snapshot)
        assert app_update["schema_version"] == 1, f"Unknown application snapshot schema: {snapshot}"
        assert app_update["previous_manifest_sha256"] == hashlib.sha256(
            (root / predecessor).read_bytes()
        ).hexdigest(), f"Previous manifest changed: {predecessor}"
        previous = reviewed_files | reviewed_migration
        for name, record in app_update["files"].items():
            allowed_build_file = snapshot == MPI_MCP_IO_SNAPSHOT and Path(name).name in {
                "CMakeLists.txt", "Makefile", "BUILDCONF.sh",
            }
            assert (name in expected or name in added) and (name.endswith(".f90") or allowed_build_file), name
            if name in previous:
                previous_digest = previous[name]["after_suite_sha256"]
            elif name in added:
                previous_digest = added[name]
            else:
                previous_digest = expected[name]["sha256"]
            assert record["before_suite_sha256"] == previous_digest, name
        reviewed_migration |= app_update["files"]
        if snapshot == MPI_MCP_IO_SNAPSHOT:
            added = mcp_snapshot["added"]
        predecessor = snapshot

    for name, record in mcp_snapshot["removed"].items():
        previous = reviewed_files | reviewed_migration
        previous_digest = previous[name]["after_suite_sha256"] if name in previous else expected[name]["sha256"]
        assert record["before_suite_sha256"] == previous_digest, name
        path = suite_source_path(root, name, renamed_paths)
        assert not path.exists(), f"Retired MPI memory probe restored: {path}"
        del expected[name]

    shared = read_snapshot(root / SHARED_PROCEDURES_SNAPSHOT)
    assert shared["schema_version"] == 1
    assert shared["previous_manifest_sha256"] == hashlib.sha256((root / predecessor).read_bytes()).hexdigest()
    previous = reviewed_files | reviewed_migration
    shared_folder = root / "src/lib/mcdhf_common"
    shared_paths = set()
    for name, record in shared["files"].items():
        assert name in expected and name in previous
        assert name.split("/")[2] in ("rmcdhf", "rmcdhf_mpi"), name
        assert record["before_suite_sha256"] == previous[name]["after_suite_sha256"], name
        if "suite_path" in record:
            former = suite_source_path(root, name, renamed_paths)
            updated = current_source_path(root, record["suite_path"])
            assert not former.exists(), f"Duplicate ordinary RMCDHF implementation: {former}"
            assert updated.parent == shared_folder and former.suffix == updated.suffix == ".f90"
            renamed_paths[name] = record["suite_path"]
            shared_paths.add(updated)
    reviewed_migration |= shared["files"]

    serial_mcp = read_snapshot(root / SERIAL_MCP_IDENTITY_SNAPSHOT)
    assert serial_mcp["schema_version"] == 1
    shared_digest = hashlib.sha256((root / SHARED_PROCEDURES_SNAPSHOT).read_bytes()).hexdigest()
    assert serial_mcp["previous_manifest_sha256"] == shared_digest, "Serial MCP snapshot predecessor mismatch"
    assert set(serial_mcp["files"]) == {"src/appl/rmcdhf/setcsl.f90", "src/appl/rmcdhf/setmcp.f90"}
    for name, record in serial_mcp["files"].items():
        assert record["before_suite_sha256"] == reviewed_migration[name]["after_suite_sha256"], name
    reviewed_migration |= serial_mcp["files"]

    bounds = read_snapshot(root / MCP_COLUMN_BOUNDS_SNAPSHOT)
    assert bounds["schema_version"] == 1
    assert bounds["previous_manifest_sha256"] == hashlib.sha256((root / SERIAL_MCP_IDENTITY_SNAPSHOT).read_bytes()).hexdigest()
    for name, record in bounds["files"].items():
        previous_digest = reviewed_migration[name]["after_suite_sha256"] if name in reviewed_migration else added[name]
        assert record["before_suite_sha256"] == previous_digest, name
    reviewed_migration |= bounds["files"]

    phase = json.loads((root / CI_ROOT_PHASE_SNAPSHOT).read_text())
    assert phase["schema_version"] == 1
    assert phase["previous_manifest_sha256"] == hashlib.sha256((root / MCP_COLUMN_BOUNDS_SNAPSHOT).read_bytes()).hexdigest()
    for name, record in phase["files"].items():
        assert record["before_suite_sha256"] == reviewed_migration[name]["after_suite_sha256"], name
    reviewed_migration |= phase["files"]
    assert set(phase["added"]) == {"src/lib/rmcdhf_common/ci_root_phase.f90"}
    added.update(phase["added"])

    variation = read_snapshot(root / VARIATION_STEP_SNAPSHOT)
    assert variation["schema_version"] == 1
    assert variation["previous_manifest_sha256"] == hashlib.sha256((root / CI_ROOT_PHASE_SNAPSHOT).read_bytes()).hexdigest()
    assert set(variation["files"]) == {f"src/appl/{solver}/solve.f90" for solver in ACTIVE_SOLVERS}
    for name, record in variation["files"].items():
        assert record["before_suite_sha256"] == reviewed_migration[name]["after_suite_sha256"], name
    reviewed_migration |= variation["files"]

    batching = read_snapshot(root / READ_BATCH_SNAPSHOT)
    assert batching["schema_version"] == 1
    assert batching["previous_manifest_sha256"] == hashlib.sha256((root / VARIATION_STEP_SNAPSHOT).read_bytes()).hexdigest()
    assert set(batching["files"]) == {
        "src/appl/rmcdhf_mpi/setham.f90", "src/apps/rmcdhf_mpi/rmcdhf_mcp_io.f90",
        "src/apps/rmcdhf_mpi/mcp_density_contractions.f90",
    }
    for name, record in batching["files"].items():
        assert record["before_suite_sha256"] == reviewed_migration[name]["after_suite_sha256"], name
    reviewed_migration |= batching["files"]

    angular_names = read_snapshot(root / SPIN_ANGULAR_NAMES_SNAPSHOT)
    assert angular_names["schema_version"] == 1
    assert angular_names["previous_manifest_sha256"] == hashlib.sha256((root / READ_BATCH_SNAPSHOT).read_bytes()).hexdigest()
    for name, record in angular_names["files"].items():
        assert record["before_suite_sha256"] == reviewed_migration[name]["after_suite_sha256"], name
    reviewed_migration |= angular_names["files"]

    predecessor = SPIN_ANGULAR_NAMES_SNAPSHOT
    for snapshot in (BATCH_LIMIT_SNAPSHOT, BATCH_DEFAULT_SNAPSHOT):
        batch_update = read_snapshot(root / snapshot)
        assert batch_update["schema_version"] == 1
        assert batch_update["previous_manifest_sha256"] == hashlib.sha256((root / predecessor).read_bytes()).hexdigest()
        assert set(batch_update["files"]) == {"src/apps/rmcdhf_mpi/rmcdhf_mcp_io.f90"}
        for name, record in batch_update["files"].items():
            assert record["before_suite_sha256"] == reviewed_migration[name]["after_suite_sha256"], name
        reviewed_migration |= batch_update["files"]
        predecessor = snapshot

    executable_names = read_snapshot(root / "docs/reference/rmcdhf_executable_names_snapshot.json")
    assert executable_names["schema_version"] == 1
    assert executable_names["previous_manifest_sha256"] == hashlib.sha256((root / predecessor).read_bytes()).hexdigest()
    assert set(executable_names["files"]) == {
        f"src/appl/{solver}/{filename}"
        for solver in ACTIVE_SOLVERS
        for filename in ("BUILDCONF.sh", "CMakeLists.txt", "Makefile")
    }
    for name, record in executable_names["files"].items():
        assert record["before_suite_sha256"] == reviewed_migration[name]["after_suite_sha256"], name
    reviewed_migration |= executable_names["files"]

    directories = read_snapshot(root / "docs/reference/rmcdhf_source_directory_snapshot.json")
    assert directories["schema_version"] == 1
    assert directories["previous_manifest_sha256"] == hashlib.sha256(
        (root / "docs/reference/rmcdhf_executable_names_snapshot.json").read_bytes()
    ).hexdigest()
    assert set(directories["files"]) == {
        f"src/appl/{solver}/{filename}"
        for solver in ACTIVE_SOLVERS for filename in ("BUILDCONF.sh", "Makefile")
    }
    for name, record in directories["files"].items():
        assert record["before_suite_sha256"] == reviewed_migration[name]["after_suite_sha256"], name
    reviewed_migration |= directories["files"]

    frozen = read_snapshot(root / FROZEN_MULTIPLIER_SNAPSHOT)
    assert frozen["schema_version"] == 1
    assert frozen["previous_manifest_sha256"] == hashlib.sha256(
        (root / "docs/reference/rmcdhf_source_directory_snapshot.json").read_bytes()
    ).hexdigest()
    assert set(frozen["files"]) == {
        "src/appl/rmcdhf_mpi/setlagmpi.f90", "src/apps/rmcdhf_mpi/mcp_density_contractions.f90"
    }
    for name, record in frozen["files"].items():
        assert record["before_suite_sha256"] == reviewed_migration[name]["after_suite_sha256"], name
    reviewed_migration |= frozen["files"]

    nucleus_input = read_snapshot(root / NUCLEUS_DATA_SNAPSHOT)
    assert nucleus_input["schema_version"] == 1
    assert nucleus_input["previous_manifest_sha256"] == hashlib.sha256(
        (root / FROZEN_MULTIPLIER_SNAPSHOT).read_bytes()
    ).hexdigest()
    assert set(nucleus_input["files"]) == {
        "src/appl/rmcdhf/getscd.f90", "src/appl/rmcdhf/rscfvu.f90",
        "src/appl/rmcdhf_mpi/getscdmpi.f90", "src/appl/rmcdhf_mpi/rscfmpivu.f90",
    }
    for name, record in nucleus_input["files"].items():
        assert record["before_suite_sha256"] == reviewed_migration[name]["after_suite_sha256"], name
    reviewed_migration |= nucleus_input["files"]

    comment_cleanup = read_snapshot(root / APP_COMMENT_CLEANUP_SNAPSHOT)
    assert comment_cleanup["schema_version"] == 1
    assert comment_cleanup["previous_manifest_sha256"] == hashlib.sha256(
        (root / NUCLEUS_DATA_SNAPSHOT).read_bytes()
    ).hexdigest()
    app_folders = {root / "src/apps" / app for app in ("mcdhf", "mcdhf_mpi")}
    for name, record in comment_cleanup["files"].items():
        assert name in expected or name in added, name
        path = suite_source_path(root, name, renamed_paths) if name in expected else current_source_path(root, name)
        assert path.parent in app_folders and path.suffix == ".f90", name
        previous = reviewed_migration[name]["after_suite_sha256"] if name in reviewed_migration else added[name]
        assert record["before_suite_sha256"] == previous, name
    reviewed_migration |= comment_cleanup["files"]

    local_names = read_snapshot(root / APP_LOCAL_NAMES_SNAPSHOT)
    assert local_names["schema_version"] == 1
    assert local_names["previous_manifest_sha256"] == hashlib.sha256(
        (root / APP_COMMENT_CLEANUP_SNAPSHOT).read_bytes()
    ).hexdigest()
    for name, record in local_names["files"].items():
        assert name in expected or name in added, name
        path = suite_source_path(root, name, renamed_paths) if name in expected else current_source_path(root, name)
        assert path.parent in app_folders and path.suffix == ".f90", name
        previous = reviewed_migration[name]["after_suite_sha256"] if name in reviewed_migration else added[name]
        assert record["before_suite_sha256"] == previous, name
    reviewed_migration |= local_names["files"]

    shared_comments = read_snapshot(root / SHARED_COMMENT_CLEANUP_SNAPSHOT)
    assert shared_comments["schema_version"] == 1
    assert shared_comments["previous_manifest_sha256"] == hashlib.sha256(
        (root / APP_LOCAL_NAMES_SNAPSHOT).read_bytes()
    ).hexdigest()
    for name, record in shared_comments["files"].items():
        assert name in shared["files"] and name in expected, name
        assert suite_source_path(root, name, renamed_paths) in shared_paths, name
        assert record["before_suite_sha256"] == reviewed_migration[name]["after_suite_sha256"], name
    reviewed_migration |= shared_comments["files"]

    shared_variable_imports = read_snapshot(root / SHARED_VARIABLE_IMPORTS_SNAPSHOT)
    assert shared_variable_imports["schema_version"] == 1
    assert shared_variable_imports["previous_manifest_sha256"] == hashlib.sha256(
        (root / SHARED_COMMENT_CLEANUP_SNAPSHOT).read_bytes()
    ).hexdigest()
    for name, record in shared_variable_imports["files"].items():
        assert name in expected or name in added, name
        path = suite_source_path(root, name, renamed_paths) if name in expected else current_source_path(root, name)
        assert (path.parent in app_folders or path in shared_paths) and path.suffix == ".f90", name
        previous = reviewed_migration[name]["after_suite_sha256"] if name in reviewed_migration else added[name]
        assert record["before_suite_sha256"] == previous, name
    reviewed_migration |= shared_variable_imports["files"]

    mpi_module_target = read_snapshot(root / MPI_MODULE_TARGET_SNAPSHOT)
    assert mpi_module_target["schema_version"] == 1
    assert mpi_module_target["previous_manifest_sha256"] == hashlib.sha256(
        (root / SHARED_VARIABLE_IMPORTS_SNAPSHOT).read_bytes()
    ).hexdigest()
    assert set(mpi_module_target["files"]) == {
        f"src/appl/rmcdhf_mpi/{filename}" for filename in ("BUILDCONF.sh", "CMakeLists.txt", "Makefile")
    }
    for name, record in mpi_module_target["files"].items():
        assert record["before_suite_sha256"] == reviewed_migration[name]["after_suite_sha256"], name
    reviewed_migration |= mpi_module_target["files"]

    terminal_output = read_snapshot(root / TERMINAL_OUTPUT_SNAPSHOT)
    assert terminal_output["schema_version"] == 1
    assert terminal_output["previous_manifest_sha256"] == hashlib.sha256(
        (root / MPI_MODULE_TARGET_SNAPSHOT).read_bytes()
    ).hexdigest()
    for name, record in terminal_output["files"].items():
        assert name in expected or name in added, name
        path = suite_source_path(root, name, renamed_paths) if name in expected else current_source_path(root, name)
        assert (path.parent in app_folders or path in shared_paths) and path.suffix == ".f90", name
        assert record["before_suite_sha256"] == reviewed_migration[name]["after_suite_sha256"], name
    reviewed_migration |= terminal_output["files"]

    common_variable_names = json.loads((root / COMMON_VARIABLE_NAMES_SNAPSHOT).read_text())
    assert common_variable_names["schema_version"] == 1
    assert common_variable_names["previous_manifest_sha256"] == hashlib.sha256(
        (root / TERMINAL_OUTPUT_SNAPSHOT).read_bytes()
    ).hexdigest()
    for name, record in common_variable_names["files"].items():
        assert name in expected or name in added, name
        path = suite_source_path(root, name, renamed_paths) if name in expected else current_source_path(root, name)
        assert path.parent == shared_folder and path.suffix == ".f90", name
        previous = reviewed_migration[name]["after_suite_sha256"] if name in reviewed_migration else added[name]
        assert record["before_suite_sha256"] == previous, name
    reviewed_migration |= common_variable_names["files"]

    cleanup = read_snapshot(root / UNUSED_PROCEDURES_SNAPSHOT)
    assert cleanup["schema_version"] == 1
    assert cleanup["previous_manifest_sha256"] == hashlib.sha256((root / COMMON_VARIABLE_NAMES_SNAPSHOT).read_bytes()).hexdigest()
    for name, record in (cleanup["files"] | cleanup["removed"]).items():
        assert name in expected and record["before_suite_sha256"] == reviewed_migration[name]["after_suite_sha256"], name
    for name in cleanup["removed"]:
        path = suite_source_path(root, name, renamed_paths)
        assert not path.exists(), f"Retired MCDHF source restored: {path}"
        del expected[name]
    reviewed_migration |= cleanup["files"]

    storage = read_snapshot(root / NATIVE_ARRAY_STORAGE_SNAPSHOT)
    assert storage["schema_version"] == 1
    assert storage["previous_manifest_sha256"] == hashlib.sha256((root / UNUSED_PROCEDURES_SNAPSHOT).read_bytes()).hexdigest()
    for name, record in storage["files"].items():
        assert name in expected or name in added, name
        assert record["before_suite_sha256"] == reviewed_migration[name]["after_suite_sha256"], name
    reviewed_migration |= storage["files"]

    radial_sets = read_snapshot(root / RADIAL_ORBITAL_SETS_SNAPSHOT)
    assert radial_sets["schema_version"] == 1
    assert radial_sets["previous_manifest_sha256"] == hashlib.sha256(
        (root / NATIVE_ARRAY_STORAGE_SNAPSHOT).read_bytes()
    ).hexdigest()
    for name, record in radial_sets["files"].items():
        assert name in expected or name in added, name
        assert record["before_suite_sha256"] == reviewed_migration[name]["after_suite_sha256"], name
    reviewed_migration |= radial_sets["files"]

    output_labels = read_snapshot(root / OUTPUT_LABELS_SNAPSHOT)
    assert output_labels["schema_version"] == 1
    assert output_labels["previous_manifest_sha256"] == hashlib.sha256(
        (root / RADIAL_ORBITAL_SETS_SNAPSHOT).read_bytes()
    ).hexdigest()
    for name, record in output_labels["files"].items():
        assert name in expected or name in added, name
        assert record["before_suite_sha256"] == reviewed_migration[name]["after_suite_sha256"], name
    reviewed_migration |= output_labels["files"]

    native_io = read_snapshot(root / NATIVE_IO_SNAPSHOT)
    assert native_io["schema_version"] == 1
    assert native_io["previous_manifest_sha256"] == hashlib.sha256((root / OUTPUT_LABELS_SNAPSHOT).read_bytes()).hexdigest()
    for name, record in native_io["files"].items():
        assert name in expected or name in added, name
        assert record["before_suite_sha256"] == reviewed_migration[name]["after_suite_sha256"], name
    reviewed_migration |= native_io["files"]

    integrated_names = read_snapshot(root / INTEGRATED_NAMES_SNAPSHOT)
    main_manifest = root / "docs/reference/rmcdhf_current_names_snapshot.json"
    assert integrated_names["schema_version"] == 1
    assert integrated_names["previous_manifest_sha256"] == hashlib.sha256((root / NATIVE_IO_SNAPSHOT).read_bytes()).hexdigest()
    assert integrated_names["main_manifest_sha256"] == hashlib.sha256(main_manifest.read_bytes()).hexdigest()
    assert set(integrated_names["files"]) == set(read_snapshot(main_manifest)["files"])
    for name, record in integrated_names["files"].items():
        assert record["before_suite_sha256"] == reviewed_migration[name]["after_suite_sha256"], name
    reviewed_migration |= integrated_names["files"]

    scientific_output = read_snapshot(root / SCIENTIFIC_OUTPUT_SNAPSHOT)
    assert scientific_output["schema_version"] == 1
    assert scientific_output["previous_manifest_sha256"] == hashlib.sha256(
        (root / INTEGRATED_NAMES_SNAPSHOT).read_bytes()
    ).hexdigest()
    for name, record in scientific_output["files"].items():
        assert name in expected or name in added, name
        assert record["before_suite_sha256"] == reviewed_migration[name]["after_suite_sha256"], name
    reviewed_migration |= scientific_output["files"]

    rank_scratch = read_snapshot(root / MPI_RANK_SCRATCH_SNAPSHOT)
    assert rank_scratch["schema_version"] == 1
    assert rank_scratch["previous_manifest_sha256"] == hashlib.sha256(
        (root / SCIENTIFIC_OUTPUT_SNAPSHOT).read_bytes()
    ).hexdigest()
    assert rank_scratch["files"].keys() == {"src/appl/rmcdhf_mpi/rscfmpivu.f90"}
    for name, record in rank_scratch["files"].items():
        assert name in expected, name
        assert record["before_suite_sha256"] == reviewed_migration[name]["after_suite_sha256"], name
    reviewed_migration |= rank_scratch["files"]

    output_routing = read_snapshot(root / STANDARD_OUTPUT_ROUTING_SNAPSHOT)
    assert output_routing["schema_version"] == 1
    assert output_routing["previous_manifest_sha256"] == hashlib.sha256(
        (root / MPI_RANK_SCRATCH_SNAPSHOT).read_bytes()
    ).hexdigest()
    for name, record in output_routing["files"].items():
        assert (name in expected or name in added) and name.endswith(".f90"), name
        assert record["before_suite_sha256"] == reviewed_migration[name]["after_suite_sha256"], name
    reviewed_migration |= output_routing["files"]

    adjustments = json.loads((root / STDOUT_ADJUSTMENTS_SNAPSHOT).read_text())
    assert adjustments["schema_version"] == 1
    assert adjustments["previous_manifest_sha256"] == hashlib.sha256(
        (root / STANDARD_OUTPUT_ROUTING_SNAPSHOT).read_bytes()
    ).hexdigest()
    assert set(adjustments["added"]) == {"src/lib/rmcdhf_common/scf_iteration_output.f90"}
    added.update(adjustments["added"])
    for name, record in adjustments["files"].items():
        assert name in expected and name.endswith(".f90"), name
        assert record["before_suite_sha256"] == reviewed_migration[name]["after_suite_sha256"], name
    reviewed_migration |= adjustments["files"]

    path_length = read_snapshot(root / PATH_LENGTH_SNAPSHOT)
    assert path_length["schema_version"] == 1
    assert path_length["previous_manifest_sha256"] == hashlib.sha256(
        (root / STDOUT_ADJUSTMENTS_SNAPSHOT).read_bytes()
    ).hexdigest()
    for name, record in path_length["files"].items():
        assert name in expected and name.endswith(".f90"), name
        assert record["before_suite_sha256"] == reviewed_migration[name]["after_suite_sha256"], name
    reviewed_migration |= path_length["files"]

    mpi_output = read_snapshot(root / MPI_OUTPUT_SNAPSHOT)
    assert mpi_output["schema_version"] == 1
    assert mpi_output["previous_manifest_sha256"] == hashlib.sha256(
        (root / PATH_LENGTH_SNAPSHOT).read_bytes()
    ).hexdigest()
    assert set(mpi_output["files"]) == {f"src/appl/{solver}/solve.f90" for solver in ACTIVE_SOLVERS}
    for name, record in mpi_output["files"].items():
        assert record["before_suite_sha256"] == reviewed_migration[name]["after_suite_sha256"], name
    reviewed_migration |= mpi_output["files"]

    portability = json.loads((root / PORTABILITY_SNAPSHOT).read_text())
    assert portability["schema_version"] == 1
    assert portability["previous_manifest_sha256"] == hashlib.sha256(
        (root / MPI_OUTPUT_SNAPSHOT).read_bytes()
    ).hexdigest()
    assert len(portability["files"]) == 41
    for name, record in portability["files"].items():
        assert (name in expected or name in added) and name.endswith(".f90"), name
        previous = reviewed_migration.get(name, {}).get("after_suite_sha256", added.get(name))
        assert previous and record["before_suite_sha256"] == previous, name
    reviewed_migration |= portability["files"]

    davidson = read_snapshot(root / MPI_DAVIDSON_SNAPSHOT)
    assert davidson["schema_version"] == 1
    assert davidson["previous_manifest_sha256"] == hashlib.sha256(
        (root / PORTABILITY_SNAPSHOT).read_bytes()
    ).hexdigest()
    assert set(davidson["files"]) == {
        f"src/appl/rmcdhf_mpi/{name}" for name in
        ("BUILDCONF.sh", "CMakeLists.txt", "Makefile", "maneigmpi.f90", "matrixmpi.f90", "newcompi.f90")
    }
    for name, record in davidson["files"].items():
        assert record["before_suite_sha256"] == reviewed_migration[name]["after_suite_sha256"], name
    reviewed_migration |= davidson["files"]

    imports = read_snapshot(root / COMPILER_IMPORTS_SNAPSHOT)
    assert imports["schema_version"] == 1
    assert imports["previous_manifest_sha256"] == hashlib.sha256(
        (root / MPI_DAVIDSON_SNAPSHOT).read_bytes()
    ).hexdigest()
    assert set(imports["files"]) == {
        f"src/appl/{solver}/{stem}.f90" for solver, suffix in (("rmcdhf", ""), ("rmcdhf_mpi", "mpi"))
        for stem in ("cofpot" + suffix, "dampor", "setcof", "setlag" + suffix, "solve")
    }
    for name, record in imports["files"].items():
        assert record["before_suite_sha256"] == reviewed_migration[name]["after_suite_sha256"], name
    reviewed_migration |= imports["files"]

    warm_start = json.loads((root / WARM_START_SNAPSHOT).read_text())
    assert warm_start["schema_version"] == 1
    assert warm_start["previous_manifest_sha256"] == hashlib.sha256(
        (root / COMPILER_IMPORTS_SNAPSHOT).read_bytes()
    ).hexdigest()
    assert set(warm_start["files"]) == {"src/appl/rmcdhf/maneig.f90", "src/appl/rmcdhf_mpi/maneigmpi.f90"}
    for name, record in warm_start["files"].items():
        assert record["before_suite_sha256"] == reviewed_migration[name]["after_suite_sha256"], name
    reviewed_migration |= warm_start["files"]
    assert set(warm_start["added"]) == {"src/lib/rmcdhf_common/mcdhf_initial_basis.f90"}
    added.update(warm_start["added"])

    dimensions = read_snapshot(root / DIMENSIONS_SNAPSHOT)
    assert dimensions["previous_manifest_sha256"] == hashlib.sha256((root / WARM_START_SNAPSHOT).read_bytes()).hexdigest()
    assert set(dimensions["files"]) == {
        f"src/appl/{solver}/{stem}{suffix}.f90" for solver, suffix in (("rmcdhf", ""), ("rmcdhf_mpi", "mpi"))
        for stem in ("getold", "maneig", "scf")
    }
    for name, record in dimensions["files"].items():
        assert record["before_suite_sha256"] == reviewed_migration[name]["after_suite_sha256"], name
    reviewed_migration |= dimensions["files"]

    damping = json.loads((root / DAMPING_SNAPSHOT).read_text())
    assert damping["schema_version"] == 1
    assert damping["previous_manifest_sha256"] == hashlib.sha256((root / DIMENSIONS_SNAPSHOT).read_bytes()).hexdigest()
    assert set(damping["files"]) == {
        "src/appl/rmcdhf/matrix.f90", "src/appl/rmcdhf_mpi/matrixmpi.f90", "src/lib/rmcdhf_common/ci_root_phase.f90"
    }
    for name, record in damping["files"].items():
        assert record["before_suite_sha256"] == reviewed_migration[name]["after_suite_sha256"], name
    reviewed_migration |= damping["files"]

    lifecycle = read_snapshot(root / SCF_LIFECYCLE_SNAPSHOT)
    assert lifecycle["schema_version"] == 1
    assert lifecycle["previous_manifest_sha256"] == hashlib.sha256((root / DAMPING_SNAPSHOT).read_bytes()).hexdigest()
    assert set(lifecycle["files"]) == {"src/appl/rmcdhf/scf.f90", "src/appl/rmcdhf_mpi/scfmpi.f90"}
    for name, record in lifecycle["files"].items():
        assert record["before_suite_sha256"] == reviewed_migration[name]["after_suite_sha256"], name
    reviewed_migration |= lifecycle["files"]

    stopping = read_snapshot(root / SCF_STOPPING_SNAPSHOT)
    assert stopping["schema_version"] == 1
    assert stopping["previous_manifest_sha256"] == hashlib.sha256((root / SCF_LIFECYCLE_SNAPSHOT).read_bytes()).hexdigest()
    assert set(stopping["files"]) == set(lifecycle["files"]) | {
        "src/appl/rmcdhf/maxarr.f90", "src/appl/rmcdhf_mpi/maxarr.f90",
    }
    for name, record in stopping["files"].items():
        assert record["before_suite_sha256"] == reviewed_migration[name]["after_suite_sha256"], name
    reviewed_migration |= stopping["files"]

    release = read_snapshot(root / SCF_RELEASE_SNAPSHOT)
    assert release["schema_version"] == 1
    assert release["previous_manifest_sha256"] == hashlib.sha256((root / SCF_STOPPING_SNAPSHOT).read_bytes()).hexdigest()
    assert set(release["files"]) == set(lifecycle["files"])
    for name, record in release["files"].items():
        assert record["before_suite_sha256"] == reviewed_migration[name]["after_suite_sha256"], name
    reviewed_migration |= release["files"]

    policy = read_snapshot(root / SCF_POLICY_SNAPSHOT)
    assert policy["schema_version"] == 1
    assert policy["previous_manifest_sha256"] == hashlib.sha256((root / SCF_STOPPING_SNAPSHOT).read_bytes()).hexdigest()
    assert set(policy["files"]) == {
        f"src/appl/{solver}/{stem}.f90"
        for solver, suffix in (("rmcdhf", ""), ("rmcdhf_mpi", "mpi"))
        for stem in ("dampck", "improv" + suffix, "getold" + suffix, "setlag" + suffix)
    }
    for name, record in policy["files"].items():
        assert record["before_suite_sha256"] == reviewed_migration[name]["after_suite_sha256"], name
    reviewed_migration |= policy["files"]

    guard = json.loads((root / RADIAL_GUARD_SNAPSHOT).read_text())
    assert guard["schema_version"] == 1
    assert guard["previous_manifest_sha256"] == hashlib.sha256((root / SCF_POLICY_SNAPSHOT).read_bytes()).hexdigest()
    assert set(guard["files"]) == {
        f"src/appl/{solver}/{stem}.f90"
        for solver, suffix in (("rmcdhf", ""), ("rmcdhf_mpi", "mpi"))
        for stem in ("dampor", "solve", "improv" + suffix, "getold" + suffix)
    }
    for name, record in guard["files"].items():
        assert record["before_suite_sha256"] == reviewed_migration[name]["after_suite_sha256"], name
    reviewed_migration |= guard["files"]
    assert set(guard["added"]) == {"src/lib/rmcdhf_common/radial_trial_control.f90"}
    added.update(guard["added"])

    dialogue = read_snapshot(root / SCF_DIALOGUE_SNAPSHOT)
    assert dialogue["schema_version"] == 1
    assert dialogue["previous_manifest_sha256"] == hashlib.sha256((root / RADIAL_GUARD_SNAPSHOT).read_bytes()).hexdigest()
    assert set(dialogue["files"]) == {
        "src/appl/rmcdhf/getold.f90", "src/appl/rmcdhf/rscfvu.f90",
        "src/appl/rmcdhf_mpi/getoldmpi.f90", "src/appl/rmcdhf_mpi/rscfmpivu.f90",
    }
    for name, record in dialogue["files"].items():
        assert record["before_suite_sha256"] == reviewed_migration[name]["after_suite_sha256"], name
    reviewed_migration |= dialogue["files"]

    options = read_snapshot(root / DAVIDSON_OPTIONS_SNAPSHOT)
    assert options["schema_version"] == 1
    assert options["previous_manifest_sha256"] == hashlib.sha256((root / SCF_DIALOGUE_SNAPSHOT).read_bytes()).hexdigest()
    assert set(options["files"]) == {
        f"src/appl/{solver}/{stem}{suffix}.f90" for solver, suffix in (("rmcdhf", ""), ("rmcdhf_mpi", "mpi"))
        for stem in ("getscd", "getold", "scf", "matrix", "maneig")
    } | {"src/appl/rmcdhf/rscfvu.f90", "src/appl/rmcdhf_mpi/rscfmpivu.f90",
         "src/appl/rmcdhf/engoutgg.f90", "src/appl/rmcdhf_mpi/engoutgg.f90",
         "src/apps/rmcdhf_mpi/mcp_density_contractions.f90"}
    for name, record in options["files"].items():
        assert record["before_suite_sha256"] == reviewed_migration[name]["after_suite_sha256"], name
    reviewed_migration |= options["files"]

    joint = json.loads((root / JOINT_STOPPING_SNAPSHOT).read_text())
    assert joint["schema_version"] == 1
    assert joint["previous_manifest_sha256"] == hashlib.sha256((root / DAVIDSON_OPTIONS_SNAPSHOT).read_bytes()).hexdigest()
    assert set(joint["files"]) == {
        f"src/appl/{solver}/{stem}{suffix}.f90" for solver, suffix in (("rmcdhf", ""), ("rmcdhf_mpi", "mpi"))
        for stem in ("scf", "matrix", "improv")
    }
    for name, record in joint["files"].items():
        assert record["before_suite_sha256"] == reviewed_migration[name]["after_suite_sha256"], name
    reviewed_migration |= joint["files"]
    assert set(joint["added"]) == {"src/lib/rmcdhf_common/scf_diagnostics.f90"}
    added.update(joint["added"])

    replay = json.loads((root / SCF_REPLAY_SNAPSHOT).read_text())
    assert replay["schema_version"] == 1
    assert replay["previous_manifest_sha256"] == hashlib.sha256((root / JOINT_STOPPING_SNAPSHOT).read_bytes()).hexdigest()
    assert set(replay["added"]) == {
        "src/lib/mcdhf_common/scf_snapshot.f90",
        "src/lib/mcdhf_common/scf_radial_assessment.f90",
    }
    added.update(replay["added"])

    actual = {
        path
        for name in ("mcdhf", "mcdhf_mpi")
        for path in (root / "src/apps" / name).iterdir()
        if path.suffix in (".f90", ".sh", ".txt") or path.name == "Makefile"
    }
    actual.update(shared_folder.glob("*.f90"))
    expected_paths = {name: suite_source_path(root, name, renamed_paths) for name in expected}
    paths = set(expected_paths.values())
    for path, count in Counter(expected_paths.values()).items():
        expected_count = 2 if path in shared_paths else 1
        assert count == expected_count, f"Unexpected source mapping count: {path}"
    assert paths.isdisjoint(current_source_path(root, name) for name in added)
    paths.update(current_source_path(root, name) for name in added)
    assert actual == paths, (actual - paths, paths - actual)
    for name, digest in added.items():
        reviewed = reviewed_migration.get(name, {}).get("after_suite_sha256", digest)
        assert hashlib.sha256(current_source_path(root, name).read_bytes()).hexdigest() == reviewed, f"Unreviewed new app source: {name}"
    for relative, record in expected.items():
        path = expected_paths[relative]
        if relative in reviewed_migration:
            assert reviewed_migration[relative]["after_suite_sha256"] == hashlib.sha256(path.read_bytes()).hexdigest(), \
                f"Unreviewed deviation from app migration snapshot: {relative}"
            continue
        if relative in reviewed_files:
            source = path.read_bytes()
            reviewed = reviewed_files[relative]
            digests = {hashlib.sha256(source).hexdigest()}
            if relative in mpi_naming["files"]:
                # Check each renamed import or build reference, then compare the
                # original spelling with the reviewed source digest.
                before_mpi_names = reverse_reviewed_edits(source.decode(), path, mpi_naming["files"][relative])
                digests.add(hashlib.sha256(before_mpi_names.encode()).hexdigest())
            assert reviewed["after_suite_sha256"] in digests, \
                f"Unreviewed deviation from reviewed GRASP snapshot: {relative}"
            continue
        edits = compatibility.get(relative, {}).get("edits", [])
        source = reverse_reviewed_edits(path.read_text(), path, edits).encode() if edits else path.read_bytes()
        digest = hashlib.sha256(source).hexdigest()
        assert digest == record["sha256"], f"Unreviewed deviation from GRASP source: {relative}"
    print(f"PASS: {len(expected)} imported files match reviewed snapshots "
          f"({len(expected.keys() & reviewed_files.keys())} exact suite file hashes)")


if __name__ == "__main__":
    main(Path(sys.argv[1]))
