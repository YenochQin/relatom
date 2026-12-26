"""Negative checks for the reviewed provenance chain, on disposable copies."""
from __future__ import annotations

import contextlib
import io
import json
from pathlib import Path
import shutil
import tempfile

from check_upstream import main as verify
from check_upstream import (
    FROZEN_MULTIPLIER_SNAPSHOT,
    NUCLEUS_DATA_SNAPSHOT,
    SPIN_ANGULAR_NAMES_SNAPSHOT,
    APP_COMMENTS_SNAPSHOT,
    APP_COMMENT_CLEANUP_SNAPSHOT,
    APP_LOCAL_NAMES_SNAPSHOT,
    APP_MODULES_SNAPSHOT,
    APP_SYMBOLS_SNAPSHOT,
    AUDITED_NAMES_SNAPSHOT,
    BASIS_OWNERSHIP_SNAPSHOT,
    READ_BATCH_SNAPSHOT,
    CI_ROOT_PHASE_SNAPSHOT,
    VARIATION_STEP_SNAPSHOT,
    COULOMB_INITIALIZATION_SNAPSHOT,
    DIAGNOSTIC_LABELS_SNAPSHOT,
    COMMON_VARIABLE_NAMES_SNAPSHOT,
    UNUSED_PROCEDURES_SNAPSHOT,
    NATIVE_ARRAY_STORAGE_SNAPSHOT,
    RADIAL_ORBITAL_SETS_SNAPSHOT,
    OUTPUT_LABELS_SNAPSHOT,
    NATIVE_IO_SNAPSHOT,
    SCIENTIFIC_OUTPUT_SNAPSHOT,
    MPI_RANK_SCRATCH_SNAPSHOT,
    STANDARD_OUTPUT_ROUTING_SNAPSHOT,
    SCF_RELEASE_SNAPSHOT, SCF_POLICY_SNAPSHOT, SCF_STOPPING_SNAPSHOT, SCF_LIFECYCLE_SNAPSHOT,
    SCF_REPLAY_SNAPSHOT, JOINT_STOPPING_SNAPSHOT, DAVIDSON_OPTIONS_SNAPSHOT, SCF_DIALOGUE_SNAPSHOT, RADIAL_GUARD_SNAPSHOT,
    DAMPING_SNAPSHOT, DIMENSIONS_SNAPSHOT, WARM_START_SNAPSHOT, COMPILER_IMPORTS_SNAPSHOT, MPI_DAVIDSON_SNAPSHOT,
    PORTABILITY_SNAPSHOT, MPI_OUTPUT_SNAPSHOT, PATH_LENGTH_SNAPSHOT, STDOUT_ADJUSTMENTS_SNAPSHOT,
    MCP_COLUMN_BOUNDS_SNAPSHOT,
    MPI_MCP_IO_SNAPSHOT,
    MPI_MODULE_TARGET_SNAPSHOT,
    MPI_RUN_LOGGING_SNAPSHOT,
    MIXING_STREAM_SNAPSHOT,
    NAMED_MCP_SNAPSHOT,
    RADIAL_STREAM_SNAPSHOT,
    REQUIRED_ASF_ROOTS_SNAPSHOT,
    RUN_TIMER_SNAPSHOT,
    SERIAL_MCP_IDENTITY_SNAPSHOT,
    SHARED_COMMENT_CLEANUP_SNAPSHOT,
    SHARED_PROCEDURES_SNAPSHOT,
    SHARED_VARIABLE_IMPORTS_SNAPSHOT,
    STATE_INPUT_SNAPSHOT,
    SPARSE_STORAGE_SNAPSHOT,
    V3_J_LABELS_SNAPSHOT,
    read_snapshot,
    current_source_path,
    suite_source_path,
)


def main() -> None:
    root = Path(__file__).resolve().parents[2]
    manifest = read_snapshot(root / "docs/reference/rmcdhf_upstream_snapshot.json")
    with tempfile.TemporaryDirectory(prefix="upstream-tamper-") as temporary:
        work = Path(temporary)
        migration = read_snapshot(root / "docs/reference/rmcdhf_descriptor_snapshot.json")
        app_symbols = read_snapshot(root / APP_SYMBOLS_SNAPSHOT)
        app_modules = read_snapshot(root / APP_MODULES_SNAPSHOT)
        audited_names = read_snapshot(root / AUDITED_NAMES_SNAPSHOT)
        mcp_snapshot = read_snapshot(root / MPI_MCP_IO_SNAPSHOT)
        removed = set(migration["removed"]) | set(app_modules["merged_interfaces"]) | set(mcp_snapshot["removed"])
        cleanup = read_snapshot(root / UNUSED_PROCEDURES_SNAPSHOT)
        removed.update(cleanup["removed"])
        renamed_paths = {name: record["suite_path"] for name, record in app_symbols["files"].items()}
        renamed_paths.update({
            name: record["suite_path"] for name, record in audited_names["files"].items() if "suite_path" in record
        })
        shared = read_snapshot(root / SHARED_PROCEDURES_SNAPSHOT)
        renamed_paths.update({
            name: record["suite_path"] for name, record in shared["files"].items() if "suite_path" in record
        })
        paths = [
            suite_source_path(root, name, renamed_paths)
            for name in manifest["files"] if name not in removed
        ]
        paths += [current_source_path(root, name) for name in mcp_snapshot["added"]]
        phase = json.loads((root / CI_ROOT_PHASE_SNAPSHOT).read_text())
        paths += [current_source_path(root, name) for name in phase["added"]]
        adjustments = json.loads((root / STDOUT_ADJUSTMENTS_SNAPSHOT).read_text())
        paths += [current_source_path(root, name) for name in adjustments["added"]]
        warm_start = json.loads((root / WARM_START_SNAPSHOT).read_text())
        paths += [current_source_path(root, name) for name in warm_start["added"]]
        guard = json.loads((root / RADIAL_GUARD_SNAPSHOT).read_text())
        paths += [current_source_path(root, name) for name in guard["added"]]
        joint = json.loads((root / JOINT_STOPPING_SNAPSHOT).read_text())
        paths += [current_source_path(root, name) for name in joint["added"]]
        replay = json.loads((root / SCF_REPLAY_SNAPSHOT).read_text())
        paths += [current_source_path(root, name) for name in replay["added"]]
        paths += list((root / "docs/reference").glob("rmcdhf_*.json"))
        for source in paths:
            target = work / source.relative_to(root)
            target.parent.mkdir(parents=True, exist_ok=True)
            shutil.copyfile(source, target)
        with contextlib.redirect_stdout(io.StringIO()):
            verify(work)
        restored = suite_source_path(work, next(iter(cleanup["removed"])), renamed_paths)
        restored.touch()
        try:
            verify(work)
        except AssertionError as error:
            assert "Retired MCDHF source restored" in str(error)
        else:
            raise AssertionError(f"Retired source accepted: {restored}")
        restored.unlink()
        for relative in ("src/lib/mcdhf_common/estimate_orbital_energy.f90", "src/apps/mcdhf/load_csf_basis_data.f90", "src/apps/mcdhf/run_scf_iterations.f90", "src/lib/mcdhf_common/solve_radial_orbital.f90",
                         "src/lib/mcdhf_common/direct_angular_coefficient.f90",
                         "src/apps/mcdhf/serial_mpi_context.f90",
                         "src/apps/mcdhf/connect_mcp_files.f90",
                         "src/apps/mcdhf/rmcdhf_main.f90",
                         "src/apps/mcdhf_mpi/rmcdhf_mpi_main.f90",
                         "src/apps/mcdhf/diagonalize_hamiltonian_block.f90",
                         "src/apps/mcdhf/configure_debug_output.f90",
                         "src/apps/mcdhf/CMakeLists.txt",
                         "src/apps/mcdhf_mpi/Makefile",
                         "src/apps/mcdhf_mpi/read_eol_average_options_mpi.f90",
                         "src/lib/mcdhf_common/rmcdhf_input_summary.f90",
                         "docs/reference/rmcdhf_source_directory_snapshot.json",
                         FROZEN_MULTIPLIER_SNAPSHOT,
                         NUCLEUS_DATA_SNAPSHOT,
                         APP_COMMENT_CLEANUP_SNAPSHOT,
                         "docs/reference/rmcdhf_io_units_snapshot.json",
                         "docs/reference/rmcdhf_app_variable_names_snapshot.json",
                         "docs/reference/rmcdhf_app_symbols_snapshot.json",
                         "docs/reference/rmcdhf_app_source_style_snapshot.json",
                         "docs/reference/rmcdhf_app_modules_snapshot.json",
                         "docs/reference/rmcdhf_semantic_names_snapshot.json",
                         AUDITED_NAMES_SNAPSHOT,
                         APP_LOCAL_NAMES_SNAPSHOT,
                         SHARED_COMMENT_CLEANUP_SNAPSHOT,
                         SHARED_VARIABLE_IMPORTS_SNAPSHOT,
                         MPI_MODULE_TARGET_SNAPSHOT, UNUSED_PROCEDURES_SNAPSHOT, NATIVE_ARRAY_STORAGE_SNAPSHOT,
                         RADIAL_ORBITAL_SETS_SNAPSHOT, OUTPUT_LABELS_SNAPSHOT, NATIVE_IO_SNAPSHOT, SCIENTIFIC_OUTPUT_SNAPSHOT,
                         MPI_RANK_SCRATCH_SNAPSHOT, STANDARD_OUTPUT_ROUTING_SNAPSHOT,
                         SCF_RELEASE_SNAPSHOT, SCF_POLICY_SNAPSHOT, SCF_STOPPING_SNAPSHOT, SCF_LIFECYCLE_SNAPSHOT,
                         JOINT_STOPPING_SNAPSHOT, DAVIDSON_OPTIONS_SNAPSHOT, SCF_DIALOGUE_SNAPSHOT, RADIAL_GUARD_SNAPSHOT, "src/lib/mcdhf_common/radial_trial_control.f90",
                         DAMPING_SNAPSHOT, DIMENSIONS_SNAPSHOT, WARM_START_SNAPSHOT, COMPILER_IMPORTS_SNAPSHOT, MPI_DAVIDSON_SNAPSHOT,
                         PORTABILITY_SNAPSHOT, MPI_OUTPUT_SNAPSHOT, PATH_LENGTH_SNAPSHOT, STDOUT_ADJUSTMENTS_SNAPSHOT,
                         "src/lib/mcdhf_common/scf_iteration_output.f90", "src/lib/mcdhf_common/scf_diagnostics.f90",
                         "src/lib/mcdhf_common/scf_snapshot.f90", "src/lib/mcdhf_common/scf_radial_assessment.f90",
                         "src/lib/mcdhf_common/mcdhf_initial_basis.f90",
                         COMMON_VARIABLE_NAMES_SNAPSHOT,
                         DIAGNOSTIC_LABELS_SNAPSHOT,
                         V3_J_LABELS_SNAPSHOT,
                         APP_COMMENTS_SNAPSHOT,
                         MPI_RUN_LOGGING_SNAPSHOT,
                         MPI_MCP_IO_SNAPSHOT,
                         RUN_TIMER_SNAPSHOT,
                         REQUIRED_ASF_ROOTS_SNAPSHOT,
                         RADIAL_STREAM_SNAPSHOT,
                         MIXING_STREAM_SNAPSHOT,
                         SPARSE_STORAGE_SNAPSHOT,
                         BASIS_OWNERSHIP_SNAPSHOT,
                         STATE_INPUT_SNAPSHOT,
                         NAMED_MCP_SNAPSHOT,
                         COULOMB_INITIALIZATION_SNAPSHOT,
                         SHARED_PROCEDURES_SNAPSHOT,
                         SERIAL_MCP_IDENTITY_SNAPSHOT,
                         MCP_COLUMN_BOUNDS_SNAPSHOT,
                         CI_ROOT_PHASE_SNAPSHOT,
                         VARIATION_STEP_SNAPSHOT, READ_BATCH_SNAPSHOT, SPIN_ANGULAR_NAMES_SNAPSHOT,
                         "src/lib/mcdhf_common/ci_root_phase.f90",
                         "src/apps/mcdhf_mpi/mcp_density_contractions.f90",
                         "docs/reference/rmcdhf_grasp_mpi_naming_snapshot.json",
                         "docs/reference/rmcdhf_grasp_shared_naming_snapshot.json",
                         "docs/reference/rmcdhf_davidson_naming_snapshot.json",
                         "docs/reference/rmcdhf_kind_alias_cleanup_snapshot.json",
                         "docs/reference/rmcdhf_csf_queries_snapshot.json",
                         "docs/reference/rmcdhf_descriptor_snapshot.json",
                         "docs/reference/rmcdhf_declarations_snapshot.json",
                         "docs/reference/rmcdhf_numeric_kind_snapshot.json",
                         "docs/reference/rmcdhf_spacing_snapshot.json",
                         "docs/reference/rmcdhf_quote_end_snapshot.json",
                         "docs/reference/rmcdhf_decimal_snapshot.json",
                         "docs/reference/rmcdhf_parser_style_snapshot.json",
                         "docs/reference/rmcdhf_operator_style_snapshot.json",
                         "docs/reference/rmcdhf_use_only_snapshot.json",
                         "docs/reference/rmcdhf_use_only_state_snapshot.json",
                         "docs/reference/rmcdhf_use_only_state2_snapshot.json",
                         "docs/reference/rmcdhf_use_only_state3_snapshot.json",
                         "docs/reference/rmcdhf_use_only_debug_snapshot.json",
                         "docs/reference/rmcdhf_use_only_state4_snapshot.json",
                         "docs/reference/rmcdhf_use_only_pack_snapshot.json",
                         "docs/reference/rmcdhf_use_only_pos_snapshot.json",
                         "docs/reference/rmcdhf_use_only_eigv_snapshot.json",
                         "docs/reference/rmcdhf_use_only_radial_snapshot.json",
                         "docs/reference/rmcdhf_use_only_scf_snapshot.json",
                         "docs/reference/rmcdhf_use_only_memory_snapshot.json",
                         "docs/reference/rmcdhf_use_only_def_orb_snapshot.json",
                         "docs/reference/rmcdhf_use_only_orb_label_snapshot.json"):
            target = work / relative
            original = target.read_bytes()
            if relative in (V3_J_LABELS_SNAPSHOT, APP_COMMENTS_SNAPSHOT, MPI_RUN_LOGGING_SNAPSHOT,
                            MPI_MCP_IO_SNAPSHOT, RUN_TIMER_SNAPSHOT, REQUIRED_ASF_ROOTS_SNAPSHOT,
                            RADIAL_STREAM_SNAPSHOT, MIXING_STREAM_SNAPSHOT, SPARSE_STORAGE_SNAPSHOT,
                            BASIS_OWNERSHIP_SNAPSHOT, STATE_INPUT_SNAPSHOT, NAMED_MCP_SNAPSHOT,
                            COULOMB_INITIALIZATION_SNAPSHOT, SHARED_PROCEDURES_SNAPSHOT, SERIAL_MCP_IDENTITY_SNAPSHOT,
                            MCP_COLUMN_BOUNDS_SNAPSHOT, CI_ROOT_PHASE_SNAPSHOT, VARIATION_STEP_SNAPSHOT, READ_BATCH_SNAPSHOT,
                            SPIN_ANGULAR_NAMES_SNAPSHOT, "docs/reference/rmcdhf_source_directory_snapshot.json",
                            FROZEN_MULTIPLIER_SNAPSHOT, NUCLEUS_DATA_SNAPSHOT, APP_COMMENT_CLEANUP_SNAPSHOT,
                            APP_LOCAL_NAMES_SNAPSHOT, SHARED_COMMENT_CLEANUP_SNAPSHOT, SHARED_VARIABLE_IMPORTS_SNAPSHOT,
                            MPI_MODULE_TARGET_SNAPSHOT, COMMON_VARIABLE_NAMES_SNAPSHOT, UNUSED_PROCEDURES_SNAPSHOT,
                            NATIVE_ARRAY_STORAGE_SNAPSHOT, RADIAL_ORBITAL_SETS_SNAPSHOT, OUTPUT_LABELS_SNAPSHOT, NATIVE_IO_SNAPSHOT,
                            SCIENTIFIC_OUTPUT_SNAPSHOT, MPI_RANK_SCRATCH_SNAPSHOT, STANDARD_OUTPUT_ROUTING_SNAPSHOT,
                            SCF_RELEASE_SNAPSHOT, SCF_POLICY_SNAPSHOT, SCF_STOPPING_SNAPSHOT, SCF_LIFECYCLE_SNAPSHOT,
                            JOINT_STOPPING_SNAPSHOT, DAVIDSON_OPTIONS_SNAPSHOT, SCF_DIALOGUE_SNAPSHOT, RADIAL_GUARD_SNAPSHOT,
                            DAMPING_SNAPSHOT, DIMENSIONS_SNAPSHOT, WARM_START_SNAPSHOT, COMPILER_IMPORTS_SNAPSHOT, MPI_DAVIDSON_SNAPSHOT,
                            PORTABILITY_SNAPSHOT, MPI_OUTPUT_SNAPSHOT, PATH_LENGTH_SNAPSHOT, STDOUT_ADJUSTMENTS_SNAPSHOT):
                snapshot = json.loads(original)
                name = next(iter(read_snapshot(target)["files"]))
                snapshot["files"][name]["after_suite_sha256"] = "0" * 64
                target.write_text(json.dumps(snapshot))
            else:
                target.write_bytes(original + b"\n")
            try:
                verify(work)
            except AssertionError:
                print(f"Rejected tampering: {relative}")
            else:
                raise AssertionError(f"Unreviewed change accepted: {relative}")
            finally:
                target.write_bytes(original)


if __name__ == "__main__":
    main()
