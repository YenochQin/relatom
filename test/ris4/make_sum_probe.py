"""Create an instrumented copy of src/apps/isotope for F1 cold direct runs.

SUM1 describes the legacy rank-local layout (G6 through 3588bdd).
Use the output in a disposable source tree. The original application is never
edited. Run each layout in its own directory with both caches absent, no save.
"""

import argparse
import shutil
from pathlib import Path


def insert(source: str, anchor: str, snippet: str, *, after: bool = False) -> str:
    if source.count(anchor) != 1:
        raise ValueError(f"Expected one occurrence of {anchor!r}")
    return source.replace(anchor, anchor + snippet if after else snippet + anchor)


def instrument(path: Path) -> str:
    source = path.read_text()
    name = path.stem
    if name == "isotope_shift_options":
        return insert(
            source,
            "end module isotope_shift_options",
            "    integer :: trace_unit = 0\n",
        )

    if name == "fit_electron_density":
        return insert(
            source,
            "        return\n\n    end subroutine fit_electron_density",
            """        block
            use isotope_shift_options, only: trace_unit
            if (trace_unit /= 0) write(trace_unit) density_expansion_coefficients(:4)
        end block
""",
        )
    indent = "    " if name == "sms_contraction" else "        "
    source = insert(
        source,
        indent + "use isotope_shift_options, only:",
        indent + "use isotope_shift_options, only: trace_unit\n",
    )
    if name == "sms_contraction":
        return insert(
            source,
            "            total_sms_by_level(level) = total_sms_by_level(level) + total_contribution\n",
            """            if (trace_unit /= 0) write(trace_unit) 2,column,row,level,a,b,c,d,coefficient, &
                leading_contribution,total_contribution,leading_sms_by_level(level),total_sms_by_level(level)
""",
            after=True,
        )
    if "field_shift_factors" in name:
        profile = "seltzer" in name
        extra = (
            ", &\n                        level_density_profile_contribution(2:)"
            if profile
            else ""
        )
        sums = (
            ", &\n                        level_density_profiles(level_index,2:)"
            if profile
            else ""
        )
        return insert(
            source,
            "leading_nms_by_level(level_index) = leading_nms_by_level(level_index) + leading_nms_contribution\n",
            f"""                    if (trace_unit /= 0) write(trace_unit) 1,column_csf_index,row_csf_index,level_index, &
                        contact_density_contribution,total_nms_contribution,radius_contribution, &
                        radius_squared_contribution,inverse_radius_contribution,inverse_radius_squared_contribution, &
                        leading_nms_contribution{extra},contact_density_by_level(level_index), &
                        total_nms_by_level(level_index),radius_by_level(level_index),radius_squared_by_level(level_index), &
                        inverse_radius_by_level(level_index),inverse_radius_squared_by_level(level_index), &
                        leading_nms_by_level(level_index){sums}
""",
            after=True,
        )

    mpi = name.endswith("_mpi")
    rank = "mpi_rank" if mpi else "0"
    ranks = "mpi_process_count" if mpi else "1"
    if mpi:
        source = insert(
            source,
            "        use mpi_state, only: mpi_barrier",
            "        use mpi_state, only: mpi_process_count\n",
        )
    guard = (
        "        if (write_cache_on_root) then"
        if mpi
        else "\n        if (one_body_cache_available) then"
    )
    source = insert(
        source,
        guard,
        """
        if (one_body_cache_available .or. two_body_cache_available .or. &
            one_body_cache_mode /= 0 .or. two_body_cache_mode /= 0) error stop "F1 requires cold direct calculation"
""",
    )
    source = insert(
        source,
        "        allocate(leading_sms_by_level(active_level_count), stat=storage_status)",
        f"""        block
            character(40) :: trace_name
            write(trace_name,'("sums-",i0,".bin")') {rank}
            open(newunit=trace_unit,file=trace_name,access="stream",form="unformatted",status="new")
            write(trace_unit) "SUM1",{rank},{ranks},active_level_count,nuclear_density_grid_point_count, &
                active_level_indices,level_two_j_plus_one,level_parity_signs
        end block
""",
    )
    snapshot = """write(trace_unit) leading_sms_by_level,total_sms_by_level,contact_density_by_level,total_nms_by_level, &
                radius_by_level,radius_squared_by_level,inverse_radius_by_level,inverse_radius_squared_by_level, &
                leading_nms_by_level,level_electron_density_profiles"""
    local = f"write(trace_unit) 0\n            {snapshot}\n"
    if mpi:
        source = insert(
            source,
            "            call reduce_mpi_real_sum_to_root(leading_sms_by_level(:), active_level_count)",
            "            " + local,
        )
    source = insert(
        source,
        'call report_csf_completion("Isotope CSF contractions", csf_count)',
        ("" if mpi else local) + snapshot + "\n            ",
    )
    return insert(
        source,
        "        if (associated(leading_sms_by_level)) then",
        f"""        if ({rank} == 0 .and. compute_higher_order_field_shift) then
            write(trace_unit) field_shift_factors_by_level,contact_density_at_origin,density_fit_residual_per_mille
        end if
        close(trace_unit)
        trace_unit = 0
""",
    )


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source", type=Path, help="source src/apps/isotope directory")
    parser.add_argument("output", type=Path, help="new application directory")
    args = parser.parse_args()
    src, dst = args.source.resolve(), args.output.resolve()
    if any((folder / "isotope_fixed_groups.f90").exists() for folder in (src, src / "common")):
        parser.error("SUM1 requires a pre-grouping source tree such as G6 (72dd20c)")
    if src == dst or src in dst.parents:
        parser.error("output must be outside the original application")
    files = ["isotope_shift_options", "sms_contraction", "fit_electron_density"]
    for suffix in ("", "_mpi"):
        files.extend(
            name + suffix
            for name in (
                "calculate_isotope_shifts",
                "calculate_field_shift_factors",
                "calculate_seltzer_field_shift_factors",
            )
        )
    edits = {name: instrument(src / f"{name}.f90") for name in files}
    shutil.copytree(src, dst)
    for name, text in edits.items():
        (dst / f"{name}.f90").write_text(text)


if __name__ == "__main__":
    main()
