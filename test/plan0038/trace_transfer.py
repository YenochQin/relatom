"""Emit a diagnostic serial CI assembly source for the single-block Ni I transfer case.

Run only in a disposable source copy. Keep the uninstrumented cold runs for
comparison. The trace records the ordered operands after screening, before
Slater lookup can reorder indices. No extra compiler flags or production hooks.
"""

from pathlib import Path


def instrument(source: str) -> str:
    output: list[str] = []
    channels: list[int] = []
    for line in source.splitlines():
        statement = line.strip()
        indent = line[: len(line) - len(statement)]
        if statement == "integer :: core_orbital_index":
            output.append(indent + "integer :: trace_unit")
        if statement == "stored_matrix_element_count = initial_stored_element_count":
            output.append(
                indent
                + 'open(newunit=trace_unit,file="raw1",access="stream",form="unformatted",status="new")'
            )
        if (
            statement
            == "call finish_reuse_block(cache, symmetry_block_index, mpi_rank)"
        ):
            output.append(indent + "close(trace_unit)")
        if statement.startswith(
            "coulomb_one_body_coefficient_count = coulomb_one_body_coefficient_count +"
        ):
            channel = 1 if not channels else 2
            other = "bra_orbital_index" if channel == 1 else "ket_orbital_index"
            labels = f"bra_orbital_index,{other},0,0,0,0"
            value = "one_body_angular_coefficient"
        elif statement.startswith(
            "coulomb_two_body_coefficient_count = coulomb_two_body_coefficient_count +"
        ):
            channel = 3
            labels = "angular_coefficient_labels(1:5,angular_coefficient_index),0"
            value = "coulomb_angular_coefficient"
        elif statement.startswith(
            "breit_coefficient_count = breit_coefficient_count +"
        ):
            channel = 4
            labels = "angular_coefficient_labels(:,angular_coefficient_index)"
            value = "angular_coefficients(angular_coefficient_index)"
        else:
            output.append(line)
            continue
        channels.append(channel)
        output.extend(
            [
                indent + f"write(trace_unit) {channel},bra_csf_index,ket_csf_index, &",
                indent + f"    {labels}, &",
                indent + f"    {value}",
                line,
            ]
        )
    result = "\n".join(output)
    if channels != [1, 2, 3, 4] or result.count("trace_unit") != 7:
        raise ValueError("CI assembly changed. Review trace positions before use.")
    return result


if __name__ == "__main__":
    root = Path(__file__).resolve().parents[2]
    print(
        instrument(
            (
                root / "src/apps/ci-solver/serial/assemble_hamiltonian_block.f90"
            ).read_text()
        )
    )
