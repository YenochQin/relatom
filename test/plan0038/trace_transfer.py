"""Emit a serial audit copy of the common CI row kernel, never a production target.

Use only in a disposable source tree. Each rawN holds the screened ordered
operands of block N before lookup. Keep separate uninstrumented cold runs.
"""

from pathlib import Path


def instrument(source: str) -> str:
    inserts = {
        "type, public :: ci_block_assembly": "integer :: trace_unit",
        "state%number = number": (
            "character(32) :: trace_name\n"
            "write(trace_name,'(a,i0)') \"raw\",number\n"
            'open(newunit=trace_unit,file=trim(trace_name),access="stream",form="unformatted",status="new")'
        ),
        "state%nt = state%nt+1_int64": "write(trace_unit) merge(1,2,a==b),bra,ket,a,b,0,0,0,0,weight",
        "state%nv = state%nv+1_int64": "write(trace_unit) 3,bra,ket,label,0,weight",
        "state%nb = state%nb+1_int64": "write(trace_unit) 4,bra,ket,label,weight",
        "call release_angular_buffer()": "close(trace_unit)",
    }
    output: list[str] = []
    seen: list[str] = []
    for line in source.splitlines():
        statement = line.strip()
        if statement in inserts:
            seen.append(statement)
            indent = line[: len(line) - len(statement)]
            output.extend(indent + item for item in inserts[statement].splitlines())
        output.append(line)
    if seen != list(inserts):
        raise ValueError("CI assembly changed. Review trace positions before use.")
    return "\n".join(output)


if __name__ == "__main__":
    root = Path(__file__).resolve().parents[2]
    print(
        instrument(
            (root / "src/apps/ci-solver/common/ci_hamiltonian_rows.f90").read_text()
        )
    )
