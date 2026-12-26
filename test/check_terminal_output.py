"""Check orbital continuation and large per-rank counters without a launcher."""
import subprocess
import sys
from pathlib import Path

from reuse_output import pair_counts


def main(probe: Path) -> None:
    failure = subprocess.run([probe, "radial"], text=True, check=True, capture_output=True)
    assert all(len(line) <= 80 for line in (failure.stdout + failure.stderr).splitlines())
    assert failure.stdout.replace("\n  ", "").startswith(
        "SCF radial_failure orbital=10p- method=1 stage=trial reason=invalid_norm rank=2 iter=17 update=5 point=123"
    )
    assert failure.stdout.count("Status            Failed") == 1
    assert failure.stderr.splitlines() == [
        "Warning [Self-consistent field iterations] Orbital 10p- failed with method 1",
        "Error [Self-consistent field iterations] Orbital 10p- failed with method 2",
    ]
    output = subprocess.check_output([probe], text=True)
    lines = output.splitlines()
    assert all(len(line) <= 80 for line in lines), output
    labels = [f"{n}p-" for n in range(7, 25)]
    assert lines[:4] == [
        " ".join(labels[:16]), " ".join(labels[16:]),
        " ".join(labels[:3] + labels[4:17]), labels[17],
    ], output
    assert lines[4].index("=") == lines[5].index("="), output
    assert lines[8:-6] == [
        "", "    Blocks   Hamiltonian mean diagonal (Eh)                       Block J/parity",
        "Average energy                 = -5.5884955564E+003 Hartrees          1     1/2-",
        "", "    Orbital updates",
        "  Orb.      Energy (Eh) Meth  Origin par   SC error Norm error  Damp  Match/Last",
        "  10p-  -3.4242014E-001    3 -4.699E-002  1.52E-002 -5.15E-002 0.125     364/434",
        "", "=" * 80, " Iteration number   4",
        "", "=" * 80, " Iteration number 999",
        "", "=" * 80, " Iteration number 1000",
    ], output
    assert lines[-6:] == [
        "",
        "==== BEGIN CI block 4/5 | J/parity=3- | CSFs=791144 | roots=3 ".ljust(80, "="),
        "---- END CI block 4/5 | J/parity=3- ".ljust(80, "-"),
        "",
        "==== BEGIN CI block 5/5 | J/parity=4- | CSFs=810146 | roots=1 ".ljust(80, "="),
        "---- END CI block 5/5 | J/parity=4- ".ljust(80, "-"),
    ], output
    assert pair_counts(output, "LBL") == [(2**63 - 1, 0)]
    assert pair_counts(output, "RCI") == [(0, 2**63 - 1)]
    mixed = "\n".join([lines[6], lines[6].replace("rank 1", "rank 0"),
                       lines[7].replace("rank 1", "rank 0"), lines[7]])
    assert pair_counts(mixed, "RCI") == [(0, 2**63 - 1)] * 2


if __name__ == "__main__":
    main(Path(sys.argv[1]))
