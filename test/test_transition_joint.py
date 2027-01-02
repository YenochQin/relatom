"""Compare joint generation with independent cold runs on a mixed-parity basis."""

from __future__ import annotations

import argparse
import os
import re
import struct
import tempfile
from pathlib import Path

from mixing_stream import Block, write_stream
from native_fixture import descriptors, write_radial_stream
from relatom_config import config, diagnostic
from test_biorthogonal_states import GRID, ISOTOPE
from test_descriptor_pipeline import execute
from test_radiative_transitions import radial

TYPES = ("E1", "M1", "E2", "M2", "E3", "M3")


def fixture(work: Path) -> None:
    """One CSF in each block. Rank 1 is empty, rank 0 shares three orders per pair."""
    (work / "nucleus.nml").write_text(ISOTOPE)
    csf = work / "atom.c"
    csf.write_text(
        "Core subshells:\n\nPeel subshells:\n  2p   3d-  3d\nCSF(s):\n"
        "  2p ( 1)\n      3/2\n       3/2-\n *\n"
        "  3d-( 1)\n      3/2\n       3/2+\n *\n"
        "  3d ( 1)\n      5/2\n       5/2+\n"
    )
    descriptors(csf)
    write_radial_stream(work / "atom.wfn", GRID, [radial(2, -2), radial(3, 2), radial(3, -3)])
    blocks = [
        Block(j, parity, 1, [1], [energy], struct.pack("<d", sign))
        for j, parity, energy, sign in ((3, -1, -0.3, 1), (3, 1, -0.2, -1), (5, 1, -0.1, 1))
    ]
    write_stream(work / "atom.mix", 1, 3, blocks, work / "atom_desc.parquet")


def regression(work: Path, binary: Path, launcher: list[str]) -> None:
    fixture(work)
    suffix = ".phase" if binary.name == "transition_phase" else ""
    report = work / f"atom.atom.mcdhf.transition{suffix}.csv"

    def run(request: tuple[str, ...], slots: int, *, observe: bool = False, save: bool = True) -> list[bytes]:
        plan = config("atom", "transition", source="mcdhf", final_state="atom", multipoles=request,
                      batch_size=slots, dump_angular_data=save)
        execute(diagnostic(binary) if observe else binary, work, plan, launcher, native=True)
        return report.read_bytes().splitlines(keepends=True)

    def files() -> dict[Path, bytes]:
        return {p: p.read_bytes() for p in work.rglob("*.angular.cache")}

    def remove_shards() -> None:
        for path in files():
            path.unlink()

    rows: dict[str, list[bytes]] = {}
    for op in TYPES:
        header, *lines = run((op,), 8192)
        assert lines and all(b"," + op.encode() + b"," in line for line in lines)
        rows[op] = lines
    original = files()
    assert len(original) == len(TYPES) * (2 if launcher else 1)
    for order, slots in ((TYPES, 0), (TYPES[::-1], 1)):
        remove_shards()
        expected = [header] + [line for op in order for line in rows[op]]
        assert run(order + order[:2], slots) == expected
        assert files() == original
        assert run(order, slots, save=False) == expected

    # Observe the same production loop. Every allowed pair has three evaluations,
    # including tensors which may vanish. No work is expected on an empty rank.
    remove_shards()
    os.environ["RELATOM_TRANSITION_WORK"] = "1"
    expected = [header] + [line for op in TYPES for line in rows[op]]
    assert run(TYPES, 2, observe=True, save=False) == expected
    assert not files()
    log = (work / (diagnostic(binary).name + ".stderr")).read_text()
    rank = 0 if launcher else -1
    visits = re.findall(r"transition block rank=(-?\d+) i=(\d+) f=(\d+) visited=(\d+) prepared=(\d+) types=(\d+)", log)
    assert sorted(visits) == sorted((str(rank), str(i), str(f), "1", "1", "3")
                                    for i in range(1, 4) for f in range(1, 4)), log
    tensors = re.findall(r"transition tensor rank=(-?\d+) i=(\d+) f=(\d+) type=(\w+) evaluations=(\d+)", log)
    assert sorted(tensors) == sorted(
        (str(rank), str(i), str(f), op, "1")
        for i in range(1, 4) for f in range(1, 4)
        for op in (("E1", "M2", "E3") if (i == 1) != (f == 1) else ("M1", "E2", "M3"))
    ), log


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("binary", type=Path)
    parser.add_argument("--mpiexec")
    args = parser.parse_args()
    with tempfile.TemporaryDirectory(prefix="transition-joint-") as tmp:
        regression(Path(tmp), args.binary.resolve(), [args.mpiexec, "-n", "2"] if args.mpiexec else [])
