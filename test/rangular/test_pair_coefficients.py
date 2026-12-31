"""Compare serial and indexed MPI MCP contributions for the same CSF pairs."""

from __future__ import annotations

import argparse
import math
import os
import subprocess
import sys
import tempfile
from pathlib import Path

SUITE = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(SUITE / "test"))
sys.path.insert(0, str(SUITE / "scripts"))
import spin_angular_compare
from relatom_config import angular, write_config
from test_csf_descriptors import Record, Shell, basic_blocks, write_fixture

KEYORB = 215
CUTOFFS = [1, 2, 1, 1]


def generate(directory: Path, command: list[str], descriptor: Path, zero_first: bool) -> spin_angular_compare.Dataset:
    directory.mkdir()
    write_config(directory, angular(zero_first=zero_first, csf_descriptors=descriptor))
    env = os.environ | {
        "MPI_TMP": str(directory), "OPENBLAS_NUM_THREADS": "1", "OMP_NUM_THREADS": "1",
        "OMPI_ALLOW_RUN_AS_ROOT": "1", "OMPI_ALLOW_RUN_AS_ROOT_CONFIRM": "1",
        "OMPI_MCA_rmaps_base_oversubscribe": "1",
    }
    result = subprocess.run(
        command, cwd=directory,
        stdin=subprocess.DEVNULL, text=True, capture_output=True, env=env, timeout=45, check=False,
    )
    assert result.returncode == 0 and "Calculation Completed :" in result.stdout, result.stdout + result.stderr
    return spin_angular_compare.Dataset(directory)


def validate_phases(dataset: spin_angular_compare.Dataset) -> None:
    # In the distinct-orbital 2s 3s states, the spatial wavefunctions are
    # (ab + ba)/sqrt(2) for J=0 and (ab - ba)/sqrt(2) for J=1. The stored
    # exchange monopole is +1 or -1, respectively. Between the closed-shell
    # spatial states aa and bb, the same integral connects both electrons
    # with coefficient +1. The one-electron aa to symmetric ab term is +sqrt(2).
    # The frozen 1s shell contributes 2J - K to that transition. The exchange
    # term has the same one-electron transition factor and the opposite sign.
    core = 1
    a, b = 2, 5  # 2s and 3s in the orbital order below
    anchors = {
        (31, 1, (5, 1), (b, a)): math.sqrt(2.0),
        (32, 1, (5, 1), (core, core, a, b)): -math.sqrt(2.0),
        (32, 1, (4, 1), (a, a, b, b)): 1.0,
        (32, 1, (5, 5), (a, a, b, b)): 1.0,
        (32, 4, (1, 1), (a, a, b, b)): -1.0,
    }
    observed: dict[tuple[int, int, tuple[int, int], tuple[int, ...]], float] = {}
    for unit in (31, 32):
        for block, label, pairs, values in dataset.groups(unit, KEYORB):
            orbitals = spin_angular_compare.orbitals(label, unit, KEYORB)
            for pair, value in zip(pairs, values, strict=True):
                key = unit, block, divmod(int(pair), dataset.ncfs[block - 1] + 1), orbitals
                if key in anchors:
                    assert key not in observed, key
                    observed[key] = float(value)
    assert observed.keys() == anchors.keys(), observed
    for key, expected in anchors.items():
        assert math.isclose(observed[key], expected, rel_tol=0.0, abs_tol=1e-13), (key, observed[key], expected)
    print(f"Analytical phase anchors: {observed}")


def kept_pair(block: int, key: int, ncfs: tuple[int, ...]) -> bool:
    column, row = divmod(key, ncfs[block - 1] + 1)
    return row == column or row <= CUTOFFS[block - 1]


def validate_restriction(full: spin_angular_compare.Dataset, restricted: spin_angular_compare.Dataset) -> None:
    assert not full.header.lfordr and restricted.header.lfordr
    assert full.ncfs == restricted.ncfs and full.ids == restricted.ids
    removed = 0
    for block in range(1, full.header.nblock + 1):
        pairs = full.structure(block).tolist()
        kept = [pair for pair in pairs if kept_pair(block, pair, full.ncfs)]
        assert kept == restricted.structure(block).tolist(), block
        removed += len(pairs) - len(kept)
    assert removed > 0, "the fixture must have coupled first-order CSFs"
    print(f"First-order restriction removed {removed} off-diagonal CSF pairs")
    for unit in range(31, full.kmax + 33):
        expected = sorted(
            (block, label, int(pair), float(value))
            for block, label, pairs, values in full.groups(unit, KEYORB)
            for pair, value in zip(pairs, values, strict=True)
            if kept_pair(block, int(pair), full.ncfs)
        )
        actual = sorted(
            (block, label, int(pair), float(value))
            for block, label, pairs, values in restricted.groups(unit, KEYORB)
            for pair, value in zip(pairs, values, strict=True)
        )
        assert actual == expected, f"First-order restriction changed retained records in channel {unit}"


def run(root: Path, args: argparse.Namespace) -> None:
    blocks = basic_blocks()
    blocks.append([Record((Shell("2s", 1, 1, 1), Shell("3s", 1, 1, 1)), 2)])
    descriptor, _, _ = write_fixture(
        root / "input", ["1s"], ["2s", "2p-", "2p", "3s", "3p-", "3p"], blocks,
        zero_order_counts=CUTOFFS,
    )
    full = generate(root / "full-serial", [str(args.serial)], descriptor, False)
    first_order = generate(root / "first-order-serial", [str(args.serial)], descriptor, True)
    validate_restriction(full, first_order)
    for mode, reference, restricted in (("full", full, False), ("first-order", first_order, True)):
        assert reference.ncfs == tuple(map(len, blocks))
        validate_phases(reference)
        for ranks in (1, 2, 4):
            command = [str(args.mpiexec), args.numproc_flag, str(ranks), str(args.mpi)]
            candidate = generate(root / f"{mode}-mpi-{ranks}", command, descriptor, restricted)
            assert len(candidate.shards) == ranks
            if ranks == 4:
                assert sum(not shard.blocks[3].rows.size for shard in candidate.shards) == 3
            comparison = spin_angular_compare.compare(reference, candidate, atol=0.0, rtol=0.0, keyorb=KEYORB)
            assert comparison["status"] == "equal", comparison
            counts = {channel["unit"]: channel["compared"] for channel in comparison["channels"]}
            assert counts[31] > 0 and counts[32] > 0 and counts[33] > 0, counts
            pairs = [block["sparse_entries"] for block in comparison["reference"]["blocks"]]
            print(f"{mode}, {ranks} MPI ranks: sparse pairs {pairs}, signed channel counts {counts}, max error 0")


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--serial", type=Path, required=True)
    parser.add_argument("--mpi", type=Path, required=True)
    parser.add_argument("--mpiexec", type=Path, required=True)
    parser.add_argument("--numproc-flag", default="-n")
    arguments = parser.parse_args()
    with tempfile.TemporaryDirectory(prefix="angular-pairs-") as temporary:
        run(Path(temporary), arguments)
