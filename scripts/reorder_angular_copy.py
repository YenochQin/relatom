"""Isolate within-group summation order in a disposable CSF--ANG copy."""

import argparse
import shutil
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np

from spin_angular_compare import (
    SPARSE_BLOCK_ENTRY,
    SPARSE_BLOCK_FIELDS,
    SPARSE_HEADER,
    Dataset,
    SparseMasterShard,
    read_sparse_master_shard,
)


def reorder(shard: SparseMasterShard, target: Path) -> tuple[int, int]:
    """Keep order_kind=0. A heap file cannot prove the emission order of ties."""
    moved = duplicates = 0
    shutil.copyfile(shard.prefix, target)
    capacity = shard.segment_capacity
    with target.open("r+b") as stream:
        for block, offsets in enumerate(shard.group_offsets):
            positions = shard.positions[block]
            bits = shard.coefficients[block].view("<u8")
            for start, stop in zip(offsets[:-1], offsets[1:], strict=True):
                if stop - start < 2:
                    continue
                group = positions[start:stop]
                order = np.argsort(group, kind="stable")
                moved += int(np.count_nonzero(order != np.arange(order.size)))
                group[:] = group[order]
                bits[start:stop] = bits[start:stop][order]
                duplicates += int(np.count_nonzero(group[1:] == group[:-1]))

            stream.seek(SPARSE_HEADER.size + block * SPARSE_BLOCK_ENTRY.size)
            entry = SPARSE_BLOCK_ENTRY.unpack(stream.read(SPARSE_BLOCK_ENTRY.size))
            metadata = dict(zip(SPARSE_BLOCK_FIELDS, entry, strict=True))
            stream.seek(metadata["data_offset"])
            for first in range(0, positions.size, capacity):
                last = min(first + capacity, positions.size)
                stream.write(positions[first:last].astype("<i4").tobytes())
                if (last - first) % 2:
                    stream.write(bytes(4))
                stream.write(bits[first:last].tobytes())
            if stream.tell() != metadata["block_end"]:
                raise ValueError(f"{target}: invalid block length at block {block + 1}")

    decoded = read_sparse_master_shard(target)
    for index, positions in enumerate(shard.positions):
        if not np.array_equal(positions, decoded.positions[index]) or not np.array_equal(
            shard.coefficients[index].view("<u8"), decoded.coefficients[index].view("<u8")
        ):
            raise ValueError(f"{target}: reordered payload mismatch at block {index + 1}")
    return moved, duplicates


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source", type=Path, help="Serial file or complete MPI shard directory")
    parser.add_argument("destination", type=Path, help="New directory for diagnostic copies")
    args = parser.parse_args()
    destination: Path = args.destination
    if destination.exists() or destination.is_symlink():
        parser.error("destination must not exist")
    dataset = Dataset(args.source)
    if dataset.format not in {"sparse", "sparse-mpi"}:
        parser.error("expected CSF--ANG input")
    with TemporaryDirectory(dir=destination.parent) as staging:
        output = Path(staging) / "reordered"
        output.mkdir()
        for shard in dataset.shards:
            if not isinstance(shard, SparseMasterShard) or shard.order_kind != 0:
                parser.error("expected reference order_kind=0")
            moved, duplicates = reorder(shard, output / shard.prefix.name)
            print(f"{shard.prefix.name} moved={moved} repeated_keys={duplicates} order_kind=0")
        output.rename(destination)


if __name__ == "__main__":
    main()
