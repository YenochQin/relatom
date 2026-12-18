"""Replay presort witnesses in bounded batches. Python timings are diagnostic only."""

import argparse
import json
from dataclasses import asdict, dataclass
from pathlib import Path
from time import perf_counter
from typing import TypeAlias

from verify_angular_records import ReconstructedRecord, read_records, reconstruct_block

Group: TypeAlias = tuple[int, int]
Entry: TypeAlias = tuple[Group, int, int]


@dataclass
class Stats:
    append_seconds: float = 0.0
    transpose_seconds: float = 0.0
    group_lookups: int = 0
    tail_slots: int = 0
    peak_index_words: int = 0
    peak_position_words: int = 0


def prefix(counts: dict[Group, int]) -> None:
    offset = 0
    for key in sorted(counts):
        length = counts[key]
        counts[key] = offset
        offset += length


def contiguous(records: list[ReconstructedRecord], stats: Stats, by_pair: bool) -> list[Entry]:
    """Store a position per entry or one position and end offset per CSF pair."""
    started = perf_counter()
    counts: dict[Group, int] = {}
    positions: list[int] = []
    ends: list[int] = []
    terms: list[tuple[Group, int]] = []
    for record in records:
        key = (record.channel, record.label)
        counts[key] = counts.get(key, 0) + 1
        if by_pair:
            if not positions or positions[-1] != record.local_position:
                positions.append(record.local_position)
                ends.append(len(terms) + 1)
            else:
                ends[-1] += 1
        else:
            positions.append(record.local_position)
        terms.append((key, record.coefficient_bits))
    stats.append_seconds += perf_counter() - started
    started = perf_counter()
    prefix(counts)
    result: list[Entry] = [((0, 0), 0, 0)] * len(terms)
    pair = 0
    for index, (key, bits) in enumerate(terms):
        if by_pair and index == ends[pair]:
            pair += 1
        target = counts[key]
        result[target] = (key, positions[pair if by_pair else index], bits)
        counts[key] = target + 1
    stats.transpose_seconds += perf_counter() - started
    stats.group_lookups += 2 * len(terms)
    stats.peak_position_words = max(stats.peak_position_words, len(positions))
    stats.peak_index_words = max(stats.peak_index_words, len(ends) + len(counts))
    return result


def pooled(records: list[ReconstructedRecord], stats: Stats, width: int) -> list[Entry]:
    """Allocate small chunks from one pool, linking only the chunks actually used."""
    started = perf_counter()
    groups: dict[Group, tuple[int, int, int]] = {}
    links: list[int] = []
    pool: list[tuple[int, int]] = []
    for record in records:
        key = (record.channel, record.label)
        head, tail, used = groups.get(key, (-1, -1, width))
        if used == width:
            chunk = len(links)
            if tail == -1:
                head = chunk
            else:
                links[tail] = chunk
            tail = chunk
            links.append(-1)
            pool.extend([(0, 0)] * width)
            used = 0
        pool[tail * width + used] = (record.local_position, record.coefficient_bits)
        groups[key] = head, tail, used + 1
    stats.append_seconds += perf_counter() - started
    started = perf_counter()
    result: list[Entry] = []
    for key in sorted(groups):
        chunk, tail, used = groups[key]
        while chunk >= 0:
            start = chunk * width
            stop = start + (used if chunk == tail else width)
            for index in range(start, stop):
                position, bits = pool[index]
                result.append((key, position, bits))
            chunk = links[chunk]
    stats.transpose_seconds += perf_counter() - started
    stats.group_lookups += len(records)
    stats.tail_slots += len(pool) - len(records)
    stats.peak_position_words = max(stats.peak_position_words, len(pool))
    stats.peak_index_words = max(stats.peak_index_words, len(links) + 3 * len(groups))
    return result


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("records", type=Path, nargs="+")
    parser.add_argument("--batch", type=int, default=4096)
    parser.add_argument("--chunk", type=int, default=8)
    args = parser.parse_args()
    if not 1 <= args.chunk <= args.batch <= 65536:
        parser.error("require 1 <= chunk <= batch <= 65536")
    stats = {name: Stats() for name in ("contiguous", "pair_ranges", "pool")}
    total = batches = 0
    for identity, block in read_records(args.records).items():
        _, _, records = reconstruct_block(block)
        total += len(records)
        for first in range(0, len(records), args.batch):
            batch = records[first:first + args.batch]
            expected = [
                ((item.channel, item.label), item.local_position, item.coefficient_bits)
                for item in sorted(batch, key=lambda item: (item.channel, item.label, item.local_position))
            ]
            for name, counters in stats.items():
                if name == "pool":
                    actual = pooled(batch, counters, args.chunk)
                else:
                    actual = contiguous(batch, counters, name == "pair_ranges")
                if actual != expected:
                    raise ValueError(f"{identity} offset {first}: {name} changed ordered contributions")
            batches += 1
    print(json.dumps({
        "scope": "Python witness batches, excluding decoding and verification",
        "records": total, "batches": batches, "batch": args.batch, "chunk": args.chunk,
        "builders": {name: asdict(counters) for name, counters in stats.items()},
    }, indent=2))


if __name__ == "__main__":
    main()
