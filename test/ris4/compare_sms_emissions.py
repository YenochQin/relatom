"""Compare two cold cache pairs and a distributed SMS trace to a G6 reference.

The candidate assigns column c to rank ((c-1) % 384) % P.
A trace directory contains rank-0.raw through rank-(P-1).raw, including empty
files. Each record is column,row,a,b,c,d (little-endian int32) and coefficient
(binary64), captured immediately before contract_sms_term in a direct run.
"""

import argparse
from contextlib import ExitStack
from pathlib import Path
from struct import Struct

HEADER = Struct("<8s64s4id32sq")
RULES = Struct("<2q2d").pack(2, 15, 0.0, 1e-12)
FOOTER = Struct("<3q")
CACHE_TERM = Struct("<2iQ4i")
TRACE_TERM = Struct("<6iQ")


def compare_bytes(reference: Path, candidate: Path) -> None:
    with reference.open("rb") as left, candidate.open("rb") as right:
        offset = 0
        while True:
            a = left.read(1024 * 1024)
            b = right.read(1024 * 1024)
            if a != b:
                first = next((i for i, (x, y) in enumerate(zip(a, b)) if x != y), min(len(a), len(b)))
                raise ValueError(f"{candidate}: first differing byte at offset {offset + first}")
            if not a:
                return
            offset += len(a)


def compare_emissions(reference: Path, directory: Path, ranks: int) -> int:
    """Consume each rank in emission order, using the reference column as the merge key."""
    if ranks < 1:
        raise ValueError("rank count must be positive")
    paths = [directory / f"rank-{rank}.raw" for rank in range(ranks)]
    if set(directory.glob("rank-*.raw")) != set(paths):
        raise ValueError(f"{directory}: expected exactly {ranks} rank files")
    length = reference.stat().st_size
    if length < HEADER.size + FOOTER.size:
        raise ValueError(f"{reference}: incomplete cache")
    with reference.open("rb") as cache, ExitStack() as stack:
        magic, _, op, csfs, orbitals, radix, cutoff, rules, footer = HEADER.unpack(cache.read(HEADER.size))
        if (magic, op, cutoff, rules, footer) != (b"ISO-2AN2", 2, 1e-10, RULES, length - FOOTER.size):
            raise ValueError(f"{reference}: expected a little-endian ISO-2AN2 cache")
        cache.seek(-FOOTER.size, 2)
        pairs, terms, size = FOOTER.unpack(cache.read(FOOTER.size))
        if size != length or length != HEADER.size + terms * CACHE_TERM.size + FOOTER.size:
            raise ValueError(f"{reference}: invalid size or term count")
        cache.seek(HEADER.size)
        streams = [stack.enter_context(path.open("rb")) for path in paths]
        previous = (0, 0)
        seen = 0
        for index in range(1, terms + 1):
            column, row, bits, a, c, b, d = CACHE_TERM.unpack(cache.read(CACHE_TERM.size))
            pair = (column, row)
            if not 1 <= column <= row <= csfs or pair < previous:
                raise ValueError(f"{reference}: invalid CSF pair at term {index}")
            if min(a, b, c, d) < 1 or max(a, b, c, d) > min(orbitals, radix - 1):
                raise ValueError(f"{reference}: invalid orbital at term {index}")
            seen += pair != previous
            previous = pair
            rank = ((column - 1) % 384) % ranks
            expected = (column, row, a, b, c, d, bits)
            raw = streams[rank].read(TRACE_TERM.size)
            if raw != TRACE_TERM.pack(*expected):
                actual = TRACE_TERM.unpack(raw) if len(raw) == TRACE_TERM.size else f"{len(raw)} bytes"
                raise ValueError(f"term {index}, rank {rank}: expected {expected}, got {actual}")
        if seen != pairs:
            raise ValueError(f"{reference}: expected {pairs} pairs, decoded {seen}")
        for rank, stream in enumerate(streams):
            if stream.read(1):
                raise ValueError(f"rank {rank}: unexpected trailing SMS data")
    return terms


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("reference", type=Path, help="G6 cold-write directory")
    parser.add_argument("candidate", type=Path, help="candidate cold-write directory")
    parser.add_argument("trace", type=Path, help="candidate direct-run directory")
    parser.add_argument("--state", required=True)
    parser.add_argument("--ranks", type=int, required=True)
    args = parser.parse_args()
    for body in ("one", "two"):
        name = f"{args.state}.isotope.{body}-body.angular.cache"
        compare_bytes(args.reference / name, args.candidate / name)
    sms = args.reference / f"{args.state}.isotope.two-body.angular.cache"
    terms = compare_emissions(sms, args.trace, args.ranks)
    print(f"Both caches match, {terms} SMS terms match across {args.ranks} ranks")


if __name__ == "__main__":
    main()
