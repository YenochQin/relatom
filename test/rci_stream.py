"""Split small CI restart fixtures at field boundaries for mutation tests."""

import struct
from pathlib import Path

RULES = struct.pack("<2q2dqd", 2, 15, 0.0, 1.0e-12, 3, 1.0e-12)


def records(path: Path) -> list[bytes]:
    fields: list[bytes] = []
    with path.open("rb") as stream:

        def take(size: int) -> bytes:
            data = stream.read(size)
            assert len(data) == size, path
            return data

        def counted(extra: int) -> bytes:
            prefix = take(4)
            (count,) = struct.unpack("<i", prefix)
            assert 0 <= count <= 1_000_000
            return prefix + take(8 * count + extra)

        signature = take(8)
        assert signature in (b"RCI-SER3", b"RCI-MPI3")
        identity = take(100)
        _, _, orbitals, blocks, _ = struct.unpack_from("<5i", identity, 64)
        rules = take(48)
        assert rules == RULES
        mass = take(16)
        model = counted(0)
        potential = counted(4)
        (points,) = struct.unpack_from("<i", potential)
        fields.extend(
            (
                signature,
                identity,
                rules,
                mass,
                model,
                potential,
                take(36 + 4 * blocks),
                take(24 * (points + 11)),
            )
        )
        for _ in range(orbitals):
            orbital = take(28)
            (tail,) = struct.unpack_from("<i", orbital, 24)
            assert 1 <= tail <= points
            fields.extend((orbital, take(16 * tail)))
        for _ in range(blocks):
            header = take(16)
            order, _, rank, ranks = struct.unpack("<4i", header)
            fields.append(header)
            for row in range(rank + 1, order + 1, ranks):
                prefix = take(12)
                (count,) = struct.unpack_from("<i", prefix)
                assert 1 <= count <= row
                fields.append(prefix + take(12 * count))
        assert not stream.read(1), path
    return fields


def write_records(path: Path, fields: list[bytes]) -> None:
    path.write_bytes(b"".join(fields))
