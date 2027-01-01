"""Check the ISO-1AN2/ISO-2AN2 streams in both directions without running a solver."""

import struct
import subprocess
import sys
import tempfile
from pathlib import Path

from compare_sms_emissions import compare_bytes, compare_emissions


def fixture(op: int, radix: int, empty: bool) -> bytes:
    header = struct.pack(
        "<8s64s4id2q2d",
        b"ISO-1AN2" if op == 1 else b"ISO-2AN2",
        b"a" * 64,
        op,
        3,
        4,
        radix,
        1e-10, 2, 15, 0.0, 1e-12,
    )
    if empty:
        return header + struct.pack("<4q", 136, 0, 0, 160)
    if op == 1:
        body = (
            struct.pack("<2iqd2i", 1, 3, 1, 0.125, 4, 2)
            + struct.pack("<2iq2d4i", 3, 3, 2, 0.5, -0.25, 1, 3, 1, 3)
        )
    else:
        body = (
            struct.pack("<2id4i", 1, 2, 0.125, 1, 3, 2, 4)
            + struct.pack("<2id4i", 1, 2, -0.25, 1, 3, 2, 4)
            + struct.pack("<2id4i", 3, 3, 0.5, 4, 2, 3, 1)
        )
    return header + struct.pack("<q", 136 + len(body)) + body + struct.pack("<3q", 2, 3, 160 + len(body))


def damaged(data: bytes, op: int) -> dict[str, bytes]:
    def change(offset: int, value: int, fmt: str = "i") -> bytes:
        copy = bytearray(data)
        struct.pack_into("<" + fmt, copy, offset, value)
        return bytes(copy)

    return {
        "empty file": b"",
        "old sequential": struct.pack("<iii", 4, -1, 4) + b"RISANG01" + bytes(120),
        "header": data[:90],
        "payload": data[:142],
        "footer": data[:-1],
        "extra": data + b"x",
        "magic": change(0, 0),
        "retired": (b"ISO-ONEB" if op == 1 else b"ISO-TWOB") + data[8:],
        "operator": change(72, 3 - op),
        "csfs": change(76, 2),
        "orbitals": change(80, 3),
        "radix": change(84, 100),
        "cutoff": change(88, 0, "q"),
        "basis": change(8, 0),
        "pre-N3": (b"ISO-1ANG" if op == 1 else b"ISO-2ANG") + data[8:96] + data[128:],
        "kernel": change(96, 1, "q"),
        "policy": change(104, 13, "q"),
        "no-skip": change(104, 14, "q"),
        "internal": change(112, 1, "q"),
        "final": change(120, 0, "q"),
        "footer offset": change(128, 0, "q"),
        "row": change(140, 4),
        "backwards": change(168 if op == 1 else 172, 1),
        "orbital": change(160 if op == 1 else 152, 5),
        "nan": change(152 if op == 1 else 144, 0x7FF8000000000000, "q"),
        "pairs": change(-24, -1, "q"),
        "terms": change(-16, 2**63 - 1, "q"),
        "length": change(-8, 0, "q"),
        **(
            {"oversize": change(144, 2**62, "q"), "negative": change(144, -1, "q"), "zero": change(144, 0, "q")}
            if op == 1
            else {}
        ),
    }


def check_rank_traces(work: Path, reference: Path) -> None:
    # The first pair repeats its orbital labels with distinct coefficients.
    # The middle rank has no terms. Neither sorting nor deduplication is allowed.
    first = struct.pack("<6id", 1, 2, 1, 2, 3, 4, 0.125)
    second = struct.pack("<6id", 1, 2, 1, 2, 3, 4, -0.25)
    last = struct.pack("<6id", 3, 3, 4, 3, 2, 1, 0.5)
    paths = [work / f"rank-{rank}.raw" for rank in range(3)]
    for path, data in zip(paths, (first + second, b"", last), strict=True):
        path.write_bytes(data)
    assert compare_emissions(reference, work, 3) == 3

    flipped = bytearray(first)
    flipped[24] ^= 1
    for rank, damaged_trace in (
        (0, second + first),
        (0, first),
        (0, flipped + second),
        (1, last),
        (2, last[:-1]),
        (2, last + last),
    ):
        old = paths[rank].read_bytes()
        paths[rank].write_bytes(damaged_trace)
        try:
            compare_emissions(reference, work, 3)
        except ValueError:
            pass
        else:
            raise AssertionError(f"accepted damaged trace on rank {rank}")
        paths[rank].write_bytes(old)


def main() -> None:
    executable, reader = (Path(arg).resolve() for arg in sys.argv[1:3])
    mpi = sys.argv[3:4]
    with tempfile.TemporaryDirectory(prefix="isotope-stream-") as temporary:
        work = Path(temporary)
        files = [
            work / f"cache.isotope.{body}-body.angular.cache" for body in ("one", "two")
        ]

        def run(mode: str, expected: str = "TT", ranks: int = 2) -> int:
            prefix = [*mpi, "-n", str(ranks)] if mpi else []
            result = subprocess.run(
                [*prefix, executable, mode],
                check=False,
                cwd=work,
                capture_output=True,
                text=True,
                timeout=30,
            )
            if not expected:
                assert result.returncode != 0 and "angular cache" in result.stderr, (
                    result
                )
                return 0
            assert result.returncode == 0, result
            lines = [
                line.split() for line in result.stdout.splitlines() if line.strip()
            ]
            flags = ["".join(line[1:]) for line in lines if line[0] == "AVAILABLE"]
            assert flags == [expected, expected], (mode, result)
            return int(next(line[1] for line in lines if line[0] == "RADIX"))

        run("missing", "FF")
        for mode in ("empty", "write"):
            radix = run(mode)
            for op, path in enumerate(files, 1):
                subprocess.run(
                    [reader, path, str(op), str(radix), mode], check=True, timeout=10
                )
                assert path.read_bytes() == fixture(op, radix, mode == "empty")
            assert not list(work.glob("*.part.*"))
        if mpi:
            serial = Path(sys.argv[4]).resolve()
            for mode in ("read", "write"):
                subprocess.run([serial, mode], cwd=work, check=True, timeout=10)
            run("read")
        check_rank_traces(work, files[1])
        originals = [fixture(op, radix, False) for op in (1, 2)]
        for path, data in zip(files, originals, strict=True):
            path.write_bytes(data)
        run("read", ranks=1)
        for op, path in enumerate(files, 1):
            flags = "FT" if op == 1 else "TF"
            retired = path.rename(work / path.name.replace(".isotope.", ".ris4."))
            run("retired", flags)
            assert not path.exists() and retired.read_bytes() == originals[op - 1]
            cases = damaged(originals[op - 1], op)
            if mpi:
                cases = {k: cases[k] for k in ("orbital", "footer", "policy", "internal", "pre-N3")}
            for case, data in cases.items():
                path.write_bytes(data)
                try:
                    compare_bytes(retired, path)
                except ValueError:
                    pass
                else:
                    raise AssertionError(f"accepted changed cache: {case}")
                run(case, flags)
                assert path.read_bytes() == data
            path.write_bytes(originals[op - 1])
            compare_bytes(retired, path)
        run("read")
        if mpi:
            run("replace", "")
        else:
            run("fail", "")
            assert [p.read_bytes() for p in files] == originals
            assert not list(work.glob("*.part.*"))
            files[0].unlink()
            files[0].mkdir()
            run("unreadable", "")
    print("Both isotope streams passed independent C and Fortran checks")


if __name__ == "__main__":
    main()
