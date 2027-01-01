"""Independent small dense reference and corrupt native stream fixtures for CI comparisons."""

from __future__ import annotations

import math
import struct
import sys
import tempfile
import unittest
from pathlib import Path

try:
    import numpy as np
except ModuleNotFoundError:
    if __name__ == "__main__":
        sys.exit(77)
    raise unittest.SkipTest("requires NumPy") from None
from mixing_stream import Block, write_stream
from rci_stream import RULES, records, write_records

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
from compare_rci_runs import compare


def fixture(root: Path, ranks: int, generation: int) -> tuple[Path, list[Path]]:
    matrices = (np.diag([2.0, 3.0]), np.diag([1.0, 2.0, 3.0, 4.0, 5.0]))
    matrices[1][0, 3] = matrices[1][3, 0] = 0.25
    blocks = []
    for j, matrix in enumerate(matrices):
        energy, vectors = np.linalg.eigh(matrix + np.eye(len(matrix)) * 0.5)
        ids = [2] if not j else [1, 3, 5]
        selected = np.array(ids) - 1
        blocks.append(
            Block(
                j * 2,
                1,
                len(matrix),
                ids,
                energy[selected].tolist(),
                vectors[:, selected].tobytes(order="F"),
            )
        )
    mix = root / f"{generation}.cimix"
    write_stream(mix, 2, 1, blocks)
    files = []
    for rank in range(ranks or 1):
        p = root / f"{generation}-{rank}.restart"
        files.append(p)
        with p.open("wb") as f:
            f.write(b"RCI-MPI3" if ranks else b"RCI-SER3")
            f.write(
                struct.pack(
                    "<64s5i2q", b"0" * 64, 2, 7, 1, 2, 3, generation if ranks else 0, 0
                )
            )
            f.write(RULES)
            f.write(struct.pack("<2dii di", 2.0, 100.0, 0, 1, 0.0, 0))
            f.write(struct.pack("<d4id3i", 137.0, 1, 2, 4, 1, 0.5, 1, 1, 1))
            f.write(bytes(24 * 12) + struct.pack("<3di2d", 0.0, 0.0, 0.0, 1, 0.0, 0.0))
            for matrix, cutoff in zip(matrices, (2, 4), strict=True):
                f.write(struct.pack("<4i", len(matrix), cutoff, rank, ranks or 1))
                for r in range(rank, len(matrix), ranks or 1):
                    columns = ([1] if r == 3 else [2] if r == 4 else []) + [r + 1]
                    n = len(columns)
                    f.write(
                        struct.pack(
                            f"<id{n}d{n}i",
                            n,
                            0.5 if rank == 0 else 0.0,
                            *(matrix[r, c - 1] for c in columns),
                            *columns,
                        )
                    )
    return mix, files


class Comparator(unittest.TestCase):
    def setUp(self) -> None:
        self.root = Path(self.enterContext(tempfile.TemporaryDirectory()))

    def test_dense(self) -> None:
        for ranks in (0, 1, 2):
            a, left = fixture(self.root, ranks, 1)
            b, right = fixture(self.root, ranks, 2)
            report = compare(a, b, left, right[::-1], batch=2)
            self.assertTrue(report["bitwise_equal"])
            self.assertFalse(report["solver_shift_checked"])
            self.assertEqual(report["differences"]["matrix"]["compared"], 9)
            for block in report["blocks"]:
                self.assertEqual(block["closed_shell_ha"], [0.5, 0.5])
                for row in block["left"]:
                    self.assertLess(row["residual_l2_ha"], 1.0e-14)

    def test_values(self) -> None:
        a, left = fixture(self.root, 2, 1)
        b, right = fixture(self.root, 2, 2)
        fields = records(right[0])
        row = bytearray(fields[-1])
        struct.pack_into(
            "<3d", row, 4, math.nextafter(0.5, 1.0), -0.0, math.nextafter(5.0, 6.0)
        )
        fields[-1] = bytes(row)
        write_records(right[0], fields)
        diff = compare(a, b, left, right, batch=1)["differences"]
        self.assertEqual(diff["matrix"]["changed"], 2)
        self.assertEqual(diff["matrix"]["max_ulp"], 1)
        self.assertEqual(diff["matrix"]["first"]["where"], "block 2 rank 0 row 5")
        self.assertEqual(diff["row_shift"]["changed"], 1)
        struct.pack_into("<i", row, 28, 3)
        fields[-1] = bytes(row)
        write_records(right[0], fields)
        diff = compare(a, b, left, right)["differences"]["matrix"]
        self.assertEqual(
            (diff["left_only"], diff["right_only"], diff["first"]["index"]), (1, 1, 2)
        )

    def test_invalid(self) -> None:
        a, left = fixture(self.root, 2, 1)
        b, right = fixture(self.root, 2, 2)
        with self.assertRaisesRegex(ValueError, "mixed"):
            compare(a, b, left, [left[0], right[1]])
        with self.assertRaisesRegex(ValueError, "rank"):
            compare(a, b, left, [right[1], right[1]])
        raw = right[0].read_bytes()
        for broken in (
            raw[:-1],
            raw[:-36],
            raw + b"x",
            raw[:-4] + bytes(4),
            raw[:-24] + struct.pack("<d", math.nan) + raw[-16:],
        ):
            right[0].write_bytes(broken)
            with self.assertRaises(ValueError):
                compare(a, b, left, right)

    def test_header_and_layout(self) -> None:
        a, left = fixture(self.root, 0, 1)
        b, right = fixture(self.root, 1, 2)
        with self.assertRaisesRegex(ValueError, "layout"):
            compare(a, b, left, right)
        fields = records(left[0])
        for i in (3, 6, 7, 8, 9):
            bad = fields.copy()
            bad[i] = struct.pack("<d", math.inf) + fields[i][8:]
            write_records(left[0], bad)
            with self.assertRaisesRegex(ValueError, "nonfinite"):
                compare(a, a, left, left)
        # A valid first block does not establish rank ownership for later blocks.
        broken = fields.copy()
        broken[13] = struct.pack("<4i", 5, 4, 1, 1)
        write_records(left[0], broken)
        with self.assertRaisesRegex(ValueError, "block 2"):
            compare(a, a, left, left)

    def test_numerical_identity(self) -> None:
        a, left = fixture(self.root, 0, 1)
        b, right = fixture(self.root, 0, 2)
        fields = records(left[0])
        for offset in (0, 8, 16, 23, 24, 32, 40):
            bad = fields.copy()
            payload = bytearray(bad[2])
            payload[offset] ^= 1
            bad[2] = bytes(payload)
            write_records(left[0], bad)
            with self.assertRaisesRegex(ValueError, "numerical identity"):
                compare(a, b, left, right)
        write_records(left[0], [b"RCI-SERL", fields[1], *fields[3:]])
        with self.assertRaisesRegex(ValueError, "signature"):
            compare(a, b, left, right)
        result = compare(a, b, left, right, legacy_left=True)
        self.assertTrue(result["bitwise_equal"])
        self.assertIsNone(result["left_numerical_identity"])

    def test_shifts_and_mix(self) -> None:
        a, left = fixture(self.root, 0, 1)
        b, right = fixture(self.root, 0, 2)
        logs = [self.root / str(i) for i in range(2)]
        for i, p in enumerate(logs):
            p.write_text(
                f"CI_SHIFT_BITS 2 4008000000000000\nCI_SHIFT_BITS 5 400C00000000000{i}\n"
            )
        data = bytearray(b.read_bytes())
        data[-8] ^= 1
        b.write_bytes(data)
        diff = compare(a, b, left, right, shifts=logs)["differences"]
        self.assertEqual(diff["solver_shift"]["max_ulp"], 1)
        self.assertEqual(diff["vector"]["changed"], 1)


if __name__ == "__main__":
    unittest.main()
