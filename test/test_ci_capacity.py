"""Synthetic row and restart evidence only, with no solver invocation."""

from __future__ import annotations

import sys
import tempfile
import unittest
from collections import Counter
from pathlib import Path

try:
    from test_compare_rci_runs import fixture
except unittest.SkipTest:
    if __name__ == "__main__":
        sys.exit(77)
    raise

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
sys.path.insert(0, str(Path(__file__).resolve().parent / "plan0038"))
from audit_capacity import take
from ci_capacity import (
    CI_IDENTITY_TEXT,
    COUNTS,
    LIMIT,
    accumulate,
    break_even,
    candidates,
    checked,
    measure,
    resources,
    restart_bytes,
    row_metrics,
)


class CapacityTest(unittest.TestCase):
    def test_layout_and_bytes(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp)
            mix, parts = fixture(path, 2, 1)
            report = measure(mix, parts[::-1])
            self.assertEqual(
                report["total"]["restart_B"], sum(p.stat().st_size for p in parts)
            )
            self.assertEqual(report["total"]["pairs"], 18)
            self.assertEqual(report["total"]["entries"], 9)
            self.assertEqual(report["max_rank_entries_by_block"], [1, 4])
            self.assertIsNone(report["increment_B"])
            with self.assertRaisesRegex(ValueError, "full interaction"):
                measure(mix, parts, parts)
            with parts[0].open("ab") as stream:
                stream.write(b"x")
            with self.assertRaisesRegex(ValueError, "size mismatch"):
                measure(mix, parts)

    def test_log_binding(self) -> None:
        import struct

        from rci_stream import records, write_records

        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp)
            mix, parts = fixture(path, 0, 1)
            fields = records(parts[0])
            options = bytearray(fields[6])
            struct.pack_into("<3i", options, 8, 0, 2, 5)
            fields[6] = bytes(options)
            fields[-6] = struct.pack("<4i", 5, 5, 0, 1)
            write_records(parts[0], fields)
            log = path / "rows.log"
            lines = []
            for block, n in enumerate((2, 5), 1):
                entries = 0
                for row in range(1, n + 1):
                    count = 1 + int(block == 2 and row >= 4)
                    entries += count
                    terms = [1, 0, 0, count - 1] + [0] * 11
                    values = [1, 0, 0, 1, count - 1, 0, 0, 0, 1, *terms, 1, *([0] * 14)]
                    lines.append(
                        "CI_ROW_V1 "
                        + " ".join(map(str, [block, 0, 1, row, count, *values]))
                    )
                packet = [
                    entries,
                    0,
                    10,
                    n,
                    0,
                    entries - n,
                    0,
                    *([0] * 9),
                    10,
                    4,
                    5,
                    5,
                    6,
                    4,
                ]
                lines.append(
                    f"CI_BLOCK_V1 {block} 0 1 {'0' * 64} {CI_IDENTITY_TEXT} 1 1 "
                    + " ".join(map(str, packet))
                )
            good = "\n".join(lines)
            log.write_text(good)
            report = measure(mix, parts, [log])
            self.assertEqual(report["shared_radial_B"]["slater"], 296)
            self.assertEqual(report["total"]["terms"], 9)
            self.assertEqual(report["total"]["invariant_stored"], 2)
            self.assertEqual(report["increment_B"]["angular_payload"], 160)
            for bad in (
                good.replace(CI_IDENTITY_TEXT, "0"),
                good.replace("0" * 64, "1" * 64),
                good + "\n" + lines[-1],
                "\n".join(lines[:-1]),
                good.replace("CI_ROW_V1 1", "CI_ROW_V1 2"),
            ):
                log.write_text(bad)
                with self.assertRaises(ValueError):
                    measure(mix, parts, [log])

    def test_checked_totals_and_cost(self) -> None:
        self.assertEqual(restart_bytes(2, 5000000000), 60000000040)
        for bad in (-1, LIMIT + 1, True):
            with self.assertRaises(ValueError):
                checked(bad)
        with self.assertRaises(ValueError):
            restart_bytes(1, LIMIT)
        with self.assertRaises(ValueError):
            accumulate({"V": LIMIT}, {"V": 1})
        self.assertEqual(break_even(4, 3, 1), 4)
        self.assertIsNone(break_even(0, 1, 1))
        sample = {
            "memory": [
                {
                    "rank": 1,
                    "A": 4,
                    "S": 6,
                    "map_B": 1,
                    "contract_B": 2,
                    "long_row_B": 3,
                    "index_B": 4,
                }
            ],
            "storage": [
                {
                    "mount": "x",
                    "old_B": 10,
                    "read_only_B": 0,
                    "target_B": 10,
                    "stage_B": 10,
                    "sort_B": 10,
                    "budget_B": 39,
                }
            ],
            "io": [{"direction": "read", "logical_B": 80, "effective_Bps": 40}],
        }
        r = resources(sample)
        self.assertEqual(r["largest_rank_B"], 210)
        self.assertFalse(r["mounts"]["x"]["fits"])
        self.assertIsNone(r["io"][0]["device_B"])
        self.assertEqual(r["io"][0]["seconds"], 2)
        with self.assertRaises(ValueError):
            candidates(
                dict(
                    rows=1,
                    T=LIMIT,
                    V=0,
                    **{f"B{s}{k}": 0 for s in "+-" for k in range(1, 7)},
                ),
                1,
            )

    def test_intersection_sms_subset_and_occurrences(self) -> None:
        values = dict.fromkeys(COUNTS, 0)
        values.update(
            with_T=1,
            with_SMS=1,
            both=1,
            dependent=2,
            T=1,
            V=4,
            SMS=2,
            dependent_T=1,
            dependent_V=4,
            dependent_SMS=2,
            longest_pair=4,
        )
        m = row_metrics(2, 1, list(values.values()))
        self.assertEqual((m["union"], m["terms"]), (1, 5))
        values["SMS"] = 5
        with self.assertRaises(ValueError):
            row_metrics(2, 1, list(values.values()))
        key = (1, 2, 1, 33, 42, b"x")
        counter = Counter([key, key])
        self.assertEqual([take(counter, key) for _ in range(3)], [True, True, False])


if __name__ == "__main__":
    unittest.main()
