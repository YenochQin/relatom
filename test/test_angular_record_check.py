"""Independent presort-record checker fixtures, duplicates and corruption tests."""

from __future__ import annotations

import io
import json
import struct
import sys
import tempfile
import unittest
from collections import Counter
from contextlib import redirect_stderr, redirect_stdout
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))
try:
    import verify_angular_records as records_check
    import spin_angular_compare
except ModuleNotFoundError as exc:
    if exc.name and exc.name.split(".")[0] == "numpy":
        print("SKIP: angular record checker requires NumPy", file=sys.stderr)
        raise SystemExit(77) from exc
    raise

KEY = 215
ORBITALS = 4
RADIX2 = KEY * KEY


def ints(*values: int) -> bytes:
    return struct.pack("<" + "i" * len(values), *values)


def record(payload: bytes) -> bytes:
    marker = struct.pack("<i", len(payload))
    return marker + payload + marker


def v_label(a: int, b: int, c: int, d: int) -> int:
    ac = min(a, c) * KEY + max(a, c)
    bd = min(b, d) * KEY + max(b, d)
    return min(ac, bd) * RADIX2 + max(ac, bd)


def write_mc2(root: Path, block_csf: tuple[int, ...], terms: list[tuple], *, kmax: int = 1) -> Path:
    """Write a minimal serial MC2 data set with sparse pairs derived from terms."""
    root.mkdir(parents=True, exist_ok=True)
    nblock = len(block_csf)
    ncf_total = sum(block_csf)
    basis = b"a" * 64
    ids = b"".join(f"{block:4d}+   ".encode("ascii") for block in range(1, nblock + 1))

    def common(unit: int) -> bytes:
        return (
            record(b"MC2" + ints(nblock, 0, 1))
            + record(ints(2, ncf_total, ORBITALS, unit) + basis)
            + record(ints(0, 0, 0))
        )

    outputs = {unit: common(unit) for unit in range(31, 33 + kmax)}
    structure = record(ints(0, nblock, kmax)) + record(ints(*block_csf)) + record(ids) + common(30)
    for block, ncf in enumerate(block_csf, 1):
        block_terms = [term for term in terms if term[0] == block]
        pairs: list[tuple[int, int]] = []
        for column in range(1, ncf + 1):
            rows = {column}
            rows.update(row for _, _, _, col, row, _ in block_terms if col == column and row != column)
            pairs.extend((column, row) for row in sorted(rows))
        position = {pair: index for index, pair in enumerate(pairs, 1)}
        ends = []
        previous = 0
        rows_all = []
        for column in range(1, ncf + 1):
            column_rows = [row for col, row in pairs if col == column]
            rows_all.extend(column_rows)
            previous += len(column_rows)
            ends.append(previous)
        structure += record(b"MCP" + ints(block, ncf)) + record(ints(len(pairs)))
        structure += record(ints(*ends, *rows_all))
        for unit in range(31, 33 + kmax):
            selected = [term for term in block_terms if term[1] == unit]
            outputs[unit] += record(b"MCP" + ints(block, ncf, len(selected)))
            labels = sorted({term[2] for term in selected})
            for label in labels:
                group = [term for term in selected if term[2] == label]
                outputs[unit] += record(ints(label, len(group)))
                payload = b""
                for _, _, _, column, row, value in group:
                    payload += ints(column, position[(column, row)]) + struct.pack("<d", value)
                outputs[unit] += record(payload)
            outputs[unit] += record(ints(0, 0))
    (root / "spin-angular.30").write_bytes(structure)
    for unit, data in outputs.items():
        (root / f"spin-angular.{unit}").write_bytes(data)
    return root


def write_witness(path: Path, blocks: list[tuple[dict, list[tuple]]]) -> None:
    lines = [records_check.MAGIC, records_check.HEADER]
    for metadata, rows in blocks:
        lines.append(
            "# block={block} csf_count={csf_count} rank={rank} rank_count={rank_count} "
            "orbital_count={orbital_count} orbital_radix={orbital_radix} "
            "retained_columns={retained_columns} initial_position={initial_position}".format(**metadata)
        )
        for row in rows:
            lines.append(",".join(map(str, row[:10])) + f",{row[10]:016x}")
    path.write_text("\n".join(lines) + "\n", encoding="ascii")


def bits(value: float) -> int:
    return struct.unpack("<Q", struct.pack("<d", value))[0]


class AngularRecordCheckTests(unittest.TestCase):
    def setUp(self) -> None:
        temporary = tempfile.TemporaryDirectory(prefix="angular-records-")
        self.addCleanup(temporary.cleanup)
        self.root = Path(temporary.name)
        self.metadata = {
            "block": 1, "csf_count": 3, "rank": 0, "rank_count": 1,
            "orbital_count": ORBITALS, "orbital_radix": KEY,
            "retained_columns": 0, "initial_position": 0,
        }
        # Pair order: (2,1) T duplicates with +0/-0; (2,2) diagonals;
        # (3,1) V duplicates; (3,2) another V record; (3,3) diagonal.
        self.t_terms = [
            (1, 31, KEY + 2, 2, 1, 0.0),
            (1, 31, KEY + 2, 2, 1, -0.0),
            (1, 31, KEY + 2, 2, 1, 0.5),
        ]
        self.v1 = v_label(1, 2, 1, 3)
        self.v2 = v_label(1, 2, 3, 2)
        self.v_terms = [
            (1, 32, self.v1, 3, 1, -0.5),
            (1, 32, self.v1, 3, 1, 0.25),
            (1, 32, self.v2, 3, 2, 1.25),
        ]
        self.rows = [
            (1, 2, 1, 31, 2, 1, 0, 0, 0, 1, bits(0.0)),
            (1, 2, 1, 31, 2, 1, 0, 0, 0, 2, bits(-0.0)),
            (1, 2, 1, 31, 2, 1, 0, 0, 0, 3, bits(0.5)),
            (1, 3, 1, 32, 1, 2, 1, 3, 0, 1, bits(-0.5)),
            (1, 3, 1, 32, 1, 2, 1, 3, 0, 2, bits(0.25)),
            (1, 3, 2, 32, 1, 2, 3, 2, 0, 1, bits(1.25)),
        ]

    def make_case(self, name: str, terms: list[tuple]) -> tuple[Path, Path]:
        root = self.root / name
        dataset = write_mc2(root / "old", (3,), terms)
        witness = root / "records.csv"
        write_witness(witness, [(self.metadata, self.rows)])
        return dataset, witness

    def report(self, name: str, terms: list[tuple]) -> dict:
        dataset, witness = self.make_case(name, terms)
        return records_check.check(dataset, [witness], keyorb=KEY)

    def test_duplicate_statistics_and_signed_zero(self) -> None:
        report = self.report("valid", [*self.t_terms, *self.v_terms])
        self.assertEqual(report["status"], "equal", report)
        self.assertEqual(report["content_status"], "equal")
        self.assertEqual(report["order_status"], "equal")
        duplicates = report["duplicates"]
        self.assertEqual((duplicates["key_count"], duplicates["record_count"]), (2, 5))
        self.assertEqual(duplicates["max_multiplicity"], 3)
        by_key = {(item["channel"], item["label"]): item for item in duplicates["items"]}
        t_duplicate = by_key[(31, KEY + 2)]
        self.assertEqual(t_duplicate["count"], 3)
        self.assertEqual(
            [entry["intra_pair_ordinal"] for entry in t_duplicate["emission_order"]], [1, 2, 3]
        )
        self.assertEqual(
            [entry["coefficient_bits"] for entry in t_duplicate["emission_order"]],
            [f"{bits(0.0):016x}", f"{bits(-0.0):016x}", f"{bits(0.5):016x}"],
        )
        v_duplicate = by_key[(32, self.v1)]
        self.assertEqual(v_duplicate["count"], 2)
        self.assertEqual(v_duplicate["position"], 4)
        self.assertEqual(report["compared_records"], 6)

    def test_detects_duplicate_reorder_including_signed_zero(self) -> None:
        reordered = [self.t_terms[1], self.t_terms[0], self.t_terms[2], *self.v_terms]
        report = self.report("reordered", reordered)
        self.assertEqual(report["content_status"], "equal")
        self.assertEqual(report["order_status"], "different")
        self.assertEqual(report["status"], "different")
        self.assertEqual(report["order_difference_count"], 1)
        self.assertEqual(report["differences"][0]["type"], "reordered")
        self.assertEqual(report["differences"][0]["label"], KEY + 2)

    def test_detects_loss_merge_changed_value_and_signed_zero_change(self) -> None:
        cases = {
            "loss": [self.t_terms[0], self.t_terms[2], *self.v_terms],
            "merge": [*self.t_terms, (1, 32, self.v1, 3, 1, -0.25), self.v_terms[2]],
            "finite": [(*self.t_terms[2][:-1], 0.75), self.t_terms[0], self.t_terms[1], *self.v_terms],
            "signed_zero": [self.t_terms[0], (*self.t_terms[1][:-1], 0.0), self.t_terms[2], *self.v_terms],
        }
        for name, terms in cases.items():
            with self.subTest(case=name):
                report = self.report(name, terms)
                self.assertEqual(report["content_status"], "different")
                self.assertEqual(report["status"], "different")
                self.assertGreater(report["difference_count"], 0)
                types = Counter(item["type"] for item in report["differences"])
                self.assertIn("missing", types)
                if name in {"merge", "finite", "signed_zero"}:
                    self.assertIn("extra", types)

    def test_detects_contribution_moved_to_another_legal_position(self) -> None:
        moved = [
            *self.t_terms,
            (1, 32, self.v1, 3, 1, -0.5),
            (1, 32, self.v1, 3, 2, 0.25),
            (1, 32, self.v2, 3, 2, 1.25),
        ]
        report = self.report("moved", moved)
        self.assertEqual(report["content_status"], "different")
        self.assertGreater(report["difference_count"], 0)
        missing = [item for item in report["differences"] if item["type"] == "missing"]
        extra = [item for item in report["differences"] if item["type"] == "extra"]
        self.assertEqual({item["local_position"] for item in missing}, {4})
        self.assertEqual({item["local_position"] for item in extra}, {5})

    def test_independently_encodes_labels_and_rejects_bad_witness(self) -> None:
        # The witness stores the raw unordered T orbital pair; the checker
        # canonicalizes it independently to the same packed label.
        dataset, witness = self.make_case("raw-order", [*self.t_terms, *self.v_terms])
        report = records_check.check(dataset, [witness], keyorb=KEY)
        self.assertEqual(report["content_status"], "equal")
        # Direct monopole in V(0) must be rejected even if the old file contained it.
        bad = list(self.rows)
        bad[3] = (1, 3, 1, 32, 1, 2, 1, 2, 0, 1, bits(-0.5))
        bad[4] = (1, 3, 1, 32, 1, 2, 1, 2, 0, 2, bits(0.25))
        write_witness(witness, [(self.metadata, bad)])
        with self.assertRaisesRegex(records_check.RecordCheckError, "direct monopole"):
            records_check.check(dataset, [witness], keyorb=KEY)
        # Wrong ordinal order.
        bad = list(self.rows)
        bad[0] = (*bad[0][:9], 2, bad[0][10])
        write_witness(witness, [(self.metadata, bad)])
        with self.assertRaisesRegex(records_check.RecordCheckError, "intra-pair ordinal"):
            records_check.check(dataset, [witness], keyorb=KEY)
        # Non-finite coefficient bits.
        bad = list(self.rows)
        bad[0] = (*bad[0][:10], 0x7FF0000000000000)
        write_witness(witness, [(self.metadata, bad)])
        with self.assertRaisesRegex(records_check.RecordCheckError, "non-finite"):
            records_check.check(dataset, [witness], keyorb=KEY)
        # A witness label that conflicts with the old sparse position layout.
        metadata = dict(self.metadata, initial_position=1)
        write_witness(witness, [(metadata, self.rows)])
        with self.assertRaisesRegex(records_check.RecordCheckError, "sparse positions"):
            records_check.check(dataset, [witness], keyorb=KEY)

    def test_prefix_needs_independent_witness(self) -> None:
        dataset, full = self.make_case("prefix", [*self.t_terms, *self.v_terms])
        partial = self.root / "partial.csv"
        metadata = dict(self.metadata, retained_columns=2, initial_position=3)
        write_witness(partial, [(metadata, self.rows[3:])])
        self.assertEqual(records_check.check(dataset, [partial])["status"], "incomplete")
        report = records_check.check(dataset, [partial], full_records=[full])
        self.assertEqual(report["status"], "equal")
        self.assertEqual(report["duplicates"]["key_count"], 2)
        changed = [*self.t_terms[:2], (*self.t_terms[2][:-1], 0.75), *self.v_terms]
        write_mc2(dataset, (3,), changed)
        report = records_check.check(dataset, [partial], full_records=[full])
        self.assertEqual(report["retained_prefix_status"], "different")
        self.assertEqual(report["status"], "different")

    def test_cli_json_and_exit_codes(self) -> None:
        dataset, witness = self.make_case("cli", [*self.t_terms, *self.v_terms])
        source = dataset / "spin-angular.30"
        original = source.read_bytes()
        with redirect_stderr(io.StringIO()), self.assertRaises(SystemExit) as exc:
            records_check.main([str(dataset), str(witness), "--json", str(source)])
        self.assertEqual(exc.exception.code, 2)
        self.assertEqual(original, source.read_bytes())
        report_path = self.root / "report.json"
        with redirect_stdout(io.StringIO()):
            code = records_check.main([str(dataset), str(witness), "--keyorb", str(KEY),
                                       "--json", str(report_path)])
        self.assertEqual(code, 0)
        self.assertEqual(json.loads(report_path.read_text())["status"], "equal")
        bad_dataset = write_mc2(
            self.root / "cli-bad",
            (3,),
            [self.t_terms[0], self.t_terms[2], *self.v_terms],
        )
        with redirect_stdout(io.StringIO()):
            self.assertEqual(
                records_check.main([str(bad_dataset), str(witness), "--keyorb", str(KEY)]), 1
            )
        with self.assertRaises(SystemExit) as raised:
            records_check.main([str(bad_dataset), str(witness), "--keyorb", "3"])
        self.assertEqual(raised.exception.code, 2)


if __name__ == "__main__":
    unittest.main()
