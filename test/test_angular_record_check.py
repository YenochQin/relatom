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
except ModuleNotFoundError as exc:
    if exc.name and exc.name.split(".")[0] == "numpy":
        print("SKIP: angular record checker requires NumPy", file=sys.stderr)
        raise SystemExit(77) from exc
    raise

KEY = 215
ORBITALS = 4
RADIX2 = KEY * KEY


def v_label(a: int, b: int, c: int, d: int) -> int:
    ac = min(a, c) * KEY + max(a, c)
    bd = min(b, d) * KEY + max(b, d)
    return min(ac, bd) * RADIX2 + max(ac, bd)


def write_angular(root: Path, block_csf: tuple[int, ...], terms: list[tuple], *, kmax: int = 1) -> Path:
    from test_mcp_compare import write_sparse_master

    blocks = []
    for block, n in enumerate(block_csf, 1):
        selected = [term for term in terms if term[0] == block]
        columns = [sorted({c} | {r for _, _, _, col, r, _ in selected if col == c}) for c in range(1, n + 1)]
        pairs = [(col, row) for col, rows in enumerate(columns, 1) for row in rows]
        groups = {}
        for _, unit, label, col, row, value in selected:
            groups.setdefault((unit - 31, label), []).append((1 + pairs.index((col, row)), value))
        blocks.append({"csf_count": n, "columns": columns,
                       "groups": [(slot, label, items) for (slot, label), items in sorted(groups.items())]})
    write_sparse_master(root / "case.spin-angular", blocks, kmax=kmax, orbitals=ORBITALS)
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
        dataset = write_angular(root / "old", (3,), terms)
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
        # A witness label that conflicts with the stored sparse position layout.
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
        write_angular(dataset, (3,), changed)
        report = records_check.check(dataset, [partial], full_records=[full])
        self.assertEqual(report["retained_prefix_status"], "different")
        self.assertEqual(report["status"], "different")

    def test_cli_json_and_exit_codes(self) -> None:
        dataset, witness = self.make_case("cli", [*self.t_terms, *self.v_terms])
        source = dataset / "case.spin-angular"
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
        bad_dataset = write_angular(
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
