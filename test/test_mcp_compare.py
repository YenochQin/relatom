"""Independent binary fixtures and CLI regression tests for the MCP comparator."""

from __future__ import annotations

import argparse
import io
import json
import os
import shutil
import struct
import subprocess
import sys
import tempfile
import unittest
from contextlib import redirect_stderr, redirect_stdout
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
try:
    import spin_angular_compare as mcp
except ModuleNotFoundError as exc:
    if exc.name and exc.name.split(".")[0] == "numpy":
        print("SKIP: MCP parser tests require NumPy", file=sys.stderr)
        raise SystemExit(77) from exc
    raise

KEY = 215
T = KEY + 2
V = ((KEY + 1) * KEY + 2) * KEY + 2
# (block, unit, label, column CSF, row CSF, value)
TERMS = [
    (1, 31, T, 2, 1, 0.5),
    (1, 31, T, 2, 1, 0.25),
    (1, 31, T, 3, 2, -0.75),
    (1, 32, V, 3, 1, 0.125),
    (1, 33, V, 3, 3, -1.25),
    (2, 32, V, 1, 1, 0.375),
]


def fixture(
    root: Path,
    *,
    endian: str = "<",
    marker: int = 4,
    integer: int = 4,
    reverse: bool = False,
    split: bool = False,
    terms: list | None = None,
    omit_pair: tuple | None = None,
    bad_index: bool = False,
    bad_column: bool = False,
    bad_count: bool = False,
    bad_endpoint: bool = False,
    basis_id: bytes = b"a" * 64,
) -> None:
    root.mkdir()
    (root / "rcsf.inp").write_text("same CSFs and orbitals\n", encoding="ascii")
    terms = TERMS if terms is None else terms
    intcode = "i" if integer == 4 else "q"
    markcode = "i" if marker == 4 else "q"

    def ints(*items: int) -> bytes:
        return struct.pack(endian + intcode * len(items), *items)

    def record(payload: bytes, continuation: bool = False) -> bytes:
        parts = [payload]
        if split and continuation and len(payload) > 1:
            # Deliberately split inside a number, as the Fortran runtime may do.
            parts = [payload[:5], payload[5:]]
        out = b""
        for i, part in enumerate(parts):
            leading = -len(part) if i < len(parts) - 1 else len(part)
            trailing = -len(part) if i > 0 else len(part)
            out += (
                struct.pack(endian + markcode, leading)
                + part
                + struct.pack(endian + markcode, trailing)
            )
        return out

    def common(unit: int) -> bytes:
        return (record(b"MC2" + ints(2, 0, 1)) + record(ints(2, 4, 4, unit) + basis_id)
                + record(ints(0, 0, 0)))
    structure = (
        record(ints(0, 2, 1))
        + record(ints(3, 1))
        + record(b"   0+      1+   ")
        + common(30)
    )
    outputs = {unit: common(unit) for unit in (31, 32, 33)}
    for block, ncf in ((1, 3), (2, 1)):
        pairs, ends = [], []
        for column in range(1, ncf + 1):
            rows = list(range(1, column))
            if reverse:
                rows.reverse()
            rows.append(column)
            pairs.extend(
                (column, row) for row in rows if (block, column, row) != omit_pair
            )
            ends.append(len(pairs))
        pair_index = {pair: i for i, pair in enumerate(pairs, 1)}
        structure += record(b"MCP" + ints(block, ncf)) + record(ints(len(pairs)))
        stored_ends = list(ends)
        if bad_endpoint and block == 1:
            stored_ends[-1] += 1
        structure += record(ints(*stored_ends, *(row for _, row in pairs)), True)
        for unit in (31, 32, 33):
            selected = [
                t
                for t in terms
                if t[0] == block and t[1] == unit
            ]
            outputs[unit] += record(
                b"MCP" + ints(block, ncf, len(selected) + int(bad_count))
            )
            for label in sorted({t[2] for t in selected}):
                values = [t for t in selected if t[2] == label]
                if reverse:
                    values.reverse()
                outputs[unit] += record(ints(label, len(values)))
                payload = b""
                for _, _, _, col, row, value in values:
                    index = 0 if bad_index else pair_index[(col, row)]
                    payload += ints(1 if bad_column else col, index) + struct.pack(
                        endian + "d", value
                    )
                outputs[unit] += record(payload, True)
            outputs[unit] += record(ints(0, 0))
    (root / f"spin-angular.30").write_bytes(structure)
    for unit, content in outputs.items():
        (root / f"spin-angular.{unit}").write_bytes(content)


SPARSE_HEADER = struct.Struct("<8s10i6q32s2q d2i".replace(" ", ""))
SPARSE_BLOCK = struct.Struct("<2i2q4q4q")
SPARSE_FOOTER = struct.Struct("<2q8s")


def write_sparse_master(
    path: Path,
    blocks: list[dict],
    *,
    rank: int = 0,
    rank_count: int = 1,
    kmax: int = 1,
    order_kind: int = 0,
    capacity: int = 65536,
    generation: int = 42,
    core: int = 0,
    electrons: int = 2,
    orbitals: int = 16,
    basis: bytes = b"\xaa" * 32,
) -> None:
    """Write a valid version 1 CSF--ANG master/shard for independent tests."""
    channels = kmax + 2
    table_length = 88 * len(blocks)
    offset = 160 + table_length
    block_entries = []
    regions = []
    csf_total = 0
    for block in blocks:
        csf_count = block["csf_count"]
        csf_total += csf_count
        columns = block.get("columns", [])
        ends = [0]
        rows = []
        for column_rows in columns:
            rows.extend(column_rows)
            ends.append(len(rows))
        sparse = struct.pack(f"<{len(ends)}i", *ends)
        if rows:
            sparse += struct.pack(f"<{len(rows)}i", *rows)
        sparse += b"\x00" * (((4 * (len(ends) + len(rows)) + 7) // 8) * 8 - 4 * (len(ends) + len(rows)))
        groups = block.get("groups", [])
        channel_offsets = [0] * (channels + 1)
        group_offsets = [0]
        labels = []
        positions = []
        coefficients = []
        for slot, label, items in groups:
            channel_offsets[slot + 1:] = [value + 1 for value in channel_offsets[slot + 1:]]
            labels.append(label)
            for position, value in items:
                positions.append(position)
                coefficients.append(value)
            group_offsets.append(len(positions))
        directory = struct.pack(f"<{len(channel_offsets)}q", *channel_offsets)
        directory += struct.pack(f"<{len(group_offsets)}q", *group_offsets)
        if labels:
            directory += struct.pack(f"<{len(labels)}i", *labels)
        directory += b"\x00" * (((8 * (channels + 1) + 8 * (len(group_offsets)) + 4 * len(labels) + 7) // 8) * 8
                               - len(directory))
        data = b""
        for start in range(0, len(positions), capacity):
            chunk_positions = positions[start:start + capacity]
            chunk_coefficients = coefficients[start:start + capacity]
            m = len(chunk_positions)
            aligned = ((4 * m + 7) // 8) * 8
            data += struct.pack(f"<{m}i", *chunk_positions)
            data += b"\x00" * (aligned - 4 * m)
            data += struct.pack(f"<{m}d", *chunk_coefficients)
        sparse_offset = offset
        directory_offset = sparse_offset + len(sparse)
        data_offset = directory_offset + len(directory)
        block_end = data_offset + len(data)
        block_entries.append(SPARSE_BLOCK.pack(
            block.get("two_j", 0), block.get("parity", 1), csf_count, block.get("cutoff", 0),
            len(columns), len(rows), len(groups), len(positions),
            sparse_offset, directory_offset, data_offset, block_end,
        ))
        regions.append((sparse, directory, data))
        offset = block_end
    footer_start = offset
    file_size = footer_start + 24
    header = SPARSE_HEADER.pack(
        b"CSF--ANG", 1, 0x01020304, 160, 88, capacity, order_kind, rank, rank_count, KEY, kmax,
        generation, len(blocks), csf_total, orbitals, electrons, core, basis, 160, footer_start,
        1.0e-10, 0, 1,
    )
    payload = header + b"".join(block_entries)
    for sparse, directory, data in regions:
        payload += sparse + directory + data
    payload += SPARSE_FOOTER.pack(file_size, generation, b"ANG-DONE")
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_bytes(payload)


class MCPTests(unittest.TestCase):
    def setUp(self) -> None:
        self.temp = tempfile.TemporaryDirectory()
        self.addCleanup(self.temp.cleanup)
        self.root = Path(self.temp.name)
        self.left, self.right = self.root / "reference", self.root / "candidate"
        fixture(self.left)

    def run_cli(self, *args: str) -> tuple[int, str, str]:
        out, err = io.StringIO(), io.StringIO()
        with redirect_stdout(out), redirect_stderr(err):
            code = mcp.main(list(args))
        return code, out.getvalue(), err.getvalue()

    def compare(self, **kwargs) -> dict:
        return mcp.compare(mcp.Dataset(self.left), mcp.Dataset(self.right), **kwargs)

    def test_formats_and_permutation(self) -> None:
        for endian in ("<", ">"):
            for marker in (4, 8):
                for integer in (4, 8):
                    with self.subTest(endian=endian, marker=marker, integer=integer):
                        fixture(
                            self.right,
                            endian=endian,
                            marker=marker,
                            integer=integer,
                            reverse=True,
                            split=True,
                        )
                        report = self.compare()
                        self.assertEqual(report["status"], "equal")
                        self.assertEqual(
                            sum(s["compared"] for s in report["channels"]), len(TERMS)
                        )
                        shutil.rmtree(self.right)

    def test_retired_files_are_ignored(self) -> None:
        for channel in list(self.left.glob("spin-angular.*")):
            for stem in ("mcp", "triplet.mcp", "triplet.spin-angular"):
                shutil.copyfile(channel, self.left / (stem + channel.suffix))
            channel.unlink()
        (self.left / "000").mkdir()
        (self.left / "000/triplet.mpi.mcpidx").write_bytes(b"retired")
        with self.assertRaisesRegex(mcp.SpinAngularError, "no spin-angular structure"):
            mcp.Dataset(self.left)

    def test_difference_location_and_tolerance(self) -> None:
        terms = list(TERMS)
        terms[3] = (*terms[3][:-1], terms[3][-1] + 1e-9)
        fixture(self.right, terms=terms)
        report = self.compare()
        self.assertEqual(report["difference_count"], 1)
        d = report["differences"][0]
        self.assertEqual(
            (d["unit"], d["block"], d["column_csf"], d["row_csf"]), (32, 1, 3, 1)
        )
        self.assertEqual(d["orbitals"], (1, 2, 1, 2))
        self.assertEqual(self.compare(atol=2e-9)["status"], "equal")
        self.assertEqual(self.compare(rtol=2e-8)["status"], "equal")
        self.assertEqual(self.compare(max_diffs=0)["differences"], [])

    def test_duplicate_multiset_and_optional_sum(self) -> None:
        fixture(self.right, terms=[(1, 31, T, 2, 1, 0.75), *TERMS[2:]])
        self.assertEqual(self.compare()["status"], "different")
        self.assertEqual(self.compare(sum_duplicates=True)["status"], "equal")

    def test_missing_group_and_empty_channel(self) -> None:
        fixture(self.right, terms=[t for t in TERMS if t[1] != 31])
        report = self.compare()
        self.assertEqual(report["status"], "different")
        self.assertEqual(report["channels"][0]["missing"], 3)

    def test_missing_contribution(self) -> None:
        fixture(self.right, terms=TERMS[1:])
        self.assertEqual(self.compare()["channels"][0]["missing"], 1)

    def test_structure_difference_even_without_coefficients(self) -> None:
        fixture(self.right, omit_pair=(1, 2, 1), terms=[t for t in TERMS if t[1] != 31])
        self.assertTrue(
            any(d["type"] == "sparse_structure" for d in self.compare()["differences"])
        )

    def test_bad_indices_counts_endpoints_and_values(self) -> None:
        cases = [
            {"bad_index": True},
            {"bad_column": True},
            {"bad_count": True},
            {"bad_endpoint": True},
        ]
        cases += [
            {"terms": [(*TERMS[0][:-1], value), *TERMS[1:]]}
            for value in (float("nan"), float("inf"))
        ]
        for kwargs in cases:
            with self.subTest(kwargs=kwargs):
                fixture(self.right, **kwargs)
                with self.assertRaises(mcp.SpinAngularError):
                    mcp.inspect(mcp.Dataset(self.right), KEY)
                shutil.rmtree(self.right)

    def test_truncation_and_trailing_bytes(self) -> None:
        fixture(self.right)
        for unit in range(30, 34):
            path = self.right / f"spin-angular.{unit}"
            original = path.read_bytes()
            for bad in (original[:-1], original + b"extra"):
                path.write_bytes(bad)
                with self.assertRaises(mcp.SpinAngularError):
                    mcp.inspect(mcp.Dataset(self.right), KEY)
            path.write_bytes(original)

    def test_continuation_sign_corruption(self) -> None:
        path = self.left / "spin-angular.31"
        data = bytearray(path.read_bytes())
        struct.pack_into("<i", data, 19, -15)
        path.write_bytes(data)
        with self.assertRaises(mcp.SpinAngularError):
            mcp.inspect(mcp.Dataset(self.left), KEY)

    def test_file_completeness(self) -> None:
        fixture(self.right)
        (self.right / "spin-angular.33").unlink()
        with self.assertRaisesRegex(mcp.SpinAngularError, "file set"):
            mcp.Dataset(self.right)

    def test_extra_and_mixed_files(self) -> None:
        fixture(self.right)
        (self.right / "spin-angular.34").write_bytes(b"unused higher multipole")
        self.assertEqual(self.compare()["status"], "equal")
        (self.right / "mpi_000.spin-angular-index").write_bytes(b"mixed")
        with self.assertRaisesRegex(mcp.SpinAngularError, "mixed"):
            mcp.Dataset(self.right)

    def test_retired_header_is_rejected(self) -> None:
        path = self.left / "spin-angular.30"
        path.write_bytes(path.read_bytes().replace(b"MC2", b"MCP", 1))
        with self.assertRaisesRegex(mcp.SpinAngularError, "MC2"):
            mcp.Dataset(self.left)

    def test_stored_serial_basis_identity(self) -> None:
        fixture(self.right, basis_id=b"a" * 64, endian=">", integer=8, marker=8)
        self.assertEqual(self.compare()["status"], "equal")
        other = self.root / "other"
        fixture(other, basis_id=b"b" * 64)
        self.assertEqual(self.run_cli("compare", str(self.right), str(other))[0], 2)
        (self.right / "rcsf.inp").unlink()
        code, out, _ = self.run_cli("compare", str(self.right), str(self.right))
        self.assertEqual(code, 0)
        self.assertEqual(json.loads(out)["csf_identity"]["sha256"], "a" * 64)
        (other / "spin-angular.32").write_bytes((self.right / "spin-angular.32").read_bytes())
        self.assertEqual(self.run_cli("inspect", str(other))[0], 2)

    def test_cli_reports_and_dump(self) -> None:
        fixture(self.right, terms=TERMS[:-1])
        report = self.root / "report.json"
        self.assertEqual(
            self.run_cli(
                "compare", str(self.left), str(self.right), "--json", str(report)
            )[0],
            1,
        )
        self.assertEqual(json.loads(report.read_text())["status"], "different")
        code, out, _ = self.run_cli(
            "dump", str(self.left), "--unit", "31", "--limit", "1"
        )
        self.assertEqual(code, 0)
        self.assertEqual(len(out.splitlines()), 1)
        self.assertEqual(json.loads(out)["coefficient"], 0.5)
        self.assertEqual(
            self.run_cli(
                "inspect", str(self.left), "--json", str(self.left / "spin-angular.31")
            )[0],
            2,
        )
        self.assertEqual(self.run_cli("inspect", str(self.left), "--keyorb", "2")[0], 2)

    def test_metadata_mismatch(self) -> None:
        fixture(self.right)
        for path in self.right.glob("spin-angular.*"):
            data = path.read_bytes().replace(
                struct.pack("<iii", 2, 4, 4), struct.pack("<iii", 3, 4, 4), 1
            )
            path.write_bytes(data)
        self.assertEqual(self.compare()["differences"][0]["type"], "metadata")
        path = self.right / "spin-angular.33"
        path.write_bytes(path.read_bytes()[:-1])
        with self.assertRaises(mcp.SpinAngularError):
            self.compare()

    def test_tolerance_validation(self) -> None:
        for value in ("nan", "inf", "-1"):
            with self.assertRaises(argparse.ArgumentTypeError):
                mcp.nonnegative(value)

    def test_extreme_finite_coefficients(self) -> None:
        fixture(self.right, terms=[(*t[:-1], -1e308) for t in TERMS])
        shutil.rmtree(self.left)
        fixture(self.left, terms=[(*t[:-1], 1e308) for t in TERMS])
        report = self.compare()
        self.assertEqual(report["difference_count"], len(TERMS))
        self.assertEqual(report["channels"][0]["max_rel_error"], 2.0)
        self.assertIsInstance(report["channels"][0]["max_abs_error"], str)
        self.assertEqual(self.compare(rtol=2)["status"], "equal")
        json.dumps(report, allow_nan=False)

    def test_sparse_master_explicit_and_ambiguity(self) -> None:
        directory = self.root / "sparse-states"
        block = {"csf_count": 2, "columns": [[1], [1, 2]],
                 "groups": [(0, T, [(2, 0.5)])]}
        write_sparse_master(directory / "state-a.spin-angular", [block])
        write_sparse_master(directory / "state-b.spin-angular", [block])
        with self.assertRaisesRegex(mcp.SpinAngularError, "multiple serial"):
            mcp.Dataset(directory)
        dataset = mcp.Dataset(directory / "state-a.spin-angular")
        self.assertEqual(dataset.format, "sparse")
        self.assertEqual(mcp.inspect(dataset, KEY)["status"], "valid")
        explicit_old = mcp.Dataset(self.left / "spin-angular.30")
        self.assertEqual(mcp.compare(explicit_old, mcp.Dataset(self.left))["status"], "equal")
        mixed = self.root / "mixed-states"
        mixed.mkdir()
        shutil.copytree(self.left, mixed / "old")
        write_sparse_master(mixed / "state.spin-angular", [block])
        (mixed / "spin-angular.30").write_bytes((self.left / "spin-angular.30").read_bytes())
        with self.assertRaisesRegex(mcp.SpinAngularError, "mixed"):
            mcp.Dataset(mixed)

    def test_sparse_compare_order_and_physical(self) -> None:
        block = {"csf_count": 2, "columns": [[1], [1, 2]],
                 "groups": [(0, T, [(2, 0.5), (2, 0.25)])]}
        reference = self.root / "sparse-reference.spin-angular"
        candidate = self.root / "sparse-candidate.spin-angular"
        write_sparse_master(reference, [block])
        write_sparse_master(candidate, [{"csf_count": 2, "columns": [[1], [1, 2]],
                                         "groups": [(0, T, [(2, 0.25), (2, 0.5)])]}])
        left, right = mcp.Dataset(reference), mcp.Dataset(candidate)
        report = mcp.compare(left, right)
        self.assertEqual(report["physical_status"], "equal")
        self.assertEqual(report["status"], "equal")
        self.assertEqual(report["order_status"], "different")
        self.assertEqual(report["order"]["difference_count"], 2)
        self.assertEqual(report["order"]["shards"][0]["rank"], 0)
        self.assertEqual(report["order"]["differences"][0]["record_index"], 1)
        self.assertEqual(report["difference_count"], 0)
        code, out, _ = self.run_cli("compare", str(reference), str(candidate))
        self.assertEqual(code, 1)
        cli_report = json.loads(out)
        self.assertEqual(cli_report["physical_status"], "equal")
        self.assertEqual(cli_report["order_status"], "different")

    def test_new_format_matches_old_fixture(self) -> None:
        # Build the same logical records as the old MC2 fixture in TERMS.
        block1 = {"csf_count": 3, "columns": [[1], [1, 2], [1, 2, 3]],
                  "groups": [
                      (0, T, [(2, 0.5), (2, 0.25), (5, -0.75)]),
                      (1, V, [(4, 0.125)]),
                      (2, V, [(6, -1.25)]),
                  ]}
        block2 = {"csf_count": 1, "two_j": 2, "parity": 1,
                  "columns": [[1]], "groups": [(1, V, [(1, 0.375)])]}
        path = self.root / "new.spin-angular"
        write_sparse_master(path, [block1, block2], core=0, orbitals=4,
                            electrons=2, kmax=1, basis=b"\xaa" * 32)
        # Old fixture uses block label "1+" for the second block.
        blocks_old = mcp.Dataset(self.left)
        new = mcp.Dataset(path)
        self.assertEqual(blocks_old.ids, ("0+", "1+"))
        self.assertEqual(new.ids, blocks_old.ids)
        report = mcp.compare(blocks_old, new)
        self.assertEqual(report["physical_status"], "equal", report)
        self.assertEqual(report["order_status"], "equal", report)
        self.assertEqual(report["order"]["shards"][0]["compared"], len(TERMS))

    def test_sparse_export_edges(self) -> None:
        path = self.root / "export.spin-angular"
        # Channels 31 (T) and 33 (V1) are empty; V0 has duplicates and signed zero.
        block = {"csf_count": 3, "columns": [[1], [1, 2], [1, 2, 3]],
                 "groups": [(1, V, [(4, -0.0), (4, 0.5), (2, -0.25)])]}
        write_sparse_master(path, [block], order_kind=0, capacity=2)
        dataset = mcp.Dataset(path)
        events = list(dataset.ordered_events(KEY))
        self.assertEqual([payload["kind"] for event, _, payload in events if event != "record"],
                         ["block", "channel", "channel", "channel"])
        channels = [payload["channel"] for event, _, payload in events if event == "channel"]
        self.assertEqual(channels, [31, 32, 33])
        block_marker = next(payload for event, _, payload in events if event == "block")
        self.assertEqual(block_marker["column_ends"], [0, 1, 3, 6])
        self.assertEqual(block_marker["rows"], [1, 1, 2, 1, 2, 3, ] if False else [1, 1, 2, 1, 2, 3])
        records = [payload for event, _, payload in events if event == "record"]
        self.assertEqual([r.group_ordinal for r in records], [1, 2, 3])
        self.assertEqual(records[0].coefficient_bits, 0x8000000000000000)
        self.assertEqual(records[0].local_position, 4)
        self.assertEqual(records[2].group_ordinal, 3)
        code, out, _ = self.run_cli("export", str(path), "--records-only",
                                    "--start", "1", "--limit", "1")
        self.assertEqual(code, 0)
        lines = [json.loads(line) for line in out.splitlines()]
        self.assertEqual(len(lines), 1)
        self.assertEqual(lines[0]["group_ordinal"], 2)
        self.assertEqual(lines[0]["coefficient_bits"], "3fe0000000000000")
        self.assertEqual(self.run_cli("export", str(path), "--unit", "33",
                                      "--records-only")[0], 0)
        empty_dir = self.root / "empty-rank"
        write_sparse_master(empty_dir / "mpi_000.spin-angular",
                            [{"csf_count": 1, "columns": [[1]]}], rank=0, rank_count=2)
        write_sparse_master(empty_dir / "mpi_001.spin-angular",
                            [{"csf_count": 1, "columns": []}], rank=1, rank_count=2)
        empty_events = list(mcp.Dataset(empty_dir).ordered_events(KEY))
        empty_marker = next(payload for event, rank, payload in empty_events
                            if event == "block" and rank == 1)
        self.assertEqual(empty_marker["column_ends"], [0])
        self.assertEqual(empty_marker["rows"], [])
        self.assertEqual(sum(1 for event, rank, _ in empty_events
                             if event == "channel" and rank == 1), 3)
        self.assertEqual(self.run_cli("export", str(self.left), "--records-only")[0], 0)
        code, out, _ = self.run_cli("export", str(self.left), "--records-only")
        self.assertEqual(code, 0)
        exported = [json.loads(line) for line in out.splitlines()]
        self.assertEqual(len(exported), len(TERMS))
        first = next(r for r in exported if (r["block"], r["channel"], r["label"],
                                             r["column_csf"], r["row_csf"]) == (1, 31, T, 2, 1))
        self.assertEqual(first["local_position"], 2)
        self.assertEqual(first["group_ordinal"], 1)
        self.assertEqual(first["coefficient_bits"], "3fe0000000000000")

    def test_rank_map_dispersed_sparse_shards(self) -> None:
        rank0 = {"csf_count": 3, "columns": [[1], [1, 2, 3]],
                 "groups": [(0, T, [(2, 0.5)])]}
        rank1 = {"csf_count": 3, "columns": [[1, 2]],
                 "groups": [(0, T, [(1, -0.25)])]}
        disk0, disk1 = self.root / "disk0", self.root / "disk1"
        write_sparse_master(disk0 / "mpi_000.spin-angular", [rank0], rank=0, rank_count=2)
        write_sparse_master(disk1 / "mpi_001.spin-angular", [rank1], rank=1, rank_count=2)
        mapping = self.root / "ranks.json"
        mapping.write_text(json.dumps({
            "0": "disk0/mpi_000.spin-angular",
            "1": "disk1/mpi_001.spin-angular",
        }))
        original = mapping.read_bytes()
        self.assertEqual(self.run_cli("inspect", str(mapping), "--json", str(mapping))[0], 2)
        self.assertEqual(mapping.read_bytes(), original)
        mapped = mcp.Dataset(self.root, mcp.parse_rank_map(mapping))
        self.assertEqual(mapped.format, "sparse-mpi")
        root = self.root / "flat"
        root.mkdir()
        shutil.copyfile(disk0 / "mpi_000.spin-angular", root / "mpi_000.spin-angular")
        shutil.copyfile(disk1 / "mpi_001.spin-angular", root / "mpi_001.spin-angular")
        flat = mcp.Dataset(root)
        report = mcp.compare(mapped, flat)
        self.assertEqual(report["physical_status"], "equal", report)
        self.assertEqual(report["order_status"], "equal", report)
        self.assertEqual(len(report["order"]["shards"]), 2)
        # per-shard order difference on rank 1 only
        changed_root = self.root / "flat-order"
        changed_root.mkdir()
        shutil.copyfile(disk0 / "mpi_000.spin-angular", changed_root / "mpi_000.spin-angular")
        rank1_changed = {"csf_count": 3, "columns": [[1, 2]],
                         "groups": [(0, T, [(1, 0.25)])]}
        write_sparse_master(changed_root / "mpi_001.spin-angular", [rank1_changed],
                            rank=1, rank_count=2)
        order_report = mcp.compare(flat, mcp.Dataset(changed_root))
        self.assertEqual(order_report["physical_status"], "different")
        self.assertEqual(order_report["order_status"], "different")
        self.assertEqual([s["status"] for s in order_report["order"]["shards"]],
                         ["equal", "different"])
        bad = self.root / "bad-ranks.json"
        bad.write_text(json.dumps({"0": "disk0/mpi_000.spin-angular",
                                   "2": "disk1/mpi_001.spin-angular"}))
        with self.assertRaisesRegex(mcp.SpinAngularError, "contiguous"):
            mcp.parse_rank_map(bad)

    def test_fortran_generated_records(self) -> None:
        compiler = shutil.which(os.environ.get("FC") or "gfortran")
        if compiler is None:
            self.skipTest("GNU Fortran unavailable")
        source = self.root / "writer.f90"
        source.write_text(
            """program writer
  implicit none
  integer :: u
  character(2) :: suffix
  do u=30,33
    write(suffix,'(i2)') u
    open(u,file='spin-angular.'//suffix,form='unformatted',status='replace')
    if(u==30) then
      write(u) 0,1,1
      write(u) 2
      write(u) '   0+   '
    endif
    write(u) 'MC2',1,0,1
    write(u) 2,2,2,u,repeat('a',64)
    write(u) .false.,0,.false.
    if(u==30) then
      write(u) 'MCP',1,2
      write(u) 3
      write(u) 1,3,1,1,2
    else if(u==31) then
      write(u) 'MCP',1,2,1
      write(u) 217,1
      write(u) 2,2,0.5d0
      write(u) 0,0
    else
      write(u) 'MCP',1,2,0
      write(u) 0,0
    endif
    close(u)
  enddo
end program
""",
            encoding="ascii",
        )
        # GNU runtime creates real chained subrecords for the 20-byte payload.
        subprocess.run(
            [
                compiler,
                "-std=f2018",
                "-fmax-subrecord-length=16",
                str(source),
                "-o",
                str(self.root / "writer"),
            ],
            check=True,
            capture_output=True,
        )
        self.right.mkdir()
        subprocess.run(
            [str(self.root / "writer")], cwd=self.right, check=True, capture_output=True
        )
        dataset = mcp.Dataset(self.right)
        groups = list(dataset.groups(31, KEY))
        self.assertEqual(groups[0][3].tolist(), [0.5])
        self.assertEqual(groups[0][2].tolist(), [7])
        self.assertEqual(mcp.inspect(dataset, KEY)["status"], "valid")


if __name__ == "__main__":
    unittest.main()
