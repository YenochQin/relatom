"""Small EOL streams for production-only scoring; no MPI or solver invocation."""

from __future__ import annotations

import csv
import json
import math
import sys
import tempfile
import unittest
from pathlib import Path
from struct import pack

try:
    import numpy as np
except ImportError:
    sys.exit(77)

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
from compare_scf_replay import compare, outcomes, read_case
from mixing_stream import Block, write_stream
from native_fixture import write_radial_stream
from scf_orbital_metrics import group_change, nodes
from scf_snapshot_data import read_context, sha
from scf_stop_screen import screens


def fixture(root: Path) -> Path:
    work = root / "test"
    folder = work / "snapshots"
    folder.mkdir(parents=True)
    descriptor = work / "test_desc.parquet"
    descriptor.write_bytes(b"synthetic")
    (work / "case.json").write_text(
        json.dumps({"sweeps": 4, "node_cutoff": 0.05, "damping": "fixed=0.90"})
    )
    (work / "COMPLETE").touch()
    (root / "COMPLETE").touch()
    lines = []
    for k in range(5):
        stem = folder / f"sweep-{k}"
        # Non-contiguous target number. A radial excursion returns before the terminal snapshot.
        shift = 1e-7 if k == 3 else 0.0
        write_stream(
            stem.with_suffix(".mix"),
            4,
            2,
            [Block(0, 1, 2, [2], [-2.0], pack("<2d", 0.0, 1.0))],
            descriptor,
        )
        write_radial_stream(
            stem.with_suffix(".wfn"),
            [0.0, 1.0, 2.0, 3.0],
            [
                (1, -1, 2.0, 1.0, [0.0, 1.0, 1.0, shift], [0.0] * 4),
                (2, -1, 1.0, 1.0, [0.0, 1.0, -1.0, 0.0], [0.0] * 4),
            ],
        )
        ctx = stem.with_suffix(".context")
        data = [
            f"RELATOM-EOL-1 {k}",
            sha(stem.with_suffix(".wfn")),
            sha(stem.with_suffix(".mix")),
            sha(descriptor) + " F 0 2 1 4 1",
            "smooth fixed=0.90 1 fixed F T",
            "4 137 1e-8 1 1 0",
            "0",
            "0 1 0",
            "1 1 -1",
            "2 1 -2",
            "3 1 -3",
            "1 -1 2 F F",
            "2 -1 1 F F",
            "1 2 -1",
            "0",
            "1 2",
            "1 2",
            "1",
            "-2",
            "0",
        ]
        ctx.write_text("\n".join(data) + "\n")
        stem.with_suffix(".ready").write_text(sha(ctx) + "\n")
        if k:
            for j, i in enumerate([2, 1, 2], 1):
                key = f"iter={k} update={j} index={i}"
                lines.append(f"SCF update {key} extra={'T' if j == 3 else 'F'}")
                if j == 3:
                    lines.append(f"SCF raw {key} attempt=1 method=1")
                lines.extend(
                    [
                        f"SCF raw {key} attempt={2 if j == 3 else 1} method={2 if j == 3 else 1}",
                        f"SCF damping {key} weight=0.90",
                        f"SCF trial iter={k} index={i} method={2 if j == 3 else 1} damping=0.90 normalized_l2=1e-7 projected_l2=1e-8",
                        f"SCF mix index={i} applied=T threshold=1e-10",
                    ]
                )
            for i in (1, 2):
                lines.append(f"SCF accepted iter={k} index={i} l2=1e-8 sc_error=2e-7")
                for j in range(1, i + 1):
                    lines.append(
                        f"SCF gram iter={k} stage=orthogonalized i={i} j={j} production={int(i == j)}"
                    )
        lines.extend(
            [
                f"SCF level iter={k} block=1 root=2 energy=-2",
                f"SCF residual iter={k} block=1 root=2 residual=1e-14 norm=1",
            ]
        )
        if k:
            lines.append(
                f"SCF decision iter={k} mode=fixed energy=passed orbital=F action={3 if k == 4 else 0}"
            )
    lines.append("SCF stop reason=fixed iteration=4")
    (work / "stdout.log").write_text("\n".join(lines) + "\n")
    return work


class ReplayTests(unittest.TestCase):
    def test_phase_context(self) -> None:
        with tempfile.TemporaryDirectory() as d:
            stem = fixture(Path(d)) / "snapshots" / "sweep-0"
            original = read_context(stem, 0).layout
            ctx = stem.with_suffix(".context")
            ctx.write_text(ctx.read_text().replace("fixed F T", "fixed F T overlap"))
            stem.with_suffix(".ready").write_text(sha(ctx) + "\n")
            self.assertEqual(read_context(stem, 0).layout.policy[-1], "overlap")
            with self.assertRaisesRegex(ValueError, "changed controls"):
                read_context(stem, 0, original)

    def test_events_and_missing_replay(self) -> None:
        with tempfile.TemporaryDirectory() as d:
            root = Path(d)
            work = fixture(root)
            case = read_case(root, None, "test", 0.05)
            self.assertEqual(case.layout.order, (2, 1))
            self.assertEqual(len(case.updates), 12)
            self.assertEqual(case.updates[2]["attempt_path"], "1 2")
            self.assertTrue(case.updates[2]["extra"])
            self.assertTrue(all(x.valid for x in case.history))
            self.assertEqual(case.layout.roots, ((1, 2),))
            self.assertEqual(len(case.groups), 4)
            future = outcomes(case)
            self.assertGreater(future[2]["future_radial"], 0)
            self.assertEqual(future[2]["end_radial"], 0)
            compare(root, None, root / "report")
            with (root / "report/decisions.csv").open() as f:
                rows = list(csv.DictReader(f))
            self.assertEqual(
                {x["status"] for x in rows if x["name"] == "A_gap_root"}, {"within"}
            )
            self.assertEqual(
                {x["status"] for x in rows if x["name"] == "A_gap_root_last"},
                {"missing_eta"},
            )
            self.assertEqual({x["probe_count"] for x in rows}, {"0"})
            (work / "snapshots/sweep-2.ready").write_text("mismatched")
            with self.assertRaisesRegex(ValueError, "marker"):
                read_case(root, None, "test", 0.05)

    def test_nodes_and_rotation(self) -> None:
        self.assertEqual(nodes(np.array([0, 1, -0.03, 1, -1]), 0.05), (1, 1))
        self.assertEqual(nodes(np.array([0, 1, -0.03, 1, -1]), 0.01), (3, 1))
        q = np.eye(3)[:, :2]
        self.assertEqual(group_change(q, -q), (0.0, 0.0))
        sub, rot = group_change(q, q @ np.array([[0.8, -0.6], [0.6, 0.8]]))
        self.assertLess(sub, 1e-14)
        self.assertAlmostEqual(rot, math.sqrt(0.8))
        x = q.copy()
        x[2, 0] = 1e-12
        self.assertAlmostEqual(group_change(q, x)[0], 1e-12, places=20)
        with self.assertRaises(ValueError):
            group_change(q, q * 0.0)

    def test_two_stage_components(self) -> None:
        pairs = [x for x in screens() if x.probe in ("last", "both")]
        self.assertEqual(len(pairs), 14)
        self.assertTrue(
            all(x.root_step and x.accepted and x.gap_factor == 1 for x in pairs)
        )
        self.assertFalse(
            any(
                x.root_step for x in screens(legacy=True) if x.probe in ("last", "both")
            )
        )


if __name__ == "__main__":
    unittest.main()
