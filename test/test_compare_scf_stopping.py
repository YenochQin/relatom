"""Synthetic fixed history with a missing probe, extra update and late excursion."""

from __future__ import annotations

import csv
import sys
import tempfile
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
import compare_scf_stopping as scf


def save(path: Path, rows: list[scf.Record]) -> None:
    with path.open("w", newline="", encoding="utf-8") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


class StoppingTests(unittest.TestCase):
    def setUp(self) -> None:
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.folder = Path(tmp.name)
        self.log = self.folder / "fixed.log"
        self.limits = scf.Limits(0.5, 0.25)
        lines: list[str] = []
        trajectory: list[scf.Record] = []
        roots: list[scf.Record] = []
        quality: list[scf.Record] = []
        for k in range(7):
            measured = k not in (0, 3)
            passed = k >= 4
            energy = "first" if k <= 1 else "passed"
            error = 0.125 if passed else 1
            orbital = "T" if passed else "F"
            streak = max(k - 3, 0)
            trajectory.append(
                {
                    "iter": k,
                    "roots_ok": True,
                    "energy": energy,
                    "orbital": orbital,
                    "joint": orbital,
                    "streak": streak,
                    "accepted_l2": 0.5,
                    "sc_error": error,
                    "tolerance": 0.125,
                    "quality_complete": True if measured else "unavailable",
                    "fixed_point": 0.25 if measured else None,
                    "future_energy_Eh": int(k < 6),
                    "future_gap_cm": scf.CM_PER_EH if k < 6 else 0,
                    **dict.fromkeys(scf.ENDPOINT, 0.0),
                }
            )
            if k:
                lines += [
                    f"SCF update iter={k} update=1 index=7 extra=F",
                    "SCF mix index=7 applied=F",
                ]
                if k == 3:
                    lines += [
                        "SCF update iter=3 update=2 index=7 extra=T",
                        "SCF mix index=7 applied=T",
                    ]
                lines.append(f"SCF accepted iter={k} index=7 l2=0.5 sc_error={error}")
            for j in (1, 2):
                e = -10 + j + int(k == 5 and j == 2)
                r = 0.5 if k == 4 and j == 2 else 0.125
                lines += [
                    f"SCF level iter={k} block=1 root={j} energy={e}",
                    f"SCF residual iter={k} block=1 root={j} residual={r} norm=2",
                ]
                roots.append(
                    {
                        "iter": k,
                        "block": 1,
                        "root": j,
                        "energy": e,
                        "stable": True,
                        "adjacent": True,
                    }
                )
                if measured:
                    quality.append(
                        {
                            "sweep": k,
                            "order": "forward",
                            "record": "root",
                            "iter": k,
                            "block": 1,
                            "root": j,
                            "energy": e,
                            "residual": r,
                            "norm": 2,
                            "rayleigh_residual": r,
                            "delta_mu": 0,
                            "index": None,
                            "eta": None,
                        }
                    )
            if measured:
                quality.append(
                    {
                        "sweep": k,
                        "order": "forward",
                        "record": "fixed_point",
                        "index": 7,
                        "eta": 0.25,
                    }
                )
            if k:
                lines.append(
                    f"SCF decision iter={k} mode=fixed energy={energy} orbital={orbital} "
                    f"joint={orbital} streak={streak} action={3 if k == 6 else 0}"
                )
        lines.append("SCF stop reason=fixed iteration=6")
        self.log.write_text("\n".join(lines), encoding="utf-8")
        quality.append(
            {
                "sweep": 3,
                "order": "reverse",
                "record": "fixed_point",
                "index": 7,
                "eta": 0,
            }
        )
        save(self.folder / "trajectory.csv", trajectory)
        save(self.folder / "roots.csv", roots)
        save(self.folder / "quality.csv", quality)

    def replace(self, before: str, after: str) -> None:
        text = self.log.read_text()
        self.assertIn(before, text)
        self.log.write_text(text.replace(before, after, 1))

    def test_sparse_probe_extra_mix_and_drift(self) -> None:
        summary, sweeps, details = scf.compare(self.folder, self.log, self.limits)
        self.assertEqual([r["first_pair"] for r in summary], [5, 3, 5, 5, 5, 5, 5, 5])
        self.assertEqual(sweeps[2]["guarded"], "mixed")
        self.assertEqual(sweeps[2]["eta"], "missing_eta")
        self.assertEqual(summary[1]["future_gap_cm"], scf.CM_PER_EH)
        self.assertEqual(summary[1]["pair_residual_Eh"], 0.0625)
        self.assertEqual(details[7]["d_over_gap"], 0.25)
        self.assertEqual(details[7]["d2_over_gap_Eh"], 0.0625)
        self.assertIsNone(details[5]["d_over_gap"])

    def test_absolute_residual_and_budget_end(self) -> None:
        summary, _, _ = scf.compare(
            self.folder, self.log, scf.Limits(0.5, 0.25, 0.0625)
        )
        self.assertEqual([r["first_pair"] for r in summary[:4]], [5, 3, 6, 6])
        self.assertEqual(summary[1]["later_failures"], 1)
        self.assertEqual(summary[2]["future_sweeps"], 0)
        self.assertIsNone(summary[2]["future_gap_cm"])

    def test_missing_mix_is_not_off(self) -> None:
        self.replace("SCF mix index=7 applied=T", "")
        summary, sweeps, _ = scf.compare(self.folder, self.log, self.limits)
        self.assertEqual(sweeps[2]["guarded"], "missing_mix")
        self.assertEqual(summary[1]["first_pair"], 3)
        self.assertEqual(summary[2]["first_pair"], 5)
        self.assertEqual(summary[2]["adjacent_pairs"], 2)

    def test_persistent_mixing_and_identity(self) -> None:
        s = scf.Sweep(mixed=[True])
        t = {
            "energy": "passed",
            "roots_ok": "True",
            "accepted_l2": "0",
            "sc_error": "0",
            "tolerance": "1",
        }
        status = scf.decisions(s, t, self.limits, 0, 0)
        self.assertEqual(status["eta"], "pass")
        records: list[scf.Record] = [{**status} for _ in range(4)]
        self.assertIsNone(scf.summarize(records, "guarded", False)["first_pair"])
        t["roots_ok"] = "False"
        status = scf.decisions(s, t, self.limits, 0, 0)
        self.assertEqual(status["joint2"], "pass")
        self.assertEqual(status["accepted"], "identity")

    def test_drift_is_checked_against_intermediate_sweeps(self) -> None:
        path = self.folder / "trajectory.csv"
        data = scf.rows(path)
        data[3]["future_gap_cm"] = "0"
        save(path, [{**r} for r in data])
        with self.assertRaisesRegex(ValueError, "interval drift"):
            scf.compare(self.folder, self.log, self.limits)

    def test_reject_duplicate_update_mismatch_and_truncation(self) -> None:
        original = self.log.read_text()
        for before, after in [
            ("mix index=7 applied=T", "mix index=8 applied=T"),
            (
                "mix index=7 applied=T",
                "mix index=7 applied=T\nSCF mix index=7 applied=T",
            ),
            ("update=2", "update=1"),
            ("iter=2 mode=fixed", "iter=1 mode=fixed"),
            (
                "iter=4 block=1 root=1 residual=0.125",
                "iter=4 block=1 root=1 residual=0.5",
            ),
            ("residual=0.125", "residual=NaN"),
            ("SCF stop reason=fixed iteration=6", ""),
        ]:
            with self.subTest(after=after):
                self.log.write_text(original)
                self.replace(before, after)
                with self.assertRaises(ValueError):
                    scf.compare(self.folder, self.log, self.limits)


if __name__ == "__main__":
    unittest.main()
