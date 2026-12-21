"""Synthetic spinors and root histories only."""

import sys
import tempfile
import unittest
from pathlib import Path

try:
    import numpy as np
except ImportError:
    sys.exit(77)

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
from scf_constraint_screen import CM_PER_EH, constrained, first_pair, followup, records


class ConstraintScreen(unittest.TestCase):
    def setUp(self) -> None:
        self.grid = np.arange(7, dtype=float)
        self.old = np.zeros((7, 2))
        self.old[2, 0] = 1
        self.partner = np.zeros_like(self.old)
        self.partner[3, 1] = 1

    def test_scale_phase_frozen(self) -> None:
        d, l2, coef = constrained(
            self.old, -2 * self.old + 0.4 * self.partner, [self.partner], self.grid
        )
        np.testing.assert_array_equal(d, 0)
        self.assertEqual(l2, 0)
        self.assertAlmostEqual(coef[0], 0.4)
        self.assertGreater(
            constrained(self.old, self.old + 0.4 * self.partner, [], self.grid)[1], 0
        )

    def test_unconstrained_tail(self) -> None:
        x = self.old.copy()
        x[5, 1] = 0.1
        d, l2, _ = constrained(self.old, x, [self.partner], self.grid)
        self.assertAlmostEqual(d[5, 1], 0.1 / np.sqrt(1.01))
        self.assertAlmostEqual(l2, np.linalg.norm(d))

    def test_degenerate(self) -> None:
        for x, frozen in [
            (self.partner, []),
            (self.partner, [self.partner]),
            (self.old, [self.partner, self.partner]),
        ]:
            with self.assertRaises(ValueError):
                constrained(self.old, x, frozen, self.grid)

    def test_pair_reset(self) -> None:
        self.assertEqual(first_pair([True, False, True, True]), 4)
        self.assertIsNone(first_pair([False, True]))

    def test_drift_and_swap(self) -> None:
        energies = np.array([[0.0, 1.0], [0.0, 1.0], [0.25, 0.75], [0.25, 0.75]])
        ci = [[np.eye(2)], [np.eye(2)], [-np.eye(2)], [np.eye(2)[::-1]]]
        orb = [np.eye(2)] * 4
        short = followup(1, energies, ci, orb, ((1, 1), (1, 2)), 1)
        self.assertTrue(short["tracked"])
        self.assertEqual(short["gap_cm"], 0.5 * CM_PER_EH)
        self.assertEqual(short["ci_peak"], 0.0)
        self.assertFalse(
            followup(1, energies, ci, orb, ((1, 1), (1, 2)), 20)["tracked"]
        )
        with self.assertRaises(ValueError):
            followup(3, energies, ci, orb, (), 1)

    def test_incomplete_samples(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            log = Path(tmp) / "stdout.log"
            log.write_text(
                "SCF sample iter=1 update=1 attempt=1 index=2 point=1 old_p=0 old_q=0 raw_p=0 raw_q=0\n"
            )
            with self.assertRaises(ValueError):
                list(records(log))


if __name__ == "__main__":
    unittest.main()
