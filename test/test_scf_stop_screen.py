"""Decision-only tests, independent of atomic files or solvers."""

import sys
import unittest
from dataclasses import replace
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
from scf_stop_screen import CM_PER_EH, Observation, Screen, budget_edges, replay


def row(i: int, **kwargs) -> Observation:
    return replace(
        Observation(
            i, True, True, True, False, 1e-15, 1e-10, 1e-7, 1e-13, 2e-10, 1e-11
        ),
        **kwargs,
    )


class Screens(unittest.TestCase):
    def setUp(self) -> None:
        self.budget = 1e-5
        self.last = Screen("last", 1e-7, gap_factor=1, eta=1e-9, probe="last")
        self.both = replace(self.last, probe="both")

    def test_pair_and_cost(self) -> None:
        data = [row(1), row(2, cut=1e-6), row(3), row(4), row(5)]
        one = replay(data, self.last, self.budget)
        two = replay(data, self.both, self.budget)
        self.assertEqual((one.first, one.probes), (3, (3,)))
        self.assertEqual(
            (two.first, two.probes, two.rejected_pairs), (5, (3, 2, 5, 4), 1)
        )
        self.assertEqual(one, replay(data[:3], self.last, self.budget))

    def test_failure_resets_and_short_circuits(self) -> None:
        for value in (None, float("nan"), float("inf"), -1.0, 1e-5):
            d = replay([row(2), row(3, cut=value), row(4)], self.both, self.budget)
            self.assertEqual((d.first, d.probes), (None, (3,)))
        for x in (
            row(3, valid=False),
            row(3, energy=False),
            row(3, residual=1.0),
            row(3, gap_cm=1),
            row(3, accepted=1),
        ):
            self.assertIsNone(replay([row(2), x, row(4)], self.last, self.budget).first)
        self.assertIsNone(replay([row(2), row(4)], self.last, self.budget).first)

    def test_guard_and_availability(self) -> None:
        for mixed in (None, True):
            data = [row(2, mixed=mixed), row(3, cut=None)]
            self.assertIsNone(
                replay(data, Screen("guard", 1e-7, True), self.budget).first
            )
            self.assertEqual(replay(data, Screen("A", 1e-7), self.budget).first, 3)
            self.assertIsNone(
                replay(data, Screen("cut", eta=1e-8, probe="each"), self.budget).first
            )

    def test_energy_breakpoints(self) -> None:
        gap = Screen("gap", gap_factor=1.0)
        data = [
            row(k, gap_cm=d) for k, d in enumerate((9.0, 6.0, 8.0, 4.0, 3.0, 2.0), 1)
        ]
        self.assertEqual(
            budget_edges(data, gap, 2, 1.0, 10.0),
            [(3, 8.0, 10.0), (5, 4.0, 8.0), (6, 3.0, 4.0)],
        )
        for k, lo, hi in budget_edges(data, gap, 2, 1.0, 10.0):
            for b in (lo, (lo + hi) / 2):
                self.assertEqual(replay(data, gap, b).first, k)
        self.assertIsNone(replay(data, gap, 2.0).first)

    def test_tail_floor_and_one_step_counterexample(self) -> None:
        data = [row(k, full=2.5e-10, cut=1e-13) for k in (2, 3)]
        self.assertIsNone(
            replay(
                data, Screen("full_scan", eta=1e-10, probe="each"), self.budget
            ).first
        )
        self.assertEqual(
            replay(data, Screen("cut", eta=1e-10, probe="each"), self.budget).first, 3
        )
        d4 = [
            row(k, gap_cm=d)
            for k, d in zip((37, 38, 39), (2.196e-6, 9.981e-7, 5.988e-7))
        ]
        self.assertEqual(replay(d4, Screen("gap", gap_factor=1), 1e-6).first, 39)
        self.assertEqual(replay(d4, Screen("gap", gap_factor=2), 1.1e-6).first, 38)

    def test_common_mode_and_joint(self) -> None:
        data = [
            row(i, root_eh=2 * self.budget / CM_PER_EH, gap_cm=0.0, orbital=False)
            for i in (2, 3)
        ]
        self.assertEqual(replay(data, self.last, self.budget).first, 3)
        self.assertIsNone(
            replay(data, replace(self.last, root_step=True), self.budget).first
        )
        self.assertIsNone(replay(data, Screen("joint2"), self.budget).first)


if __name__ == "__main__":
    unittest.main()
