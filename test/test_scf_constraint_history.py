"""Regression checks for offline historical safeguards. No atomic solver."""

import sys
import unittest
from dataclasses import replace
from pathlib import Path

try:
    import numpy as np
except ImportError:
    sys.exit(77)
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
from scf_constraint_history import History, evaluate
from scf_stop_screen import Observation


def sample(n: int) -> History:
    return History(
        "case",
        ["1.1", "1.2"],
        np.zeros((n + 1, 2)),
        [
            Observation(k, k > 1, False, True, False, 0.0, 0.0, 0.0, 0.0, None, None)
            for k in range(1, n + 1)
        ],
    )


def select(out: list[dict], rule: str) -> dict:
    return next(
        x
        for x in out
        if x["budget"] == 1e-3 and x["rule"] == rule and x["window"] == "all"
    )


class Checks(unittest.TestCase):
    def test_unavailable_probe_is_not_a_veto(self) -> None:
        out, _, _ = evaluate(sample(25), [0.0] * 25, 1.0, {2})
        self.assertIsNone(select(out, "joint2")["first"])
        self.assertEqual(select(out, "full")["first"], 3)
        self.assertEqual(select(out, "full")["missing"], "3")
        self.assertEqual(select(out, "W20")["first"], 21)

    def test_history_reset_and_peak(self) -> None:
        h = sample(45)
        h.observations[19] = replace(h.observations[19], valid=False)
        p = [0.0] * 45
        p[2] = 2.0
        out, _, edges = evaluate(h, p, 1.0, set())
        self.assertEqual(select(out, "full")["first"], 5)
        self.assertEqual(select(out, "W20")["first"], 41)
        self.assertEqual(min(r["first"] for r in edges if r["rule"] == "W20"), 41)

    def test_late_drift_cannot_change_first(self) -> None:
        h = sample(50)
        out, _, _ = evaluate(h, [0.0] * 50, 1.0, set())
        h.energy[44:, 0] = 1e-6
        changed, _, _ = evaluate(h, [0.0] * 50, 1.0, set())
        for rule in ("full", "R5", "all5", "W20", "both"):
            self.assertEqual(select(out, rule)["first"], select(changed, rule)["first"])
            self.assertEqual(select(changed, rule)["excess_at"], 44)
            self.assertEqual(select(changed, rule)["status"], "exceeded")

    def test_no_future_is_not_success(self) -> None:
        out, _, _ = evaluate(sample(3), [0.0] * 3, 1.0, set())
        self.assertEqual(select(out, "full")["status"], "short")
        self.assertEqual(select(out, "W20")["status"], "no_pair")


if __name__ == "__main__":
    unittest.main()
