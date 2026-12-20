"""Causal offline drift tests using manufactured energies, no solver."""

from __future__ import annotations

import sys
import unittest
from dataclasses import replace
from pathlib import Path

try:
    import numpy as np
except ImportError:
    sys.exit(77)

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
from compare_scf_history import (
    C,
    History,
    Observation,
    causal,
    confirm,
    coordinates,
    extrapolate,
    intervals,
    score,
)


def trajectory(steps: np.ndarray) -> History:
    e = np.vstack([np.zeros(steps.shape[1]), np.cumsum(steps, axis=0)]) / C
    observations = [
        Observation(
            k,
            True,
            True,
            True,
            True,
            0,
            0,
            np.ptp(change) * C,
            max(abs(change)),
            None,
            None,
        )
        for k, change in enumerate(np.diff(e, axis=0), 1)
    ]
    return History("synthetic", [str(i) for i in range(e.shape[1])], e, observations)


class TestHistory(unittest.TestCase):
    def test_geometric_modes(self) -> None:
        q, tail, p20 = extrapolate(
            np.array([2.0, -2.0, 1.0, 0.0, 1.0, 1.0]),
            np.array([1.0, -1.0, -0.5, 0.0, 1.0, 1.2]),
            5,
        )
        np.testing.assert_allclose(tail[:2], 1)
        np.testing.assert_allclose(p20[:2], 1 - 0.5**4)
        self.assertTrue(np.isnan(q[2:]).all())

    def test_prefix_and_invalid_sweep(self) -> None:
        steps = np.outer(0.9 ** np.arange(36), [1.0, -1.0, 0.2]) * 1e-5
        data = trajectory(steps)
        a, t = causal(data)
        steps[24:] *= -200
        b, v = causal(trajectory(steps))
        for name in a:
            np.testing.assert_array_equal(a[name][:25], b[name][:25])
        self.assertEqual([r for r in t if r["k"] <= 24], [r for r in v if r["k"] <= 24])
        data.observations[15] = replace(data.observations[15], valid=False)
        risk, _ = causal(data)
        self.assertTrue(np.isinf(risk["all5"][16:26]).all())
        self.assertTrue(np.isfinite(risk["all5"][26]))

    def test_signed_pair_and_cancellation(self) -> None:
        changes = np.array([[1.0, -2.0, 0.0], [0.0, 2.0, -1.0]])
        np.testing.assert_allclose(coordinates(changes)[:, 3] / C, [3, -2])
        history = trajectory(np.vstack([changes, -changes[::-1]]))
        risk, _ = causal(history)
        self.assertAlmostEqual(risk["W2"][3], 3.0)
        self.assertGreater(risk["W3"][4], 0)

    def test_missing_future(self) -> None:
        hist = trajectory(np.ones((6, 2)) * 2e-6)
        self.assertEqual(score(hist, 6, 1, 20)["status"], "short")
        self.assertEqual(score(hist, 4, 1, 20)["status"], "short")
        self.assertEqual(score(hist, 4, 1e-6, 20)["status"], "exceeded")
        self.assertEqual(score(hist, 4, 1e-5, None)["status"], "within")
        hist.observations[-1] = replace(hist.observations[-1], valid=False)
        self.assertEqual(score(hist, 4, 1, None)["status"], "invalid")

    def test_first_confirmation_intervals(self) -> None:
        data = trajectory(np.outer(0.8 ** np.arange(60), [1.0, -1.0]) * 1e-4)
        risks, _ = causal(data)
        for rule, risk in risks.items():
            for interval in intervals(data, rule, risk):
                b = (interval["lower"] + interval["upper"]) / 2
                self.assertEqual(confirm(data.observations, risk, b), interval["first"])
        for k in range(10, 20):
            self.assertAlmostEqual(
                risks["all5"][k],
                max(2e-4 * sum(0.8 ** np.arange(k - 5, k)), 2e-4 * 0.8**k / 0.2),
            )


if __name__ == "__main__":
    unittest.main()
