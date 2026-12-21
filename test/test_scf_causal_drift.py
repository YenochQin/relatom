"""Causal forecast tests with manufactured histories, including a changed future."""

import sys
import unittest
from collections import defaultdict
from dataclasses import replace
from pathlib import Path

try:
    import numpy as np
except ImportError:
    sys.exit(77)

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
from scf_causal_drift import C, History, assess, forecast, gates, predict
from scf_stop_screen import Observation


def sample(n: int = 17) -> tuple:
    obs = [
        Observation(k, True, False, True, False, 0.0, 0.0, 0.0, 0.0, None, None)
        for k in range(1, n + 1)
    ]
    h = History("fixture", ["1.1", "1.2"], np.zeros((n + 1, 2)), obs)
    path = (1.0 - 0.5 ** np.arange(n + 1))[:, None, None]
    trial = [np.array([0.5**k]) for k in range(1, n + 1)]
    return (
        h,
        path,
        trial,
        [np.zeros(1) for _ in trial],
        [x * 0.5 for x in trial],
        ["5p-"],
    )


class TestDrift(unittest.TestCase):
    def test_geometric(self) -> None:
        x = sample()[1][:11]
        for mode, b in [("probe", 0.5**10), ("trial", 0.5**9), ("step", 0.0)]:
            a = forecast(
                x,
                np.array([0.5, -0.5]) * (x[-1, 0, 0] - x[5, 0, 0]),
                np.array([b]),
                np.array([0.5]),
                mode,
            )
            self.assertAlmostEqual(a["radial"], 0.5**10)
            self.assertAlmostEqual(a["gap"], C * 0.5**10)
            self.assertAlmostEqual(a["root"], C * 0.5**11)

    def test_reversals(self) -> None:
        x = np.array([0.0, 1.0, 0.0, 0.5, 0.0])[:, None, None]
        args = x, np.array([0.0, 1.0]), np.ones(1), np.zeros(1)
        a = forecast(*args, "trial")
        self.assertEqual(a["persistence"][0], 0)
        self.assertEqual(a["radial"], a["step"][0])
        self.assertLess(a["radial"], forecast(*args, "straight")["radial"])

    def test_missing_and_reset(self) -> None:
        args = sample()
        args[4][9] = None
        models, _ = predict(*args)
        trace = gates(args[0], models, [0.0] * 17, 1.0)
        t = [
            r
            for r in trace
            if r["rule"] == "probe" and r["span"] == 5 and r["budget"] == 0.001
        ]
        self.assertEqual([x["pair"] for x in t[9:12]], ["fail", "unknown", "pass"])
        tab = defaultdict(list)
        assess(args[0], args[1], models, trace, tab)
        sel = next(
            x
            for x in tab["decisions"]
            if x["rule"] == "probe" and x["span"] == 5 and x["budget"] == 0.001
        )
        self.assertEqual(
            (sel["first"], sel["first_observed"], sel["earlier_missing"]),
            (None, 12, 11),
        )
        args[0].observations[5] = replace(args[0].observations[5], valid=False)
        m, _ = predict(*args)
        self.assertNotIn((15, 5, "trial"), m)
        self.assertIn((16, 5, "trial"), m)

    def test_no_future(self) -> None:
        args = sample()
        a, _ = predict(*args)
        trace = gates(args[0], a, [0.0] * 17, 1.0)
        args[0].energy[12:] += 1
        args[1][12:] *= -1
        for seq in args[2:5]:
            seq[11:] = [np.array([0.7])] * 6
        b, _ = predict(*args)
        for key, row in a.items():
            if key[0] <= 11:
                for k, v in row.items():
                    np.testing.assert_equal(v, b[key][k])
        self.assertEqual(
            [x for x in trace if x["k"] <= 11],
            [x for x in gates(args[0], b, [0.0] * 17, 1.0) if x["k"] <= 11],
        )

    def test_no_decay(self) -> None:
        for v in (np.arange(11.0), np.zeros(11)):
            p = forecast(
                v[:, None, None], np.zeros(2), np.ones(1), np.zeros(1), "trial"
            )
            self.assertFalse(p["valid"])
            self.assertIsNone(p["gap"])


if __name__ == "__main__":
    unittest.main()
