"""Synthetic detailed logs, without a solver invocation."""

import sys
import tempfile
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
from scf_cycle_screen import screen


def trajectory(period: int, decay: float = 1, amplitude: float = 1) -> str:
    lines = []
    for k in range(3 * period):
        i = k + 1
        phase = k % period
        scale = decay ** (k // period)
        lines.extend(
            [
                f"SCF trial iter={i} index=2 raw_norm= {10 + k}",
                f"SCF energy iter={i} eol=-100 delta= {2 * phase - period + 1}",
                f"SCF accepted iter={i} index=1 orbital=4p- sc_error= 0.1",
                f"SCF accepted iter={i} index=2 orbital=5f sc_error= {amplitude * scale * phase}",
                f"SCF maxima iter={i} tolerance= 1.0E-008",
                f"SCF decision iter={i} mode=joint",
            ]
        )
    return "\n".join(lines) + "\n"


class ScreenTests(unittest.TestCase):
    def analyze(self, text: str) -> dict[str, object]:
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "scf.log"
            path.write_text(text, encoding="utf-8")
            return screen(path)

    def test_periods(self) -> None:
        for p in (2, 14, 15, 32):
            report = self.analyze(trajectory(p))
            self.assertEqual(
                report["first_cycle"],
                {"iteration": 3 * p, "period": p, "orbitals": ["5f"]},
            )
            self.assertEqual(report["first_growth_by_index"], {"2": 3})

    def test_exclusions(self) -> None:
        log = trajectory(2)
        for text in (
            trajectory(33),
            trajectory(2, 0.99),
            trajectory(2, amplitude=0),
            trajectory(2, amplitude=1e-8),
            log.replace("delta= -1", "delta= 1"),
            log.replace("delta= -1", "delta= -2", 1),
            log.replace("SCF decision iter=2", "missing"),
            log + "SCF failed iter=3\n",
            log + "SCF rebound iter=6\n",
        ):
            with self.subTest(text=text[-60:]):
                self.assertIsNone(self.analyze(text)["first_cycle"])

    def test_invalid(self) -> None:
        log = trajectory(2)
        for text in ("", log + log, log.replace("delta= -1", "delta= NaN")):
            with self.assertRaises(ValueError):
                self.analyze(text)


if __name__ == "__main__":
    unittest.main()
