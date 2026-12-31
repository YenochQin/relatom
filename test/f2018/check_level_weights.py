"""Verify normalization and rejection of invalid TOML weights without retries."""

import subprocess
import sys
import tempfile
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from relatom_config import config, write_config


def main(binary: Path) -> None:
    with tempfile.TemporaryDirectory() as directory:
        work = Path(directory)
        for mode, weights in (
            ("equal", []),
            ("standard", []),
            ("user", [2, 3, 5]),
            ("user", [-1, 3, 5]),
        ):
            options = {"level_weights": weights} if weights else {}
            plan = config(
                "case",
                "mcdhf",
                levels_by_block=["1-2", "1"],
                varied_orbitals="1s",
                level_weighting=mode,
                **options,
            )
            write_config(work, plan)
            result = subprocess.run(
                [binary],
                cwd=work,
                stdin=subprocess.DEVNULL,
                text=True,
                capture_output=True,
                timeout=10,
                check=False,
            )
            if any(weight < 0 for weight in weights):
                assert (
                    result.returncode != 0 and "mcdhf.level_weights" in result.stderr
                ), result
            else:
                assert (
                    result.returncode == 0
                    and f"PASS level weights {mode}" in result.stdout
                ), result


if __name__ == "__main__":
    main(Path(sys.argv[1]).resolve())
