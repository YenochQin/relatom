"""Exercise the real selection parser before either solver can create mixing output."""

import json
import re
import subprocess
import sys
from pathlib import Path
from tempfile import TemporaryDirectory


def main() -> None:
    if sys.argv[1] == "--reject":
        with TemporaryDirectory(dir=Path.cwd()) as directory:
            path = Path(directory) / "boundary.cimix"
            marker = b"previous run"
            path.write_bytes(marker)
            for profile in ("default", "compact", "unknown"):
                (Path(directory) / "relatom.toml").write_text(
                    'conf="boundary"\nmpi_tmp="."\n[ci-solver]\nlevels_by_block=["1 30"]\nrestart=true\nself_energy=false\n'
                    f'davidson_profile="{profile}"\n', encoding="utf-8")
                result = subprocess.run(
                    sys.argv[2:],
                    cwd=directory,
                    stdin=subprocess.DEVNULL,
                    text=True,
                    capture_output=True,
                    timeout=20,
                    check=False,
                )
                output = result.stdout + result.stderr
                diagnostic = "Invalid solver dimensions in block 1"
                if profile == "unknown":
                    diagnostic = "davidson_profile"
                assert result.returncode != 0 and diagnostic in output, output
                assert path.read_bytes() == marker, "previous mixing output changed"
        return
    program = Path(sys.argv[1])
    subprocess.run([program], check=True, timeout=10)
    for mode, selection, count, highest, diagnostic in (
        ("boundary", "1 2", 2, 2, ""),
        ("boundary", "1 30", 2, 30, ""),
        ("boundary", "1-30", 30, 30, ""),
        ("above", "1 2", 2, 2, ""),
        ("above", "1 30", 0, 0, "Invalid solver dimensions in block 1"),
        ("above", "1-30", 0, 0, "Invalid solver dimensions in block 1"),
        ("above_compact", "1 30", 2, 30, ""),
        ("compact", "1 30", 2, 30, ""),
        ("over_compact", "1 30", 0, 0, "Invalid solver dimensions in block 1"),
        ("highest", "1 2000", 2, 2000, ""),
        ("highest", "2001", 0, 0, "requires at least one valid"),
        ("single", "1", 1, 1, ""),
        ("multiple", "1\n1 3\n2", 4, 3, ""),
        (
            "mixing",
            "1-30\n" * 12,
            0,
            0,
            "mixing coefficient offset overflow in block 12",
        ),
    ):
        with TemporaryDirectory(dir=Path.cwd()) as directory:
            config = Path(directory) / "relatom.toml"
            profile = "compact" if mode.endswith("compact") else "default"
            config.write_text(
                f'conf="{mode}"\nmpi_tmp="."\n[mcdhf]\nlevels_by_block={json.dumps(selection.splitlines())}\nvaried_orbitals="1s"\ndavidson_profile="{profile}"\n',
                encoding="utf-8",
            )
            result = subprocess.run(
                [program, "-c", config],
                stdin=subprocess.DEVNULL,
                text=True,
                capture_output=True,
                timeout=10,
                check=False,
            )
        output = result.stdout + result.stderr
        if diagnostic:
            assert result.returncode != 0 and diagnostic in output, output
        else:
            assert result.returncode == 0, output
            assert re.search(rf"retained\s+{count}\s+highest\s+{highest}\b", output), (
                output
            )


if __name__ == "__main__":
    main()
