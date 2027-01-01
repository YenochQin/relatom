"""Compile isolated screening rules against the same independent boundary probe."""

from __future__ import annotations

import subprocess
import sys
from pathlib import Path
from tempfile import TemporaryDirectory

from screening_variant import GROUPS, variant


def check(compiler: str, modules: Path, library: Path) -> None:
    probe = Path(__file__).with_name("screening_probe.f90").resolve()
    for group in GROUPS:
        with TemporaryDirectory(prefix=f"angular-{group}-") as temp:
            work = Path(temp)
            source = work / "angular_screening.f90"
            source.write_text(variant(group))
            binary = work / "probe"
            subprocess.run(
                [
                    compiler,
                    "-std=f2018",
                    "-O2",
                    "-I.",
                    f"-I{modules}",
                    str(source),
                    str(probe),
                    str(library),
                    "-o",
                    str(binary),
                ],
                check=True,
                cwd=work,
            )
            subprocess.run([str(binary), group], check=True, cwd=work)
            print(f"{group} boundaries passed")


if __name__ == "__main__":
    check(sys.argv[1], Path(sys.argv[2]).resolve(), Path(sys.argv[3]).resolve())
