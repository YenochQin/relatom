"""Every calculation front end selects exactly one TOML before touching state files."""

from __future__ import annotations

import os
import subprocess
import sys
import tempfile
from pathlib import Path

OLD_OPTIONS = {
    "biorthtransform": ["--ci"],
    "ci-solver": ["--save-matrix-source"],
    "gj": ["case", "--ci"],
    "hyperfine": ["case", "--ci"],
    "isotope": ["case", "--nonci"],
    "isotope-line-shift": ["case"],
    "jj2lsj_omp": ["case"],
    "mcdhf": ["--spin-angular-read-batch=1"],
    "nucleus": ["--state", "case"],
    "radial-density": ["case", "--nonci", "--order=1"],
    "spin-angular": ["--csf-descriptors", "case_desc.parquet"],
    "transition": ["--ci"],
    "transition_phase": ["--ci"],
    "wavefunction-quality": ["inspect", "--state", "case"],
    "wfn-estimator": ["--header", "case_header.toml"],
    "wfn-merge": ["select", "--input", "file.wfn"],
}


def check(fixture: bytes, launcher: list[str], program: Path) -> None:
    with tempfile.TemporaryDirectory(dir=Path.cwd()) as folder:
        cwd = Path(folder)
        legacy = cwd / "config.toml"
        default = cwd / "relatom.toml"
        custom = cwd / "one step.toml"
        legacy.write_bytes(fixture)
        custom.write_text('conf="custom"\n', encoding="utf-8")

        def invoke(args: list[str], expected: str, *, success: bool = False) -> None:
            before = {p.name: p.read_bytes() for p in cwd.iterdir()}
            result = subprocess.run(
                [*launcher, str(program), *args],
                cwd=cwd,
                env=os.environ | {"MPI_TMP": str(cwd / "ignored")},
                input="obsolete\ny\nn\n",
                text=True,
                capture_output=True,
                timeout=20,
                check=False,
            )
            output = result.stdout + result.stderr
            assert (result.returncode == 0) == success, (program, args, output)
            assert expected in output, (program, args, output)
            assert "(y/n)" not in output and "Name of state:" not in output, output
            assert output.count("[configurations]") <= 1, output
            assert {p.name: p.read_bytes() for p in cwd.iterdir()} == before, (program, args)

        invoke([], "cannot read relatom.toml")
        default.write_text('conf="standard"\n', encoding="utf-8")
        invoke([], "conf=standard")
        invoke(["-c", custom.name], "conf=custom")
        invoke(["-c", "absent.toml"], "cannot read absent.toml")
        invoke(["--config", custom.name], "Usage:")
        invoke(OLD_OPTIONS[program.stem.removesuffix("_mpi")], "Usage:")
        # Neither legacy input can supply a missing top-level directory.
        (cwd / "disks").write_text("invalid old file\n")
        default.write_bytes(fixture.replace(b'mpi_tmp = "."\n', b""))
        if launcher:
            invoke(["--check-config"], "mpi_tmp")
        else:
            invoke(["--check-config"], "configuration for conf=as2", success=True)
        default.write_bytes(fixture.replace(b'mpi_tmp = "."', b'mpi_tmp = "unused scratch"'))
        invoke(["--check-config"], "configuration for conf=as2", success=True)
        app = program.stem.removesuffix("_mpi")
        if app in ("ci-solver","spin-angular"):
            default.write_text(fixture.decode().replace(f"[{app}]",f"[{app}]\nshared_cache_max_bytes = -1",1))
            invoke(["--check-config"],"shared_cache_max_bytes")
        invoke(["-c", custom.name, "--state", "obsolete"], "Usage:")
        invoke(["--help"], "relatom.toml", success=True)


def main(argv: list[str]) -> None:
    split = argv.index("--")
    fixture = Path(__file__).with_name("application_config.toml").read_bytes()
    for name in argv[split + 1 :]:
        check(fixture, argv[:split], Path(name).resolve())


if __name__ == "__main__":
    main(sys.argv[1:])
