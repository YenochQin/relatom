"""Small biotransform/transition pipeline with generated one-electron fixtures."""

from __future__ import annotations

import argparse
import os
import re
import shutil
import subprocess
import sys
import tempfile
import tomllib
from pathlib import Path

from mixing_stream import Block, mixing_blocks, read_stream
from native_fixture import descriptors
from radial_density.regression import fixture
from relatom_config import check_report, config, report_values, write_config
from relatom_config import ci as ci_config

sys.path.insert(0, str(Path(__file__).resolve().parent / "rmcdhf"))
from compare_rwfn import Orbital, read_radial_stream, read_rwfn


def execute(
    binary: Path, directory: Path, plan: str, launcher: list[str], *, native: bool, failure: str = "", skipped: bool = False
) -> None:
    # Only the optional external GRASP baseline still uses its original interface.
    if native:
        write_config(directory, plan)
    result = subprocess.run(
        [*launcher, str(binary)],
        cwd=directory,
        input=None if native else plan,
        stdin=subprocess.DEVNULL if native else None,
        text=True,
        check=False,
        capture_output=True,
        env=os.environ
        | {
            "OPENBLAS_NUM_THREADS": "1",
            "OMP_NUM_THREADS": "1",
            "MPI_TMP": str(directory),
            "OMPI_MCA_rmaps_base_oversubscribe": "1",
        },
        timeout=60,
    )
    (directory / (binary.name + ".stdout")).write_text(result.stdout)
    (directory / (binary.name + ".stderr")).write_text(result.stderr)
    if failure:
        assert result.returncode != 0 and failure in result.stderr, result.stdout + result.stderr
        assert "[Output]" not in result.stdout
        return
    assert (
        result.returncode == 0 and "Calculation Completed :" in result.stdout + result.stderr
    ), result.stdout + result.stderr
    if native:
        assert "Name of state:" not in result.stdout and "(y/n)" not in result.stdout
        if skipped:
            assert "[Output]" not in result.stdout
            return
        settings = tomllib.loads(plan)
        assert all(len(line) <= 80 for line in result.stdout.splitlines()), result.stdout
        lines = result.stdout.splitlines()
        iterations = [i for i, line in enumerate(lines) if line.strip().startswith("Iteration number ")]
        assert lines.count("=" * 80) == 1 + len(iterations), result.stdout
        assert all(lines[i-1] == "=" * 80 for i in iterations), result.stdout
        if binary.name.startswith(("biorthtransform", "transition")):
            startup, actual = result.stdout.split("[configurations]")
            actual = actual.replace("\n" + " " * 20, "")
            selection, files = actual.split("[Output]")
            phase = "[Transition]" if binary.name.startswith("transition") else "[Biorthogonal transformation]"
            inputs, _ = selection.split(phase)
            assert "Angular data read from file:" not in inputs, inputs
            values = report_values(result.stdout)
            table = "transition" if binary.name.startswith("transition") else "biorthtransform"
            assert values["conf"] == settings["conf"]
            assert values["final_state"] == settings[table]["final_state"]
            assert values["source"] == settings[table]["source"]
            for role in ("Initial","Final"):
                for label, suffix in (("file", "_desc.parquet"), ("header", "_header.toml")):
                    field = f"  {role + ' CSF ' + label:<20}"
                    assert field + f"<{role.lower()}>" + suffix in startup, startup
            if binary.name.startswith("biorthtransform"):
                assert all(f"  {role}" in files for role in (
                    "Initial orbitals", "Initial mixing", "Final orbitals", "Final mixing", "Manifest", "Result directory"
                )), files
            else:
                assert values["multipoles"] == list(dict.fromkeys(settings["transition"]["multipoles"]))
                for block in selection.split(" angular coefficients sorted\n")[1:]:
                    total = int(block.splitlines()[0].split("=")[1])
                    counts = re.findall(r"^  Blocks \d+ -> \d+  coefficients = (\d+)$", block.split("\n\n")[0], re.MULTILINE)
                    assert counts and sum(map(int, counts)) == total, block
                assert "  Manifest" not in files
                suffix = ".transition.phase.csv" if binary.name == "transition_phase" else ".transition.csv"
                assert suffix in files, files
        else:
            if binary.name.startswith(("gj", "hyperfine", "isotope")):
                values = report_values(result.stdout)
                assert values["conf"] == "case"
                assert values["source"] == settings[binary.name.removesuffix("_mpi")]["source"]
                _, actual = result.stdout.split("[configurations]")
                confirmed, files = actual.split("[Output]")
                assert "grid" not in values and "speed_of_light_au" not in values
                if binary.name.startswith("gj"):
                    assert "[Landé g factors]" in confirmed
                    assert ("case.cigj" if settings["gj"]["source"] == "ci" else "case.gj") in files
                if binary.name.startswith("hyperfine"):
                    assert "[Hyperfine structure]" in confirmed
                    assert "case.hyperfine\n" in files and "case.hyperfine.off-diagonal\n" in files
                heading = "Mixing file blocks\nstored_block   block_csf   block_ASF   2J+1 parity\n"
                assert result.stdout.count(heading) == 1, result.stdout
                fields = ("electron_count", "total_csf_count", "orbital_count", "block_count")
                counts = [line for line in lines if line.partition("=")[0].strip() in fields]
                assert len(counts) == len(fields), result.stdout
                for field, line in zip(fields, counts, strict=True):
                    assert re.fullmatch(rf"  {field:<20}= \d+", line), line
                header = heading.splitlines()[1]
                first = lines.index(header) + 1
                edges = [cell.end() for cell in re.finditer(r"\S+", header)]
                for row in lines[first:first + int(counts[-1].split()[-1])]:
                    assert [cell.end() for cell in re.finditer(r"-?\d+", row)] == edges, row
                if binary.name.startswith("isotope"):
                    assert not values["higher_order_field_shift"]
                    assert "angular.cache" not in files
                    assert "[Output]\n  Isotope shifts    case.mcdhf.isotope-shift" in result.stdout, result.stdout
                    assert "Execution Begins" not in result.stdout and "Execution Finished" not in result.stdout


def pipeline(
    binaries: Path, root: Path, native: bool, launcher: list[str], ci: bool
) -> dict[str, bytes | list[Block] | dict[tuple[int, int], Orbital]]:
    root.mkdir(parents=True)
    work = root / "biotransform"
    work.mkdir()
    wave_suffix = "wfn" if native else "w"
    mix_suffix = ("cimix" if ci else "mix") if native else ("cm" if ci else "m")
    transformed_mix_suffix = "cbm" if ci else "bm"
    ci_answer = "y" if ci else "n"
    source = "ci" if ci else "mcdhf"
    transition_name = "left.right.ct" if ci else "left.right.t"
    for stem, gap in (("left", False), ("right", True)):
        template = root / stem
        fixture(template, gap, True, native=native)
        shutil.copyfile(template / "nucleus.nml", work / "nucleus.nml")
        shutil.copyfile(template / "case.wfn", work / f"{stem}.{wave_suffix}")
        shutil.copyfile(template / "case.mix", work / f"{stem}.{mix_suffix}")
        if native:
            for file_suffix in ("_desc.parquet", "_header.toml"):
                shutil.copyfile(template / f"case{file_suffix}", work / f"{stem}{file_suffix}")
        else:
            shutil.copyfile(template / "case.c", work / f"{stem}.c")
    suffix = "_mpi" if launcher else ""
    biorthogonal_program = "biorthtransform" if native else "rbiotransform"
    execute(
        binaries / (biorthogonal_program + suffix), work,
        config("left", "biorthtransform", source=source, final_state="right") if native else f"y\n{ci_answer}\nleft\nright\ny\n", launcher, native=native
    )
    outputs: dict[str, bytes | list[Block] | dict[tuple[int, int], Orbital]] = {}
    pair = work / "biorth/left/right" / ("ci" if ci else "mcdhf")
    for stem, side in (("left", "initial"), ("right", "final")):
        wavefunction = work / f"{stem}.bw"
        mixing = work / f"{stem}.{transformed_mix_suffix}"
        if native:
            outputs[wavefunction.name] = read_radial_stream(pair / f"{side}.biorth.wfn")
            outputs[mixing.name] = read_stream(
                pair / f"{side}.biorth.{mix_suffix}", work / f"{stem}_desc.parquet"
            )
        else:
            outputs[wavefunction.name] = read_rwfn(wavefunction)
            outputs[mixing.name] = mixing_blocks(mixing)
    # RCI's existing solver requires at least as many CSFs in every block
    # as MPI ranks. Use a single two-CSF block for the two-rank regression.
    rci_work = root / "rci"
    fixture(rci_work, False, False, native=native)
    if native:
        for filename in ("case.w", "case.m", "case.cm"):
            (rci_work / filename).write_bytes(b"stale legacy file")
        descriptors(rci_work / "case.c")
        (rci_work / "case.c").unlink()
    else:
        (rci_work / "case.wfn").rename(rci_work / "case.w")
        (rci_work / "case.mix").rename(rci_work / "case.m")
        (rci_work / "case.cimix").rename(rci_work / "case.cm")
    execute(
        binaries / (("ci-solver" if native else "rci") + suffix),
        rci_work,
        ci_config(levels=("1",)) if native else "y\ncase\nn\nn\nn\nn\nn\nn\n1\n",
        launcher,
        native=native,
    )
    outputs["rci.mixing"] = mixing_blocks(rci_work / ("case.cimix" if native else "case.cm"))
    if native:
        assert (rci_work / "case.cisum").stat().st_size > 0
        log_dir = rci_work / "000" if launcher else rci_work
        assert not (log_dir / "case.ci-solver.log").exists()
        check_report((rci_work / f"ci-solver{suffix}.stdout").read_text(), ci_config(levels=("1",)), "ci-solver")
    for program, extensions in [
        ("gj", ["gj"]),
        ("rhfs", ["h", "hoffd"]),
        ("ris4", ["i"]),
    ]:
        executable = {"rhfs": "hyperfine", "ris4": "isotope"}.get(program, program) if native else program
        execute(binaries / (executable + suffix), rci_work,
                config("case", executable, source="mcdhf") if native else "y\ncase\nn\n" + ("n\nn\n" if program == "ris4" else ""), launcher, native=native)
        for extension in extensions:
            suffix_name = {
                "h": "hyperfine", "hoffd": "hyperfine.off-diagonal", "i": "mcdhf.isotope-shift"
            }.get(extension, extension) if native else extension
            path = rci_work / f"case.{suffix_name}"
            assert path.stat().st_size > 0
            outputs[program + "." + extension] = path.read_bytes()
    execute(binaries / ("gj" + suffix), rci_work, config("case", "gj", source="ci") if native else "y\ncase\ny\n", launcher, native=native)
    outputs["gj.cgj"] = (rci_work / ("case.cigj" if native else "case.cgj")).read_bytes()
    transition = "transition" if native else "rtransition"
    for program in ((transition + "_mpi",) if launcher else (transition, transition + "_phase")):
        destination = root / program
        shutil.copytree(work, destination)
        execute(binaries / program, destination, config("left", "transition", source=source, final_state="right", multipoles=["E1"]) if native else f"y\n{ci_answer}\nleft\nright\nE1\n", launcher, native=native)
        name = transition_name
        if native:
            phase = ".phase" if program == "transition_phase" else ""
            name = f"left.right.{'ci' if ci else 'mcdhf'}.transition{phase}.csv"
            assert not (destination / Path(name).with_suffix("")).exists()
        assert (destination / name).stat().st_size > 0
        if native:
            assert not (destination / "SLASK").exists()
        outputs[program + ".t"] = (destination / name).read_bytes()
    return outputs


def check_property_options(binaries: Path, root: Path, launcher: list[str]) -> None:
    root.mkdir()
    for program in ("gj", "hyperfine", "isotope", "radial-density"):
        folder = root / program
        fixture(folder, False, False)
        binary = binaries / (program + ("_mpi" if launcher else ""))
        options = {"order": 1} if program == "radial-density" else {}
        write_config(folder, config("case", program, source="mcdhf", default_settings=False, **options))
        run = subprocess.run(
            [*launcher, binary], stdin=subprocess.DEVNULL, cwd=folder, capture_output=True,
            text=True, timeout=30, check=False, env=os.environ | {"MPI_TMP": str(folder)},
        )
        if launcher:
            assert "default_settings: MPI supports only true" in run.stderr, run
            assert "[configurations]" not in run.stdout and "[Output]" not in run.stdout
            assert "Calculation Completed" not in run.stdout
            assert run.returncode != 0
            continue
        assert run.returncode == 0, run
        prompts, _ = run.stdout.split("[configurations]")
        assert "?" not in prompts
        values = report_values(run.stdout)
        assert "first_order_csf_cutoff" not in values and values["grid"]["radial_point_count"] == 590
        if program == "radial-density":
            assert values["order"] == 1
        if program == "isotope":
            assert values["higher_order_field_shift"] is False


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--bin", type=Path, required=True)
    parser.add_argument("--baseline", type=Path)
    parser.add_argument("--output", type=Path)
    parser.add_argument("--mpiexec")
    parser.add_argument("--ranks", type=int, default=2)
    parser.add_argument("--ci", action="store_true")
    args = parser.parse_args()
    with tempfile.TemporaryDirectory(prefix="descriptor-pipeline-") as temporary:
        root = args.output.resolve() if args.output else Path(temporary)
        root.mkdir(exist_ok=True)
        launcher = [args.mpiexec, "-n", str(args.ranks)] if args.mpiexec else []
        check_property_options(args.bin.resolve(), root / "options", launcher)
        candidate = pipeline(args.bin.resolve(), root / "native", True, launcher, args.ci)
        if args.baseline:
            reference = pipeline(
                args.baseline.resolve(), root / "baseline", False, launcher, args.ci
            )
            assert candidate == reference, "Pipeline output differs from baseline"
    print("PASS descriptor-only biotransform/transition pipeline")


if __name__ == "__main__":
    main()
