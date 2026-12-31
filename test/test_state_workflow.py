"""Exercise the state-named orbital, angular, SCF and CI programs in one directory."""

import argparse
import os
import re
import selectors
import struct
import subprocess
import tempfile
from pathlib import Path

from mixing_stream import read_stream
from native_fixture import descriptors
from test_csf_descriptors import Record, Shell, text_record

CSF = """Core subshells:

Peel subshells:
  1s   2s
CSF(s):
  1s ( 2)

         0+
  2s ( 2)

         0+
"""


def workflow(binaries: Path, root: Path, launcher: list[str]) -> None:
    permanent = root / "serial io"
    permanent.mkdir()
    launch = root / "launch" if launcher else permanent
    scratch_roots = (root / "scratch A", root / "scratch B")
    if launcher:
        launch.mkdir()
        # Each rank resolves its own relative scratch root from the launch directory.
        (launch / "disks").write_text(f"'{permanent}'\n" + "".join(f"'../{scratch.name}'\n" for scratch in scratch_roots))
    (permanent / "nucleus.nml").write_bytes(
        (Path(__file__).resolve().parents[1] / "data/nucleus.nml").read_bytes()
    )

    def run(
        program: str, answers: str, directory: Path | None = None, *, failure: str | None = None
    ) -> str:
        mpi = program.endswith("_mpi")
        result = subprocess.run(
            [*(launcher if mpi else []), binaries / program],
            cwd=directory or (launch if mpi else permanent),
            env=os.environ | {"OPENBLAS_NUM_THREADS": "1", "OMP_NUM_THREADS": "1"},
            input=answers,
            text=True,
            capture_output=True,
            timeout=45,
            check=False,
        )
        output = result.stdout + result.stderr
        if failure:
            assert result.returncode != 0 and failure in result.stderr, output
            assert "Calculation Completed :" not in output, output
            assert "[Output]" not in result.stdout, output
        else:
            assert result.returncode == 0 and "Wall time:" in result.stdout, output
            assert "Execution complete." not in output, output
            assert result.stdout.count("Calculation Completed :") == 1, output
            if program.startswith(("ci-solver", "mcdhf")):
                assert result.stdout.count("Columns: block index,   J/parity,    CSF count.") == 1, output
                before, confirmed = result.stdout.split("[Input]\n")
                assert "Enter the atomic state function indices" in before
                selection = confirmed.split("\n[", 1)[0]
                assert "  Block             1  J/parity = 0+  CSFs = 2" in selection
                if "  State             blocks\n" in selection:
                    assert "  Block             2  J/parity = 0-  CSFs = 2" in selection
                    assert re.findall(r"^    ASF root +(\d+)", selection, re.MULTILINE) == ["1", "2", "1"]
            if program.startswith("ci-solver"):
                assert re.search(
                    r"^Davidson profile=(?:default|compact) direct_limit=\d+ initial_order=\d+\n"
                    r"  extra_columns=\d+ iterations_per_root=\d+$", before, re.MULTILINE
                ), output
                report = result.stdout.split("[Output]")[1].split("Calculation Completed :")[0].replace("\n" + " " * 20, "")
                assert all(ext in report for ext in (".cimix", ".cisum", ".ci-solver.log")), output
                assert "  Matrix " in output and "  Block status " in output and "  Radial integrals " in output
                assert "Restarting RCI90?" not in confirmed
                assert "MIXing coefficients File generated" not in output and "Finish time, Statistics" not in output
            if program.startswith("mcdhf"):
                lines = result.stdout.splitlines()
                for field in ("Symmetry blocks", "CSF count", "Working tolerance", "Varied orbitals"):
                    row, = [line for line in lines if line.startswith("  " + field)]
                    assert row[20:].strip() and row[20] != " ", row
                sections = ["[Input]", "[Spin-angular coefficients]", "[Self-consistent field iterations]",
                            "  Initialization", "  SCF result", "[Output]"]
                assert all(lines.count(section)==1 for section in sections)
                assert [lines.index(x) for x in sections] == sorted(lines.index(x) for x in sections)
                assert lines.index("[Input]") > next(i for i,x in enumerate(lines) if "maximum_scf_iterations):" in x)
                files = result.stdout.split("[Output]")[1].split("Calculation Completed")[0]
                assert ".mcdhf.log" in files.replace("\n" + " " * 20, ""), files
                assert all("  " + role in files for role in ("Orbitals", "Mixing", "Log", "Summary")), files
            if program.startswith("spin-angular"):
                lines = result.stdout.splitlines()
                blocks = [i for i, line in enumerate(lines) if line.startswith("Block = ")]
                assert blocks and result.stdout.count(" completed ") == len(blocks), output
                files = result.stdout.split("[Output]\n")[1].replace("\n" + " " * 20, "")
                assert ".spin-angular.log" in files and re.search(r"\.spin-angular$", files, re.MULTILINE), files
                assert ("mpi_<rank>.spin-angular" in files) == mpi
                assert result.stdout.count("Sorted groups (sum over shards): T = ") == len(blocks)
                for number, start in enumerate(blocks, 1):
                    assert lines[start-2] and not lines[start-1], output
                    assert lines[start].startswith(f"Block = {number} , csf_count = "), output
                    assert " , J/parity = " in lines[start]
                    analysis = next(i for i in range(start, len(lines)) if f"Block {number} completed" in lines[i]) - 1
                    title = f" Block {number} completed "
                    left = (80 - len(title)) // 2
                    assert lines[analysis + 1] == ("-" * left + title).ljust(80, "-"), output
                    assert lines[analysis + 2:analysis + 4] == ["", "density of non-zero elements of H(DC):"], output
                    assert re.fullmatch(r"\d+ / \d+", lines[analysis + 4]), output
                assert "\nAngular coefficients block 1 sorted\none-electron coefficients = " in output, output
                assert "\ntwo-electron coefficients = " in output, output
        assert all(len(line) <= 80 for line in result.stdout.splitlines()), output
        if mpi:
            assert result.stdout.index("Work Dir (Parallel I/O):") < result.stdout.index("=" * 80), output
        assert result.stdout.splitlines().count("Input files") == 1, output
        assert result.stdout.count("Start Calculation:") == 1, output
        assert result.stdout.index("Start Calculation:") < result.stdout.index("\nInput files\n"), output
        lines = result.stdout.splitlines()
        iterations = [i for i, line in enumerate(lines) if line.strip().startswith("Iteration number ")]
        if program.startswith("mcdhf") and not failure:
            assert iterations, output
            for i in iterations:
                assert lines[i-1] == "=" * 80 and lines[i+1].strip() != "-" * 20, output
            heading = "  Orb.      Energy (Eh) Meth  Origin par   SC error Norm error  Damp  Match/Last"
            assert lines.count(heading) == len(iterations), output
            energies = [line for line in lines if line.startswith("Average energy")]
            assert energies and all(line.index("=") == 31 for line in energies), output
        assert lines.count("=" * 80) == 1 + len(iterations), output
        assert result.stdout.index("=" * 80) < result.stdout.index("Name of state:"), output
        assert "  CSF header       " in result.stdout, output
        if program != "wfn-estimator":
            assert "  CSF file         <state>_desc.parquet" in result.stdout, output
            assert "  CSF header       <state>_header.toml" in result.stdout, output
        assert result.stdout.count("Name of state:") == 1 and "Name of state:" not in result.stderr, output

        return result.stdout

    suffix = "_mpi" if launcher else ""
    previous_files: dict[Path, bytes] = {}
    solver = "mcdhf" + suffix
    if not launcher:
        run(solver, "N\n", failure="Unexpected end of input while reading Default settings?")
    long_state = "N_3s".ljust(127, "_")
    for name in ("N", "N_3s", long_state):
        text = permanent / f"{name}.c"
        text.write_text(CSF if name == "N" else CSF.replace("2s", "3s"))
        descriptors(text)
        text.unlink()
        pair = [
            permanent / f"{name}{ending}"
            for ending in ("_header.toml", "_desc.parquet")
        ]
        if name == "N":
            older = permanent / f"{name}_descriptors.parquet"
            older.write_bytes(b"older descriptor must not shadow the current file")
            pair.append(older)
        previous_files.update({path: path.read_bytes() for path in pair})
        run("wfn-estimator", f"{name}\ny\n2\n*\n")
        run("spin-angular" + suffix, name + ("\nn\nn\n" if launcher else "\ny\n"))
        if name == "N":
            initial = permanent / "N.initial.wfn"
            valid = initial.read_bytes()
            short = bytearray(valid)
            # Change the first orbital's advertised extent while retaining the
            # shared grid and the existing fixed-width P/Q columns.
            struct.pack_into("<i", short, struct.calcsize("<8s4i"), 2)
            initial.write_bytes(short)
            run(solver, f"{name}\ny\n1\n1s\n\n1\n", failure="fewer than three supported target points")
            initial.write_bytes(valid)
        scf_answers = f"{name}\ny\n1\n1s\n\n1\n"
        reference = run(solver, scf_answers)
        if name == "N":
            # Use identical descriptor bytes and rank counts under a second, deep launch root.
            deep = root.joinpath(*(["长路径 with spaces"] * 14))
            deep.mkdir(parents=True)
            for filename in ("nucleus.nml", "N_header.toml", "N_desc.parquet"):
                (deep / filename).write_bytes((permanent / filename).read_bytes())
            if launcher:
                (deep / "disks").write_text(f"'{deep}'\n" + "'scratch'\n" * 2)
            run("wfn-estimator", "N\ny\n2\n*\n", deep)
            run("spin-angular" + suffix, "N\n" + ("n\nn\n" if launcher else "y\n"), deep)
            actual = run(solver, scf_answers, deep)
            for extension in (".initial.wfn", ".wfn", ".mix"):
                assert (deep / ("N" + extension)).read_bytes() == (permanent / ("N" + extension)).read_bytes(), extension
            records_pattern = r"^(?: Iteration number|Average energy|  1s )[^\n]*"
            assert re.findall(records_pattern, actual, re.MULTILINE) == re.findall(records_pattern, reference, re.MULTILINE)
        run(
            "ci-solver" + suffix,
            f"y\n{name}\n" + ("n\n" if launcher else "") + "n\n" * 6 + "1\n",
        )
        if not launcher and name == "N":
            assert "Level 1 will be computed." in (permanent / "N.cisum").read_text()

        if name in ("N_3s", long_state):
            for source, ci_answer in (("mcdhf", "n"), ("ci", "y")):
                run("jj2lsj_omp", f"{name}\n{ci_answer}\nn\ny\n")
                if name == long_state:
                    labels = (permanent / f"{name}.{source}.lsj.labels").read_bytes()
                    assert labels and labels == (permanent / f"N_3s.{source}.lsj.labels").read_bytes()

        for path, expected in previous_files.items():
            assert path.read_bytes() == expected, path
        for extension in (
            ".initial.wfn",
            ".wfn",
            ".mix",
            ".rmcdhf.summary",
            ".cimix",
        ):
            path = permanent / (name + extension)
            assert path.is_file() and path.stat().st_size > 0, path
            previous_files[path] = path.read_bytes()
        for retired in (".rangular.log", ".rmcdhf.log"):
            assert not (launch / (name + retired)).exists()
        for extension in (".spin-angular.log", ".mcdhf.log"):
            assert (launch / (name + extension)).read_text().splitlines()[0] == name
        for rank in range(2 if launcher else 1):
            channel_dir = permanent
            if launcher:
                scratch = scratch_roots[rank]
                channel_dir = scratch / f"{rank:03d}"
                shard = scratch / f"mpi_{rank:03d}.spin-angular"
                assert set(scratch.iterdir()) == {channel_dir, shard, shard.with_name(shard.name + ".lock")}
            else:
                shard = permanent / f"{name}.spin-angular"
                previous_files[shard] = shard.read_bytes()
            payload = shard.read_bytes()
            assert payload[:8] == b"ANG-CSFS" and payload[-8:] == b"ANG-DONE"
            restart_name = f"{name}.rci.rank{rank:03d}.restart" if launcher else f"{name}.rci.restart"
            restart = channel_dir / restart_name
            assert restart.stat().st_size > 0
            previous_files[restart] = restart.read_bytes()

    assert (permanent / "N.initial.wfn").read_bytes() != (
        permanent / "N_3s.initial.wfn"
    ).read_bytes()
    for generic in (
        "rcsf_header.toml",
        "rcsf_desc.parquet",
        "rcsf_descriptors.parquet",
        "rwfn.inp",
        "rwfn.out",
        "rmix.out",
        "rmcdhf.sum",
        "rmcdhf.log",
        "rangular.log",
        "mcp000.30",
        "mcp.30",
        "mcp.mcpidx",
        "rci.res",
        "rci000.res",
    ):
        assert not list(root.rglob(generic)), generic

    saved_wave = permanent / "N_3s.wfn"
    archived_wave = saved_wave.with_suffix(".w")
    saved_wave.rename(archived_wave)
    result = subprocess.run(
        [*launcher, binaries / ("ci-solver" + suffix)],
        cwd=launch,
        input="y\nN_3s\n" + ("n\n" if launcher else "") + "n\n" * 6 + "1\n",
        text=True,
        capture_output=True,
        timeout=45,
        check=False,
    )
    assert result.returncode != 0 and "N_3s.wfn" in result.stderr, result.stderr
    assert not saved_wave.exists()
    assert archived_wave.read_bytes() == previous_files[saved_wave]

    # Resume the first state after the second state has generated its own MCP and RCI files.
    run("ci-solver" + suffix, "n\nN\ny\nn\n1\n")
    assert (permanent / "N.cimix").read_bytes() == previous_files[permanent / "N.cimix"]

    if not launcher:
        result = subprocess.run(
            [binaries / "wfn-estimator"],
            cwd=permanent,
            input="N_3s\ny\n1\nN_3s.w\n*\n",
            text=True,
            capture_output=True,
            timeout=15,
            check=False,
        )
        assert result.returncode != 0 and "Use a .wfn" in result.stderr, result.stderr
        assert (permanent / "N_3s.initial.wfn").read_bytes() == previous_files[permanent / "N_3s.initial.wfn"]
        (permanent / "N.initial_header.toml").write_bytes(
            (permanent / "N_header.toml").read_bytes()
        )
        path = permanent / "N.initial.wfn"
        original = path.read_bytes()
        for program, state, error in (
            ("wfn-estimator", "N", "Orbital path also belongs"),
            ("mcdhf", "N.initial", "Invalid state name"),
        ):
            result = subprocess.run(
                [binaries / program],
                cwd=permanent,
                input=f"{state}\ny\n",
                text=True,
                capture_output=True,
                timeout=15,
                check=False,
            )
            assert (
                result.returncode != 0 and error in result.stderr
            ), result.stderr
            assert path.read_bytes() == original
    # Reject bad prefixes before touching calculation output, even with old inputs present.
    invalid = root / "invalid"
    invalid.mkdir()
    if launcher:
        (invalid / "disks").write_bytes((launch / "disks").read_bytes())
    for source, target in (
        ("N_header.toml", "rcsf_header.toml"),
        ("N_desc.parquet", "rcsf_desc.parquet"),
        ("nucleus.nml", "nucleus.nml"),
    ):
        (invalid / target).write_bytes((permanent / source).read_bytes())
    expected_inputs = {item.name: item.read_bytes() for item in invalid.iterdir()}
    for prefix in ("", "y ! Default settings", "two names", "../N", "a\\N", ".", "..", "N.3s", "a\x01b", "x" * 128):
        run("spin-angular" + suffix, f"{prefix}\ny\n", invalid, failure="Invalid state name")
    assert {item.name: item.read_bytes() for item in invalid.iterdir()} == expected_inputs
    run("wfn-estimator", "y\ny\n2\n*\n", invalid, failure="y_header.toml")
    assert not (invalid / "rwfn.inp").exists()

    # Request roots in two blocks with equal J and opposite parity.
    even = [Record((Shell(label, 2),), 0) for label in ("1s", "2s")]
    odd = [
        Record((Shell(label, 1, 1, 1), Shell("2p-", 1, 1, 1)), 0, -1)
        for label in ("1s", "2s")
    ]
    basis = permanent / "blocks.c"
    basis.write_text(
        "Core subshells:\n\nPeel subshells:\n1s 2s 2p-\nCSF(s):\n"
        + "".join(map(text_record, even)) + " *\n" + "".join(map(text_record, odd))
    )
    descriptors(basis)
    basis.unlink()
    run("wfn-estimator", "blocks\ny\n2\n*\n")
    run("spin-angular" + suffix, "blocks\n" + ("n\nn\n" if launcher else "y\n"))

    def check_roots(path: Path) -> None:
        blocks = read_stream(path, permanent / "blocks_desc.parquet")
        assert [(block.csf_count, block.roots, block.two_j, block.parity) for block in blocks] == [
            (2, [1, 2], 0, 1), (2, [1], 0, -1),
        ], path

    root_requirement = "Block 2 (0-) requires at least one valid atomic state function index"
    missing_root = "Missing level selection. " + root_requirement
    blank_selections = ["\n", " \t\n"]
    run(solver, "blocks\ny\n1-2\n1\n1\n1s\n\n1\n")
    path = permanent / "blocks.mix"
    check_roots(path)
    original = path.read_bytes()
    for blank_selection in blank_selections:
        run(solver, "blocks\ny\n1\n" + blank_selection, failure=missing_root)
        assert path.read_bytes() == original

    ci_answers = "y\nblocks\n" + ("n\n" if launcher else "") + "n\n" * 6
    run("ci-solver" + suffix, ci_answers + "1\t2\n1\n")
    path = permanent / "blocks.cimix"
    check_roots(path)
    if not launcher:
        lines = [line.strip() for line in (permanent / "blocks.cisum").read_text().splitlines()]
        count_line = lines.index("3 levels will be computed;")
        assert lines[count_line + 1] == "their indices are: 1, 2, 1."
    outputs = {item: item.read_bytes() for item in [path, *root.rglob("blocks.rci*.restart")]}
    assert len(outputs) == (3 if launcher else 2)
    run("ci-solver" + suffix, ci_answers + "\n1\n", failure="Missing level selection. Block 1 (0+)")
    assert all(item.read_bytes() == previous for item, previous in outputs.items())

    command = [*launcher, binaries / ("ci-solver" + suffix)]
    with subprocess.Popen(command, cwd=launch, stdin=subprocess.PIPE, stdout=subprocess.PIPE,
                          stderr=subprocess.PIPE) as process:
        assert process.stdin is not None and process.stdout is not None
        try:
            process.stdin.write((ci_answers + "1\n").encode())
            process.stdin.flush()
            prompt = b""
            with selectors.DefaultSelector() as ready:
                ready.register(process.stdout, selectors.EVENT_READ)
                while not any(line.split()[:3] == [b"Block", b"2", b"block_csf_count"]
                              for line in prompt.split(b"\n")[:-1]):
                    assert ready.select(timeout=30), prompt.decode()
                    chunk = os.read(process.stdout.fileno(), 8192)
                    assert chunk, prompt.decode()
                    prompt += chunk
            assert prompt.count(b"Enter the atomic state function indices") == 1, prompt.decode()
            assert prompt.count(b"Columns: block index,   J/parity,    CSF count.") == 1, prompt.decode()
            assert b"There are 2 symmetry blocks." in prompt, prompt.decode()
            remaining_stdout, stderr = process.communicate(b"\n", timeout=30)
            assert process.returncode != 0 and missing_root.encode() in stderr, (prompt + remaining_stdout, stderr)
            assert b"Enter the atomic state function indices" not in stderr
            assert b"Calculation Completed :" not in prompt + remaining_stdout
        finally:
            if process.poll() is None:
                process.kill()
    assert all(item.read_bytes() == previous for item, previous in outputs.items())

    bad_choices = [(choice, missing_root) for choice in blank_selections[1:]]
    bad_choices += [(choice, root_requirement) for choice in ("0\n", "1-3\n", "1-\n")]
    if not launcher:
        # Open MPI's stdin forwarding may leave rank 0 waiting after the launcher sees EOF.
        bad_choices.append(("", missing_root))
    for bad_choice, expected_error in bad_choices:
        run("ci-solver" + suffix, ci_answers + "1\n" + bad_choice, failure=expected_error)
        assert all(item.read_bytes() == previous for item, previous in outputs.items())
    run("ci-solver" + suffix, "n\nblocks\ny\nn\n1-2\n1\n")
    check_roots(path)
    summary = (permanent / "blocks.cisum").read_text()
    # Both spacing tables belong to the primary eigenenergies, before the separate self-energy estimates.
    assert summary.count("Energy of each level relative to immediately lower level:") == 1, summary
    assert summary.count("Energy of each level relative to lowest level:") == 1, summary

    # Interaction flag bit zero marks diagonal-only angular data.
    shards = ([scratch / f"mpi_{rank:03d}.spin-angular" for rank, scratch in enumerate(scratch_roots)]
              if launcher else [permanent / "blocks.spin-angular"])
    for shard in shards:
        data = bytearray(shard.read_bytes())
        struct.pack_into("<i", data, 176, 1)
        shard.write_bytes(data)
    run(solver, "blocks\ny\n1\n1\n1\n1s\n\n1\n",
        failure="Regenerate the angular data with spin-angular")


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("binaries", type=Path)
    parser.add_argument("--mpiexec")
    args = parser.parse_args()
    with tempfile.TemporaryDirectory(prefix="states-") as directory:
        workflow(
            args.binaries.resolve(),
            Path(directory),
            [args.mpiexec, "-n", "2"] if args.mpiexec else [],
        )
