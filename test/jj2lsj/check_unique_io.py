"""Exercise the production label reader, block workspace and reassignment algorithm."""
from pathlib import Path
import subprocess
import sys
import tempfile


def level(number: int, j: str = "0") -> str:
    return f"{number:3d} {j:>4}     +        {-number:16.9f}     {100:7.3f}%\n"


def component(mix: float, weight: float, label: str) -> str:
    return f"       {mix:12.8f}   {weight:11.8f}   {label}\n"


def check_block_storage(executable: Path, root: Path, header: str) -> None:
    def run(name: str, body: str, *, limited: bool = False, error: str = "") -> Path:
        def limit_address_space() -> None:
            import resource
            _, hard = resource.getrlimit(resource.RLIMIT_AS)
            resource.setrlimit(resource.RLIMIT_AS, (64 * 1024**2, hard))

        work = root / name
        work.mkdir()
        (work / "input.lbl").write_text(header + body)
        result = subprocess.run([executable], cwd=work, capture_output=True, timeout=60,
                                preexec_fn=limit_address_space if limited else None)
        if error:
            assert result.returncode != 0 and f"assign_unique_lsj_labels: {error}".encode() in result.stderr, result
        else:
            assert result.returncode == 0, (name, result.stderr)
        return work

    # Level 2 successively loses A, B and C, then takes its fourth label.
    # The original predecessors must precede the unused tail after rotation.
    first = level(1) + component(-0.8, 0.64, "A")
    skipped = component(0.7, 0.49, "A") + component(-0.5, 0.25, "B") + component(0.4, 0.16, "C")
    winner = component(-0.2, 0.04, "D")
    tail = component(-0.0, 0.0, "E" * 256)
    others = level(3) + component(0.6, 0.36, "B") + level(4) + component(0.55, 0.3025, "C")
    body = first + level(2) + skipped + winner + tail + others
    work = run("rotations", body)
    assert (work / "unique.lbl").read_text() == header + first + level(2) + winner + skipped + tail + others
    assert (work / "unique.summary").read_text().splitlines()[4:8] == [
        "Pos   1   0.640000000    1   A", "Pos   3   0.360000000    1   B",
        "Pos   4   0.302500000    1   C", "Pos   2   0.040000000    4   D",
    ]

    # An equal leading weight must favor the earlier level, including after directory growth.
    tall = "".join(level(i % 999 + 1) + component(1.0, 1.0, f"label {i}") for i in range(10000))
    work = run("levels-limit", tall)
    assert (work / "unique.lbl").read_text() == header + tall
    summary = (work / "unique.summary").read_text().splitlines()
    assert [line.split()[-1] for line in summary[4:-2]] == [str(i) for i in range(10000)]
    run("levels-overflow", tall + first, error="level capacity exceeded")

    # The 10,000th component slot is required for lookahead even at EOF.
    filler = component(-0.0, 0.0, "tail")
    wide = level(2) + component(1.0, 1.0, "B") + filler * 9998
    alternating = " \n".join([first, wide + first, first, wide])
    work = run("alternating", alternating.rstrip("\n"))
    assert (work / "unique.lbl").read_text() == header + alternating
    assert (work / "unique.summary").read_text().count("Composition  Serial No.") == 4
    for name, ending in (("eof", ""), ("next", first), ("separator", " \n" + first)):
        run(f"components-overflow-{name}", wide + filler + ending, error="component capacity exceeded")

    if sys.platform.startswith("linux"):
        # Identical payload sizes, but only the second input needs all levels resident at once.
        rows = [level(i) + component(1.0, 1.0, f"root {i}") + filler * 8191 for i in range(1, 33)]
        groups = " \n".join("".join(rows[i:i + 8]) for i in range(0, len(rows), 8))
        work = run("bounded-blocks", groups, limited=True)
        assert (work / "unique.lbl").read_text() == header + groups
        run("bounded-failure", "".join(rows), limited=True, error="cannot allocate level components")


def main() -> None:
    if sys.argv[1] == "--compile":
        compiler, destination = sys.argv[2:4]
        root = Path(__file__).resolve().parents[2]
        work = Path(destination).resolve()
        work.mkdir(parents=True, exist_ok=True)
        subprocess.run([compiler, "-std=f2018", "-fcheck=all", "-fbacktrace",
                        str(root / "src/lib/relatom_base/cal_constants.f90"),
                        str(root / "src/lib/relatom_base/grasp_parameters.f90"),
                        str(root / "src/lib/relatom_base/input_error_handling.f90"),
                        str(root / "src/apps/jj2lsj/jj2lsj_label_blocks.f90"),
                        str(root / "src/apps/jj2lsj/jj2lsj_unique_labels.f90"),
                        str(root / "test/jj2lsj/unique_io.f90"),
                        "-o", "unique"], cwd=work, check=True)
        return
    executable = Path(sys.argv[1]).resolve()
    header = " Pos   J   Parity      Energy Total      Comp. of ASF\n"
    one = level(1) + component(1.0, 1.0, "label A")
    # Collision requires reassignment, preserving the original label algorithm.
    collision = (level(1) + component(0.8, 0.64, "label A")
                 + component(0.6, 0.36, "label B")
                 + level(2) + component(0.9, 0.81, "label A")
                 + component(0.4, 0.16, "label C"))
    valid = {"one": one, "collision": collision,
             "groups": one + " \n" + level(2, "1") + component(1.0, 1.0, "label B")}
    invalid = {"empty": "", "header_only": header,
               "bad_level": header + level(1).replace("-1.000", "xx.000"),
               "no_components": header + level(1),
               "empty_group": header + level(1) + " \n",
               "bad_component": header + level(1) + "       invalid number\n",
               "short_component": header + level(1) + "       1.0\n",
               "zero_weight": header + level(1) + component(1.0, 0.0, "label A"),
               "nan_weight": header + level(1) + component(1.0, float('nan'), "label A")}
    invalid["exhausted_labels"] = header + one + level(2) + component(1.0, 1.0, "label A")
    invalid["zero_after_collision"] = (header + one + level(2)
                                       + component(0.5, 0.25, "label A")
                                       + component(0.0, 0.0, "label B"))
    invalid["empty_middle"] = header + one + " \n \n" + one
    invalid["trailing_separator"] = header + one + " \n"
    invalid["truncated_next_level"] = header + one + level(2)[:40]
    invalid["negative_weight"] = header + one + component(0.1, -0.01, "label B")
    invalid["infinite_amplitude"] = header + level(1) + component(float("inf"), 1.0, "label A")
    invalid["nan_energy"] = header + level(1).replace("-1.000000000", "         NaN") + component(1.0, 1.0, "A")
    with tempfile.TemporaryDirectory(prefix="unique-io-") as temporary:
        root = Path(temporary)
        for name, body in valid.items():
            work = root / name
            work.mkdir()
            (work / "input.lbl").write_text(header + body)
            result = subprocess.run([executable], cwd=work, capture_output=True, timeout=30)
            assert result.returncode == 0, (name, result.stdout, result.stderr)
            output = (work / "unique.lbl").read_text()
            assert "label A" in output
            if name == "collision":
                assert "label B" in (work / "unique.summary").read_text()
            reference = Path(sys.argv[2]) if len(sys.argv) > 2 else Path(__file__).with_name("unique_expected")
            for filename in ("unique.lbl", "unique.summary"):
                target = reference / f"{name}-{filename}"
                actual = (work / filename).read_bytes()
                assert actual == target.read_bytes(), (name, filename)
        for name, body in invalid.items():
            work = root / name
            work.mkdir()
            (work / "input.lbl").write_text(body)
            result = subprocess.run([executable], cwd=work, capture_output=True, timeout=30)
            assert result.returncode != 0, (name, "invalid input accepted")
            assert b"assign_unique_lsj_labels:" in result.stderr, (name, result.stderr)
        check_block_storage(executable, root, header)
    print(f"assign_unique_lsj_labels: {len(valid)} reference and {len(invalid)} malformed cases plus block checks passed")


if __name__ == "__main__":
    main()
