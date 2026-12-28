"""Wait for each question before sending its answer over a pipe."""

import os
import selectors
import subprocess
import sys
import tempfile
from pathlib import Path


def dialogue(
    binary: Path, work: Path, replies: list[tuple[str, str]]
) -> tuple[int, str, str]:
    with (
        subprocess.Popen(
            [binary],
            cwd=work,
            stdin=subprocess.PIPE,
            stdout=subprocess.PIPE,
            stderr=subprocess.PIPE,
        ) as process,
        selectors.DefaultSelector() as selector,
    ):
        assert process.stdin and process.stdout
        selector.register(process.stdout, selectors.EVENT_READ)
        output = bytearray()
        try:
            for index, (question, answer) in enumerate(replies):
                start = len(output)
                while len(output) == start or not output.endswith(
                    (question + "\n").encode()
                ):
                    assert selector.select(5), (question, output.decode())
                    data = os.read(process.stdout.fileno(), 4096)
                    assert data, (question, output.decode())
                    output.extend(data)
                if index:
                    assert output[start:] == ("\n" + question + "\n").encode(), (
                        output.decode()
                    )
                process.stdin.write((answer + "\n").encode())
                process.stdin.flush()
            tail, errors = process.communicate(timeout=5)
        finally:
            if process.poll() is None:
                process.kill()
                process.wait()
        return process.returncode, (output + tail).decode(), errors.decode()


def main(nucleus: Path, estimator: Path) -> None:
    with tempfile.TemporaryDirectory(dir=Path.cwd()) as directory:
        work = Path(directory)
        code, output, errors = dialogue(
            nucleus,
            work,
            [
                ("nuclear_charge (Z)", "28"),
                ("nuclear_mass_number (A, 0 for a point nucleus)", "58"),
            ],
        )
        lines = output.splitlines()
        title = lines.index("    Write nuclear parameters to nucleus.nml.")
        assert "╚" in lines[title - 3] and lines[title - 2] == "", output
        assert lines[title - 1].startswith("    RelAtom ") and output.count("RelAtom ") == 1, output
        assert (
            code != 0 and "Error [Input]" in errors and "fermi_diffuseness_fm" in errors
        ), errors
        assert "[Output]" not in output and not (work / "nucleus.nml").exists()

        question = "Use default settings? (y/n)"
        code, output, errors = dialogue(
            estimator,
            work,
            [
                ("Name of state:", "missing"),
                (question, "?"),
                (question, "y"),
            ],
        )
        assert output.count(question) == 2 and errors.count("Enter y or n.") == 1, (
            output,
            errors,
        )
        assert (
            code != 0 and "Error [Input]" in errors and "missing_header.toml" in errors
        ), errors
        assert "[Output]" not in output and "Calculation Completed" not in output


if __name__ == "__main__":
    main(Path(sys.argv[1]).resolve(), Path(sys.argv[2]).resolve())
