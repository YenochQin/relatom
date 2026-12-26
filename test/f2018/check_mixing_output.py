"""Exercise atomic publication, snapshot identity and failed mixing passes."""

from __future__ import annotations

import struct
import subprocess
import sys
import tempfile
from pathlib import Path

PAYLOAD_ERRORS = (
    "Cannot write ASF mixing coefficients",
    "Cannot flush mixing payload",
    "Cannot close the mixing payload",
    "Incomplete mixing payload after flush",
)


def exercise(command: list[str], scenario: str, expected: str = "") -> None:
    with tempfile.TemporaryDirectory(prefix="mix-output-") as directory:
        path = Path(directory) / "fixture.mix"
        path.write_bytes(b"previous pass")
        result = subprocess.run(
            [*command, scenario],
            cwd=directory,
            check=False,
            capture_output=True,
            text=True,
            timeout=20,
        )
        output = result.stdout + result.stderr
        assert not list(Path(directory).glob("*.part*"))
        assert path.is_file(), output
        payload = path.read_bytes()
        if expected:
            failures = (
                line for line in output.splitlines() if "Mixing output failure:" in line
            )
            diagnostic = next(failures, "")
            assert result.returncode > 0 and expected in diagnostic, output
            assert "Mixing output file: fixture.mix" in output, output
            assert "fatal Fortran runtime error" not in output, output
            if len(command) > 1:
                assert "Mixing stream disconnected before MPI abort" in output, output
            if scenario == "limited-rewrite":
                assert payload[:8] == b"CSF--MIX" and len(payload) == 272
                assert struct.unpack_from("<qdqd4d", payload, 208) == (2, -2.0, 1, -1.0, 1.0, 0.0, 0.0, 1.0)
            else:
                assert payload == b"previous pass"
            if scenario.startswith("limited"):
                assert any(message in diagnostic for message in PAYLOAD_ERRORS), output
            print(scenario, result.returncode, len(payload), payload[:8], diagnostic)
            return
        assert result.returncode == 0, output
        assert (Path(directory) / "snapshot.mix").read_bytes() == payload
        assert len(payload) == 272 and payload[:8] == b"CSF--MIX"
        assert struct.unpack_from("<5q", payload, 8) == (2, 2, 2, 4, 2)
        assert payload[48:112] == b"a" * 64
        directory_entries = (0, 1, 2, 1, 0, 240, 2, -1, 2, 1, 1, 256)
        levels_and_vectors = (2, -3.0, 1, -1.5, 1.0, 0.0, 0.0, 1.0)
        assert struct.unpack_from("<12q", payload, 112) == directory_entries
        assert struct.unpack_from("<qdqd4d", payload, 208) == levels_and_vectors


if __name__ == "__main__":
    command = sys.argv[1:]
    exercise(command, "valid")
    if len(command) == 1:
        exercise(command, "incomplete", "Cannot close an incomplete mixing stream")
    exercise(command, "limited", "Mixing output failure:")
    exercise(command, "limited-rewrite", "Mixing output failure:")
    exercise(command, "nonfinite", "Cannot write ASF mixing coefficients")
    exercise(command, "order", "Out-of-order mixing block")
