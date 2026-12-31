"""Check automatic discovery, path handling and the nucleus input writer only."""

import subprocess
import sys
import tempfile
from pathlib import Path

from relatom_config import check_report


def main(nucleus: Path, estimator: Path, fixture: Path, scratch: Path) -> None:
    with tempfile.TemporaryDirectory(dir=scratch) as directory:
        work = Path(directory)
        config = work / "relatom.toml"
        contents = fixture.read_bytes()
        config.write_bytes(contents)
        run = subprocess.run(
            [nucleus],
            cwd=work,
            stdin=subprocess.DEVNULL,
            capture_output=True,
            text=True,
            check=True,
        )
        check_report(run.stdout, contents.decode(), "nucleus")
        assert config.read_bytes() == contents
        actual = (work / "nucleus.nml").read_bytes()
        assert b"nuclear_charge" in actual.lower()

        # Use a distinct filename and no local relatom.toml to catch accidental fallback.
        custom = work / "relatom input.toml"
        custom.write_bytes(contents)
        projection = work / "nested"
        projection.mkdir()
        # A malformed default file must be ignored when -c chooses another file.
        (projection / "relatom.toml").write_text("bad[")
        run = subprocess.run(
            [nucleus, "-c", "../relatom input.toml"],
            cwd=projection,
            input="poison\n",
            capture_output=True,
            text=True,
            check=True,
        )
        check_report(run.stdout, contents.decode(), "nucleus", "../relatom input.toml")
        assert actual == (projection / "nucleus.nml").read_bytes()
        for invalid in (["-c"], ["-c", ""], ["--config", str(custom)],
                        ["-c", "absent.toml"], ["-c", str(custom), "-c", str(config)]):
            result = subprocess.run([nucleus, *invalid], cwd=work, input=b"y\n", capture_output=True)
            assert result.returncode != 0 and not result.stdout.count(b"[configurations]"), result
        assert not list(work.rglob("*.log"))

        # A projection can point to the parent's file from another directory.
        named = work / "layer inputs.toml"
        named.write_text(
            'conf="projection"\n[wfn-estimator]\nprevious_wfn="source.wfn"\n'
            "[mcdhf]\nignored=true\n",
            encoding="utf-8",
        )
        result = subprocess.run(
            [estimator, "--check-config", "../layer inputs.toml"],
            cwd=projection,
            stdin=subprocess.DEVNULL,
            stdout=subprocess.PIPE,
            check=True,
        )
        assert b"conf=projection" in result.stdout
        assert (
            b"[configurations]" in result.stdout
            and b"../layer inputs.toml" in result.stdout
        )
        assert b"previous_wfn" in result.stdout and b"[mcdhf]" not in result.stdout
        assert b'previous_orb' in result.stdout and b'= "*"' in result.stdout
        assert b"default_settings = true" in result.stdout

        # A bad table must not fall back to valid interactive answers.
        config.write_text(
            'conf="example"\n[wfn-estimator]\nnew_add_method="file"\n',
            encoding="utf-8",
        )
        result = subprocess.run(
            [estimator],
            check=False,
            cwd=work,
            input=b"example\ny\n",
            capture_output=True,
        )
        assert result.returncode != 0
        assert b"conf=example wfn-estimator.new_add_wfn" in result.stderr
        assert b"Name of state" not in result.stdout


if __name__ == "__main__":
    main(*(Path(arg).resolve() for arg in sys.argv[1:]))
