"""Compare serial RIS4 reports from freshly computed and cached Ni coefficients."""

import shutil
import sys
import tempfile
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from radial_density.regression import run


def main() -> None:
    command = [str(Path(sys.argv[1]).resolve())]
    data = Path(sys.argv[2])
    for higher_order in ("n", "y"):
        with tempfile.TemporaryDirectory(prefix="ris4-cache-reuse-") as temporary:
            work = Path(temporary)
            for name in ("nucleus.nml", "test.mix", "test.wfn", "test_desc.parquet", "test_header.toml"):
                shutil.copyfile(data / name, work / name)

            answers = f"y\ntest\nn\n{higher_order}\n"
            cold = run(command, work, answers + "y\n")
            assert cold.index("Compute higher order") < cold.index("[Input]") < cold.index("[Isotope shifts]")
            assert cold.index("[Isotope shifts]") < cold.index("Save ang. coefficients")
            caches = {path: path.read_bytes() for path in (work / "test.isotope.one-body.angular.cache", work / "test.isotope.two-body.angular.cache")}
            assert all(path.name in cold.split("[Output]")[1] for path in caches)
            report = work / "test.mcdhf.isotope-shift"
            expected = report.read_bytes()
            report.unlink()

            output = run(command, work, answers)
            assert "One-body angular file available" in output, output
            assert "Two-body angular file available" in output, output
            assert "angular.cache" not in output.split("[Output]")[1]
            assert report.read_bytes() == expected, "Cache reuse changed the RIS4 report"
            for path, contents in caches.items():
                assert path.read_bytes() == contents, f"Cache reuse changed {path.name}"

            # A single cache miss must list only the file published in this run.
            one, two = caches
            one.unlink()
            partial = run(command, work, answers + "y\n")
            listing = partial.split("[Output]")[1]
            assert one.name in listing and two.name not in listing
            assert one.read_bytes() == caches[one] and two.read_bytes() == caches[two]
            assert report.read_bytes() == expected


if __name__ == "__main__":
    main()
