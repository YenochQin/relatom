"""Compare serial RIS4 reports from freshly computed and cached Ni coefficients."""

import shutil
import sys
import tempfile
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from radial_density.regression import run
from relatom_config import config


def main() -> None:
    command = [str(Path(sys.argv[1]).resolve())]
    data = Path(sys.argv[2])
    for higher_order in (False, True):
        with tempfile.TemporaryDirectory(prefix="ris4-cache-reuse-") as temporary:
            work = Path(temporary)
            for name in ("nucleus.nml", "test.mix", "test.wfn", "test_desc.parquet", "test_header.toml"):
                shutil.copyfile(data / name, work / name)

            options = {"source": "mcdhf", "higher_order_field_shift": higher_order}
            saving = config("test", "isotope", save_angular_cache=True, **options)
            cold = run(command, work, saving)
            assert cold.index("[configurations]") < cold.index("[Isotope shifts]")
            assert "Save ang. coefficients" not in cold and "Compute higher order" not in cold
            caches = {path: path.read_bytes() for path in (work / "test.isotope.one-body.angular.cache", work / "test.isotope.two-body.angular.cache")}
            assert all(path.name in cold.split("[Output]")[1] for path in caches)
            report = work / "test.mcdhf.isotope-shift"
            expected = report.read_bytes()
            report.unlink()

            output = run(command, work, config("test", "isotope", **options))
            assert "One-body angular file available" in output, output
            assert "Two-body angular file available" in output, output
            assert "angular.cache" not in output.split("[Output]")[1]
            assert report.read_bytes() == expected, "Cache reuse changed the RIS4 report"
            for path, contents in caches.items():
                assert path.read_bytes() == contents, f"Cache reuse changed {path.name}"

            # A single cache miss must list only the file published in this run.
            one, two = caches
            one.unlink()
            partial = run(command, work, saving)
            listing = partial.split("[Output]")[1]
            assert one.name in listing and two.name not in listing
            assert one.read_bytes() == caches[one] and two.read_bytes() == caches[two]
            assert report.read_bytes() == expected


if __name__ == "__main__":
    main()
