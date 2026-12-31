"""Exercise root-owned descriptor input through real MPI broadcasts and MCP output."""
from __future__ import annotations

import argparse
import csv
import math
import os
import shutil
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

SUITE = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(SUITE / "test"))
sys.path.insert(0, str(SUITE / "scripts"))
import spin_angular_compare
from mixing_stream import read_stream
from radial_density.regression import fixture
from relatom_config import angular, write_config
from test_csf_descriptors import Record, Shell, basic_blocks, write_fixture

ARGUMENTS: argparse.Namespace


class MpiDescriptorTests(unittest.TestCase):
    def setUp(self) -> None:
        self.temporary = tempfile.TemporaryDirectory(prefix="rgmpi-")
        self.addCleanup(self.temporary.cleanup)
        self.root = Path(self.temporary.name)
        parquet_path, _, self.text_path = write_fixture(
            self.root / "inputs", ["1s"], ["2s", "2p-", "2p", "3s", "3p-", "3p"], basic_blocks()
        )
        self.binary_path = parquet_path

    def execute(
        self, label: str, ranks: int, options: list[str], *, descriptor: Path | str | None = None,
        zero_first: bool = False, default_text: bool = False,
    ) -> tuple[subprocess.CompletedProcess[str], Path]:
        directory = self.root / label
        directory.mkdir()
        if default_text:
            shutil.copyfile(self.binary_path, directory / "case_desc.parquet")
            shutil.copyfile(self.binary_path.parent / "csfs_header.toml", directory / "case_header.toml")
        binary = ARGUMENTS.diagnostic if "--timings" in options else ARGUMENTS.rangular
        paths = {"csf_descriptors": descriptor} if descriptor else {}
        write_config(directory, angular(zero_first=zero_first, **paths))
        return self.run_mpi(binary, directory, ranks, options), directory

    @staticmethod
    def run_mpi(
        executable: Path, directory: Path, ranks: int, options: list[str]
    ) -> subprocess.CompletedProcess[str]:
        environment = os.environ | {
            "MPI_TMP": str(directory), "OMP_NUM_THREADS": "1", "OPENBLAS_NUM_THREADS": "1",
            "OMPI_ALLOW_RUN_AS_ROOT": "1", "OMPI_ALLOW_RUN_AS_ROOT_CONFIRM": "1",
            "OMPI_MCA_rmaps_base_oversubscribe": "1",
        }
        return subprocess.run(
            [str(ARGUMENTS.mpiexec), ARGUMENTS.numproc_flag, str(ranks), str(executable), *options],
            cwd=directory, stdin=subprocess.DEVNULL, text=True, capture_output=True,
            env=environment, timeout=30, check=False,
        )

    def successful_run(
        self, label: str, ranks: int, options: list[str], *, descriptor: Path | str | None = None,
        zero_first: bool = False, default_text: bool = False,
    ) -> Path:
        result, directory = self.execute(
            label, ranks, options, descriptor=descriptor, zero_first=zero_first, default_text=default_text
        )
        self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
        self.assertIn("Calculation Completed :", result.stdout)
        return directory

    @staticmethod
    def outputs(directory: Path) -> dict[str, bytes]:
        return {str(path.relative_to(directory)): path.read_bytes() for path in directory.glob("mpi_*.spin-angular")}

    def dataset(self, directory: Path) -> spin_angular_compare.Dataset:
        return spin_angular_compare.Dataset(directory)

    def test_full_interaction_and_empty_ranks(self) -> None:
        reference_dataset = None
        for ranks in (1, 2, 4):
            with self.subTest(ranks=ranks):
                text_directory = self.successful_run(f"text-{ranks}", ranks, [], default_text=True)
                binary_directory = self.successful_run(
                    f"binary-{ranks}", ranks,
                    ["--timings", "timings.csv"], descriptor=self.binary_path,
                )
                self.assertFalse((binary_directory / "rcsf.inp").exists())
                self.assertEqual(len(self.outputs(text_directory)), ranks)
                input_comparison = spin_angular_compare.compare(self.dataset(text_directory), self.dataset(binary_directory),
                                                     atol=0.0, rtol=0.0)
                self.assertEqual(input_comparison["status"], "equal", input_comparison)
                for rank_index in range(ranks):
                    profile = binary_directory / f"{rank_index:03d}" / f"timings.rank{rank_index:03d}.csv"
                    with profile.open() as stream:
                        rows = list(csv.DictReader(stream))
                    self.assertTrue(all(float(row["wall_seconds"]) >= 0 for row in rows))
                    loads = [row for row in rows if row["stage"] == "csf_load_and_broadcast"]
                    self.assertEqual([int(row["records"]) for row in loads], [5, 2, 3])
                    self.assertTrue(all(row["storage"] == "descriptors" for row in loads))
                    self.assertEqual(rows[-1]["stage"], "program_before_finalize_including_interaction_input")
                current_dataset = self.dataset(binary_directory)
                if reference_dataset is None:
                    reference_dataset = self.dataset(text_directory)
                comparison = spin_angular_compare.compare(reference_dataset, current_dataset, atol=0.0, rtol=0.0)
                self.assertEqual(comparison["status"], "equal", comparison)
                self.assertGreater(sum(channel["compared"] for channel in comparison["channels"]), 0)

    def test_first_order_and_absolute_profile_paths(self) -> None:
        parquet_path, _, _ = write_fixture(
            self.root / "first-inputs", ["1s"], ["2s", "2p-", "2p", "3s", "3p-", "3p"],
            basic_blocks(), zero_order_counts=[1, 2, 2],
        )
        full = self.successful_run(
            "full", 2, [], descriptor=parquet_path, zero_first=False
        )
        candidate = self.successful_run(
            "first", 2,
            ["--timings", str(self.root / "profile.csv")], descriptor=parquet_path,
            zero_first=True,
        )
        self.assertNotEqual(self.outputs(full), self.outputs(candidate))
        summary = (candidate / "000" / "fort.24").read_text()
        self.assertEqual(
            [line.strip() for line in summary.splitlines() if "zero-order space" in line],
            [f"Configuration state functions 1--{count} constitute the zero-order space." for count in [1, 2, 2]],
        )
        self.assertTrue((self.root / "profile.rank000.csv").is_file())
        self.assertTrue((self.root / "profile.rank001.csv").is_file())

    def test_invalid_or_missing_zero_first_counts_stop_mpi_job(self) -> None:
        for case, counts, message in (
            ("missing", None, "missing block_info.zero_order_counts"),
            ("empty-prefix", [0, 1, 1], "positive zero_order_counts"),
            ("wrong-length", [1], "length does not match block count"),
            ("outside-block", [1, 3, 1], "invalid zero-order CSF count for block 2"),
        ):
            with self.subTest(case=case):
                parquet, _, _ = write_fixture(
                    self.root / f"inputs-{case}", ["1s"], ["2s", "2p-", "2p", "3s", "3p-", "3p"],
                    basic_blocks(), zero_order_counts=counts,
                )
                result, directory = self.execute(
                    case, 2, [], descriptor=parquet, zero_first=True
                )
                self.assertNotEqual(result.returncode, 0)
                self.assertIn(message, result.stderr)
                self.assertFalse(self.outputs(directory))

    def test_rci_zero_first_is_independent_of_default_settings(self) -> None:
        if ARGUMENTS.rci is None:
            self.skipTest("ci-solver_mpi is needed for the shared partition test")
        energies: dict[str, float] = {}
        for name, defaults, restricted, counts in [
            ("default-full", True, False, None),
            ("default-full-with-counts", True, False, [1]),
            ("default-partition", True, True, [1]),
            ("nondefault-partition", False, True, [1]),
        ]:
            with self.subTest(case=name):
                directory = self.root / name
                fixture(directory, True, True)
                # Two first-order CSFs with nonzero Coulomb coupling. The
                # partition removes their off-diagonal term from the CI matrix.
                parquet, header, _ = write_fixture(
                    directory, [], ["1s", "3s", "2p"],
                    [[
                        Record((Shell("1s", 2),), 0),
                        Record((Shell("3s", 2),), 0),
                        Record((Shell("2p", 2, 0, 0),), 0),
                    ]],
                    zero_order_counts=counts,
                )
                parquet.rename(directory / "case_desc.parquet")
                header.rename(directory / "case_header.toml")
                for filename in ("case.c", "case.cimix", "rcsf.inp"):
                    (directory / filename).unlink()
                (directory / "relatom.toml").write_text(
                    'conf="case"\n[ci-solver]\nlevels_by_block=["1"]\n'
                    'breit=false\nvacuum_polarization=false\nself_energy=false\n'
                    f"default_settings={str(defaults).lower()}\n"
                    f"zero_first={str(restricted).lower()}\n",
                    encoding="utf-8",
                )
                result = self.run_mpi(ARGUMENTS.rci, directory, 2, [])
                self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
                self.assertTrue((directory / "case.cimix").is_file())
                summary = (directory / "case.cisum").read_text()
                self.assertEqual("Configuration state functions 1--1 constitute the zero-order space" in summary, restricted)
                block, = read_stream(directory / "case.cimix", directory / "case_desc.parquet")
                energy, = block.energies
                self.assertTrue(math.isfinite(energy), f"{name}: nonfinite CI energy {energy}")
                energies[name] = energy
        self.assertEqual(len(energies), 4, f"RCI cases with finite energies: {list(energies)}")
        self.assertAlmostEqual(energies["default-full"], energies["default-full-with-counts"])
        self.assertNotAlmostEqual(energies["default-full-with-counts"], energies["default-partition"])
        self.assertAlmostEqual(energies["default-partition"], energies["nondefault-partition"])

    def test_relative_inputs_use_serial_directory(self) -> None:
        # Relative paths are resolved before access from the rank-specific cwd.
        relative_binary = "../inputs/csfs_desc.parquet"
        reference = self.successful_run("relative-text", 2, [], descriptor=self.binary_path)
        candidate = self.successful_run("relative-binary", 2, [], descriptor=relative_binary)
        comparison = spin_angular_compare.compare(self.dataset(reference), self.dataset(candidate), atol=0.0, rtol=0.0)
        self.assertEqual(comparison["status"], "equal", comparison)

    def test_invalid_descriptor_stops_mpi_job(self) -> None:
        import pyarrow as arrow
        from pyarrow import parquet
        for label in ("truncated", "bad-state"):
            with self.subTest(case=label):
                path = self.root / f"{label}_desc.parquet"
                shutil.copyfile(self.binary_path.parent / "csfs_header.toml", self.root / f"{label}_header.toml")
                if label == "truncated":
                    path.write_bytes(self.binary_path.read_bytes()[:-1])
                else:
                    table = parquet.read_table(self.binary_path)
                    columns = [c.to_pylist() for c in table.columns]
                    columns[1][0] = 1  # invalid full-shell seniority
                    parquet.write_table(arrow.Table.from_arrays(
                        [arrow.array(v, type=arrow.int8()) for v in columns], schema=table.schema), path)
                result, _ = self.execute(label, 2, [], descriptor=path)
                self.assertNotEqual(result.returncode, 0, result.stdout + result.stderr)
                self.assertIn("CSF descriptor", result.stderr)

    def test_existing_profile_is_preserved(self) -> None:
        profile_path = self.root / "existing.rank000.csv"
        profile_path.write_text("keep this file\n")
        result, _ = self.execute(
            "existing-profile", 2,
            ["--timings", str(self.root / "existing.csv")], descriptor=self.binary_path,
        )
        self.assertNotEqual(result.returncode, 0)
        self.assertEqual(profile_path.read_text(), "keep this file\n")

    def test_command_line_validation_and_help(self) -> None:
        for options in (["--csf-descriptors"], ["--unknown"],
                        ["--csf-text", "input.c", "--csf-descriptors", "input.bin"],
                        ["--csf-descriptors", "mpi_000.spin-angular"]):
            result = subprocess.run([str(ARGUMENTS.rangular), *options], cwd=self.root,
                                    text=True, capture_output=True, timeout=10, check=False)
            self.assertNotEqual(result.returncode, 0)
        result = subprocess.run([str(ARGUMENTS.rangular), "--help"], cwd=self.root,
                                text=True, capture_output=True, timeout=10, check=False)
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertIn("relatom.toml", result.stdout)
        self.assertNotIn("--csf-descriptors", result.stdout)
        self.assertNotIn("--timings", result.stdout)

    def test_help_before_work_directory_setup(self) -> None:
        directory = self.root / "help"
        directory.mkdir()
        programs = [(ARGUMENTS.rangular, "relatom.toml", 3), (ARGUMENTS.diagnostic, "--timings", 4)]
        if ARGUMENTS.rci:
            programs.append((ARGUMENTS.rci, "relatom.toml", 3))
        for binary, option, line_count in programs:
            with self.subTest(binary=binary):
                result = self.run_mpi(binary, directory, 2, ["--help"])
                self.assertEqual(result.returncode, 0, result.stderr)
                self.assertEqual(len(result.stdout.splitlines()), line_count, result.stdout)
                self.assertEqual(result.stdout.count(option), 1, result.stdout)
                self.assertNotIn(option, result.stderr)
                self.assertEqual(list(directory.iterdir()), [])

    def test_worker_directory_failure(self) -> None:
        directory = self.root / "worker-failure"
        directory.mkdir()
        # Only rank 1 finds a regular file instead of its scratch directory.
        (directory / "001").write_text("occupied")
        write_config(directory, angular())
        result = self.run_mpi(ARGUMENTS.rangular, directory, 2, [])
        self.assertNotEqual(result.returncode, 0)
        self.assertIn(f"error183 cannot enter MPI rank directory {directory}/001", result.stderr)
        self.assertIn("error201 MPI work directory setup failed", result.stderr)
        self.assertNotIn("error183", result.stdout)
        self.assertNotIn("Calculation Completed :", result.stdout)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--rangular", type=lambda value: Path(value).resolve(), required=True)
    parser.add_argument("--diagnostic", type=Path, required=True)
    parser.add_argument("--rci", type=lambda value: Path(value).resolve())
    parser.add_argument("--mpiexec", type=lambda value: Path(value).resolve(), required=True)
    parser.add_argument("--numproc-flag", default="-np")
    ARGUMENTS, remaining = parser.parse_known_args()
    unittest.main(argv=[sys.argv[0], *remaining])
