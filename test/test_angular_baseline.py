"""Offline tests for the replayable angular baseline manifest capture."""

from __future__ import annotations

import copy
import hashlib
import json
import shutil
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

from test_mcp_compare import write_sparse_master

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))
import capture_angular_baseline as baseline


def digest(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


class BaselineCaptureTests(unittest.TestCase):
    def setUp(self) -> None:
        temporary = tempfile.TemporaryDirectory(prefix="angular-baseline-")
        self.addCleanup(temporary.cleanup)
        self.root = Path(temporary.name)
        self.repository = self.root / "repository"
        self.repository.mkdir()
        subprocess.run(["git", "init", "-q", str(self.repository)], check=True)
        subprocess.run(["git", "-C", str(self.repository), "config", "user.email", "test@example.invalid"], check=True)
        subprocess.run(["git", "-C", str(self.repository), "config", "user.name", "Fixture Author"], check=True)
        source = self.repository / "source.f90"
        source.write_text("program fixture\nend program fixture\n", encoding="ascii")
        subprocess.run(["git", "-C", str(self.repository), "add", "source.f90"], check=True)
        subprocess.run(["git", "-C", str(self.repository), "commit", "-q", "-m", "fixture"], check=True)
        source.write_text("program fixture\n  ! modified\nend program fixture\n", encoding="ascii")
        (self.repository / "new_file.f90").write_text("untracked baseline change\n", encoding="ascii")

        self.build = self.root / "build"
        for target in ("spin-angular", "spin-angular_mpi"):
            variant = "mpi" if target.endswith("_mpi") else "serial"
            directory = self.build / "src/apps/spin-angular" / variant / "CMakeFiles" / f"{target}.dir"
            directory.mkdir(parents=True)
            (directory / "link.txt").write_text(
                f"gfortran -o bin/{target} obj.o -lopenblas\n", encoding="ascii"
            )
        (self.build / "CMakeCache.txt").write_text(
            "CMAKE_BUILD_TYPE:STRING=Release\n"
            "CMAKE_Fortran_COMPILER:FILEPATH=/usr/bin/gfortran\n"
            "CMAKE_Fortran_FLAGS:STRING=\n"
            "CMAKE_Fortran_FLAGS_RELEASE:STRING=-O3\n"
            "BLA_VENDOR:STRING=All\n"
            "BLAS_LIBRARIES:FILEPATH=/usr/lib/libopenblas.so\n"
            "LAPACK_LIBRARIES:STRING=/usr/lib/libopenblas.so;-lm;-ldl\n"
            "MPI_Fortran_COMPILER:FILEPATH=/usr/bin/mpif90\n"
            "MPIEXEC_EXECUTABLE:FILEPATH=/usr/bin/mpiexec\n"
            "GRASP_ENABLE_MPI:BOOL=ON\n"
            "GRASP_BUILD_SERIAL_APPS:BOOL=ON\n",
            encoding="ascii",
        )
        commands = []
        for target, source_file in (
            ("spin-angular", "/src/apps/spin-angular/serial/rangular_main.f90"),
            ("spin-angular_mpi", "/src/apps/spin-angular/mpi/rangular_mpi_main.f90"),
        ):
            commands.append({
                "directory": str(self.build),
                "command": f"/usr/bin/gfortran -O3 -c {self.repository}{source_file} -o "
                           f"CMakeFiles/{target}.dir/rangular_main.f90.o",
                "file": f"{self.repository}{source_file}",
                "output": f"src/apps/spin-angular/{'mpi' if target.endswith('_mpi') else 'serial'}/"
                          f"CMakeFiles/{target}.dir/rangular_main.f90.o",
            })
        (self.build / "compile_commands.json").write_text(json.dumps(commands), encoding="utf-8")

        self.binary_serial = self.root / "spin-angular"
        self.binary_mpi = self.root / "spin-angular_mpi"
        for program, target in (("true", self.binary_serial), ("false", self.binary_mpi)):
            executable = shutil.which(program)
            assert executable is not None, program
            shutil.copyfile(executable, target)
        self.binary_serial.chmod(0o755)
        self.binary_mpi.chmod(0o755)

        self.inputs = self.root / "inputs"
        self.inputs.mkdir()
        (self.inputs / "relatom.toml").write_text('conf = "case"\n[spin-angular]\n', encoding="ascii")
        (self.inputs / "case_desc.parquet").write_bytes(b"descriptor fixture\n")
        basis = digest(self.inputs / "case_desc.parquet")
        (self.inputs / "case_header.toml").write_text(f'csf_sha256 = "{basis}"\n', encoding="ascii")
        (self.inputs / "case.initial.wfn").write_bytes(b"wavefunction fixture\n")
        self.serial_samples = self.root / "serial-samples"
        write_sparse_master(self.serial_samples / "case.spin-angular", [{"csf_count": 2, "columns": [[1], [2]]}],
                            orbitals=4, basis=bytes.fromhex(basis))
        self.mpi_files = {}
        for name, ranks in (("single", 1), ("multi", 2)):
            directory = self.root / f"mpi-{name}-samples"
            for rank in range(ranks):
                shard = directory / f"mpi_{rank:03d}.spin-angular"
                columns = [[col] for col in range(rank + 1, 3, ranks)]
                write_sparse_master(shard, [{"csf_count": 2, "columns": columns}], rank=rank,
                                    rank_count=ranks, orbitals=4, basis=bytes.fromhex(basis))
            self.mpi_files[name] = directory
        self.config = {
            "source_repo": str(self.repository),
            "build_dir": str(self.build),
            "inputs": {
                "config": str(self.inputs / "relatom.toml"),
                "descriptor": str(self.inputs / "case_desc.parquet"),
                "header": str(self.inputs / "case_header.toml"),
                "initial_wavefunction": str(self.inputs / "case.initial.wfn"),
            },
            "settings": {
                "nuclear_model": "finite Fermi nucleus",
                "zero_order_cutoff": [1, 1, 1],
                "orbital_order": ["1s", "2s", "2p-", "2p"],
                "asf": "even AS2",
                "weights": "equal",
                "threshold": 1.0e-12,
                "damping": "default",
                "threads": {"OMP_NUM_THREADS": "1", "OPENBLAS_NUM_THREADS": "1"},
                "binding": "core 0,1",
                "filesystem": "baseline scratch filesystem",
                "cache_state": "cold",
            },
            "modes": {
                "serial": {
                    "layout": "ANG-CSFS",
                    "binary": str(self.binary_serial),
                    "protocol_samples": str(self.serial_samples),
                },
                "mpi_single_rank": {
                    "layout": "ANG-CSFS",
                    "binary": str(self.binary_mpi),
                    "mpi_launcher": shutil.which("mpiexec") or "/usr/bin/mpiexec",
                    "ranks": 1,
                    "protocol_samples": str(self.mpi_files["single"]),
                },
                "mpi_multi_rank": {
                    "layout": "ANG-CSFS",
                    "binary": str(self.binary_mpi),
                    "mpi_launcher": shutil.which("mpiexec") or "/usr/bin/mpiexec",
                    "ranks": 2,
                    "protocol_samples": str(self.mpi_files["multi"]),
                },
            },
        }

    def capture(self, config: dict, name: str = "baseline") -> tuple[Path, dict]:
        specification = self.root / f"{name}.json"
        specification.write_text(json.dumps(config, indent=2), encoding="utf-8")
        output = self.root / name
        manifest = baseline.capture(specification, output)
        return output, manifest

    def test_capture_complete_manifest_and_archives(self) -> None:
        output, manifest = self.capture(self.config)
        self.assertTrue((output / "manifest.json").is_file())
        self.assertTrue((output / "working_tree.patch").is_file())
        self.assertIn("modified", (output / "working_tree.patch").read_text(encoding="utf-8"))
        self.assertTrue(manifest["source"]["dirty"])
        self.assertTrue(manifest["source"]["branch"])
        self.assertTrue(len(manifest["source"]["commit"]) == 40)
        untracked = {item["path"] for item in manifest["source"]["untracked"]}
        self.assertIn("new_file.f90", untracked)
        archived = output / manifest["source"]["untracked"][0]["archive_path"]
        self.assertEqual(archived.read_bytes(), (self.repository / "new_file.f90").read_bytes())
        self.assertEqual(manifest["settings"], self.config["settings"])
        self.assertEqual(manifest["inputs"]["config"]["copy_sha256"], digest(self.inputs / "relatom.toml"))
        self.assertEqual(manifest["inputs"]["descriptor"]["copy_sha256"],
                         digest(self.inputs / "case_desc.parquet"))
        self.assertTrue((output / manifest["inputs"]["descriptor"]["archive_path"]).is_file())
        self.assertEqual(set(manifest["modes"]), {"serial", "mpi_single_rank", "mpi_multi_rank"})
        serial = manifest["modes"]["serial"]
        multi = manifest["modes"]["mpi_multi_rank"]
        self.assertEqual(serial["layout"], "ANG-CSFS")
        for mode in manifest["modes"].values():
            self.assertEqual(mode["angular_convention"], 2)
            self.assertEqual(mode["angular_cutoff_bits"], "3d719799812dea11")
        self.assertEqual(serial["ranks"], 1)
        self.assertIsNone(serial["mpi_launcher"])
        self.assertEqual(multi["layout"], "ANG-CSFS")
        self.assertEqual(multi["ranks"], 2)
        self.assertIsNotNone(multi["mpi_launcher"])
        self.assertEqual(serial["build"]["cmake_cache"]["values"]["CMAKE_BUILD_TYPE"], "Release")
        self.assertTrue(serial["build"]["compile_commands"]["entries"])
        self.assertTrue(serial["build"]["link_commands"])
        self.assertEqual(serial["build"]["binary"]["sha256"], digest(self.binary_serial))
        self.assertEqual(multi["build"]["binary"]["sha256"], digest(self.binary_mpi))
        self.assertIn("dependencies", serial["build"])
        for mode in manifest["modes"].values():
            self.assertTrue(mode["protocol_samples"])
            for sample in mode["protocol_samples"]:
                archived = output / sample["archive_path"]
                self.assertTrue(archived.is_file())
                self.assertEqual(sample["copy_sha256"], digest(archived))
        self.assertIn("platform", manifest["host"])
        self.assertEqual(manifest["thread_environment_configured"], self.config["settings"]["threads"])
        checksums = (output / "SHA256SUMS").read_text(encoding="utf-8").splitlines()
        listed = {line.split("  ", 1)[1]: line.split("  ", 1)[0] for line in checksums}
        self.assertIn("manifest.json", listed)
        self.assertEqual(listed["manifest.json"], digest(output / "manifest.json"))
        for relative, expected in listed.items():
            self.assertEqual(digest(output / relative), expected)

    def test_capture_excludes_sibling_objects_and_stale_build_paths(self) -> None:
        stale = self.build / "src/apps/spin-angular/CMakeFiles/spin-angular.dir"
        stale.mkdir(parents=True)
        (stale / "link.txt").write_text("obsolete link command")
        commands = self.build / "compile_commands.json"
        entries = json.loads(commands.read_text())
        entries.append({
            "directory": str(self.build),
            "file": "/src/apps/spin-angular/common/angular_output.f90",
            "output": "src/apps/spin-angular/common/CMakeFiles/rangular_support.dir/angular_output.f90.o",
        })
        commands.write_text(json.dumps(entries))
        metadata = baseline.build_metadata(self.build, "spin-angular", self.binary_serial)
        self.assertEqual(metadata["compile_commands"]["entries"], entries[:1])
        self.assertEqual(len(metadata["link_commands"]), 1)
        self.assertNotIn("obsolete", metadata["link_commands"][0]["command"])

    def test_rejects_incomplete_or_misleading_baselines(self) -> None:
        cases = []
        config = copy.deepcopy(self.config)
        del config["settings"]["nuclear_model"]
        cases.append(("missing-setting", config))
        config = copy.deepcopy(self.config)
        del config["modes"]["serial"]
        cases.append(("missing-serial", config))
        config = copy.deepcopy(self.config)
        config["modes"]["serial"]["mpi_launcher"] = "/usr/bin/mpiexec"
        cases.append(("serial-launcher", config))
        config = copy.deepcopy(self.config)
        config["modes"]["serial"]["binary"] = str(self.binary_mpi)
        cases.append(("serial-binary", config))
        config = copy.deepcopy(self.config)
        config["modes"]["serial"]["layout"] = "mc2"
        cases.append(("serial-layout", config))
        config = copy.deepcopy(self.config)
        config["modes"]["mpi_single_rank"]["ranks"] = 2
        cases.append(("single-ranks", config))
        config = copy.deepcopy(self.config)
        config["modes"]["mpi_multi_rank"]["ranks"] = 1
        cases.append(("multi-ranks", config))
        config = copy.deepcopy(self.config)
        config["modes"]["serial"]["protocol_samples"] = str(self.mpi_files["single"])
        cases.append(("serial-samples", config))
        config = copy.deepcopy(self.config)
        config["modes"]["mpi_single_rank"]["protocol_samples"] = [str(self.serial_samples / "case.spin-angular")]
        cases.append(("mpi-samples", config))
        config = copy.deepcopy(self.config)
        config["modes"]["serial"]["protocol_samples"] = str(self.serial_samples / "spin-angular.30")
        cases.append(("missing-channels", config))
        config = copy.deepcopy(self.config)
        config["modes"]["mpi_multi_rank"]["protocol_samples"] = str(self.mpi_files["single"])
        cases.append(("missing-shards", config))
        for name, invalid in cases:
            with self.subTest(case=name):
                specification = self.root / f"{name}.json"
                specification.write_text(json.dumps(invalid), encoding="utf-8")
                output = self.root / f"out-{name}"
                with self.assertRaises((baseline.BaselineError, OSError, KeyError, ValueError)):
                    baseline.capture(specification, output)
                self.assertFalse(output.exists())

    def test_refuses_existing_output_and_cli_returns_json(self) -> None:
        output, _ = self.capture(self.config, "existing")
        (output / "marker.txt").write_text("keep\n", encoding="ascii")
        specification = self.root / "existing.json"
        specification.write_text(json.dumps(self.config), encoding="utf-8")
        with self.assertRaises(baseline.BaselineError):
            baseline.capture(specification, output)
        self.assertEqual((output / "marker.txt").read_text(encoding="ascii"), "keep\n")
        result = subprocess.run(
            [sys.executable, str(ROOT / "scripts/capture_angular_baseline.py"),
             "--spec", str(specification), "--output", str(self.root / "cli")],
            text=True, capture_output=True, check=False,
        )
        self.assertEqual(result.returncode, 0, result.stderr)
        summary = json.loads(result.stdout)
        self.assertEqual(summary["modes"], ["mpi_multi_rank", "mpi_single_rank", "serial"])


if __name__ == "__main__":
    unittest.main()
