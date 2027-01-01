"""Compare both producer bindings on the same CSF input, including zero-first."""

from __future__ import annotations

import argparse
import csv
import os
import subprocess
import sys
import tempfile
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path[:0] = [str(ROOT / "scripts"), str(ROOT / "test")]

from compare_rangular_versions import generation_independent_hash
from relatom_config import angular, check_report
from spin_angular_compare import Dataset
from test_csf_descriptors import basic_blocks, write_fixture
from test_presort_records import assert_complete, check_run, run_command


def verify_link(nm: str, program: Path, diagnostic: Path) -> None:
    symbols = subprocess.check_output([nm, str(program)], text=True).lower()
    observed = subprocess.check_output([nm, str(diagnostic)], text=True).lower()
    for name in (
        "read_yes_no",
        "read_state_entry",
        "resolve_mixing_file",
        "trace_breit_angular_coefficient",
        "debug_output_settings",
        "configure_debug_output",
    ):
        assert name not in symbols and name not in observed, (program, diagnostic, name)
    for name in (
        "rangular_profile",
        "angular_record_trace",
        "angular_heap_observation",
        "memory_ledger",
        "compare_budget",
        "reader_storage",
        "memory_report_mode",
        "angular_reports",
        "angular_block_profile",
        "memory_comparison",
    ):
        assert name in observed and name not in symbols, (program, name)
    for name in (
        "report_comparison",
        "finish_write",
        "resident_csf_bytes",
        "manage_angular_coefficient_buffer",
        "group_depth",
        "stream_write_metrics",
        "angular_cache_statistics",
        "calculate_closed_shell_mcp",
        "load_window_block",
    ):
        assert name not in symbols, (program, name)
    assert "write_angular_record_from_label" not in observed


def compare(root: Path, args: argparse.Namespace) -> None:
    descriptor, header, _ = write_fixture(
        root / "inputs",
        ["1s"],
        ["2s", "2p-", "2p", "3s", "3p-", "3p"],
        basic_blocks(),
        zero_order_counts=[1, 1, 1],
    )
    launcher = [args.mpiexec, args.flag, "2"] if args.mpiexec else []
    ranks = 2 if launcher else 0
    for restricted in (False, True):
        reference = None
        for variant in (
            "production",
            "disabled",
            "detailed",
            "config",
            "default",
            "config-tool",
            "config-trace",
        ):
            work = root / f"{variant}-{restricted}"
            work.mkdir()
            tool = variant in {"disabled", "detailed", "config-tool", "config-trace"}
            cmd = [*launcher, str(args.diagnostic if tool else args.program)]
            explicit = variant in {"config", "config-tool", "config-trace"}
            path = work / ("input with spaces.toml" if explicit else "relatom.toml")
            options = {} if ranks or variant in {"config", "default", "config-tool"} else {"reuse_cache_mib": 8}
            text = angular(zero_first=restricted, csf_descriptors=descriptor, header=header, window_power=1, **options)
            path.write_text(text, encoding="utf-8")
            if explicit:
                cmd += ["-c", str(path)]
            enabled = variant in {"detailed", "config-trace"}
            if enabled:
                cmd += [
                    "--timings",
                    str(work / "time.csv"),
                    "--timing-detail",
                    "--presort-records",
                    str(work / "records.csv"),
                ]
                if not ranks:
                    cmd += ["--reuse-stats", "cache.csv"]
            result = run_command(
                cmd, work, environment={"RELATOM_MEMORY_REPORT": "detail" if enabled else "off"}
            )
            assert_complete(result)
            filename = str(path) if explicit else "relatom.toml"
            values = check_report(result.stdout, text, "spin-angular", filename)
            expected = {"toml_file": filename, "conf": "case", "zero_first": restricted}
            if ranks:
                expected["mpi_tmp"] = "."
            if ranks and not restricted:
                expected["reuse"] = False
            assert values == expected, values
            assert not list(work.rglob("*.log"))
            if enabled and not ranks:
                with (work / "cache.csv").open(newline="") as stream:
                    cache_rows = list(csv.DictReader(stream))
                assert len(cache_rows) == 3
                assert all(int(r["probes"]) >= int(r["hits"]) for r in cache_rows)
            assert ("memory stage=angular_heap" in result.stderr) == enabled, (
                result.stderr
            )
            assert not list(work.rglob("fort.99"))
            if enabled:
                check_run(work, ranks)
                files = list(work.glob("time*.csv"))
                assert len(files) == max(1, ranks)
                for path in files:
                    with path.open(newline="") as stream:
                        rows = list(csv.DictReader(stream))
                    assert any(row["storage"] == "descriptors" for row in rows)
                    assert any(row["stage"] == "window_sort_and_write" for row in rows)
            else:
                assert not list(work.rglob("*.csv"))
            digest = {
                file.name: generation_independent_hash(file)
                for file in Dataset(work).paths
            }
            if reference is None:
                reference = digest
            assert digest == reference, (work, reference, digest)

    # Reject malformed and missing files without prompting, even with extra CLI options.
    bad = root / "invalid"
    bad.mkdir()
    (bad / "relatom.toml").write_text('conf="case"\nmpi_tmp="."\n[spin-angular]\nzero_first=3\n')
    failed = run_command([*launcher, str(args.program)], bad)
    assert failed.returncode and "Name of state:" not in failed.stdout, failed
    assert not list(bad.rglob("*.spin-angular"))
    (bad / "relatom.toml").unlink()
    for binary in (args.program, args.diagnostic):
        for options in ([], ["--csf-descriptors", str(descriptor)]):
            result = run_command([*launcher, str(binary), *options], bad)
            assert result.returncode and ("Usage:" if options else "relatom.toml") in result.stderr, result
            assert "Name of state:" not in result.stdout
            assert not list(bad.rglob("*.spin-angular"))


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--program", type=Path, required=True)
    parser.add_argument("--diagnostic", type=Path, required=True)
    parser.add_argument("--mpiexec")
    parser.add_argument("--flag")
    parser.add_argument("--nm")
    args = parser.parse_args()
    if args.nm:
        verify_link(args.nm, args.program, args.diagnostic)
    with tempfile.TemporaryDirectory(prefix="angular-bindings-") as tmp:
        root = Path(tmp)
        for option in (
            "--timings",
            "--timing-detail",
            "--presort-records",
            "--reuse-stats",
        ):
            failed = run_command([str(args.program), option], root)
            assert failed.returncode and "Usage:" in failed.stderr, failed
        assert not list(root.iterdir())
        os.environ.pop("RELATOM_MEMORY_POLICY", None)
        compare(root, args)


if __name__ == "__main__":
    main()
