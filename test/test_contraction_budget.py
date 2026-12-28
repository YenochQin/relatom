"""Two independent two-CSF blocks, one T group each, no atomic solvers."""
import os
import subprocess
import sys
import tempfile
from pathlib import Path

from test_angular_sparse_storage import make_shard, parse_file

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
from analyze_angular_profile import memory_report


def fixture() -> bytes:
    groups = [(31, 217, [(2, value) for value in (0.125, -0.25, 0.5)])]
    return make_shard([(2, [0, 1, 3], [1, 1, 2], groups)] * 2)


def main(binary: Path) -> None:
    with tempfile.TemporaryDirectory() as directory:
        root = Path(directory)
        path = root / "case.spin-angular"
        path.write_bytes(fixture())
        parse_file(path)
        env = {k: v for k, v in os.environ.items() if not k.startswith("RELATOM_")}
        env.update(RELATOM_MEMORY_POLICY="auto", RELATOM_MEMORY_REPORT="detail")
        for mode in ("block", "direct"):
            env["RELATOM_DENSITY_MODE"] = mode
            result = subprocess.run([binary, "fixture"], cwd=root, env=env, text=True, capture_output=True, timeout=30)
            # The temporary directory disappears on failure. Keep the raw record in CTest's log.
            print(mode, result.stdout.strip(), result.stderr, sep="\n", flush=True)
            assert result.returncode == 0, result.returncode
            assert "real EOL bits verified" in result.stdout
            assert "67200108" in result.stdout.split()
            log = root / f"{mode}.log"
            log.write_text(result.stderr)
            analysis = memory_report([log])
            ledger, = analysis["rank_ledgers"]
            table = ledger["objects"]["group_table"]
            assert table["max_used_B"] == table["max_capacity_B"] == 67200108
            assert table["allocations"] == table["releases"] == 6
            assert not ledger["live"] and not ledger["outstanding"]
            events = analysis["events"]
            lifetimes = [row for row in events if row["stage"] == "cache_lifetime"]
            assert len(lifetimes) == 7, lifetimes
            for row in lifetimes:
                assert row["batch_records"] == 1 and row["segment_B"] == 12, row
                assert row["lookup_B"] + row["bitmap_B"] == row["optional_peak_B"], row
            assert lifetimes[0]["table_uses"] == 2 and lifetimes[0]["probes"] == 2
            assert lifetimes[0]["used_B"] == lifetimes[0]["table_B"] == 120
            assert lifetimes[6]["replays"] == 2 and lifetimes[6]["probes"] == 2
            assert lifetimes[6]["requests"] == 2 and lifetimes[6]["hits"] == lifetimes[6]["builds"] == 0
            scans = [row for row in events if row["stage"] == "cache_scan"]
            for row in scans:
                if row["operation"] == "table":
                    assert row["reads"] == row["sparse_B"] == row["directory_B"] == row["payload_B"] == 0
                else:
                    assert row["reads"] == 6 and row["payload_B"] == 96, row
                    assert row["sparse_B"] % 48 == 0 and row["directory_B"] % 8 == 0, row
        env.update(RELATOM_DENSITY_MODE="block", RELATOM_CONTRACTION_MIB="0")
        subprocess.run([binary, "zero"], cwd=root, env=env, check=True, timeout=30)
        env["RELATOM_CONTRACTION_MIB"] = "64"
        # The streaming allocation probe must actually attempt the table before
        # switching to resident input. With no procfs, auto grants zero bytes.
        if not Path("/proc/meminfo").exists():
            env["RELATOM_MEMORY_POLICY"] = "report"
        result = subprocess.run([binary], cwd=root, env=env, capture_output=True, text=True, timeout=30)
        print("EAL", result.stdout.strip(), result.stderr, sep="\n", flush=True)
        result.check_returncode()
        log = root / "eal.log"
        log.write_text(result.stderr)
        analysis = memory_report([log])
        ledger, = analysis["rank_ledgers"]
        assert not ledger["live"] and not ledger["outstanding"]
        assert ledger["objects"]["group_table"]["max_capacity_B"] == 120
        assert ledger["objects"]["resident_payload"]["allocations"] == 2
        assert ledger["objects"]["potential_bitmap"]["max_used_B"] > 0
        events = analysis["events"]
        scans = [row for row in events if row["stage"] == "cache_scan" and row["operation"] == "build"]
        assert scans and all(row["reads"] == row["payload_B"] == row["sparse_B"] == row["directory_B"] == 0
                             for row in scans), scans
        lifetimes = [row for row in events if row["stage"] == "cache_lifetime"]
        coverage = next(row for row in lifetimes if row["source"] == "coverage")
        assert coverage["mode"] == "EAL" and coverage["hits"] == coverage["hit_orbitals"] == 1
        assert coverage["requests"] == 2 and coverage["builds"] == 1

        groups = [(31, 217, [(2, 0.125)] * 257)]
        path.write_bytes(make_shard([(2, [0, 1, 3], [1, 1, 2], groups)] * 2, capacity=257))
        for scenario, message in (("preload-failure", "angular coefficients"), ("table-failure", "serial group table")):
            failure = subprocess.run([binary, scenario], cwd=root, env=env, capture_output=True, text=True, timeout=30)
            if failure.returncode == 77:  # Other toolchains do not link the allocation probe.
                print("Skipped allocation injection", scenario)
                continue
            assert failure.returncode > 0 and f"Insufficient memory for {message}" in failure.stderr, failure
            assert "on-demand replay" not in failure.stderr, failure
            if scenario == "preload-failure":
                assert "Symmetry block 1" in failure.stderr, failure
            log = root / f"{scenario}.log"
            log.write_text(failure.stderr)
            ledger, = memory_report([log])["rank_ledgers"]
            name = "resident_payload" if scenario == "preload-failure" else "group_table"
            assert ledger["objects"][name]["rollbacks"] == 1 and not ledger["outstanding"]
            print("Verified allocation failure", scenario)


if __name__ == "__main__":
    main(Path(sys.argv[1]).resolve())
