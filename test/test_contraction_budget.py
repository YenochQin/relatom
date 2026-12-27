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
            events = memory_report([log])["events"]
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
        result = subprocess.run([binary], cwd=root, env=env, capture_output=True, text=True, timeout=30)
        print("EAL", result.stdout.strip(), result.stderr, sep="\n", flush=True)
        result.check_returncode()
        log = root / "eal.log"
        log.write_text(result.stderr)
        lifetimes = [row for row in memory_report([log])["events"] if row["stage"] == "cache_lifetime"]
        coverage = next(row for row in lifetimes if row["source"] == "coverage")
        assert coverage["mode"] == "EAL" and coverage["hits"] == coverage["hit_orbitals"] == 1
        assert coverage["requests"] == 2 and coverage["builds"] == 1


if __name__ == "__main__":
    main(Path(sys.argv[1]).resolve())
