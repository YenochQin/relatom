"""Check actual dictionary growth, scratch reuse and exact byte boundaries."""
import csv
import os
import subprocess
import sys
import tempfile
from pathlib import Path

from test_angular_sparse_storage import parse_file

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
from analyze_angular_profile import memory_report


def run(root: Path, binary: Path, mode: str, grant: int, *, reject: bool = False) -> bytes:
    work = root / f"{mode}-{grant}"
    work.mkdir()
    env = os.environ | {"RELATOM_ANGULAR_WINDOW_POWER": "1", "RELATOM_MEMORY_REPORT": "detail"}
    process = subprocess.run([binary, mode, str(grant)], cwd=work, env=env, capture_output=True,
                             text=True, timeout=20)
    output = work / "case.spin-angular"
    if reject:
        assert process.returncode and "Required bytes" in process.stderr and not output.exists(), process
        if mode == "boundary" and grant == 1146880:
            assert "Required bytes 1316920, grant 1146880" in process.stderr
        return b""
    assert process.returncode == 0, process
    log = work / "detail.log"
    log.write_text(process.stderr)
    ledger, = memory_report([log])["rank_ledgers"]
    assert not ledger["live"] and not ledger["outstanding"] and not ledger["cancelled_pending_B"]
    data = parse_file(output)
    block, = data["blocks"]
    with (work / "timings.csv").open(newline="") as stream:
        peak, = [int(r["records"]) for r in csv.DictReader(stream) if r["stage"] == "window_peak_bytes"]
    assert peak <= grant
    # Column ends and channel offsets are block workspace, not window bytes.
    assert ledger["peaks"]["address_B"]["bytes"] == peak + 4 * block["local_columns"] + 32
    objects = ledger["objects"]
    if mode == "repeat":
        assert block["group_count"] == 6 and block["contribution_count"] == 48
        for name in ("window_sort", "window_directory", "window_pack"):
            assert objects[name]["allocations"] == objects[name]["releases"] == 1
        assert objects["dictionary"]["allocations"] == objects["dictionary"]["releases"] == 2
        assert ledger["growth"]["dictionary"]["both_B"] == 48 + 72
    elif mode == "exact":
        assert block["group_count"] == 5
        assert objects["dictionary"]["max_capacity_B"] == (60 if grant == 1508 else 72)
    else:
        old = 26338 if mode == "boundary" else 64
        assert block["group_count"] == 1 and block["contribution_count"] == 2 * old + 1
        assert objects["dictionary"]["allocations"] == 1
        overlap = 20 * (old + 3 * old // 2)
        assert ledger["growth"]["window_input"]["both_B"] == overlap
        assert peak == overlap + 20 + 12 + 8 + 8 + 3
    return output.read_bytes()


if __name__ == "__main__":
    probe = Path(sys.argv[1]).resolve()
    with tempfile.TemporaryDirectory() as folder:
        root = Path(folder)
        run(root, probe, "repeat", 65536)
        run(root, probe, "boundary", 1146880, reject=True)
        for scenario, minimum in (("exact", 1508), ("grow", 3251), ("boundary", 1316951)):
            reference = run(root, probe, scenario, 2**22)
            assert run(root, probe, scenario, minimum) == reference
            run(root, probe, scenario, minimum - 1, reject=True)
