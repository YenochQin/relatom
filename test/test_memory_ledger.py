"""Replay real array events, including repeated blocks, growth and interrupted requests."""
import csv
import os
import subprocess
import sys
import tempfile
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
from analyze_angular_profile import ProfileError, memory_report
from test_windowed_compact import compact_fixture


def run(work: Path, binary: Path, mode: str, *args: str) -> Path:
    work.mkdir()
    env = {k: v for k, v in os.environ.items() if not k.startswith(("RELATOM_", "SLURM_"))}
    env.update(RELATOM_MEMORY_REPORT=mode, RELATOM_ANGULAR_WINDOW_POWER="1")
    log = work / "memory.log"
    with log.open("w") as stderr:
        subprocess.run([binary, *args], cwd=work, env=env, stderr=stderr, check=True, timeout=20)
    return log


def lifecycle(root: Path, binary: Path) -> None:
    log = run(root / "ledger", binary, "detail", "ledger")
    rows = log.read_text().splitlines(keepends=True)
    ledger, = memory_report([log])["rank_ledgers"]
    assert ledger["peak_by_event_block_B"] == {1: 112, 2: 112, 3: 112}
    assert ledger["peaks"]["with_requests_B"]["bytes"] == 160
    assert ledger["peaks"]["pending_B"]["bytes"] == 32
    assert ledger["cancelled_pending_B"] == 48
    assert ledger["moves"] == ledger["rollbacks"] == 3
    assert ledger["growth"]["fixture"]["both_B"] == 112
    last = ledger["last_release"]["fixture"]
    assert last["generation"] < last["first_touch"] == last["last_touch"] < last["release"]
    assert not any(ledger["end"].values()) and not ledger["live"] and not ledger["outstanding"]
    # An unfinished request remains visible. A gap cannot yield a trusted peak.
    log.write_text("".join(rows[:5]))
    partial, = memory_report([log])["rank_ledgers"]
    assert partial["end"]["owned_B"] == 32 and partial["end"]["pending_B"] == 16
    assert partial["end"]["reserved_B"] == 128
    # The same generation numbers on different ranks describe independent timelines.
    shared = [line.replace("scope=private", "scope=shared") for line in rows]
    mapped = [line.replace("scope=shared", "scope=mapping").replace("rank=0 ", "rank=1 ") for line in shared]
    log.write_text("".join(a + b for a, b in zip(shared, mapped, strict=True)))
    owner, worker = memory_report([log])["rank_ledgers"]
    assert owner["peaks"]["owned_B"]["bytes"] == worker["peaks"]["address_B"]["bytes"] == 112
    assert "owned_B" not in worker["peaks"] and "pending_B" not in worker["peaks"]
    assert owner["cancelled_pending_B"] == 48 and worker["cancelled_pending_B"] == 0
    overflow = rows[0].replace("capacity_B=64", "capacity_B=9223372036854775808")
    for damaged in (rows[1:], rows[:2] + rows[3:], rows + rows, [overflow]):
        log.write_text("".join(damaged))
        try:
            memory_report([log])
        except ProfileError:
            continue
        raise AssertionError("invalid allocation stream accepted")


def compact(root: Path, binary: Path) -> None:
    logs = [run(root / mode, binary, mode) for mode in ("off", "summary", "detail")]
    for log in logs:
        assert (log.parent / "probe.spin-angular").read_bytes() == compact_fixture()
        assert ("stage=allocation " in log.read_text()) == (log == logs[-1])
    ledger, = memory_report([logs[-1]])["rank_ledgers"]
    growth = ledger["growth"]["window_input"]
    assert (growth["old_B"], growth["new_B"], growth["both_B"]) == (32780, 49160, 81940)
    assert ledger["objects"]["resident_payload"]["max_capacity_B"] == 12 * 2051 + 8 * 3
    payload = ledger["last_release"]["resident_payload"]
    assert payload["first_touch"] < payload["last_touch"] < payload["release"]
    # One old and one new key in window 2, no dictionary rebuild at the empty tail.
    dictionary = ledger["objects"]["dictionary"]
    assert dictionary["max_capacity_B"] == dictionary["max_used_B"] == 24
    for name in ("dictionary", "window_sort", "window_directory", "window_pack"):
        assert ledger["objects"][name]["allocations"] == ledger["objects"][name]["releases"] == 4
    assert not ledger["live"] and not ledger["outstanding"] and not ledger["cancelled_pending_B"]
    with (logs[-1].parent / "writer.csv").open(newline="") as stream:
        peak, = [int(r["records"]) for r in csv.DictReader(stream) if r["stage"] == "window_peak_bytes"]
    assert peak == 90592
    # Writer grant excludes column ends and channel offsets.
    assert ledger["objects"]["channels"]["peak_during_B"] == peak + 4 * 5 + 8 * 4
    assert ledger["peaks"]["pending_B"]["bytes"] == 20 * 2050
    assert ledger["peaks"]["reusable_B"]["bytes"] == 49160 + 41000 + 16 + 384
    # One streaming and one resident loan both move the original reader
    # generation out and back. The subsequent scans consume the returned rows.
    moves = [line for line in logs[-1].read_text().splitlines()
             if " object=reader_rows operation=move " in line]
    assert len(moves) == 5  # Two loans plus one resident selection.
    for mode, reason in (("close", "still on loan"), ("select", "still on loan"),
                         ("double", "Invalid row loan"), ("wrong", "Invalid row return")):
        path = root / mode
        path.mkdir()
        failed = subprocess.run([binary, mode], cwd=path, capture_output=True, text=True, timeout=20,
                                env=os.environ | {"RELATOM_ANGULAR_WINDOW_POWER": "1"})
        assert failed.returncode != 0 and reason in failed.stderr, failed


if __name__ == "__main__":
    with tempfile.TemporaryDirectory() as folder:
        lifecycle(Path(folder), Path(sys.argv[1]).resolve())
        compact(Path(folder), Path(sys.argv[2]).resolve())
