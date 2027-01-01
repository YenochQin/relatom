"""Compare empty-kernel behavior, controller rejection and an unselected block."""

import csv
import os
from pathlib import Path
import subprocess
import sys
import tempfile

from check import input_text, prepare, write_config


def check(executable: Path, work: Path, mode: str, threads: int) -> None:
    prepare(work, "f5s", identity=True)
    if mode == "both":
        write_config(work, input_text("full"))
    else:
        selection = ["1", ""] if mode == "skip" else ["", "1"]
        write_config(work, input_text("full", all_levels=False, levels_by_block=selection))
    result = subprocess.run(
        [executable], cwd=work, stdin=subprocess.DEVNULL, text=True, capture_output=True, timeout=30,
        env=dict(os.environ, TEST_MODE=mode, OMP_NUM_THREADS=str(threads), OMP_DYNAMIC="FALSE",
                 OPENBLAS_NUM_THREADS="1", JJ2LSJ_PROFILE="1"),
    )
    with (work / "rows.csv").open() as stream:
        events = [(row["phase"], int(row["block"]), int(row["items"])) for row in csv.DictReader(stream)]
    assert "program stop C" not in result.stderr and "Using linear lookup" not in result.stderr, result
    if mode in ("controller", "both"):
        assert result.returncode > 0 and "No LS-CSFs generated in block 2" in result.stderr, result
        assert "[Output]" not in result.stdout and "Probe completed" not in result.stdout
        assert "LS rows processed in block 2" not in result.stdout
        assert events[-2:] == [("screen", 2, 1), ("ls_basis", 2, 0)], events
        if mode == "both":
            assert "LS rows processed in block 1: 49/49" in result.stdout
            assert [phase for phase, _, _ in events].count("f5_index") == 1
            return
        assert len(events) == 2, events
        # Run headers are written at initialization, before screening any block.
        assert not (work / "test.mcdhf.lsj.csf-list").read_bytes()
        for suffix, header in (("labels", "Comp. of ASF"), ("expansion", "NCFG =")):
            lines = (work / f"test.mcdhf.lsj.{suffix}").read_text().splitlines()
            assert len(lines) == 1 and header in lines[0], lines
        return

    assert result.returncode == 0 and "Probe completed" in result.stdout, result
    if mode == "kernel":
        assert result.stdout.count("LS rows processed in block 2: 0/0") == 1, result
        assert events == [("empty_done", 0, 0), ("f5_index", 0, 5544), ("total", 0, 0)], events
    else:
        assert ("ls_basis", 1, 49) in events and all(block != 2 for _, block, _ in events), events
        assert "LS rows processed in block 1: 49/49" in result.stdout
        assert "[Output]" in result.stdout and (work / "test.mcdhf.lsj.labels").stat().st_size > 0


if __name__ == "__main__":
    with tempfile.TemporaryDirectory(prefix="jj2lsj-zero-") as directory:
        for mode in ("kernel", "controller", "skip", "both"):
            for threads in (1, 4):
                check(Path(sys.argv[1]).resolve(), Path(directory) / f"{mode}-{threads}", mode, threads)
