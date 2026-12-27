"""Offline checks for repeated CI blocks and per-rank application observations."""

import sys
import tempfile
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
from analyze_application_memory import report


def main() -> None:
    with tempfile.TemporaryDirectory() as directory:
        path = Path(directory) / "detail.log"
        records = [
            f"CI storage rank={rank} ranks=2 order=12 mode=disk block=1 restart_B=160\n"
            f"CI candidate rank={rank} block=1 mode=disk selected=T peak_B=101\n"
            f"CI candidate rank={rank} block=1 mode=sparse selected=F peak_B=109\n"
            f"memory stage=ci_disk rank={rank} block=1 private_peak_B=101 available_B={available}\n"
            f"CI disk product rank={rank} block=1 vectors=3 logical_read_B=160 "
            "position_header_s=0.0 read_check_s=0.2 local_work_s=0.1 reduction_s=0.02\n"
            f"CI interval rank={rank} block=1 phase=davidson ticks={rank + 1} ticks_per_s=2\n"
            for rank, available in enumerate(("108", "unknown"))
        ]
        path.write_text(
            "".join(records * 2) + "isotope layout budget=shared shared_B=512\n"
            "biorth group rank=0 side=1 group=2 block=3 peak_B=110\n"
        )
        result = report(path)
        assert len(result["ci"]) == 2
        for item in result["ci"]:
            assert item["complete"] and item["disk_read_B"] == 320
            first, second = item["ranks"]
            assert first["vectors"] == 3 and first["batches"] == 1
            assert first["candidates"]["disk"]["fits_recorded_share"] is True
            assert first["candidates"]["sparse"]["fits_recorded_share"] is False
            assert second["candidates"]["disk"]["fits_recorded_share"] is None
        assert result["intervals"][0]["slowest_s"] == 2
        assert result["observations"]["isotope layout"][0]["shared_B"] == 512
        assert result["observations"]["biorth group"][0]["peak_B"] == 110
        path.write_text(records[0])
        assert not report(path)["ci"][0]["complete"]
        path.write_text(records[0].replace("logical_read_B=160", "logical_read_B=480"))
        try:
            report(path)
        except ValueError as exc:
            assert "disk batch differs" in str(exc)
        else:
            raise AssertionError("multiple right-hand sides counted as separate disk passes")


if __name__ == "__main__":
    main()
