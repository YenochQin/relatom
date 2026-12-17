"""JSON report output shared by the offline angular diagnostics."""

import json
from pathlib import Path
from typing import Any


def emit_report(report: dict[str, Any], destination: Path | None) -> None:
    """Never replace an existing file, including aliases of an input."""
    payload = json.dumps(report, ensure_ascii=False, indent=2, allow_nan=False) + "\n"
    if destination is not None:
        with destination.open("x", encoding="utf-8") as stream:
            stream.write(payload)
    print(payload, end="")
