"""Read per-rank pair counters even when the launcher interleaves records."""

import re


def pair_counts(log: str, source: str) -> list[tuple[int, int]]:
    other = {"RCI": "computed_pairs", "LBL": "regular_pair_visits"}[source]
    pairs: dict[tuple[int, int], dict[str, int]] = {}
    pattern = rf"^{source} block (\d+) rank (\d+) +(\w+) = (\d+)$"
    for match in re.finditer(pattern, log, re.MULTILINE):
        block, rank, key, value = match.groups()
        assert len(match[0]) <= 80, match[0]
        counts = pairs.setdefault((int(block), int(rank)), {})
        assert key in ("reused_pairs", other) and key not in counts, match[0]
        counts[key] = int(value)
    assert pairs and all(len(row) == 2 for row in pairs.values()), log
    return [(row["reused_pairs"], row[other]) for row in pairs.values()]
