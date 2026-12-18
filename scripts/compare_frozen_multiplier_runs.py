"""Compare a direct-read MPI SCF baseline with the frozen-side candidate, offline."""

import argparse
from collections import Counter
import csv
import hashlib
import json
import math
from pathlib import Path
import re
import struct

# Scientific values in solver output use both Fortran and C exponent notation.
NUMBER = r"[+-]?(?:\d+(?:\.\d*)?|\.\d+)(?:[DEde][+-]?\d+)?"
MULTIPLIER = re.compile(rf"^\s*(\d+[a-z]-?)\s+(\d+[a-z]-?)\s+({NUMBER})\s*$", re.M)
ROOT = re.compile(rf"^Level\s+(\d+)\s+Energy\s*=\s*({NUMBER})\s+Weight\s*=\s*({NUMBER})", re.M)


def digest(path: Path) -> str:
    checksum = hashlib.sha256()
    with path.open("rb") as stream:
        for chunk in iter(lambda: stream.read(1024 * 1024), b""):
            checksum.update(chunk)
    return checksum.hexdigest()


def solver_output(work: Path) -> str:
    if (work / "stdout.log").is_file():
        return (work / "stdout.log").read_text() + "\n" + (work / "stderr.log").read_text()
    return (work / "scf.stdout").read_text()


def solver_finished(output: str) -> bool:
    return "RMCDHF_MPI: Execution complete." in output or bool(re.search(
        r"^Calculation Completed : \d{4}-\d\d-\d\d \d\d:\d\d:\d\d\.\d{3} [+-]\d{4}\n"
        r"Wall time: (?:\d+ seconds|unavailable)$", output, re.M
    ))


def reached_iteration_limit(output: str) -> bool:
    return ("Self-consistent field did not converge within maximum_scf_iterations" in output
            or "Maximum iterations in SCF Exceeded" in output)


def converged_iterations(work: Path) -> int:
    output = solver_output(work)
    if not solver_finished(output) or reached_iteration_limit(output):
        raise ValueError(f"{work}: solver did not finish at its SCF convergence criterion")
    numbers = list(map(int, re.findall(r"^\s*Iteration number\s+(\d+)\s*$", output, re.M)))
    if not numbers or numbers != list(range(1, len(numbers) + 1)):
        raise ValueError(f"{work}: incomplete iteration history")
    return len(numbers)


def logged_science(work: Path, iterations: int, pairs: int, roots: int) -> dict:
    output = solver_output(work)
    if not solver_finished(output):
        raise ValueError(f"{work}: solver completion missing")
    sections = re.split(r"^\s*Iteration number\s+(\d+)\s*$", output, flags=re.M)
    if list(map(int, sections[1::2])) != list(range(1, iterations + 1)):
        raise ValueError(f"{work}: unexpected iteration sequence")
    multipliers = [MULTIPLIER.findall(block) for block in sections[2::2]]
    for rows in multipliers:
        if len(rows) != pairs or len({(j, m) for j, m, value in rows}) != pairs:
            raise ValueError(f"{work}: expected {pairs} distinct multiplier pairs per iteration")
    levels = ROOT.findall(output)
    if roots < 1 or len(levels) != roots * (iterations + 1):
        raise ValueError(f"{work}: incomplete root energies and weights")
    energy_label = "Weighted average energy of these levels =" if roots > 1 else "Weighted average energy:"
    weighted = re.findall(rf"{energy_label}\s*({NUMBER})", output)
    if len(weighted) != iterations + 1:
        raise ValueError(f"{work}: incomplete weighted energy sequence")
    return dict(roots=levels, weighted_energies=weighted, multipliers=multipliers,
                iteration_limit=reached_iteration_limit(output))


def science(work: Path, state: str, iterations: int, pairs: int, logs: Path | None = None) -> dict:
    hashes = {}
    for suffix, signature in [("mix", b"CSF--MIX"), ("wfn", b"RAD--WFN")]:
        path = work / f"{state}.{suffix}"
        with path.open("rb") as stream:
            if stream.read(8) != signature:
                raise ValueError(f"{path}: wrong output format")
            if suffix == "mix":
                _, _, _, _, roots = struct.unpack("<5q", stream.read(40))
        hashes[suffix] = digest(path)
    return logged_science(logs or work, iterations, pairs, roots) | {"output_sha256": hashes}


def rank_trace(work: Path, state: str, rank: int, iterations: int, expected_calls: int) -> tuple[dict, dict]:
    folder = work / f"{rank:03d}"
    paths = [path for suffix in ("spin-angular.io.csv", "mcp.io.csv")
             if (path := folder / f"{state}.{suffix}").is_file()]
    if len(paths) != 1:
        raise ValueError(f"{folder}: expected exactly one state I/O trace")
    calls = Counter()
    sweep_seconds = {}
    times = Counter()
    counts = Counter()
    channels = {}
    segmented = False
    with paths[0].open(newline="") as stream:
        for row in csv.DictReader(stream):
            if int(row["rank"]) != rank:
                raise ValueError(f"{folder}: rank mismatch")
            epoch = int(row["epoch"])
            phase, source = row["phase"], row["source"]
            if phase in ("potential_coefficients", "scf_iteration"):
                seconds = float(row["wall_seconds"])
                if not math.isfinite(seconds) or seconds < 0:
                    raise ValueError(f"{folder}: invalid elapsed time")
                times[phase] += seconds
                if phase == "potential_coefficients":
                    calls[epoch] += 1
                else:
                    if epoch in sweep_seconds:
                        raise ValueError(f"{folder}: duplicate SCF iteration timing for epoch {epoch}")
                    sweep_seconds[epoch] = seconds
            if source in ("contraction", "matrix") and phase in ("channel", "sparse"):
                for field in ("bytes_read", "bytes_skipped", "groups_read", "groups_skipped"):
                    value = int(row[field])
                    if value < 0:
                        raise ValueError(f"{folder}: negative {field}")
                    counts[f"{source}_{field}"] += value
                segmented |= row.get("reason", "").startswith("CSF--ANG ")
                key = epoch, phase, source, int(row["block"]), int(row["channel"])
                if key in channels:
                    raise ValueError(f"{folder}: duplicate trace record {key}")
                channels[key] = tuple(int(row[field]) for field in (
                    "groups_read", "groups_skipped", "contributions", "skipped_contributions",
                    "bytes_read", "bytes_skipped"))
    if list(sweep_seconds) != list(range(2, iterations + 2)) or calls != {
        epoch: expected_calls for epoch in range(1, iterations + 1)
    }:
        raise ValueError(f"{folder}: incomplete SCF trace or wrong potential count: {dict(calls)}")
    for source, epochs in (("matrix", range(iterations + 1)), ("contraction", range(1, iterations + 1))):
        if {key[0] for key in channels if key[1:3] == ("channel", source)} != set(epochs):
            raise ValueError(f"{folder}: incomplete {source} channel epochs")
    # CSF--ANG charges a physical segment once, even if some of its groups are
    # skipped. Logical skipped bytes cannot be added to physical bytes read.
    layout = {}
    for key, values in channels.items():
        if key[2] == "matrix":
            layout[key] = values
        elif key[1] == "channel":
            totals = tuple(a + b for a, b in zip(values[::2], values[1::2]))
            layout[key] = totals[:2] if segmented else totals
    intervals = folder / "d0-phases.csv"
    if intervals.is_file():
        with intervals.open(newline="") as stream:
            outer = [row for row in csv.DictReader(stream) if row["phase"] == "scf"]
        if len(outer) != 1 or int(outer[0]["rank"]) != rank:
            raise ValueError(f"{intervals}: expected one full SCF interval for rank {rank}")
        duration = int(outer[0]["end_ns"]) - int(outer[0]["start_ns"])
        if duration <= 0:
            raise ValueError(f"{intervals}: invalid full SCF interval")
        times["scf"] = duration / 1e9
    return dict(calls_per_epoch=dict(calls), seconds=dict(times), counts=dict(counts),
                iteration_seconds={epoch - 1: seconds for epoch, seconds in sweep_seconds.items()}), layout


def compare(before: Path, after: Path, state: str, ranks: int, iterations: int | None, pairs: int,
            before_calls: int, after_calls: int, *, baseline_logs: Path | None = None,
            candidate_logs: Path | None = None) -> dict:
    if iterations is None:
        iterations = converged_iterations(baseline_logs or before)
        candidate_iterations = converged_iterations(candidate_logs or after)
        if candidate_iterations != iterations:
            raise ValueError(f"SCF stop differs: baseline {iterations}, candidate {candidate_iterations} iterations")
    if min(ranks, iterations, pairs, before_calls, after_calls) < 1 or before.samefile(after):
        raise ValueError("supply distinct run directories and positive counts")
    for work in (before, after):
        rank_dirs = {p.name for p in work.iterdir() if p.name.isdecimal() and p.is_dir()}
        if rank_dirs != {f"{rank:03d}" for rank in range(ranks)}:
            raise ValueError(f"{work}: rank directories do not match requested layout")
    for name in ("nucleus.nml", f"{state}_desc.parquet", f"{state}_header.toml", f"{state}.initial.wfn"):
        if digest(before / name) != digest(after / name):
            raise ValueError(f"input mismatch: {name}")
    baseline = science(before, state, iterations, pairs, baseline_logs)
    candidate = science(after, state, iterations, pairs, candidate_logs)
    for field in baseline:
        if baseline[field] != candidate[field]:
            raise ValueError(f"scientific mismatch: {field}")
    result = {"iterations": iterations, "science": candidate}
    records = {"baseline": [], "candidate": []}
    for rank in range(ranks):
        old, old_layout = rank_trace(before, state, rank, iterations, before_calls)
        new, new_layout = rank_trace(after, state, rank, iterations, after_calls)
        if old_layout != new_layout:
            raise ValueError(f"rank {rank}: matrix reads or contraction channel totals changed")
        records["baseline"].append(old)
        records["candidate"].append(new)
    for label, rows in records.items():
        counts = Counter()
        for row in rows:
            counts.update(row["counts"])
        phases = ("potential_coefficients", "scf_iteration")
        if all("scf" in row["seconds"] for row in rows):
            phases += ("scf",)
        result[label] = dict(ranks=rows, counts=dict(counts), slowest_rank_seconds={
            phase: max(row["seconds"][phase] for row in rows)
            for phase in phases
        })
    result["contraction_savings"] = {
        field: result["baseline"]["counts"][f"contraction_{field}"] - result["candidate"]["counts"][f"contraction_{field}"]
        for field in ("groups_read", "bytes_read")
    }
    savings = result["contraction_savings"]
    if savings["groups_read"] <= 0 or savings["bytes_read"] < 0:
        raise ValueError("expected fewer contraction groups without increased reads")
    return result


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("baseline", type=Path)
    parser.add_argument("candidate", type=Path)
    parser.add_argument("--state", required=True, help="common calculation state basename")
    parser.add_argument("--baseline-logs", type=Path, help="separate directory with baseline stdout.log and stderr.log")
    parser.add_argument("--candidate-logs", type=Path, help="separate directory with candidate stdout.log and stderr.log")
    parser.add_argument("--ranks", type=int, default=48)
    stopping = parser.add_mutually_exclusive_group()
    stopping.add_argument("--iterations", type=int, default=1, help="expected fixed iteration count (default 1)")
    stopping.add_argument("--converged", action="store_true", help="require natural SCF termination at the same observed iteration")
    parser.add_argument("--pairs", type=int, default=64)
    parser.add_argument("--before-calls", type=int, default=87)
    parser.add_argument("--after-calls", type=int, default=23)
    args = parser.parse_args()
    if Path(args.state).name != args.state or not args.state:
        parser.error("state must be a basename")
    try:
        report = compare(args.baseline, args.candidate, args.state, args.ranks, None if args.converged else args.iterations,
                         args.pairs, args.before_calls, args.after_calls, baseline_logs=args.baseline_logs,
                         candidate_logs=args.candidate_logs)
    except (OSError, ValueError, KeyError, struct.error) as exc:
        parser.exit(1, f"Comparison failed: {exc}\n")
    print(json.dumps(report, indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
