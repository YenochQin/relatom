"""Independent two-block EOL checks from ANG-CSFS, sweep mixing vectors and solver witnesses."""

from __future__ import annotations

import argparse
import shutil
import struct
import tempfile
from collections import defaultdict
from itertools import combinations, pairwise
from pathlib import Path

from angular_scf_case import angular_case, estimate_command
from mixing_stream import read_stream
from relatom_config import angular, diagnostic
from test_angular_sparse_storage import parse_file
from test_rmcdhf_mcp_paths import density_environment, execute, make_basis

# The fixture in make_basis has four even CSFs and one odd CSF. One root
# per block, with equal level weights. Only the first two orbitals vary.
OCCUPATIONS = (((2, 0), (1, 1), (0, 2), (0, 0)), ((1, 0),))
Key = tuple[str, int, int, int, int, int]
Trace = dict[Key, list[str]]


def bits(value: float) -> str:
    return struct.pack(">d", value).hex().upper()


def reductions(parts: list[float]) -> set[float]:
    """Possible MPI_SUM associations for at most four partial sums, without a tolerance."""
    if len(parts) == 1:
        return {parts[0]}
    possible = set()
    for i, j in combinations(range(len(parts)), 2):
        rest = [value for k, value in enumerate(parts) if k not in (i, j)]
        possible.update(reductions([*rest, parts[i] + parts[j]]))
    return possible


def read_trace(path: Path) -> Trace:
    trace: Trace = defaultdict(list)
    with path.open() as stream:
        for line in stream:
            phase, epoch, orbital, block, channel, label, value = line.split()
            if phase in {"H", "H_shifted", "group", "normalized", "DA"}:
                trace[phase, int(epoch), int(orbital), int(block), int(channel), int(label)].append(value)
    return dict(trace)


def check_matrices(shards: list[dict], traces: list[Trace], sweep: int) -> int:
    checked = 0
    for block, states in enumerate(OCCUPATIONS, 1):
        partials = []
        entries = []
        for shard, trace in zip(shards, traces, strict=True):
            raw = shard["blocks"][block - 1]
            diagonals = set(raw["column_ends"][1:])
            subtotal = 0.0
            for position in range(1, raw["sparse_positions"] + 1):
                key = sweep, 0, block, 0, position
                unshifted, = trace.pop(("H", *key))
                shifted, = trace.pop(("H_shifted", *key))
                value, = struct.unpack(">d", bytes.fromhex(unshifted))
                if position in diagonals:
                    subtotal += value
                    entries.append((value, shifted))
                else:
                    assert shifted == unshifted, (key, unshifted, shifted)
                checked += 1
            partials.append(subtotal)
        assert len(entries) == len(states)
        shifts = {total / len(states) for total in reductions(partials)}
        assert any(all(bits(value - shift) == actual for value, actual in entries) for shift in shifts), (
            sweep, block, shifts, entries
        )
    return checked


def sums(shard: dict, vectors: list[tuple[float, ...]]) -> dict[tuple[int, int, int], float]:
    """Contract the decoded columns directly, in stored order, including repeated positions."""
    header = shard["header"]
    result = {}
    for block, (raw, vector) in enumerate(zip(shard["blocks"], vectors, strict=True), 1):
        ends = raw["column_ends"]
        densities = []
        for local, (start, stop) in enumerate(pairwise(ends)):
            col = header["rank"] + header["rank_count"] * local
            for row in raw["rows"][start:stop]:
                densities.append((vector[row - 1] * vector[col] * 0.5, row - 1 == col))
        channels, groups = raw["channel_offsets"], raw["group_offsets"]
        for channel, (first, last) in enumerate(pairwise(channels), 31):
            for index in range(first, last):
                value = 0.0
                for i in range(groups[index], groups[index + 1]):
                    density, diagonal = densities[raw["positions"][i] - 1]
                    term = density * raw["coefficients"][i]
                    value += term if diagonal else term + term
                result[block, channel, raw["labels"][index]] = value
    return result


def check_potentials(
    work: Path, shards: list[dict], traces: list[Trace], sweep: int, varied: int, *, mpi: bool,
) -> tuple[int, int]:
    capture = work / "cap" / f"sweep-{sweep}"
    mix = read_stream(capture.with_suffix(".mix"), work / "case_desc.parquet")
    assert [(b.csf_count, b.roots) for b in mix] == [(4, [1]), (1, [1])]
    vectors = [struct.unpack(f"<{block.csf_count}d", block.coefficients) for block in mix]
    epoch = sweep + 1
    groups = da = 0
    normalized: dict[tuple[int, int, int, int], set[str]] = defaultdict(set)
    channels: set[int] = set()
    # Serial multipliers visit the frozen partner once. MPI skips that side.
    for orbital in range(1, (varied if mpi else 2) + 1):
        calls = 2 if orbital <= varied else 1
        partials = [0.0] * len(shards)
        for states, vector in zip(OCCUPATIONS, vectors, strict=True):
            for i, (counts, coefficient) in enumerate(zip(states, vector, strict=True)):
                partials[i % len(shards)] += coefficient * coefficient * 0.5 * counts[orbital - 1]
        weights = reductions(partials)
        assert min(weights) > 0.0
        for shard, trace in zip(shards, traces, strict=True):
            radix = shard["header"]["radix"]
            partners: dict[int, list[float]] = {}
            for (block, channel, label), value in sums(shard, vectors).items():
                remainder = label
                indices = []
                while remainder:
                    remainder, index = divmod(remainder, radix)
                    indices.append(index)
                if orbital not in indices:
                    continue
                key = epoch, orbital, block, channel, label
                raw = trace.pop(("group", *key))
                normal = trace.pop(("normalized", *key))
                assert raw == [bits(value)] * calls, (key, raw, bits(value))
                weights = {w for w in weights if normal == [bits(0.5 * value / w)] * len(raw)}
                assert weights, (key, normal, partials)
                normalized[shard["header"]["rank"], block, channel, label].add(normal[0])
                channels.add(channel)
                groups += len(raw)
                if channel == 31:
                    indices.remove(orbital)
                    partner, = indices
                    partners.setdefault(partner, []).append(value)
            for slot, (partner, terms) in enumerate(partners.items(), 1):
                key = "DA", epoch, orbital, 0, slot, partner
                actual = trace.pop(key)
                expected = []
                for weight in weights:
                    value = 0.5 * terms[0] / weight
                    for term in terms[1:]:
                        value += 0.5 * term / weight
                    expected.append(bits(value))
                assert len(actual) == calls and len(set(actual)) == 1 and actual[0] in expected, (key, actual, expected)
                da += len(actual)
    assert groups > 0 and da > 0 and {31, 32, 33} <= channels
    if not mpi or varied == 2:
        # A cached normalized coefficient would be wrong for the second orbital.
        assert any(len(values) == 2 for values in normalized.values())
    return groups, da


def check(work: Path, ranks: int, varied: int) -> None:
    names = [f"mpi_{r:03}.spin-angular" for r in range(ranks)] if ranks else ["case.spin-angular"]
    shards = [parse_file(work / name) for name in names]
    traces = [read_trace((work / f"{rank:03}" if ranks else work) / "case.spin-angular.bits")
              for rank in range(len(names))]
    for rank, shard in enumerate(shards):
        assert (shard["header"]["rank"], shard["header"]["rank_count"]) == (rank, len(names))
        if rank:
            assert shard["blocks"][1]["local_columns"] == 0
    for sweep in range(3):
        entries = check_matrices(shards, traces, sweep)
        groups, da = check_potentials(work, shards, traces, sweep, varied, mpi=bool(ranks))
        print(f"ranks={ranks} varied={varied} sweep={sweep} H_shifted={entries} normalized={groups} DA={da}")
    for trace in traces:
        assert not trace, list(trace)[:5]


def run(root: Path, binaries: Path, mpiexec: str | None, ranks: int) -> None:
    template = root / "input"
    make_basis(template)
    execute(estimate_command(binaries, template), template, name="estimate")
    launcher = [mpiexec, "-n", str(ranks)] if mpiexec else []
    suffix = "_mpi" if mpiexec else ""
    env = density_environment()
    execute([*launcher, str(binaries / f"spin-angular{suffix}")], template,
            angular(window_power=1), name="generate", environment=env)
    for varied in (1, 2):
        settings = angular_case(varied="1s" if varied == 1 else "1s,2s")
        reference = {}
        for mode, budget in (("block", "64"), ("direct", "0")):
            work = shutil.copytree(template, root / f"{varied}-{mode}")
            (work / "relatom.toml").write_text(settings + f'density_mode="{mode}"\n', encoding="utf-8")
            capture = work / "cap"
            capture.mkdir()
            env = density_environment(budget)
            env["RELATOM_SCF_CAPTURE"] = str(capture)
            options = ["--spin-angular-trace"] if mpiexec else ["--timings", "solver.csv"]
            log = execute([*launcher, str(diagnostic(binaries / f"mcdhf{suffix}")), "--spin-angular-verify", *options],
                          work, name="scf", environment=env)
            assert "SCF stop reason=limit iteration=2" in log
            assert ("group table to on-demand replay" in log) == (budget == "0")
            check(work, ranks, varied)
            for extension in ("mix", "wfn"):
                output = (work / f"case.{extension}").read_bytes()
                assert output and (capture / f"sweep-2.{extension}").read_bytes() == output
                assert output == reference.setdefault(extension, output), (varied, mode, extension)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("binaries", type=Path)
    parser.add_argument("--mpiexec")
    parser.add_argument("--ranks", type=int, choices=(1, 2, 4))
    args = parser.parse_args()
    if bool(args.mpiexec) != bool(args.ranks):
        parser.error("--mpiexec and --ranks must be supplied together")
    with tempfile.TemporaryDirectory(prefix="window-reference-") as folder:
        run(Path(folder).resolve(), args.binaries.resolve(), args.mpiexec, args.ranks or 0)
