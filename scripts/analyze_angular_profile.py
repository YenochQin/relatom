#!/usr/bin/env python3
"""Normalize angular timings, solver traces, memory decisions and /proc samples.

The report keeps generator stages, solver/MCP reader phases and external I/O
counters separate. Missing or combined measurements are reported explicitly
instead of being inferred. No calculation is started by this tool.
"""

from __future__ import annotations

import argparse
import csv
import json
import math
import re
import sys
from collections import defaultdict
from datetime import datetime
from pathlib import Path
from typing import Any

from angular_report import emit_report

GENERATION_HEADER = ["stage", "block", "channel", "wall_seconds", "records", "storage"]
SOLVER_PROFILE_HEADER = [
    "stage", "block", "orbital", "channel", "wall_seconds", "records", "bytes", "source",
]
TRACE_REQUIRED = {
    "phase", "source", "epoch", "rank", "orbital", "block", "channel", "sparse_blocks",
    "groups_read", "groups_skipped", "contributions", "skipped_contributions", "bytes_read",
    "bytes_skipped", "max_group", "wall_seconds", "structure_bytes", "table_bytes",
    "solver_bytes", "peak_estimate_bytes", "reason",
}
TRACE_DATA_PHASES = {
    "channel", "sparse", "cache", "directory", "decode", "payload", "accumulate", "radial_integral",
}
PROCESS_COUNTERS = (
    "rchar", "wchar", "syscr", "syscw", "read_bytes", "write_bytes", "cancelled_write_bytes",
)
RANK_FILE = re.compile(r"\.rank([0-9]{3,})\.csv$")


class ProfileError(ValueError):
    """Malformed or inconsistent profile input."""


def require(condition: bool, message: str) -> None:
    if not condition:
        raise ProfileError(message)


def expand_files(paths: list[Path], suffix: str) -> list[Path]:
    files: list[Path] = []
    for path in paths:
        if path.is_dir():
            discovered = sorted(item for item in path.glob(f"*{suffix}") if item.is_file())
            require(bool(discovered), f"{path}: no *{suffix} files found")
            files.extend(discovered)
        elif path.is_file():
            files.append(path)
        else:
            raise ProfileError(f"{path}: no such profile file or directory")
    return files


def number(text: Any, context: str, *, nonnegative: bool = True) -> float:
    try:
        value = float(text)
    except (TypeError, ValueError) as error:
        raise ProfileError(f"{context}: invalid number {text!r}") from error
    require(math.isfinite(value), f"{context}: non-finite number")
    if nonnegative:
        require(value >= 0, f"{context}: negative value")
    return value


def integer(text: Any, context: str, *, nonnegative: bool = True) -> int:
    try:
        value = int(text)
    except (TypeError, ValueError) as error:
        raise ProfileError(f"{context}: invalid integer {text!r}") from error
    if nonnegative:
        require(value >= 0, f"{context}: negative integer")
    return value


def parse_stage_csv(path: Path, header: list[str]) -> list[dict[str, str]]:
    with path.open(newline="", encoding="utf-8") as stream:
        reader = csv.DictReader(stream)
        require(reader.fieldnames == header, f"{path}: unexpected header {reader.fieldnames}")
        rows = []
        for line, row in enumerate(reader, 2):
            require(all(key in row and row[key] is not None for key in header), f"{path}:{line}: incomplete row")
            rows.append(row)
    require(bool(rows), f"{path}: no timing rows")
    return rows


def pool_report(rows: list[dict[str, str]], rank: int) -> list[dict[str, Any]]:
    """Split variable frames by row order. A partial block is a lower bound."""
    blocks: dict[int, list[dict[str, str]]] = defaultdict(list)
    for row in rows:
        blocks[int(row["block"])].append(row)
    result: list[dict[str, Any]] = []
    for block, events in blocks.items():
        stages = {row["stage"] for row in events}
        if "pair_generation_and_buffering" not in stages or not stages.intersection(
            {"sort_pool_batch", "sort_pool_peak_bytes"}
        ):
            continue
        context = f"rank {rank} block {block}"
        finished = "write_angular_block" in stages
        paired = False
        generated = 0
        disk = [0, 0]
        batches = [0, 0]
        counts: dict[int, dict[str, int]] = defaultdict(lambda: defaultdict(int))
        grant = run_bytes = None
        for row in events:
            stage, channel, records = row["stage"], int(row["channel"]), int(row["records"])
            if stage == "pair_generation_and_buffering":
                require(not paired, f"{context}: duplicate pair boundary")
                paired = True
                generated = records
            elif stage == "sort_pool_batch":
                require(channel >= 31 and records > 0, f"{context}: invalid frame")
                phase = int(paired)
                disk[phase] += records * 20 + 72
                batches[phase] += 1
                counts[channel]["sealed" if paired else "prefix"] += records
                counts[channel]["seal_frames" if paired else "prefix_frames"] += 1
            elif stage == "sort_pool_grant_bytes":
                grant = records
            elif stage == "sort_run_bytes":
                run_bytes = records
            elif stage in {"sort_pool_retained", "sort_merge_bytes", "sort_and_output"}:
                require(records >= 0 and channel >= 31, f"{context}: invalid channel accounting")
                counts[channel][stage] += records
        if run_bytes is not None:
            require(run_bytes == sum(disk), f"{context}: initial stream bytes disagree with frame counts")
        entry: dict[str, Any] = {
            "rank": rank, "block": block, "complete": finished, "generated": generated,
            "traversal_frames": batches[0], "seal_frames": batches[1], "traversal_B": disk[0],
            "seal_B": disk[1], "grant_B": grant,
        }
        result.append(entry)
        if not finished:
            continue
        require(run_bytes is not None, f"{context}: missing initial run size")
        require(sum(c["sort_and_output"] for c in counts.values()) == generated, f"{context}: incomplete channels")
        channels = []
        live = 0
        copy_peak = pack_peak = materialized = retained = 0
        for channel, c in sorted(counts.items(), reverse=True):
            tail = c["sort_and_output"] - c["prefix"]
            require(tail >= c["sealed"] + c["sort_pool_retained"], f"{context}: invalid tail for channel {channel}")
            if c["prefix"] or c["sealed"]:
                require(tail == c["sealed"] + c["sort_pool_retained"], f"{context}: unaccounted mixed tail")
            live += 20 * tail
            copy_peak = max(copy_peak, live + 20 * tail)
            pack_peak = max(pack_peak, live + 40 * tail)
            materialized += c["sort_merge_bytes"]
            retained += c["sort_pool_retained"]
            channels.append({
                "channel": channel, "prefix": c["prefix"], "tail": tail, "sealed": c["sealed"],
                "retained": c["sort_pool_retained"], "prefix_frames": c["prefix_frames"],
                "seal_frames": c["seal_frames"], "materialized_B": c["sort_merge_bytes"],
            })
        entry.update(channels=channels[::-1], materialized_B=materialized, temporary_write_B=run_bytes + materialized,
                     retained_payload_B=20 * retained, ideal_copy_peak_B=copy_peak, ideal_pack_peak_B=pack_peak)
    return result


def generation_report(paths: list[Path]) -> dict[str, Any]:
    files = expand_files(paths, ".csv")
    stage_totals: dict[str, dict[str, Any]] = {}
    rank_stage_totals: dict[int, dict[str, float]] = defaultdict(lambda: defaultdict(float))
    rank_rows: dict[int, int] = defaultdict(int)
    storage_by_stage: dict[str, set[str]] = defaultdict(set)
    records_by_stage: dict[str, int] = defaultdict(int)
    resource_rows: list[dict[str, Any]] = []
    pool_blocks: list[dict[str, Any]] = []
    byte_peaks: dict[str, int] = {}
    growth_stops: dict[str, int] = defaultdict(int)
    pair_outer: dict[tuple[int, int], float] = defaultdict(float)
    pair_segments: dict[str, dict[tuple[int, int], float]] = defaultdict(lambda: defaultdict(float))
    detail_stages = {
        "pair_loop_one_electron_kernel", "pair_loop_two_electron_kernel",
        "pair_loop_staging",
    }
    total_rows = 0
    for path in files:
        match = RANK_FILE.search(path.name)
        file_rank = int(match[1]) if match else 0
        rows = parse_stage_csv(path, GENERATION_HEADER)
        for line, row in enumerate(rows, 2):
            context = f"{path.name}:{line}"
            stage = row["stage"].strip()
            require(bool(stage), f"{context}: empty stage")
            block = integer(row["block"], f"{context} block", nonnegative=False)
            channel = integer(row["channel"], f"{context} channel", nonnegative=False)
            wall = number(row["wall_seconds"], f"{context} wall_seconds")
            records = integer(row["records"], f"{context} records", nonnegative=False)
            storage = row["storage"].strip()
            total_rows += 1
            entry = stage_totals.setdefault(stage, {
                "rows": 0, "wall_seconds": 0.0, "max_row_wall_seconds": 0.0,
            })
            entry["rows"] += 1
            entry["wall_seconds"] += wall
            entry["max_row_wall_seconds"] = max(entry["max_row_wall_seconds"], wall)
            rank_stage_totals[file_rank][stage] += wall
            rank_rows[file_rank] += 1
            storage_by_stage[stage].add(storage)
            if records >= 0:
                records_by_stage[stage] += records
            if stage.startswith(("sort_", "window_")) and stage.endswith("_bytes"):
                require(records >= 0, f"{context}: negative byte count")
                byte_peaks[stage] = max(byte_peaks.get(stage, 0), records)
                resource_rows.append(dict(rank=file_rank, block=block, channel=channel, stage=stage,
                                          bytes=records, source=storage))
            if stage == "sort_growth_stop":
                growth_stops[storage] += 1
            if stage == "pair_generation_and_buffering":
                pair_outer[(file_rank, block)] += wall
            if stage in detail_stages or stage == "pair_loop_reuse_cache":
                pair_segments[stage][(file_rank, block)] += wall
        pool_blocks.extend(pool_report(rows, file_rank))
    for stage, entry in stage_totals.items():
        entry["records"] = records_by_stage.get(stage, 0)
        entry["storage"] = sorted(storage_by_stage[stage])
        entry["max_rank_wall_seconds"] = max(
            rank_stage_totals[rank][stage] for rank in rank_stage_totals
        )
    ranks = sorted(rank_stage_totals)
    outer_total = sum(pair_outer.values())
    segment_totals = {name: sum(values.values()) for name, values in pair_segments.items()}
    accounted = sum(
        segment_totals.get(name, 0.0)
        for name in ("pair_loop_one_electron_kernel", "pair_loop_two_electron_kernel",
                     "pair_loop_staging", "pair_loop_reuse_cache")
    )
    residual = outer_total - accounted
    disk_sort = any({"disk", "hybrid"} & storage_by_stage.get(name, set())
                    for name in ("sort_and_output", "sort_group_and_write"))
    serial_like = max(ranks) == 0 and "directory_and_publish" not in stage_totals
    missing = []
    if "pair_generation_and_buffering" not in stage_totals:
        missing.append("pair_generation_and_buffering")
    for name in ("pair_loop_one_electron_kernel", "pair_loop_two_electron_kernel", "pair_loop_staging"):
        if name not in stage_totals:
            missing.append(name)
    windowed = "window_block_finalize" in stage_totals or "window_sort_and_write" in stage_totals
    direct = windowed or storage_by_stage.get("sparsity_final_write") == {"direct"}
    if not direct and "sparsity_scratch_readback" not in stage_totals:
        missing.append("sparsity_scratch_readback")
    if not windowed and "sparsity_final_write" not in stage_totals:
        missing.append("sparsity_final_write")
    run_order = stage_totals.get("sort_run_order", {})
    run_seconds = run_order.get("wall_seconds", 0.0)
    run_records = run_order.get("records", 0)
    merge_passes = stage_totals.get("sort_merge_pass", {})
    order_stage = "sort_stable_order" if "sort_stable_order" in stage_totals else "sort_heap_order"
    # Empty ranks and an entirely copied LBL prefix need no new window sort.
    if windowed:
        required_writes = {"window_block_finalize", "sort_formal_sparse_bytes", "sort_formal_payload_bytes",
                           "sort_formal_directory_bytes"}
        if records_by_stage.get("pair_generation_and_buffering", 0):
            required_writes.add("window_sort_and_write")
    else:
        required_writes = {order_stage, "sort_group_and_write", "sparsity_final_write"}
    for name in sorted(required_writes - {"sparsity_final_write"}):
        if name not in stage_totals:
            missing.append(name)
    if disk_sort and "sort_scratch_readback" not in stage_totals:
        missing.append("sort_scratch_readback")
    directory_status = "present"
    if "directory_and_publish" not in stage_totals:
        directory_status = "not_applicable" if serial_like else "missing"
        if directory_status == "missing":
            missing.append("directory_and_publish")
    readback = {
        "sparsity_scratch_readback": stage_totals.get("sparsity_scratch_readback", {}).get("wall_seconds"),
        "sort_scratch_readback": stage_totals.get("sort_scratch_readback", {}).get("wall_seconds"),
        "disk_sort_observed": disk_sort,
        "direct_columns": direct,
        "status": "present" if (direct or "sparsity_scratch_readback" in stage_totals)
        and (not disk_sort or "sort_scratch_readback" in stage_totals) else "missing",
    }
    return {
        "files": [str(path.resolve()) for path in files],
        "ranks": ranks,
        "row_count": total_rows,
        "rank_rows": {str(rank): rank_rows[rank] for rank in ranks},
        "stage_totals": stage_totals,
        "sort_resources": {
            "unit": "bytes", "source": "generation CSV records", "rows": resource_rows,
            "max_single_observation": byte_peaks, "growth_stops": dict(growth_stops),
            "merge_bytes_each_direction": records_by_stage.get("sort_merge_bytes"),
            "run_bytes": records_by_stage.get("sort_run_bytes"), "pool_blocks": pool_blocks,
        },
        "breakdown": {
            "pair_filtering_and_kernels_and_staging": {
                "outer_total_seconds": outer_total,
                "one_electron_kernel_seconds": segment_totals.get("pair_loop_one_electron_kernel", 0.0),
                "two_electron_kernel_seconds": segment_totals.get("pair_loop_two_electron_kernel", 0.0),
                "staging_seconds": segment_totals.get("pair_loop_staging", 0.0),
                "reuse_cache_seconds": segment_totals.get("pair_loop_reuse_cache", 0.0),
                "filter_and_control_residual_seconds": residual,
                "status": "detailed" if detail_stages <= set(stage_totals) else "partial_or_coarse",
            },
            "readback": readback,
            "grouping_and_final_write": {
                "initial_run_frames": records_by_stage.get("sort_run_frames", 0),
                "initial_run_records": run_records,
                "initial_run_order_seconds": run_seconds,
                "initial_run_payload_mib_per_second": (
                    20 * run_records / (1024**2 * run_seconds) if run_seconds else None
                ),
                # Materialized passes and the final on-demand merge are disjoint.
                # The latter is timed inside sort_scratch_readback, never added twice.
                "merge_passes_across_channels": merge_passes.get("rows", 0),
                "direct_merge_channels": stage_totals.get("sort_merge_direct", {}).get("rows"),
                "direct_merge_records": records_by_stage.get("sort_merge_direct"),
                "direct_merge_seconds": stage_totals.get("sort_merge_direct", {}).get("wall_seconds"),
                "merge_records_across_passes": merge_passes.get("records", 0),
                "merge_seconds": merge_passes.get("wall_seconds", 0.0),
                "sort_stable_order_seconds": stage_totals.get("sort_stable_order", {}).get("wall_seconds"),
                "sort_heap_order_seconds": stage_totals.get("sort_heap_order", {}).get("wall_seconds"),
                "sort_group_and_write_seconds": stage_totals.get("sort_group_and_write", {}).get("wall_seconds"),
                "sparsity_final_write_seconds": stage_totals.get("sparsity_final_write", {}).get("wall_seconds"),
                "window_sort_and_write_seconds": stage_totals.get("window_sort_and_write", {}).get("wall_seconds"),
                "window_block_finalize_seconds": stage_totals.get("window_block_finalize", {}).get("wall_seconds"),
                "status": "present" if required_writes <= set(stage_totals) else "missing",
            },
            "directory_and_publish": {
                "seconds": stage_totals.get("directory_and_publish", {}).get("wall_seconds"),
                "status": directory_status,
            },
        },
        "missing_stages": missing,
    }


def density_counters() -> dict[str, int | float]:
    return {"evaluations": 0, "hits": 0, "prepare_seconds": 0.0, "peak_bytes_per_rank": 0}


def solver_profile_report(paths: list[Path]) -> dict[str, Any]:
    density: dict[str, dict[str, int | float]] = defaultdict(density_counters)
    files = expand_files(paths, ".csv")
    stage_totals: dict[str, dict[str, Any]] = {}
    for path in files:
        rows = parse_stage_csv(path, SOLVER_PROFILE_HEADER)
        for line, row in enumerate(rows, 2):
            context = f"{path.name}:{line}"
            stage = row["stage"].strip()
            require(bool(stage), f"{context}: empty stage")
            integer(row["block"], f"{context} block", nonnegative=False)
            integer(row["orbital"], f"{context} orbital", nonnegative=False)
            integer(row["channel"], f"{context} channel", nonnegative=False)
            wall = number(row["wall_seconds"], f"{context} wall_seconds")
            records = integer(row["records"], f"{context} records", nonnegative=False)
            byte_count = integer(row["bytes"], f"{context} bytes", nonnegative=False)
            if stage in ("density_prepare", "density_hits"):
                counters = density[row["source"].strip()]
                counters["evaluations" if stage == "density_prepare" else "hits"] += records
                counters["prepare_seconds"] += wall
                counters["peak_bytes_per_rank"] = max(counters["peak_bytes_per_rank"], byte_count)
            entry = stage_totals.setdefault(stage, {
                "rows": 0, "wall_seconds": 0.0, "records": 0, "bytes": 0,
            })
            entry["rows"] += 1
            entry["wall_seconds"] += wall
            if records >= 0:
                entry["records"] += records
            if byte_count >= 0:
                entry["bytes"] += byte_count
    selectors = {
        "sparse_structure": ["sparse_structure_read"],
        "payload": ["matrix_payload_read", "potential_payload_read"],
        "decode": ["matrix_decode", "potential_decode"],
        "matrix_accumulation": ["matrix_accumulation", "matrix_diagonal_terms", "matrix_radial_integral"],
        "density_evaluation": ["density_evaluation"],
        "contraction": ["contraction"],
        "potential": [
            "potential_coefficients", "radial_direct_potential",
            "radial_exchange_potential", "potential_constraints",
        ],
        "multipliers": ["lagrange_multipliers"],
    }
    categories: dict[str, Any] = {
        "directory": {"status": "included_in_sparse_structure", "seconds": None,
                      "reason": "ANG-CSFS loads the column structure and directory together"},
        "wait": {"status": "not_applicable", "seconds": None, "reason": "serial solver has no MPI wait"},
        "reduction": {"status": "not_applicable", "seconds": None,
                      "reason": "serial solver has no MPI reduction"},
    }
    if "angular_preload" in stage_totals:
        selectors["angular_preload"] = ["angular_preload"]
        categories["directory"] = {"status": "included_in_angular_preload", "seconds": None,
                                   "reason": "Serial preload includes the window and block directories"}
    missing = []
    for category, stages in selectors.items():
        present = [stage for stage in stages if stage in stage_totals]
        seconds = sum(stage_totals[stage]["wall_seconds"] for stage in present)
        records = sum(stage_totals[stage]["records"] for stage in present)
        byte_count = sum(stage_totals[stage]["bytes"] for stage in present)
        categories[category] = {
            "status": "present" if present else "missing",
            "seconds": seconds if present else None,
            "records": records if present else None,
            "bytes": byte_count if present else None,
            "stages": present,
        }
        if not present:
            missing.append(category)
    if "contraction" in categories and categories["contraction"]["status"] == "present":
        categories["density_evaluation"]["note"] = "diagonal CSF density terms are separate from MCP contraction"
        categories["contraction"]["note"] = "includes contraction density evaluation and accumulation"
    if density:
        categories["contraction"]["note"] = (
            "Window accumulation includes direct evaluation. "
            "See density_by_mode for separate block preparation and counters."
        )
    skipped = stage_totals.get("potential_skipped", {"bytes": 0, "records": 0, "wall_seconds": 0.0})
    skipped_blocks = stage_totals.get("skipped_block_read", {"bytes": 0, "records": 0, "wall_seconds": 0.0})
    payload_bytes = categories["payload"]["bytes"] or 0
    sparse_bytes = categories["sparse_structure"]["bytes"] or 0
    preload_bytes = stage_totals.get("angular_preload", {}).get("bytes", 0)
    return {
        "files": [str(path.resolve()) for path in files],
        "density_by_mode": dict(density),
        "stage_totals": stage_totals,
        "categories": categories,
        "io": {
            "effective_bytes": preload_bytes + payload_bytes + sparse_bytes,
            "skipped_bytes": skipped["bytes"] + skipped_blocks["bytes"],
            "skipped_block_contributions": skipped_blocks["records"],
            "skipped_groups": skipped["records"],
            "skip_seconds": skipped["wall_seconds"] + skipped_blocks["wall_seconds"],
        },
        "missing_categories": missing,
    }


def trace_report(paths: list[Path]) -> dict[str, Any]:
    files = expand_files(paths, ".csv")
    stage_totals: dict[str, float] = defaultdict(float)
    detail: dict[str, dict[str, float]] = defaultdict(lambda: defaultdict(float))
    channel_io: dict[str, dict[str, Any]] = {}
    sparse = {"rows": 0, "bytes": 0, "wall_seconds": 0.0, "records": 0}
    rows_total = 0
    ranks: set[int] = set()
    segmented = False
    segment_bytes = directory_bytes = 0
    density: dict[str, dict[str, int | float]] = defaultdict(density_counters)
    for path in files:
        with path.open(newline="", encoding="utf-8") as stream:
            reader = csv.DictReader(stream)
            require(reader.fieldnames is not None and TRACE_REQUIRED <= set(reader.fieldnames),
                    f"{path}: unexpected solver trace header")
            for line, row in enumerate(reader, 2):
                context = f"{path.name}:{line}"
                rows_total += 1
                phase = row["phase"].strip()
                source = row["source"].strip()
                require(bool(phase), f"{context}: empty phase")
                integer(row["epoch"], f"{context} epoch", nonnegative=False)
                rank = integer(row["rank"], f"{context} rank", nonnegative=False)
                integer(row["orbital"], f"{context} orbital", nonnegative=False)
                integer(row["block"], f"{context} block", nonnegative=False)
                integer(row["channel"], f"{context} channel", nonnegative=False)
                integer(row["groups_read"], f"{context} groups_read")
                integer(row["groups_skipped"], f"{context} groups_skipped")
                integer(row["contributions"], f"{context} contributions")
                integer(row["skipped_contributions"], f"{context} skipped_contributions")
                integer(row["bytes_read"], f"{context} bytes_read")
                integer(row["bytes_skipped"], f"{context} bytes_skipped")
                integer(row["max_group"], f"{context} max_group")
                wall = number(row["wall_seconds"], f"{context} wall_seconds")
                ranks.add(rank)
                if phase == "channel":
                    segmented |= row["reason"].startswith("ANG-CSFS")
                    entry = channel_io.setdefault(source, {
                        "rows": 0, "groups_read": 0, "groups_skipped": 0,
                        "contributions": 0, "skipped_contributions": 0,
                        "bytes_read": 0, "bytes_skipped": 0, "max_group": 0,
                        "payload_reads": 0, "wall_seconds": 0.0,
                    })
                    entry["rows"] += 1
                    entry["groups_read"] += integer(row["groups_read"], context)
                    entry["groups_skipped"] += integer(row["groups_skipped"], context)
                    entry["contributions"] += integer(row["contributions"], context)
                    entry["skipped_contributions"] += integer(row["skipped_contributions"], context)
                    entry["bytes_read"] += integer(row["bytes_read"], context)
                    entry["bytes_skipped"] += integer(row["bytes_skipped"], context)
                    entry["max_group"] = max(entry["max_group"], integer(row["max_group"], context))
                    entry["wall_seconds"] += wall
                    match = re.search(r"payload_reads=([0-9]+)", row["reason"])
                    if match:
                        entry["payload_reads"] += int(match[1])
                elif phase == "sparse":
                    sparse["rows"] += 1
                    sparse["bytes"] += integer(row["bytes_read"], context)
                    sparse["wall_seconds"] += wall
                    sparse["records"] += integer(row["contributions"], context)
                elif phase in ("directory", "decode", "payload", "accumulate", "radial_integral"):
                    if phase == "directory":
                        directory_bytes += integer(row["bytes_read"], context)
                    if phase == "payload":
                        segment_bytes += integer(row["bytes_read"], context)
                    base_source = source.removesuffix("_detail")
                    detail[phase][base_source] += wall
                elif phase == "density":
                    counts = re.fullmatch(r"evaluations=([0-9]+) hits=([0-9]+)", row["reason"].strip())
                    require(counts is not None, f"{context}: invalid density counters")
                    if counts is not None:
                        counters = density[source]
                        counters["evaluations"] += int(counts[1])
                        counters["hits"] += int(counts[2])
                        counters["prepare_seconds"] += wall
                        counters["peak_bytes_per_rank"] = max(
                            counters["peak_bytes_per_rank"], integer(row["table_bytes"], context)
                        )
                elif phase == "cache":
                    stage_totals["cache_events"] += wall
                else:
                    stage_totals[phase] += wall
    potential_stages = [
        name for name in ("potential_coefficients", "radial_potential", "radial_reduction")
        if name in stage_totals
    ]
    multiplier_stages = [
        name for name in ("multiplier_radial", "multiplier_reduction") if name in stage_totals
    ]
    reduce_stages = [
        name for name in ("matrix_reduction", "radial_reduction", "multiplier_reduction")
        if name in stage_totals
    ]
    matrix_accumulate = detail.get("accumulate", {}).get("matrix", 0.0)
    contraction_accumulate = detail.get("accumulate", {}).get("contraction", 0.0)
    # Historical timing logs charge the directory even for filtered groups.
    payload_bytes = segment_bytes if segmented else sum(16 * entry["contributions"] for entry in channel_io.values())
    total_bytes = sum(entry["bytes_read"] for entry in channel_io.values())
    require(total_bytes >= payload_bytes, "channel bytes smaller than contribution payload")
    category_values: dict[str, Any] = {
        "directory": {
            "status": "present" if detail.get("directory") else "missing",
            "seconds": sum(detail.get("directory", {}).values()),
            "bytes_read": directory_bytes if segmented else total_bytes - payload_bytes,
        },
        "sparse_structure": {
            "status": "present" if sparse["rows"] else "missing",
            "seconds": sparse["wall_seconds"], "bytes": sparse["bytes"], "rows": sparse["records"],
        },
        "payload": {
            "status": "present" if detail.get("payload") else "missing",
            "seconds": sum(detail.get("payload", {}).values()),
            "bytes_read": payload_bytes,
            "application_payload_reads": sum(entry["payload_reads"] for entry in channel_io.values()),
        },
        "decode": {
            "status": "present" if detail.get("decode") else "missing",
            "seconds": sum(detail.get("decode", {}).values()),
        },
        "matrix_accumulation": {
            "status": "present" if "matrix" in detail.get("accumulate", {}) else "missing",
            "seconds": matrix_accumulate,
        },
        "density_evaluation": {
            "status": "present_combined_with_contraction"
            if "contraction" in detail.get("accumulate", {}) else "missing",
            "seconds": contraction_accumulate,
            "combined_with": "contraction" if contraction_accumulate or
            "contraction" in detail.get("accumulate", {}) else None,
            "note": "MPI contraction loop evaluates CSF density and accumulates in one pass",
        },
        "contraction": {
            "status": "present_combined_with_density_evaluation"
            if "contraction" in detail.get("accumulate", {}) else "missing",
            "seconds": contraction_accumulate,
            "stage_seconds": stage_totals.get("contraction_scan"),
            "combined_with": "density_evaluation" if contraction_accumulate or
            "contraction" in detail.get("accumulate", {}) else None,
        },
        "potential": {
            "status": "present" if potential_stages else "missing",
            "seconds": sum(stage_totals[name] for name in potential_stages),
            "stages": potential_stages,
        },
        "multipliers": {
            "status": "present" if multiplier_stages else "missing",
            "seconds": sum(stage_totals[name] for name in multiplier_stages),
            "stages": multiplier_stages,
        },
        "wait": {
            "status": "present" if "matrix_barrier" in stage_totals else "missing",
            "seconds": stage_totals.get("matrix_barrier", 0.0),
        },
        "reduction": {
            "status": "present" if reduce_stages else "missing",
            "seconds": sum(stage_totals[name] for name in reduce_stages),
            "stages": reduce_stages,
        },
    }
    if density:
        modes = set(density) - {"empty"}
        if modes == {"block"}:
            category_values["density_evaluation"] = {
                "status": "present", "seconds": density["block"]["prepare_seconds"],
                "note": "Column sweep and diagonal bitmap construction",
            }
            category_values["contraction"].update(status="present", combined_with=None)
        else:
            category_values["density_evaluation"]["note"] = (
                "Direct evaluations are included in the contraction loop. "
                "Block preparation is reported separately in density_by_mode."
            )
    missing = [name for name, value in category_values.items() if str(value["status"]).startswith("missing")]
    return {
        "files": [str(path.resolve()) for path in files],
        "ranks": sorted(ranks),
        "row_count": rows_total,
        "stage_totals": dict(sorted(stage_totals.items())),
        "detail_timings": {phase: dict(sorted(values.items())) for phase, values in sorted(detail.items())},
        "channel_io": channel_io,
        "density_by_mode": dict(density),
        "sparse_io": sparse,
        "categories": category_values,
        "missing_categories": missing,
    }


def parse_io_text(record: dict[str, Any]) -> dict[str, int] | None:
    if "text" not in record:
        return None
    values: dict[str, int] = {}
    for line in record["text"].splitlines():
        key, separator, raw = line.partition(":")
        if not separator:
            continue
        try:
            values[key.strip()] = int(raw.strip())
        except ValueError:
            return None
    return values


def parse_meminfo(text: str) -> dict[str, int]:
    result: dict[str, int] = {}
    for line in text.splitlines():
        key, separator, raw = line.partition(":")
        if not separator:
            continue
        fields = raw.split()
        if not fields:
            continue
        try:
            result[key.strip()] = int(fields[0])
        except ValueError:
            continue
    return result


def parse_pressure(text: str) -> dict[str, int]:
    result: dict[str, int] = {}
    for scope in ("some", "full"):
        match = re.search(rf"^{scope}\s+.*?\btotal=(\d+)", text, re.M)
        if match:
            result[scope] = int(match[1])
    return result


def parse_diskstats(text: str, device: str) -> dict[str, int] | None:
    for line in text.splitlines():
        fields = line.split()
        if len(fields) < 14 or f"{fields[0]}:{fields[1]}" != device:
            continue
        values = list(map(int, fields[3:14]))
        return {
            "reads": values[0], "sectors_read": values[2],
            "writes": values[4], "sectors_written": values[6],
            "io_ms": values[9], "weighted_ms": values[10],
        }
    return None


def load_samples(path: Path) -> list[dict[str, Any]]:
    if path.is_dir():
        candidates = [path / "samples.jsonl", path / "samples" / "samples.jsonl"]
        sample_file = next((item for item in candidates if item.is_file()), None)
        require(sample_file is not None, f"{path}: samples.jsonl not found")
    else:
        sample_file = path
    snapshots = []
    with sample_file.open(encoding="utf-8") as stream:
        for line_number, line in enumerate(stream, 1):
            if not line.strip():
                continue
            try:
                snapshot = json.loads(line)
            except json.JSONDecodeError as error:
                raise ProfileError(f"{sample_file}:{line_number}: invalid JSON") from error
            require(isinstance(snapshot, dict), f"{sample_file}:{line_number}: snapshot must be an object")
            snapshots.append(snapshot)
    require(bool(snapshots), f"{sample_file}: no snapshots")
    return snapshots


def snapshot_seconds(snapshots: list[dict[str, Any]]) -> float | None:
    first, last = snapshots[0], snapshots[-1]
    if isinstance(first.get("elapsed_seconds"), (int, float)) and isinstance(
        last.get("elapsed_seconds"), (int, float)
    ):
        return float(last["elapsed_seconds"]) - float(first["elapsed_seconds"])
    if isinstance(first.get("utc"), str) and isinstance(last.get("utc"), str):
        try:
            start = datetime.fromisoformat(first["utc"])
            finish = datetime.fromisoformat(last["utc"])
        except ValueError:
            return None
        return (finish - start).total_seconds()
    return None


def rank_memory_report(snapshots: list[dict[str, Any]]) -> dict[str, Any] | None:
    """Only add PSS within a single complete rank sweep. Never add cgroup peaks."""
    expected = snapshots[0].get("expected_ranks")
    if all("expected_ranks" not in sample for sample in snapshots):
        return None
    require(type(expected) is int and expected > 0, "invalid memory rank count")
    peaks: dict[str, int | None] = {"RSS_B": None, "HWM_B": None, "PSS_B": None}
    scopes: dict[int, dict[str, Any]] = {}
    complete = 0
    missing_pss = 0
    peak_index = None
    for index, sample in enumerate(snapshots):
        require(sample.get("expected_ranks") == expected, "inconsistent memory sampling layout")
        for group in sample.get("memory_groups", []):
            key = group.get("id")
            require(type(key) is int and key >= 0, "invalid memory group id")
            scope = scopes.setdefault(key, {"id": key, "depth": group.get("depth"), "observations": 0,
                                            "max_current_B": None, "reported_peak_B": None})
            scope["observations"] += 1
            for field, target in (("current_B", "max_current_B"), ("peak_B", "reported_peak_B")):
                value = group.get(field)
                if value is not None:
                    require(type(value) is int and value >= 0, "invalid cgroup memory sample")
                    scope[target] = max(scope[target] or 0, value)
        processes = sample.get("processes", [])
        ranks = [proc.get("rank") for proc in processes]
        if (len(ranks) != expected or not all(type(r) is int and 0 <= r < expected for r in ranks)
                or len(set(ranks)) != expected):
            continue
        complete += 1
        for proc in processes:
            for field, peak in peaks.items():
                value = proc.get(field)
                if value is not None:
                    require(type(value) is int and value >= 0, "invalid rank memory sample")
                    if field != "PSS_B":
                        peaks[field] = max(peak or 0, value)
        if any(proc.get("PSS_B") is None for proc in processes):
            missing_pss += 1
            continue
        total = sum(proc["PSS_B"] for proc in processes)
        if peaks["PSS_B"] is None or total > peaks["PSS_B"]:
            peaks["PSS_B"], peak_index = total, index
    return {
        "expected_ranks": expected, "complete_rank_sweeps": complete,
        "incomplete_rank_sweeps": len(snapshots) - complete,
        "complete_pss_sweeps": complete - missing_pss, "missing_pss_sweeps": missing_pss,
        "max_rank_rss_B": peaks["RSS_B"], "max_rank_hwm_B": peaks["HWM_B"],
        "max_sweep_pss_B": peaks["PSS_B"], "pss_peak_snapshot_index": peak_index,
        "cgroups": list(scopes.values()),
        "scope": "Sequential sweeps. Group peaks may include other processes and time outside this interval.",
    }


def io_sample_report(paths: list[Path], device: str | None) -> dict[str, Any]:
    files: list[Path] = []
    for path in paths:
        if path.is_dir():
            if (path / "samples.jsonl").is_file() or (path / "samples" / "samples.jsonl").is_file():
                files.append(path)
            else:
                discovered = sorted(item for item in path.glob("*.jsonl") if item.is_file())
                require(bool(discovered), f"{path}: no *.jsonl files found")
                files.extend(discovered)
        elif path.is_file():
            files.append(path)
        else:
            raise ProfileError(f"{path}: no such sample file or directory")
    reports = []
    for path in files:
        snapshots = load_samples(path)
        first, last = snapshots[0], snapshots[-1]
        process_values: dict[tuple[int, int], dict[int, dict[str, int]]] = defaultdict(dict)
        for index, snapshot in enumerate(snapshots):
            for process in snapshot.get("processes", []):
                pid = process.get("pid")
                start = process.get("starttime_ticks")
                if not isinstance(pid, int) or not isinstance(start, int):
                    continue
                counters = parse_io_text(process.get("io", {}))
                if counters is None:
                    continue
                process_values[(pid, start)][index] = counters
        all_totals: dict[str, int] = defaultdict(int)
        complete_totals: dict[str, int] = defaultdict(int)
        complete_count = partial_count = invalid_count = 0
        for key, observations in sorted(process_values.items()):
            ordered = [observations[index] for index in sorted(observations)]
            if len(ordered) < 2:
                partial_count += 1
                continue
            deltas = {}
            valid = True
            for name in PROCESS_COUNTERS:
                if name not in ordered[0] or name not in ordered[-1]:
                    continue
                values = [item.get(name) for item in ordered]
                if any(value is None for value in values) or any(
                    values[i] < values[i - 1] for i in range(1, len(values))
                ):
                    valid = False
                    break
                deltas[name] = values[-1] - values[0]
            if not valid:
                invalid_count += 1
                continue
            for name, value in deltas.items():
                all_totals[name] += value
            if len(observations) == len(snapshots):
                complete_count += 1
                for name, value in deltas.items():
                    complete_totals[name] += value
            else:
                partial_count += 1
        page_cache: dict[str, dict[str, int]] = {name: {} for name in ("Cached", "MemAvailable", "Dirty", "Writeback")}
        pressure_values: dict[str, tuple[int | None, int | None]] = {}
        for snapshot in snapshots:
            system = snapshot.get("system", {})
            meminfo = parse_meminfo(system.get("meminfo", {}).get("text", ""))
            for name in page_cache:
                if name in meminfo:
                    current = page_cache[name]
                    current["first"] = meminfo[name] if "first" not in current else current["first"]
                    current["last"] = meminfo[name]
                    current["min"] = min(current.get("min", meminfo[name]), meminfo[name])
                    current["max"] = max(current.get("max", meminfo[name]), meminfo[name])
            pressure = parse_pressure(system.get("pressure/io", {}).get("text", ""))
            for scope, total in pressure.items():
                old_first, _ = pressure_values.get(scope, (None, None))
                pressure_values[scope] = (total if old_first is None else old_first, total)
        device_result: dict[str, Any] = {"status": "not_requested", "device": device}
        if device is not None:
            first_stats = parse_diskstats(first.get("system", {}).get("diskstats", {}).get("text", ""), device)
            last_stats = parse_diskstats(last.get("system", {}).get("diskstats", {}).get("text", ""), device)
            if first_stats is None or last_stats is None:
                device_result = {"status": "missing", "device": device}
            else:
                sectors_read = last_stats["sectors_read"] - first_stats["sectors_read"]
                sectors_written = last_stats["sectors_written"] - first_stats["sectors_written"]
                requests_read = last_stats["reads"] - first_stats["reads"]
                requests_written = last_stats["writes"] - first_stats["writes"]
                io_ms = last_stats["io_ms"] - first_stats["io_ms"]
                weighted_ms = last_stats["weighted_ms"] - first_stats["weighted_ms"]
                device_result = {
                    "status": "present",
                    "device": device,
                    "read_bytes": sectors_read * 512,
                    "write_bytes": sectors_written * 512,
                    "read_requests": requests_read,
                    "write_requests": requests_written,
                    "io_ms": io_ms,
                    "weighted_ms": weighted_ms,
                    "mean_queue_depth": weighted_ms / io_ms if io_ms else None,
                }
        pressure_result = {
            scope: {"start_us": start, "end_us": finish,
                    "delta_us": finish - start if start is not None and finish is not None else None}
            for scope, (start, finish) in pressure_values.items()
        }
        interval = snapshot_seconds(snapshots)
        reports.append({
            "file": str(path.resolve()),
            "snapshots": len(snapshots),
            "rank_memory": rank_memory_report(snapshots),
            "interval_seconds": interval,
            "processes_observed": len(process_values),
            "complete_processes": complete_count,
            "partial_processes": partial_count,
            "invalid_processes": invalid_count,
            "process_counters_all": {name: all_totals.get(name) for name in PROCESS_COUNTERS},
            "process_counters_complete": {name: complete_totals.get(name) for name in PROCESS_COUNTERS},
            "device": device_result,
            "page_cache_kib": {
                name: values for name, values in page_cache.items() if values
            },
            "pressure_io": pressure_result,
            "pressure_note": "PSI totals are cumulative microseconds; Delta is end-start",
        })
    return {"files": reports}


MISSING = {"unknown", "unlimited", "invalid", "read_failed"}
TEXT_FIELDS = {"stage", "mode", "source", "applied_source", "operation", "scope", "slurm_scope", "quota_usage",
               "old_source", "candidate", "object"}
FLAG_FIELDS = {"ready", "mapped", "warm"}
COUNT_FIELDS = {
    "block", "rank", "owner", "local_ranks", "epoch", "channel_capacity", "roots", "limit",
    "ticks", "ticks_per_s", "high_events", "oom_events", "evaluations", "hits", "spilled_channels",
    "batches", "pressure_stops", "allocation_failures", "depth", "channel", "last_position",
    "generation", "covered", "requests", "builds", "hit_orbitals", "table_uses", "replays", "probes",
    "batch_records", "elapsed_ticks", "reads", "orbital", "iteration", "levels", "vmas", "first_local_rank", "seq", "replaces",
}
FALLBACK_MODES = {
    "block to direct": "direct",
    "column map to lookup": "lookup",
    "column map allocation failed, using lookup": "lookup",
    "group table to on-demand replay": "replay",
}
FALLBACK = re.compile(
    r"Angular cache fallback rank=([0-9]+) block=([0-9]+) (.+?) "
    r"requested_bytes=(-4|[0-9]+) available_bytes=([0-9]+)"
)


def fallback_record(line: str, context: str) -> str:
    """Normalize the existing unconditional MCDHF warnings without copying log text."""
    match = FALLBACK.fullmatch(line)
    if not match or match[3] not in FALLBACK_MODES:
        raise ProfileError(f"{context}: malformed angular cache fallback")
    rank, block, reason, request, available = match.groups()
    if request == "-4":
        request, source = "invalid", "invalid_requirements"
    elif int(request) > int(available):
        source = "over_budget"
    else:
        source = "allocation_failed"
    return (f"memory stage=fallback rank={rank} block={block} mode={FALLBACK_MODES[reason]} "
            f"requested_B={request} available_B={available} source={source}")


def cache_summary(events: list[dict[str, Any]]) -> list[dict[str, Any]]:
    """Keep warning counts distinct from completed density scans and from physical I/O."""
    groups: dict[tuple[int, int], dict[str, Any]] = {}
    for event in events:
        stage = event["stage"]
        if stage not in {"fallback", "density"}:
            continue
        key = event["input"], event["block"]
        row = groups.setdefault(key, {
            "input": key[0], "block": key[1], "fallbacks": {}, "causes": {}, "scans": {},
            "min_available_B": None, "max_available_B": None, "max_table_B": None,
        })
        if stage == "fallback":
            for field, label in (("fallbacks", "mode"), ("causes", "source")):
                name = event[label]
                row[field][name] = row[field].get(name, 0) + 1
        else:
            mode = event["mode"]
            if mode == "direct" and "mapped" in event:
                mode = "mapped" if event.get("mapped") else "lookup"
            row["scans"][mode] = row["scans"].get(mode, 0) + 1
        for target, field, bound in (("min_available_B", "available_B", min),
                                     ("max_available_B", "available_B", max),
                                     ("max_table_B", "table_B", max)):
            value = event.get(field)
            if value is not None:
                row[target] = value if row[target] is None else bound(value, row[target])
    return [groups[key] for key in sorted(groups)]


class RankLedger:
    """Replay one process in emission order, retaining live objects and peak witnesses only."""

    def __init__(self) -> None:
        self.seq = 0
        self.live: dict[int, dict[str, Any]] = {}
        self.requests: dict[int, dict[str, Any]] = {}
        self.peaks: dict[str, dict[str, Any]] = {}
        self.overlaps: dict[str, dict[str, int]] = {}
        self.rollbacks = 0
        self.moves = 0
        self.cancelled = 0
        self.objects: dict[str, dict[str, int]] = {}
        self.last_release: dict[str, dict[str, int | None]] = {}
        self.block_peaks: dict[int, int] = {}

    def totals(self) -> dict[str, int]:
        address = owned = pending = reusable = 0
        for item in self.live.values():
            address += item["capacity_B"]
            if item["operation"] == "reuse":
                reusable += item["capacity_B"]
            if item["scope"] != "mapping":
                owned += item["capacity_B"]
                pending += item["pending_B"]
        reserved = sum(item["capacity_B"] if item["operation"] == "request" else item["pending_B"]
                       for item in self.requests.values())
        return {"address_B": address, "owned_B": owned, "pending_B": pending,
                "reusable_B": reusable, "reserved_B": reserved, "with_requests_B": address + reserved}

    def record(self, event: dict[str, Any], context: str) -> None:
        numbers = ("rank", "owner", "block", "ticks", "seq", "generation", "replaces", "capacity_B", "pending_B")
        require(all(isinstance(event.get(key), int) and 0 <= event[key] <= 2**63 - 1 for key in numbers)
                and event.get("object") and event.get("scope") in {"private", "shared", "mapping"},
                f"{context}: incomplete allocation event")
        require(isinstance(event.get("used_B"), int) or event.get("missing", {}).get("used_B") == "unknown",
                f"{context}: missing logical usage")
        require((event["owner"] == event["rank"] if event["scope"] == "private" else event["owner"] == 0),
                f"{context}: inconsistent owner")
        require(event["seq"] == self.seq + 1, f"{context}: missing or reordered rank allocation event")
        self.seq += 1
        key, op, size = event["generation"], event.get("operation"), event["capacity_B"]
        stats = self.objects.setdefault(event["object"], {"allocations": 0, "releases": 0, "rollbacks": 0,
                                                          "max_capacity_B": 0})
        identity = ("block", "object", "scope", "owner", "replaces")
        previous = self.requests.get(key) or self.live.get(key)
        if op != "request":
            require(previous is not None and all(previous[k] == event[k] for k in identity),
                    f"{context}: unknown or changed allocation")
        if op == "request":
            require(key == self.seq and not previous, f"{context}: duplicate allocation")
            self.requests[key] = event
        elif op == "extend":
            require(key in self.live and key not in self.requests and self.live[key]["capacity_B"] == size,
                    f"{context}: invalid retained allocation")
            self.requests[key] = event
        elif op in ("acquire", "rollback", "retain", "cancel"):
            request = self.requests.pop(key, None)
            growing = op in ("retain", "cancel")
            require(request is not None and (request["operation"] == "extend") == growing,
                    f"{context}: unmatched allocation response")
            if op in ("rollback", "cancel"):
                self.rollbacks += 1
                stats["rollbacks"] += 1
                return
            if growing:
                require(size == request["capacity_B"] + request["pending_B"], f"{context}: invalid retained size")
                for field in ("first_touch", "last_touch"):
                    if field in self.live[key]:
                        event[field] = self.live[key][field]
            else:
                stats["allocations"] += 1
                require(size <= request["capacity_B"], f"{context}: capacity exceeds request")
                old = event["replaces"]
                if old:
                    require(old in self.live and self.live[old]["object"] == event["object"],
                            f"{context}: replacement without a live predecessor")
                    prior = self.live[old]["capacity_B"]
                    if prior + size > self.overlaps.get(event["object"], {}).get("both_B", -1):
                        self.overlaps[event["object"]] = {"seq": self.seq, "block": event["block"],
                                                         "old_B": prior, "new_B": size, "both_B": prior + size}
            self.live[key] = event
        else:
            require(op in ("touch", "move", "reuse", "release") and key in self.live and key not in self.requests
                    and self.live[key]["capacity_B"] == size, f"{context}: invalid allocation transition")
            prior_event = self.live[key]
            require(event["pending_B"] <= prior_event["pending_B"], f"{context}: renewed write promise")
            if op == "reuse":
                require(event["used_B"] == 0 and event["pending_B"] == 0, f"{context}: invalid reusable buffer")
            if op not in ("touch", "reuse"):
                require(event["used_B"] == prior_event["used_B"] and event["pending_B"] == prior_event["pending_B"],
                        f"{context}: transfer or release changed accounting")
            if op == "release":
                stats["releases"] += 1
                self.cancelled += prior_event["pending_B"] if event["scope"] != "mapping" else 0
                self.last_release[event["object"]] = {
                    "generation": key, "block": event["block"], "first_touch": prior_event.get("first_touch"),
                    "last_touch": prior_event.get("last_touch"), "release": self.seq, "line": event["line"],
                    "capacity_B": size, "used_B": event["used_B"], "pending_B": event["pending_B"],
                }
                del self.live[key]
                return
            if op == "move":
                self.moves += 1
            for field in ("first_touch", "last_touch"):
                if field in prior_event:
                    event[field] = prior_event[field]
            if op == "touch" and event["used_B"]:
                event.setdefault("first_touch", self.seq)
                event["last_touch"] = self.seq
            self.live[key] = event
        if key in self.live:
            current = self.live[key]
            stats["max_capacity_B"] = max(stats["max_capacity_B"], current["capacity_B"])
            if current["used_B"] is not None:
                stats["max_used_B"] = max(stats.get("max_used_B", 0), current["used_B"])
            require((current["used_B"] or 0) + current["pending_B"] <= current["capacity_B"],
                    f"{context}: inconsistent committed size")
        totals = self.totals()
        for item in self.live.values():
            obj = self.objects[item["object"]]
            obj["peak_during_B"] = max(obj.get("peak_during_B", 0), totals["address_B"])
        block = event["block"]
        self.block_peaks[block] = max(self.block_peaks.get(block, 0), totals["address_B"])
        for metric, value in totals.items():
            require(value <= 2**63 - 1, f"{context}: ledger byte count overflow")
            if value > self.peaks.get(metric, {}).get("bytes", 0):
                self.peaks[metric] = {"bytes": value, "seq": self.seq, "line": event["line"], "block": event["block"],
                                      "objects": list(self.live.values()), "requests": list(self.requests.values())}

    def report(self) -> dict[str, Any]:
        return {"objects": self.objects, "last_release": self.last_release, "peak_by_event_block_B": self.block_peaks,
                "events": self.seq, "peaks": self.peaks, "growth": self.overlaps, "moves": self.moves,
                "rollbacks": self.rollbacks, "cancelled_pending_B": self.cancelled, "end": self.totals(),
                "outstanding": list(self.requests.values()), "live": list(self.live.values())}


def memory_report(paths: list[Path]) -> dict[str, Any]:
    """Read structured stderr records. Never sum rank or stage peaks."""
    events: list[dict[str, Any]] = []
    maxima: dict[str, dict[str, int]] = defaultdict(dict)
    counts: dict[str, int] = defaultdict(int)
    reasons: dict[str, int] = defaultdict(int)
    failures: list[int] = []
    comparisons: dict[tuple[str, int, str, str, str], int] = defaultdict(int)
    ledgers: dict[tuple[int, int], RankLedger] = defaultdict(RankLedger)
    for index, path in enumerate(paths):
        with path.open(encoding="utf-8", errors="replace") as stream:
            for line_no, raw in enumerate(stream, 1):
                match = re.search(r"(?<!\w)(?:memory (?:stage=|detail )|Angular cache fallback )", raw)
                if not match:
                    continue
                context = f"input {index + 1} line {line_no}"
                event: dict[str, Any] = {"input": index + 1, "line": line_no}
                missing: dict[str, str] = {}
                # The I4 allocation probe used a two-word source label.
                record = raw[match.start():].rstrip().removesuffix(" source=map failure")
                if record.startswith("Angular cache fallback "):
                    record = fallback_record(record, context)
                if raw.rstrip().endswith(" source=map failure"):
                    record += " source=map_failure"
                for token in record.split()[1:]:
                    if token == "detail":
                        event["stage"] = "detail"
                        continue
                    if token == "serial":
                        event["rank"] = 0
                        continue
                    key, sep, value = token.partition("=")
                    require(bool(sep) and key not in event, f"{context}: malformed or repeated memory field")
                    if key in TEXT_FIELDS:
                        require(bool(re.fullmatch(r"[A-Za-z0-9_-]+", value)), f"{context}: invalid memory label")
                        event[key] = value
                    elif key in FLAG_FIELDS:
                        require(value in {"T", "F"}, f"{context}: invalid flag")
                        event[key] = value == "T"
                    elif key in COUNT_FIELDS or re.fullmatch(r"[A-Za-z0-9_]+_B", key):
                        if value in MISSING:
                            event[key] = None
                            missing[key] = value
                            reasons[f"{key}:{value}"] += 1
                        else:
                            require(value.isascii() and value.isdigit(), f"{context}: invalid byte/count value")
                            event[key] = int(value)
                    else:
                        # Identify schema drift without echoing paths or arbitrary log contents.
                        field = key if re.fullmatch(r"[A-Za-z][A-Za-z0-9_]{0,63}", key) else "<invalid name>"
                        raise ProfileError(f"{context}: unexpected memory field {field}")
                stage = event.get("stage")
                require(bool(stage) and ("rank" in event or "owner" in event), f"{context}: incomplete memory row")
                if stage in {"fallback", "density"}:
                    require(isinstance(event.get("block"), int) and bool(event.get("mode")),
                            f"{context}: incomplete cache row")
                if stage == "fallback":
                    require(bool(event.get("source")), f"{context}: missing fallback cause")
                if stage == "budget_comparison":
                    require(all(event.get(key) for key in ("operation", "scope", "old_source", "candidate"))
                            and isinstance(event.get("block"), int), f"{context}: incomplete budget comparison")
                    comparisons[event["operation"], event["block"], event["scope"],
                                event["old_source"], event["candidate"]] += 1
                if missing:
                    event["missing"] = missing
                counts[stage] += 1
                if stage == "allocation":
                    ledgers[index + 1, event.get("rank")].record(event, context)
                    continue
                if stage == "detail" and (index + 1, event.get("rank")) in ledgers:
                    event["ledger"] = ledgers[index + 1, event["rank"]].totals()
                for key, value in event.items():
                    if key.endswith("_B") and value is not None:
                        maxima[stage][key] = max(maxima[stage].get(key, 0), value)
                if any((event.get(key) or 0) > 0 for key in ("deficit_B", "job_max_deficit_B")):
                    failures.append(len(events))
                events.append(event)
    require(bool(events or ledgers), "no structured memory records in supplied logs")
    return {
        "source": "RelAtom memory diagnostics and cache warnings", "byte_unit": "B", "stage_counts": dict(counts),
        "max_single_observation": dict(maxima), "missing_counts": dict(reasons),
        "rank_ledgers": [{"input": index, "rank": rank, **ledger.report()}
                         for (index, rank), ledger in sorted(ledgers.items())],
        "budget_comparisons": [
            {"operation": operation, "block": block, "scope": scope, "old_source": source,
             "candidate": candidate, "observations": count}
            for (operation, block, scope, source, candidate), count in sorted(comparisons.items())
        ],
        "shortfall_event_indices": failures, "cache_by_block": cache_summary(events), "events": events,
    }


def analyze(
    generation: list[Path] | None,
    solver_traces: list[Path] | None,
    solver_profiles: list[Path] | None,
    samples: list[Path] | None,
    device: str | None,
    memory_logs: list[Path] | None = None,
) -> dict[str, Any]:
    require(any((generation, solver_traces, solver_profiles, samples, memory_logs)),
            "provide at least one generation, solver, memory or sample input")
    result: dict[str, Any] = {"tool": "analyze_angular_profile.py", "version": 1}
    if memory_logs:
        result["memory"] = memory_report(memory_logs)
    if generation:
        result["generation"] = generation_report(generation)
        grants: dict[tuple[int, int], list[int]] = defaultdict(list)
        for row in result.get("memory", {}).get("events", []):
            if row["stage"] == "sort" and isinstance(row.get("applied_B"), int) and "block" in row and "rank" in row:
                grants[row["rank"], row["block"]].append(row["applied_B"])
        for item in result["generation"]["sort_resources"]["pool_blocks"]:
            matches = grants[item["rank"], item["block"]]
            if item["grant_B"] is None and len(matches) == 1:
                item["grant_B"] = matches[0]
            if item["complete"] and item["grant_B"] is not None:
                for kind in ("copy", "pack"):
                    item[f"ideal_{kind}_deficit_B"] = max(0, item[f"ideal_{kind}_peak_B"] - item["grant_B"])
    if solver_profiles:
        result["solver_profile"] = solver_profile_report(solver_profiles)
    if solver_traces:
        result["solver_trace"] = trace_report(solver_traces)
    if samples:
        result["io_samples"] = io_sample_report(samples, device)
    return result


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--generation", type=Path, nargs="+", help="generator --timings CSV files/directories")
    parser.add_argument("--solver-trace", type=Path, nargs="+", help="mcdhf_mpi .io.csv trace files/directories")
    parser.add_argument("--solver-profile", type=Path, nargs="+", help="serial mcdhf --timings CSV files")
    parser.add_argument("--samples", type=Path, nargs="+", help="sample_rmcdhf_mpi samples.jsonl files/directories")
    parser.add_argument("--memory-log", type=Path, nargs="+", help="memory summary/detail or angular fallback logs")
    parser.add_argument("--device", help="numeric major:minor for /proc/diskstats device bytes")
    parser.add_argument("--json", type=Path, help="also save the JSON report")
    args = parser.parse_args(argv)
    if args.device is not None and not re.fullmatch(r"[0-9]+:[0-9]+", args.device):
        parser.error("--device requires numeric major:minor")
    try:
        report = analyze(
            args.generation, args.solver_trace, args.solver_profile, args.samples, args.device, args.memory_log
        )
        emit_report(report, args.json)
    except (ProfileError, OSError, json.JSONDecodeError, ValueError) as error:
        parser.exit(2, f"error: {error}\n")
    return 0


if __name__ == "__main__":
    sys.exit(main())
