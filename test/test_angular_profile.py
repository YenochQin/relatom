"""Normalization tests for generator timings, solver traces and /proc samples."""

from __future__ import annotations

import csv
import io
import json
import sys
import tempfile
import unittest
from contextlib import redirect_stderr, redirect_stdout
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))
import analyze_angular_profile as analyze


def write_csv(path: Path, header: list[str], rows: list[dict[str, object]]) -> None:
    with path.open("w", newline="", encoding="utf-8") as stream:
        writer = csv.DictWriter(stream, fieldnames=header)
        writer.writeheader()
        writer.writerows(rows)


class AngularProfileTests(unittest.TestCase):
    def setUp(self) -> None:
        temporary = tempfile.TemporaryDirectory(prefix="angular-profile-")
        self.addCleanup(temporary.cleanup)
        self.root = Path(temporary.name)

    def test_memory_decisions_and_unknowns(self) -> None:
        log = self.root / "rank.log"
        log.write_text(
            "ordinary output /private/name\n"
            "memory stage=sort serial block=1 applied_B=1048576 cap_B=unlimited\n"
            "memory stage=node operation=sort owner=0 block=1 local_ranks=2 ready=T mandatory_B=100 elastic_B=22 source=map failure\n"
            "[1,0]<stderr>:memory detail rank=0 block=1 PSS_B=read_failed RSS_B=1024 cgroup_B=0\n"
            "memory detail rank=1 block=1 PSS_B=unknown RSS_B=2048 cgroup_B=invalid\n"
            "memory stage=sort_usage rank=1 block=1 live_B=8192 batches=3 pressure_stops=1 allocation_failures=0\n"
            "memory stage=ci_sparse rank=1 block=1 warm=F deficit_B=1 source=reserve_shortfall scope=cgroup\n"
        )
        report = analyze.analyze(None, None, None, None, None, [log])["memory"]
        self.assertEqual(report["max_single_observation"]["detail"]["RSS_B"], 2048)
        self.assertEqual(report["shortfall_event_indices"], [5])
        self.assertEqual(report["events"][2]["cgroup_B"], 0)
        self.assertIsNone(report["events"][2]["PSS_B"])
        self.assertEqual(report["events"][2]["missing"]["PSS_B"], "read_failed")
        self.assertTrue(report["events"][1]["ready"])
        self.assertEqual(report["events"][1]["source"], "map_failure")
        self.assertFalse(report["events"][5]["warm"])
        self.assertNotIn("/private", json.dumps(report))
        for bad in ("host_B=-1", "scope=/private/path", "rank=1 rank=2", "mapped=maybe"):
            log.write_text(f"memory stage=node owner=0 {bad}\n")
            with self.assertRaises(analyze.ProfileError):
                analyze.memory_report([log])

    def test_window_cache_lifetime_fields(self) -> None:
        log = self.root / "cache.log"
        prefix = "memory stage=cache_lifetime rank=0 epoch=1 generation=1 mode=EOL "
        log.write_text(
            prefix + "source=epoch covered=3 requests=1 hits=0 hit_orbitals=0 builds=1 "
            "table_uses=2 replays=0 probes=2 table_B=120 used_B=120 batch_records=1 "
            "segment_B=12 optional_peak_B=180 lookup_B=156 bitmap_B=24\n"
        )
        report = analyze.memory_report([log])
        event, = report["events"]
        self.assertEqual(event["batch_records"], 1)
        self.assertEqual(event["segment_B"], 12)
        self.assertEqual(event["lookup_B"] + event["bitmap_B"], event["optional_peak_B"])
        self.assertNotIn("batch_records", report["max_single_observation"]["cache_lifetime"])
        for bad in ("batch_records=-1", "batch_records=1.5", "batch_records=1 batch_records=2"):
            log.write_text(prefix + bad + "\n")
            with self.assertRaises(analyze.ProfileError):
                analyze.memory_report([log])
        log.write_text(prefix + "batch_record=1\n")
        with self.assertRaisesRegex(analyze.ProfileError, r"unexpected memory field batch_record$"):
            analyze.memory_report([log])

    def test_cache_fallbacks_and_density_scans(self) -> None:
        old = self.root / "old.log"
        old.write_text(
            "[1,0]<stderr>:Angular cache fallback rank=0 block=4 block to direct requested_bytes=1470209448 "
            "available_bytes=687028933\n"
            "Angular cache fallback rank=0 block=4 column map to lookup requested_bytes=724057564 "
            "available_bytes=687028933\n"
        )
        self.assertEqual(analyze.memory_report([old])["stage_counts"], {"fallback": 2})
        new = self.root / "new.log"
        new.write_text(
            "memory stage=density rank=1 epoch=2 block=4 mode=direct mapped=T table_B=67108865 optional_B=16 "
            "pressure_room_B=unknown available_B=16 budget_B=67108881 block_density_B=32\n"
            "Angular cache fallback rank=1 block=4 block to direct requested_bytes=32 available_bytes=16\n"
            "Angular cache fallback rank=0 block=4 column map allocation failed, using lookup "
            "requested_bytes=16 available_bytes=16\n"
            "memory stage=density rank=0 epoch=2 block=4 mode=direct mapped=F available_B=16\n"
            "Angular cache fallback rank=0 block=0 group table to on-demand replay requested_bytes=120 available_bytes=0\n"
            "memory stage=density rank=0 epoch=3 block=0 mode=replay mapped=F table_B=0 optional_B=0 source=rank_limit\n"
        )
        report = analyze.memory_report([old, new])
        first, replay, second = report["cache_by_block"]
        self.assertEqual(first["fallbacks"], {"direct": 1, "lookup": 1})
        self.assertEqual(first["causes"], {"over_budget": 2})
        self.assertEqual(first["scans"], {})
        self.assertIsNone(first["max_table_B"])
        self.assertEqual(first["min_available_B"], 687028933)
        self.assertEqual(replay["fallbacks"], {"replay": 1})
        self.assertEqual(replay["scans"], {"replay": 1})
        self.assertEqual(replay["min_available_B"], 0)
        self.assertEqual(second["max_table_B"], 67108865)
        self.assertEqual(second["scans"], {"mapped": 1, "lookup": 1})
        self.assertEqual(second["causes"], {"allocation_failed": 1, "over_budget": 1})
        self.assertEqual(report["shortfall_event_indices"], [])
        old.write_text("Angular cache fallback rank=0 block=4 block to direct requested_bytes=1\n")
        with self.assertRaises(analyze.ProfileError):
            analyze.memory_report([old])

    def test_freeze_boundary_and_tail_replay(self) -> None:
        path = self.root / "generation.rank001.csv"
        events = [
            ("sort_pool_batch", 34, 4), ("pair_generation_and_buffering", -1, 19),
            ("sort_pool_batch", 34, 3), ("sort_pool_retained", 34, 7),
            ("sort_pool_peak_bytes", -1, 399), ("sort_run_bytes", -1, 284),
            ("sort_and_output", 33, 5), ("sort_merge_bytes", 34, 0),
            ("sort_and_output", 34, 14), ("write_angular_block", -1, -1),
        ]
        rows = [dict(stage=s, block=3, channel=c, records=n, storage="pool", wall_seconds=0) for s, c, n in events]
        write_csv(path, analyze.GENERATION_HEADER, rows)
        log = self.root / "budget.log"
        log.write_text("memory stage=sort rank=1 block=3 applied_B=399\n")
        report = analyze.analyze([path], None, None, None, None, [log])
        block, = report["generation"]["sort_resources"]["pool_blocks"]
        self.assertEqual((block["traversal_B"], block["seal_B"], block["temporary_write_B"]), (152, 132, 284))
        self.assertEqual(block["retained_payload_B"], 140)
        self.assertEqual(block["ideal_copy_deficit_B"], 1)
        self.assertEqual(block["ideal_pack_deficit_B"], 201)
        write_csv(path, analyze.GENERATION_HEADER, rows[:3])
        partial, = analyze.generation_report([path])["sort_resources"]["pool_blocks"]
        self.assertFalse(partial["complete"])
        self.assertNotIn("temporary_write_B", partial)
        rows[5]["records"] = 283
        write_csv(path, analyze.GENERATION_HEADER, rows)
        with self.assertRaises(analyze.ProfileError):
            analyze.generation_report([path])

    def test_window_writes_and_copied_prefix(self) -> None:
        path = self.root / "generation.rank000.csv"
        for generated in (0, 12):
            with self.subTest(generated=generated):
                stages = [
                    ("pair_generation_and_buffering", generated),
                    ("window_prefix_copy", 6),
                    ("window_block_finalize", 3),
                    ("window_peak_bytes", 512),
                    ("sort_formal_sparse_bytes", 64),
                    ("sort_formal_directory_bytes", 48),
                    ("sort_formal_payload_bytes", 72),
                    ("directory_and_publish", 3),
                ]
                if generated:
                    stages.append(("window_sort_and_write", generated))
                write_csv(path, analyze.GENERATION_HEADER, [
                    dict(stage=name, channel=-1, block=1, wall_seconds=0, records=count, storage="window")
                    for name, count in stages
                ])
                report = analyze.generation_report([path])
                self.assertEqual(report["sort_resources"]["max_single_observation"]["window_peak_bytes"], 512)
                self.assertEqual(report["breakdown"]["readback"]["status"], "present")
                self.assertEqual(report["breakdown"]["grouping_and_final_write"]["status"], "present")
                self.assertTrue(all(name.startswith("pair_loop_") for name in report["missing_stages"]))

    def test_merge_direct_without_materialization(self) -> None:
        path = self.root / "generation.rank000.csv"
        write_csv(path, analyze.GENERATION_HEADER, [
            dict(stage=name, channel=31, block=1, wall_seconds=elapsed, records=count, storage=source)
            for name, elapsed, count, source in (
                ("sort_merge_bytes", 0, 0, "per_direction"),
                ("sort_merge_workspace_bytes", 0, 1234, "allocated"),
                ("sort_merge_direct", 1.5, 300000, "disk"),
                ("sort_scratch_readback", 1.5, 300000, "disk"),
            )
        ])
        report = analyze.generation_report([path])
        grouping = report["breakdown"]["grouping_and_final_write"]
        self.assertEqual(grouping["merge_passes_across_channels"], 0)
        self.assertEqual(grouping["direct_merge_channels"], 1)
        self.assertEqual(grouping["direct_merge_records"], 300000)
        self.assertEqual(grouping["direct_merge_seconds"], 1.5)
        self.assertEqual(report["sort_resources"]["merge_bytes_each_direction"], 0)

    def test_byte_bounds_are_not_summed_as_peaks(self) -> None:
        path = self.root / "generation.rank002.csv"
        write_csv(path, analyze.GENERATION_HEADER, [
            dict(stage=name, channel=-1, block=block, wall_seconds=0, records=count, storage=source)
            for name, block, count, source in (
                ("sort_live_bytes", 1, 100, "capacity"), ("sort_live_bytes", 2, 80, "capacity"),
                ("sort_merge_bytes", 1, 250, "per_direction"), ("sort_merge_bytes", 1, 250, "per_direction"),
                ("sort_growth_stop", 2, 20, "pressure"),
            )
        ])
        data = analyze.generation_report([path])["sort_resources"]
        self.assertEqual(data["max_single_observation"]["sort_live_bytes"], 100)
        self.assertEqual(data["merge_bytes_each_direction"], 500)
        self.assertIsNone(data["run_bytes"])
        self.assertEqual(data["growth_stops"], {"pressure": 1})
        self.assertEqual(data["rows"][0]["rank"], 2)

    def test_generation_detailed_and_coarse_categories(self) -> None:
        timings = self.root / "timings.csv"
        write_csv(timings, analyze.GENERATION_HEADER, [
            {"stage": "pair_generation_and_buffering", "block": 1, "channel": -1, "wall_seconds": 10.0,
             "records": 100, "storage": "memory_or_spill"},
            {"stage": "pair_loop_one_electron_kernel", "block": 1, "channel": -1, "wall_seconds": 3.0,
             "records": 10, "storage": "detail"},
            {"stage": "pair_loop_two_electron_kernel", "block": 1, "channel": -1, "wall_seconds": 5.0,
             "records": 80, "storage": "detail"},
            {"stage": "pair_loop_reuse_cache", "block": 1, "channel": -1, "wall_seconds": 0.75,
             "records": 10, "storage": "detail"},
            {"stage": "pair_loop_staging", "block": 1, "channel": -1, "wall_seconds": 1.0,
             "records": 90, "storage": "detail"},
            {"stage": "sparsity_scratch_readback", "block": 1, "channel": -1, "wall_seconds": 0.5,
             "records": 20, "storage": "disk"},
            {"stage": "sparsity_final_write", "block": 1, "channel": -1, "wall_seconds": 0.25,
             "records": 20, "storage": "disk"},
            {"stage": "sort_heap_order", "block": 1, "channel": 31, "wall_seconds": 0.2,
             "records": 10, "storage": "memory"},
            {"stage": "sort_group_and_write", "block": 1, "channel": 31, "wall_seconds": 0.3,
             "records": 10, "storage": "memory"},
        ])
        report = analyze.generation_report([timings])
        pairs = report["breakdown"]["pair_filtering_and_kernels_and_staging"]
        self.assertEqual(pairs["outer_total_seconds"], 10.0)
        self.assertEqual(pairs["one_electron_kernel_seconds"], 3.0)
        self.assertEqual(pairs["two_electron_kernel_seconds"], 5.0)
        self.assertEqual(pairs["staging_seconds"], 1.0)
        self.assertEqual(pairs["filter_and_control_residual_seconds"], 0.25)
        self.assertEqual(pairs["reuse_cache_seconds"], 0.75)
        self.assertEqual(pairs["status"], "detailed")
        self.assertEqual(report["breakdown"]["readback"]["status"], "present")
        self.assertEqual(report["breakdown"]["directory_and_publish"]["status"], "not_applicable")
        self.assertEqual(report["breakdown"]["grouping_and_final_write"]["status"], "present")
        self.assertEqual(report["missing_stages"], [])
        self.assertEqual(report["stage_totals"]["sort_group_and_write"]["storage"], ["memory"])

        # MPI directory/publish and rank-aware storage.
        rank0 = self.root / "run.rank000.csv"
        rank1 = self.root / "run.rank001.csv"
        rows = [
            {"stage": "sort_and_output", "block": 1, "channel": 31, "wall_seconds": 1.0,
             "records": 5, "storage": "disk"},
            {"stage": "directory_and_publish", "block": 0, "channel": -1, "wall_seconds": 2.0,
             "records": 4, "storage": "disk"},
        ]
        write_csv(rank0, analyze.GENERATION_HEADER, rows)
        write_csv(rank1, analyze.GENERATION_HEADER, rows)
        mpi = analyze.generation_report([rank0, rank1])
        self.assertEqual(mpi["ranks"], [0, 1])
        self.assertEqual(mpi["breakdown"]["directory_and_publish"]["status"], "present")
        self.assertEqual(mpi["breakdown"]["directory_and_publish"]["seconds"], 4.0)
        self.assertIn("sort_scratch_readback", mpi["missing_stages"])

    def test_serial_solver_profile_categories_and_io_bytes(self) -> None:
        profile = self.root / "solver.csv"
        write_csv(profile, analyze.SOLVER_PROFILE_HEADER, [
            {"stage": "sparse_structure_read", "block": 1, "orbital": 0, "channel": 30,
             "wall_seconds": 0.5, "records": 20, "bytes": 80, "source": "matrix"},
            {"stage": "matrix_payload_read", "block": 1, "orbital": 0, "channel": 31,
             "wall_seconds": 1.5, "records": 10, "bytes": 160, "source": "matrix"},
            {"stage": "matrix_decode", "block": 1, "orbital": 0, "channel": 31,
             "wall_seconds": 0.1, "records": 3, "bytes": 0, "source": "matrix"},
            {"stage": "matrix_accumulation", "block": 1, "orbital": 0, "channel": 31,
             "wall_seconds": 0.4, "records": 10, "bytes": 0, "source": "matrix"},
            {"stage": "matrix_radial_integral", "block": 1, "orbital": 0, "channel": 31,
             "wall_seconds": 0.2, "records": 3, "bytes": 0, "source": "matrix"},
            {"stage": "density_evaluation", "block": 0, "orbital": 1, "channel": 0,
             "wall_seconds": 0.8, "records": 0, "bytes": 0, "source": "potential"},
            {"stage": "potential_coefficients", "block": 0, "orbital": 1, "channel": 0,
             "wall_seconds": 2.0, "records": 0, "bytes": 0, "source": "orbital"},
            {"stage": "contraction", "block": 0, "orbital": 1, "channel": 0,
             "wall_seconds": 1.2, "records": 30, "bytes": 0, "source": "potential"},
            {"stage": "potential_payload_read", "block": 0, "orbital": 1, "channel": 0,
             "wall_seconds": 0.6, "records": 30, "bytes": 480, "source": "potential"},
            {"stage": "skipped_block_read", "block": 2, "orbital": 0, "channel": 0,
             "wall_seconds": 0.1, "records": 3, "bytes": 48, "source": "matrix"},
            {"stage": "potential_skipped", "block": 0, "orbital": 1, "channel": 0,
             "wall_seconds": 0.05, "records": 4, "bytes": 64, "source": "potential"},
            {"stage": "lagrange_multipliers", "block": 0, "orbital": 0, "channel": 0,
             "wall_seconds": 0.7, "records": 0, "bytes": 0, "source": "iteration"},
            {"stage": "radial_direct_potential", "block": 0, "orbital": 1, "channel": 0,
             "wall_seconds": 0.3, "records": 0, "bytes": 0, "source": "orbital"},
            {"stage": "radial_exchange_potential", "block": 0, "orbital": 1, "channel": 0,
             "wall_seconds": 0.4, "records": 0, "bytes": 0, "source": "orbital"},
            {"stage": "potential_constraints", "block": 0, "orbital": 1, "channel": 0,
             "wall_seconds": 0.1, "records": 0, "bytes": 0, "source": "orbital"},
        ])
        report = analyze.solver_profile_report([profile])
        categories = report["categories"]
        self.assertEqual(categories["directory"]["status"], "included_in_sparse_structure")
        self.assertEqual(categories["wait"]["status"], "not_applicable")
        self.assertEqual(categories["sparse_structure"]["seconds"], 0.5)
        self.assertEqual(categories["sparse_structure"]["bytes"], 80)
        self.assertAlmostEqual(categories["payload"]["seconds"], 2.1)
        self.assertEqual(categories["payload"]["bytes"], 640)
        self.assertEqual(categories["decode"]["seconds"], 0.1)
        self.assertAlmostEqual(categories["matrix_accumulation"]["seconds"], 0.6)
        self.assertEqual(categories["density_evaluation"]["seconds"], 0.8)
        self.assertEqual(categories["contraction"]["seconds"], 1.2)
        self.assertAlmostEqual(categories["potential"]["seconds"], 2.8)
        self.assertEqual(categories["multipliers"]["seconds"], 0.7)
        self.assertEqual(report["io"]["effective_bytes"], 720)
        self.assertEqual(report["io"]["skipped_bytes"], 112)
        self.assertEqual(report["io"]["skipped_block_contributions"], 3)
        self.assertEqual(report["io"]["skipped_groups"], 4)
        self.assertEqual(report["missing_categories"], [])

    def test_serial_preload_counts_input_once(self) -> None:
        profile = self.root / "resident.csv"
        write_csv(profile, analyze.SOLVER_PROFILE_HEADER, [
            {"stage": stage, "block": 0, "orbital": 0, "channel": 0, "wall_seconds": 0.1,
             "records": 6, "bytes": size, "source": "input"}
            for stage, size in (("angular_preload", 320), ("sparse_structure_read", 0),
                                ("matrix_payload_read", 0), ("potential_payload_read", 0))
        ])
        report = analyze.solver_profile_report([profile])
        self.assertEqual(report["categories"]["angular_preload"]["bytes"], 320)
        self.assertEqual(report["io"]["effective_bytes"], 320)

    def test_mpi_solver_trace_channels_details_and_categories(self) -> None:
        trace_path = self.root / "case.rank000.spin-angular.io.csv"
        header = [
            "phase", "source", "epoch", "rank", "orbital", "block", "channel", "sparse_blocks",
            "groups_read", "groups_skipped", "contributions", "skipped_contributions", "bytes_read",
            "bytes_skipped", "max_group", "wall_seconds", "structure_bytes", "table_bytes",
            "solver_bytes", "peak_estimate_bytes", "reason",
        ]
        base = {name: 0 for name in header}
        base.update(phase="stage", source="", epoch=1, rank=0, orbital=0, block=1, channel=0,
                    reason="")
        rows = []
        def add(**values: object) -> None:
            row = dict(base)
            row.update(values)
            rows.append(row)
        add(phase="channel", source="matrix", channel=31, groups_read=2, groups_skipped=1,
            contributions=10, skipped_contributions=3, bytes_read=256, bytes_skipped=48,
            max_group=7, wall_seconds=1.5, reason="batch_records=65536 payload_reads=2")
        add(phase="channel", source="contraction", channel=31, groups_read=2, groups_skipped=1,
            contributions=10, skipped_contributions=3, bytes_read=256, bytes_skipped=48,
            max_group=7, wall_seconds=0.8, reason="batch_records=65536 payload_reads=1")
        add(phase="sparse", source="matrix", channel=30, contributions=20, bytes_read=80,
            wall_seconds=0.5)
        for phase, source, wall in (
            ("directory", "matrix_detail", 0.1), ("decode", "matrix_detail", 0.05),
            ("payload", "matrix_detail", 0.9), ("accumulate", "matrix_detail", 0.4),
            ("radial_integral", "matrix_detail", 0.2),
            ("directory", "contraction_detail", 0.2), ("decode", "contraction_detail", 0.1),
            ("payload", "contraction_detail", 0.5), ("accumulate", "contraction_detail", 0.3),
        ):
            add(phase=phase, source=source, wall_seconds=wall)
        for phase, wall in (
            ("matrix_assembly", 2.0), ("potential_coefficients", 1.5),
            ("radial_potential", 0.5), ("multiplier_radial", 0.6),
            ("matrix_barrier", 0.2), ("matrix_reduction", 0.3),
            ("contraction_scan", 1.3),
        ):
            add(phase=phase, wall_seconds=wall)
        write_csv(trace_path, header, rows)
        report = analyze.trace_report([trace_path])
        self.assertEqual(report["ranks"], [0])
        channel = report["channel_io"]["matrix"]
        self.assertEqual(channel["bytes_read"], 256)
        self.assertEqual(report["categories"]["directory"]["bytes_read"], 192)
        self.assertEqual(channel["bytes_skipped"], 48)
        self.assertEqual(channel["payload_reads"], 2)
        categories = report["categories"]
        self.assertEqual(categories["directory"]["status"], "present")
        self.assertAlmostEqual(categories["directory"]["seconds"], 0.3)
        self.assertEqual(categories["sparse_structure"]["status"], "present")
        self.assertEqual(categories["sparse_structure"]["bytes"], 80)
        self.assertEqual(categories["sparse_structure"]["seconds"], 0.5)
        self.assertAlmostEqual(categories["payload"]["seconds"], 1.4)
        self.assertEqual(categories["payload"]["bytes_read"], 320)
        self.assertEqual(categories["payload"]["application_payload_reads"], 3)
        self.assertAlmostEqual(categories["decode"]["seconds"], 0.15)
        self.assertEqual(categories["matrix_accumulation"]["seconds"], 0.4)
        self.assertEqual(categories["density_evaluation"]["status"], "present_combined_with_contraction")
        self.assertEqual(categories["contraction"]["seconds"], 0.3)
        self.assertEqual(categories["potential"]["status"], "present")
        self.assertEqual(categories["multipliers"]["seconds"], 0.6)
        self.assertEqual(categories["wait"]["seconds"], 0.2)
        self.assertEqual(categories["reduction"]["seconds"], 0.3)
        self.assertEqual(report["missing_categories"], [])

    def test_missing_process_io_and_output_collision(self) -> None:
        samples = self.root / "samples.jsonl"
        original = json.dumps({"processes": [{"pid": 1, "starttime_ticks": 1, "io": {"error": "denied"}}]}) + "\n"
        samples.write_text(original)
        report = analyze.io_sample_report([samples], None)["files"][0]
        self.assertIsNone(report["process_counters_all"]["rchar"])
        with redirect_stderr(io.StringIO()), self.assertRaises(SystemExit) as exc:
            analyze.main(["--samples", str(samples), "--json", str(samples)])
        self.assertEqual(exc.exception.code, 2)
        self.assertEqual(samples.read_text(), original)

    def test_io_samples_process_device_page_cache_and_pressure(self) -> None:
        samples = self.root / "samples.jsonl"
        def snapshot(elapsed: float, counters: dict[str, int], cached: int, dirty: int,
                     writeback: int, disk_values: tuple[int, ...], psi_some: int, psi_full: int) -> dict:
            io_text = "".join(f"{name}: {value}\n" for name, value in counters.items())
            disk = (
                f"8 1 sda {' '.join(map(str, disk_values))}\n"
                "259 0 nvme0n1 0 0 0 0 0 0 0 0 0 0 0\n"
            )
            meminfo = (
                f"MemAvailable: 500 kB\nCached: {cached} kB\nDirty: {dirty} kB\n"
                f"Writeback: {writeback} kB\n"
            )
            pressure = f"some avg10=0.00 total={psi_some}\nfull avg10=0.00 total={psi_full}\n"
            return {
                "utc": f"2026-12-17T00:00:0{int(elapsed)}Z",
                "elapsed_seconds": elapsed,
                "processes": [
                    {
                        "pid": 100, "starttime_ticks": 50,
                        "environment": {"rank": "0"},
                        "io": {"text": io_text},
                    },
                    {
                        "pid": 101, "starttime_ticks": 51,
                        "environment": {"rank": "1"},
                        "io": {"text": io_text},
                    },
                ],
                "system": {
                    "meminfo": {"text": meminfo},
                    "diskstats": {"text": disk},
                    "pressure/io": {"text": pressure},
                },
            }
        first_counters = {
            "rchar": 1000, "wchar": 2000, "syscr": 10, "syscw": 20,
            "read_bytes": 300, "write_bytes": 400, "cancelled_write_bytes": 5,
        }
        second_counters = {
            "rchar": 1100, "wchar": 2200, "syscr": 12, "syscw": 23,
            "read_bytes": 350, "write_bytes": 450, "cancelled_write_bytes": 7,
        }
        disk_first = (10, 0, 200, 5, 20, 0, 400, 10, 0, 300, 600)
        disk_second = (12, 0, 210, 8, 23, 0, 450, 14, 0, 310, 650)
        lines = [
            json.dumps(snapshot(1.0, first_counters, 1000, 10, 2, disk_first, 100, 20)),
            json.dumps(snapshot(3.0, second_counters, 1200, 5, 1, disk_second, 400, 60)),
        ]
        samples.write_text("\n".join(lines) + "\n", encoding="utf-8")
        report = analyze.io_sample_report([samples], "8:1")
        entry = report["files"][0]
        self.assertEqual(entry["snapshots"], 2)
        self.assertAlmostEqual(entry["interval_seconds"], 2.0)
        self.assertEqual(entry["processes_observed"], 2)
        self.assertEqual(entry["complete_processes"], 2)
        self.assertEqual(entry["process_counters_complete"]["rchar"], 200)
        self.assertEqual(entry["process_counters_complete"]["wchar"], 400)
        self.assertEqual(entry["process_counters_complete"]["syscr"], 4)
        self.assertEqual(entry["process_counters_complete"]["syscw"], 6)
        self.assertEqual(entry["process_counters_complete"]["cancelled_write_bytes"], 4)
        device = entry["device"]
        self.assertEqual(device["status"], "present")
        self.assertEqual(device["read_bytes"], 10 * 512)
        self.assertEqual(device["write_bytes"], 50 * 512)
        self.assertEqual(device["read_requests"], 2)
        self.assertEqual(device["write_requests"], 3)
        self.assertEqual(device["io_ms"], 10)
        self.assertEqual(device["mean_queue_depth"], 5.0)
        cache = entry["page_cache_kib"]
        self.assertEqual(cache["Cached"], {"first": 1000, "last": 1200, "min": 1000, "max": 1200})
        self.assertEqual(cache["Dirty"]["max"], 10)
        self.assertEqual(cache["Writeback"]["min"], 1)
        self.assertEqual(entry["pressure_io"]["some"]["delta_us"], 300)
        self.assertEqual(entry["pressure_io"]["full"]["delta_us"], 40)
        missing = analyze.io_sample_report([samples], "9:9")["files"][0]["device"]
        self.assertEqual(missing["status"], "missing")

    def test_cli_report_and_rejections(self) -> None:
        timings = self.root / "timings.csv"
        write_csv(timings, analyze.GENERATION_HEADER, [
            {"stage": "pair_generation_and_buffering", "block": 1, "channel": -1,
             "wall_seconds": 1.0, "records": 10, "storage": "memory"},
        ])
        output = self.root / "report.json"
        with redirect_stdout(io.StringIO()) as captured:
            code = analyze.main(["--generation", str(timings), "--json", str(output)])
        self.assertEqual(code, 0)
        self.assertEqual(json.loads(output.read_text())["generation"]["ranks"], [0])
        self.assertEqual(json.loads(captured.getvalue())["generation"]["row_count"], 1)
        bad = self.root / "bad.csv"
        write_csv(bad, analyze.GENERATION_HEADER, [
            {"stage": "pair_generation_and_buffering", "block": 1, "channel": -1,
             "wall_seconds": -1.0, "records": 0, "storage": "memory"},
        ])
        with self.assertRaises(analyze.ProfileError):
            analyze.generation_report([bad])
        malformed = self.root / "malformed.jsonl"
        malformed.write_text("{not json}\n", encoding="utf-8")
        with self.assertRaises(analyze.ProfileError):
            analyze.io_sample_report([malformed], None)
        with redirect_stderr(io.StringIO()), self.assertRaises(SystemExit) as raised:
            analyze.main(["--generation", str(timings), "--device", "sda"])
        self.assertEqual(raised.exception.code, 2)


if __name__ == "__main__":
    unittest.main()
