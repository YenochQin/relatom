#!/usr/bin/env python3
"""Capture a replayable angular-coefficient baseline manifest without running calculations.

The JSON specification fixes the build, inputs, settings and three separate
protocol records (serial MC2, MPI one rank and MPI multiple ranks). See
docs/implemented/design-0038-angular-baseline-and-timing.md for the schema.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import math
import os
import platform
import shutil
import stat
import subprocess
import sys
import tomllib

from datetime import datetime, timezone
from pathlib import Path
from typing import Any

import spin_angular_compare as angular

MODES = ("serial_mc2", "mpi_single_rank", "mpi_multi_rank")
REQUIRED_SETTINGS = (
    "nuclear_model", "zero_order_cutoff", "orbital_order", "asf", "weights",
    "threshold", "damping", "threads", "binding", "filesystem", "cache_state",
)
REQUIRED_INPUTS = ("descriptor", "header", "initial_wavefunction")
OPTIONAL_INPUTS = ("csf_text", "nucleus")
THREAD_VARIABLES = (
    "OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS",
    "BLIS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "NUMEXPR_NUM_THREADS",
)
CMAKE_KEYS = (
    "CMAKE_BUILD_TYPE", "CMAKE_Fortran_COMPILER", "CMAKE_Fortran_COMPILER_ID",
    "CMAKE_Fortran_COMPILER_VERSION", "CMAKE_Fortran_FLAGS", "CMAKE_Fortran_FLAGS_RELEASE",
    "CMAKE_Fortran_FLAGS_DEBUG", "CMAKE_C_COMPILER", "CMAKE_C_FLAGS",
    "BLA_VENDOR", "BLAS_LIBRARIES", "BLAS_LINKER_FLAGS", "LAPACK_LIBRARIES",
    "LAPACK_LINKER_FLAGS", "MPI_Fortran_COMPILER", "MPIEXEC_EXECUTABLE",
    "MPI_Fortran_LIBRARIES", "GRASP_ENABLE_MPI", "GRASP_BUILD_SERIAL_APPS", "GRASP_ANGULAR_BATCH", "GRASP_ANGULAR_SEGMENT",
    "GRASP_OPENMPI_OSC_SM",
)


class BaselineError(ValueError):
    """Invalid specification or missing baseline evidence."""


def require(condition: bool, message: str) -> None:
    if not condition:
        raise BaselineError(message)


def sha256_file(path: Path) -> str:
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def file_identity(path: Path) -> dict[str, Any]:
    resolved = path.resolve()
    require(resolved.is_file(), f"not a regular file: {path}")
    return {
        "path": str(resolved),
        "bytes": resolved.stat().st_size,
        "sha256": sha256_file(resolved),
        "mode": oct(stat.S_IMODE(resolved.stat().st_mode)),
    }


def run_text(command: list[str], cwd: Path | None = None, timeout: float = 30.0) -> dict[str, Any]:
    try:
        result = subprocess.run(
            command, cwd=cwd, text=True, capture_output=True, timeout=timeout, check=False
        )
    except (OSError, subprocess.TimeoutExpired) as error:
        return {"command": command, "status": "unavailable", "error": str(error)}
    return {
        "command": command,
        "returncode": result.returncode,
        "stdout": result.stdout.strip(),
        "stderr": result.stderr.strip(),
    }


def git_metadata(repository: Path, output: Path) -> dict[str, Any]:
    require(repository.is_dir(), f"source_repo is not a directory: {repository}")

    def git(arguments: list[str]) -> subprocess.CompletedProcess[str]:
        result = subprocess.run(
            ["git", "-C", str(repository), *arguments], text=True, capture_output=True, check=False
        )
        require(result.returncode == 0, f"git {' '.join(arguments)} failed: {result.stderr.strip()}")
        return result

    head = git(["rev-parse", "HEAD"]).stdout.strip()
    branch = git(["rev-parse", "--abbrev-ref", "HEAD"]).stdout.strip()
    status = git(["status", "--porcelain=v1", "--untracked-files=all"]).stdout
    diff = subprocess.run(
        ["git", "-C", str(repository), "diff", "HEAD", "--binary"],
        capture_output=True, check=True,
    ).stdout
    patch = output / "working_tree.patch"
    untracked = git(["ls-files", "--others", "--exclude-standard", "-z"]).stdout.split("\0")
    patch.write_bytes(diff)
    untracked_records = []
    for name in sorted(item for item in untracked if item):
        path = repository / name
        if path.is_symlink():
            raise BaselineError(f"untracked symlink cannot be archived safely: {name}")
        if path.is_file():
            size = path.stat().st_size
            record: dict[str, Any] = {"path": name, "bytes": size}
            if path.name.endswith(".f90.in") or path.suffix.lower() in {".f", ".f90", ".inc", ".c", ".h", ".rs", ".py", ".cmake", ".sh", ".md"} or (
                path.name in {"CMakeLists.txt", "Cargo.toml", "Cargo.lock"}
            ):
                destination = output / "untracked" / name
                destination.parent.mkdir(parents=True, exist_ok=True)
                shutil.copy2(path, destination)
                record["archive_path"] = str(destination.relative_to(output))
                record["sha256"] = sha256_file(destination)
                require(record["sha256"] == sha256_file(path), f"source changed during capture: {name}")
            elif size <= 64 * 1024 * 1024:
                record["sha256"] = sha256_file(path)
            untracked_records.append(record)
        else:
            untracked_records.append({"path": name, "kind": "nonregular"})
    return {
        "repository": str(repository.resolve()),
        "commit": head,
        "branch": branch,
        "dirty": bool(status.strip()),
        "status_lines": status.splitlines(),
        "working_tree_patch": {"path": "working_tree.patch", "bytes": len(diff), "sha256": sha256_file(patch)},
        "untracked": untracked_records,
    }


def parse_cmake_cache(path: Path) -> dict[str, str]:
    values: dict[str, str] = {}
    for line in path.read_text(encoding="utf-8").splitlines():
        if not line or line.startswith(("#", "//")) or "=" not in line:
            continue
        key, value = line.split("=", 1)
        key = key.split(":", 1)[0]
        if key in CMAKE_KEYS:
            values[key] = value
    return values


def build_metadata(build_dir: Path, target: str, binary: Path) -> dict[str, Any]:
    cache = build_dir / "CMakeCache.txt"
    require(cache.is_file(), f"missing CMakeCache.txt in {build_dir}")
    commands_path = build_dir / "compile_commands.json"
    require(commands_path.is_file(), f"missing compile_commands.json in {build_dir}")
    commands = json.loads(commands_path.read_text(encoding="utf-8"))
    selected = []
    marker = f"/apps/{target}/"
    target_dir = f"CMakeFiles/{target}.dir"
    for entry in commands:
        source = str(entry.get("file", ""))
        output_name = str(entry.get("output", ""))
        command = str(entry.get("command", ""))
        if marker in source or target_dir in output_name or target_dir in command:
            selected.append({
                "directory": entry.get("directory"),
                "file": entry.get("file"),
                "output": entry.get("output"),
                "command": entry.get("command"),
            })
    require(bool(selected), f"compile_commands.json has no entries for target {target}")
    link_candidates = sorted(
        build_dir.glob(f"src/apps/{target}/CMakeFiles/{target}.dir/link.txt")
    )
    require(bool(link_candidates), f"missing link.txt for target {target}")
    links = [
        {"path": str(path.resolve()), "command": path.read_text(encoding="utf-8").strip()}
        for path in link_candidates
    ]
    cached = parse_cmake_cache(cache)
    compiler = cached.get("CMAKE_Fortran_COMPILER", "")
    mpi_compiler = cached.get("MPI_Fortran_COMPILER", "")
    launcher = cached.get("MPIEXEC_EXECUTABLE", "")
    return {
        "build_dir": str(build_dir.resolve()),
        "cmake_cache": {"path": str(cache.resolve()), "sha256": sha256_file(cache), "values": cached},
        "compile_commands": {
            "path": str(commands_path.resolve()),
            "sha256": sha256_file(commands_path),
            "entries": selected,
        },
        "link_commands": links,
        "toolchains": {
            "fortran_compiler_version": run_text([compiler, "--version"]) if compiler else None,
            "mpi_fortran_version": run_text([mpi_compiler, "--version"]) if mpi_compiler else None,
            "mpi_launcher_version": run_text([launcher, "--version"]) if launcher else None,
        },
        "binary": file_identity(binary),
        "dependencies": linked_libraries(binary),
    }


def linked_libraries(binary: Path) -> dict[str, Any]:
    shutil_which = shutil.which("ldd")
    if shutil_which is None:
        return {"status": "unavailable", "entries": []}
    result = subprocess.run([shutil_which, str(binary)], text=True, capture_output=True, check=False)
    entries = []
    for line in result.stdout.splitlines():
        fields = line.strip().split()
        if not fields:
            continue
        name = fields[0]
        target = None
        if "=>" in fields:
            position = fields.index("=>")
            if position + 1 < len(fields) and fields[position + 1].startswith("/"):
                target = fields[position + 1]
        elif name.startswith("/"):
            target = name
        if target is None:
            entries.append({"name": name, "path": None})
            continue
        path = Path(target)
        record: dict[str, Any] = {"name": name, "path": str(path.resolve())}
        if path.is_file():
            record["sha256"] = sha256_file(path)
        entries.append(record)
    return {
        "status": "ok" if result.returncode == 0 else "error",
        "returncode": result.returncode,
        "entries": entries,
        "stderr": result.stderr.strip(),
    }


def validate_settings(settings: Any) -> dict[str, Any]:
    require(isinstance(settings, dict), "settings must be an object")
    missing = [key for key in REQUIRED_SETTINGS if key not in settings]
    require(not missing, f"missing baseline settings: {missing}")
    for key in ("nuclear_model", "orbital_order", "asf", "weights", "binding", "filesystem"):
        value = settings[key]
        require(value not in (None, "", [], {}), f"settings.{key} must be non-empty")
    cutoff = settings["threshold"]
    require(
        isinstance(cutoff, (int, float)) and not isinstance(cutoff, bool)
        and math.isfinite(float(cutoff)) and float(cutoff) >= 0,
        "settings.threshold must be finite and nonnegative",
    )
    require(settings["cache_state"] in ("cold", "warm"), "settings.cache_state must be cold or warm")
    require(isinstance(settings["threads"], dict) and settings["threads"], "settings.threads must be an object")
    for name, value in settings["threads"].items():
        require(isinstance(name, str) and name, "thread variable names must be strings")
        require(value is not None and str(value) != "", f"settings.threads.{name} is empty")
    return settings


def copy_inputs(inputs: Any, output: Path) -> dict[str, Any]:
    require(isinstance(inputs, dict), "inputs must be an object")
    missing = [key for key in REQUIRED_INPUTS if key not in inputs]
    require(not missing, f"missing baseline inputs: {missing}")
    unknown = [key for key in inputs if key not in REQUIRED_INPUTS + OPTIONAL_INPUTS]
    require(not unknown, f"unknown input keys: {unknown}")
    directory = output / "inputs"
    directory.mkdir()
    captured: dict[str, Any] = {}
    for key in REQUIRED_INPUTS + OPTIONAL_INPUTS:
        if key not in inputs:
            continue
        source = Path(inputs[key])
        identity = file_identity(source)
        destination = directory / source.name
        require(not destination.exists(), f"input basename collision: {source.name}")
        shutil.copyfile(source, destination)
        identity["archive_path"] = str(destination.relative_to(output))
        identity["copy_sha256"] = sha256_file(destination)
        require(identity["copy_sha256"] == identity["sha256"], f"copy mismatch: {source}")
        captured[key] = identity
    return captured


def protocol_files(value: Any, mode: str) -> list[tuple[Path, Path]]:
    require(value not in (None, "", []), f"mode {mode}: protocol_samples are required")
    source_paths: list[tuple[Path, Path]] = []
    items = value if isinstance(value, list) else [value]
    for item in items:
        path = Path(item)
        if path.is_dir():
            if mode == "serial_mc2":
                files = sorted(
                    child for child in path.iterdir()
                    if child.is_file() and child.match("spin-angular.[0-9][0-9]")
                )
            else:
                files = sorted(
                    child for child in path.rglob("mpi_*.spin-angular-index") if child.is_file()
                )
            require(bool(files), f"mode {mode}: no protocol samples in {path}")
            for child in files:
                relative = child.relative_to(path)
                if mode == "serial_mc2":
                    relative = Path(child.name)
                source_paths.append((child, relative))
        elif path.is_file():
            source_paths.append((path, Path(path.name)))
        else:
            raise BaselineError(f"mode {mode}: missing protocol sample {path}")
    require(bool(source_paths), f"mode {mode}: protocol_samples are empty")
    for path, relative in source_paths:
        name = path.name
        if mode == "serial_mc2":
            require(
                path.match("spin-angular.[0-9][0-9]"),
                f"serial protocol sample is not an MC2 channel: {path}",
            )
        else:
            require(
                name.endswith(".spin-angular-index"),
                f"MPI protocol sample is not an indexed shard: {path}",
            )
    if mode == "serial_mc2":
        require(
            any(path.name == "spin-angular.30" for path, _ in source_paths),
            "serial protocol samples must include spin-angular.30",
        )
    return source_paths


def archive_protocols(value: Any, mode: str, output: Path) -> list[dict[str, Any]]:
    directory = output / "protocol" / mode
    directory.mkdir(parents=True)
    records = []
    for source, relative in protocol_files(value, mode):
        destination = directory / relative
        destination.parent.mkdir(parents=True, exist_ok=True)
        require(not destination.exists(), f"mode {mode}: duplicate protocol sample {relative}")
        shutil.copyfile(source, destination)
        identity = file_identity(source)
        identity["archive_path"] = str(destination.relative_to(output))
        identity["copy_sha256"] = sha256_file(destination)
        require(identity["copy_sha256"] == identity["sha256"], f"copy mismatch: {source}")
        records.append(identity)
    return records


def resolve_program(value: str, label: str) -> Path:
    candidate = Path(value)
    if candidate.is_file():
        return candidate.resolve()
    found = shutil.which(value)
    require(found is not None, f"{label} executable not found: {value}")
    return Path(found).resolve()


def host_metadata() -> dict[str, Any]:
    info: dict[str, Any] = {
        "platform": platform.platform(),
        "system": platform.system(),
        "release": platform.release(),
        "machine": platform.machine(),
        "python": platform.python_version(),
        "cpu_count": os.cpu_count(),
        "affinity": sorted(os.sched_getaffinity(0)) if hasattr(os, "sched_getaffinity") else None,
    }
    cpuinfo = Path("/proc/cpuinfo")
    if cpuinfo.is_file():
        for line in cpuinfo.read_text(encoding="utf-8", errors="replace").splitlines():
            key, _, value = line.partition(":")
            if key.strip() in ("model name", "microcode") and key.strip() not in info:
                info[key.strip()] = value.strip()
    memory_max = Path("/sys/fs/cgroup/memory.max")
    if memory_max.is_file():
        info["cgroup_memory_max"] = memory_max.read_text(encoding="utf-8").strip()
    thread_environment = {
        name: os.environ.get(name) for name in THREAD_VARIABLES if name in os.environ
    }
    info["thread_environment_observed"] = thread_environment
    return info


def run_filesystem(path: Path) -> dict[str, Any]:
    if not path.exists():
        return {"path": str(path.resolve()), "status": "missing"}
    result = run_text(["findmnt", "-n", "-o", "SOURCE,FSTYPE,OPTIONS", "-T", str(path)])
    record: dict[str, Any] = {"path": str(path.resolve())}
    if result.get("returncode") == 0 and result.get("stdout"):
        source, filesystem, options = (result["stdout"].split(None, 2) + ["", ""])[:3]
        record.update(source=source, fstype=filesystem, options=options)
    else:
        record["findmnt"] = result
    stats = os.statvfs(path)
    record["statvfs"] = {
        "block_size": stats.f_frsize,
        "blocks": stats.f_blocks,
        "free_blocks": stats.f_bfree,
        "available_blocks": stats.f_bavail,
    }
    return record


def capture(specification: Path, output: Path) -> dict[str, Any]:
    specification = specification.resolve()
    output = output.resolve()
    require(not output.exists(), f"output directory already exists: {output}")
    config = json.loads(specification.read_text(encoding="utf-8"))
    require(isinstance(config, dict), "specification must be a JSON object")
    for key in ("source_repo", "build_dir", "inputs", "settings", "modes"):
        require(key in config, f"missing specification field: {key}")
    modes = config["modes"]
    require(isinstance(modes, dict), "modes must be an object")
    missing_modes = [name for name in MODES if name not in modes]
    require(not missing_modes, f"missing baseline modes: {missing_modes}")
    extra_modes = [name for name in modes if name not in MODES]
    require(not extra_modes, f"unknown baseline modes: {extra_modes}")
    settings = validate_settings(config["settings"])
    output.mkdir(parents=True)
    try:
        repository = Path(config["source_repo"]).resolve()
        build_dir = Path(config["build_dir"]).resolve()
        source_metadata = git_metadata(repository, output)
        inputs = copy_inputs(config["inputs"], output)
        with (output / inputs["header"]["archive_path"]).open("rb") as stream:
            header = tomllib.load(stream)
        basis_id = inputs["descriptor"]["sha256"]
        require(header.get("csf_sha256") == basis_id, "header and descriptor identity mismatch")
        metadata = None
        mpi_cutoffs = None
        keyorb = config.get("keyorb", 215)
        require(type(keyorb) is int and keyorb >= 2, "keyorb must be an integer >= 2")
        mode_records: dict[str, Any] = {}
        identities: dict[str, dict[str, Any]] = {}
        for name in MODES:
            mode = modes[name]
            require(isinstance(mode, dict), f"mode {name} must be an object")
            require("binary" in mode, f"mode {name}: binary is required")
            binary = resolve_program(str(mode["binary"]), f"mode {name} binary")
            layout = mode.get("layout")
            if name == "serial_mc2":
                require(layout == "mc2", "serial_mc2.layout must be mc2")
                require(not mode.get("mpi_launcher"), "serial_mc2 must not use an MPI launcher")
                require(type(mode.get("ranks", 1)) is int and mode.get("ranks", 1) == 1, "serial_mc2 must be a single process")
                target = str(mode.get("target", "spin-angular"))
            else:
                require(layout == "indexed", f"{name}.layout must be indexed")
                require(mode.get("mpi_launcher"), f"{name}.mpi_launcher is required")
                ranks = mode.get("ranks")
                require(isinstance(ranks, int) and not isinstance(ranks, bool), f"{name}.ranks must be an integer")
                if name == "mpi_single_rank":
                    require(ranks == 1, "mpi_single_rank.ranks must be 1")
                else:
                    require(ranks > 1, "mpi_multi_rank.ranks must exceed 1")
                launcher = resolve_program(str(mode["mpi_launcher"]), f"{name} launcher")
                mode = dict(mode, mpi_launcher_identity=file_identity(launcher))
                target = str(mode.get("target", "spin-angular_mpi"))
            build = build_metadata(build_dir, target, binary)
            identities[name] = build["binary"]
            samples = archive_protocols(mode.get("protocol_samples"), name, output)
            directory = output / "protocol" / name
            dataset = angular.Dataset(directory)
            require(dataset.header.nprocs == mode.get("ranks", 1), f"{name}: rank count mismatch")
            require(len(dataset.paths) == len(samples), f"{name}: unexpected protocol files")
            require(dataset.header.basis_id == basis_id, f"{name}: descriptor identity mismatch")
            if metadata is None:
                metadata = dataset.metadata
            require(dataset.metadata == metadata, f"{name}: inconsistent protocol metadata")
            if dataset.cutoffs is not None:
                if mpi_cutoffs is None:
                    mpi_cutoffs = dataset.cutoffs
                require(dataset.cutoffs == mpi_cutoffs, f"{name}: inconsistent interaction cutoffs")
            require(dataset.header.nw < keyorb, f"{name}: invalid orbital radix")
            angular.inspect(dataset, keyorb)
            filesystem_path = mode.get("run_directory")
            mode_records[name] = {
                "layout": layout,
                "target": target,
                "ranks": mode.get("ranks", 1),
                "mpi_launcher": mode.get("mpi_launcher_identity"),
                "command": mode.get("command"),
                "stdin": mode.get("stdin"),
                "build": build,
                "protocol_samples": samples,
                "filesystem": run_filesystem(Path(filesystem_path)) if filesystem_path else None,
            }
        require(
            identities["serial_mc2"]["sha256"] != identities["mpi_single_rank"]["sha256"]
            and identities["serial_mc2"]["path"] != identities["mpi_single_rank"]["path"],
            "serial_mc2 and mpi_single_rank must use different executables",
        )
        manifest = {
            "capture_version": 2,
            "keyorb": keyorb,
            "created_utc": datetime.now(timezone.utc).isoformat(),
            "specification": file_identity(specification),
            "source": source_metadata,
            "settings": settings,
            "inputs": inputs,
            "host": host_metadata(),
            "modes": mode_records,
            "thread_environment_configured": settings["threads"],
        }
        manifest_path = output / "manifest.json"
        manifest_path.write_text(
            json.dumps(manifest, indent=2, ensure_ascii=False, allow_nan=False) + "\n",
            encoding="utf-8",
        )
        checksum_lines = []
        for path in sorted(item for item in output.rglob("*") if item.is_file()):
            checksum_lines.append(f"{sha256_file(path)}  {path.relative_to(output)}")
        (output / "SHA256SUMS").write_text("\n".join(checksum_lines) + "\n", encoding="utf-8")
        return manifest
    except Exception:
        shutil.rmtree(output, ignore_errors=True)
        raise


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--spec", type=Path, required=True, help="baseline JSON specification")
    parser.add_argument("--output", type=Path, required=True, help="new baseline archive directory")
    arguments = parser.parse_args(argv)
    try:
        manifest = capture(arguments.spec, arguments.output)
    except (BaselineError, OSError, ValueError, KeyError, json.JSONDecodeError) as error:
        parser.exit(2, f"error: {error}\n")
    summary = {
        "commit": manifest["source"]["commit"],
        "dirty": manifest["source"]["dirty"],
        "modes": sorted(manifest["modes"]),
        "output": str(arguments.output.resolve()),
    }
    print(json.dumps(summary, ensure_ascii=False))
    return 0


if __name__ == "__main__":
    sys.exit(main())
