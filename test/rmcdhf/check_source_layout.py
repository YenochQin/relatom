"""Check immutable import records and the current MCDHF source layout."""

import argparse
import hashlib
import json
import re
from pathlib import Path

# Values recorded in rmcdhf_lowercase_snapshot.json at the original migration.
IMPORT_DIGESTS = {
    "rmcdhf_upstream_snapshot.json": "dbb6a23e5d35a33c10cd4d8e74617f8fd0e99231dd1f5ebf637fcaf305a128b8",
    "rmcdhf_f2018_compatibility.json": "feb42e546322e9a7d257db40eaf5d152ca21ae45a04a5d7c25e4135ecc62de9a",
}

# ADR 0001/0002 and obsolete solver names, including the old src/appl layout.
RETIRED = re.compile(r"rmcdhf(?:_mpi)?|r?mcdhf(?:90|_orbopt|_mem|_strict|_diag|_csfg)(?:_.*)?", re.IGNORECASE)

# The diagnostic executables are not retired solver variants. Check their
# entry points explicitly before accepting either target name.
DIAGNOSTIC_MAINS = {
    "mcdhf_diag": "src/diagnostics/apps/mcdhf/serial/rmcdhf_main.f90",
    "mcdhf_mpi_diag": "src/diagnostics/apps/mcdhf/mpi/rmcdhf_mpi_main.f90",
}

OWNERS = {
    "rmcdhf_common": ("src/apps/mcdhf/common", "solve_radial_orbital.f90"),
    "mcdhf": ("src/apps/mcdhf/serial", "rmcdhf_main.f90"),
    "mcdhf_mpi": ("src/apps/mcdhf/mpi", "rmcdhf_mpi_main.f90"),
}
# These interfaces deliberately select different implementations per executable.
# A newly split shared module needs an explicit ownership decision.
APP_VARIANTS = {
    "assemble_hamiltonian_block_interface",
    "build_direct_radial_potential_interface",
    "build_exchange_radial_potential_interface",
    "check_orbital_damping_interface",
    "configure_debug_output_interface",
    "connect_mcp_files_interface",
    "open_mixing_output_interface",
    "orbital_potential_coefficients",
    "read_eol_level_weights_interface",
    "scf_input",  # serial paths and MPI rank-local paths share the job interface
}
FORTRAN = {".f90", ".f", ".f95", ".for"}
MODULE = re.compile(r"^\s*module[ \t]+(\w+)[ \t]*(?:!.*)?$", re.IGNORECASE | re.MULTILINE)


class LayoutError(ValueError):
    """An import record or a source ownership rule has been violated."""


def solver_files(folder: Path, anchor: str) -> set[Path]:
    if not (folder / anchor).is_file():
        raise LayoutError(f"Missing MCDHF source: {folder / anchor}")
    return {p for p in folder.rglob("*") if p.suffix.lower() in FORTRAN and p.is_file()}


def modules(path: Path) -> set[str]:
    return {name.casefold() for name in MODULE.findall(path.read_text(encoding="utf-8"))}


def compiled_sources(build: Path) -> dict[str, set[Path]]:
    # Follow the actual target, not the source directory. Independent test
    # drivers may compile a solver file too. Other targets can use generated files.
    compiled: dict[str, set[Path]] = {name: set() for name in (*OWNERS, *DIAGNOSTIC_MAINS)}
    for entry in json.loads((build / "compile_commands.json").read_text()):
        if Path(entry["file"]).suffix.lower() not in FORTRAN:
            continue
        target = re.search(r"(?:^|/)CMakeFiles/([^/]+)\.dir/", Path(entry["output"]).as_posix())
        if target and target[1] in compiled:
            compiled[target[1]].add((Path(entry["directory"]) / entry["file"]).resolve())
    return compiled


def check_layout(source: Path, build: Path) -> None:
    source = source.resolve()
    for name, digest in IMPORT_DIGESTS.items():
        record = source / "docs/reference" / name
        if not record.is_file() or hashlib.sha256(record.read_bytes()).hexdigest() != digest:
            raise LayoutError(f"Missing or changed import record: {record}")

    targets = set((build / "f2018-targets.txt").read_text().splitlines())
    compiled = compiled_sources(build)
    for target in targets:
        if target in DIAGNOSTIC_MAINS:
            main = source / DIAGNOSTIC_MAINS[target]
            if not main.is_file() or main not in compiled[target]:
                raise LayoutError(f"Missing diagnostic entry point for {target}: {main}")
        elif RETIRED.fullmatch(target):
            raise LayoutError(f"Retired MCDHF build target: {target}")
    for parent in (source / "src/apps", source / "src/appl"):
        if parent.is_dir():
            for entry in parent.iterdir():
                if entry.is_dir() and RETIRED.fullmatch(entry.name):
                    raise LayoutError(f"Retired MCDHF source directory: {entry}")

    sources = {name: solver_files(source / directory, anchor) for name, (directory, anchor) in OWNERS.items()}
    common = sources["rmcdhf_common"]
    shared_names = {path.stem.casefold() for path in common}
    shared_modules = {module for path in common for module in modules(path)}
    app_modules: dict[str, set[str]] = {"mcdhf": set(), "mcdhf_mpi": set()}
    for app, defined in app_modules.items():
        for path in sorted(sources[app]):
            names = modules(path)
            if path.stem.casefold() in shared_names or names & shared_modules:
                raise LayoutError(f"Shared MCDHF implementation duplicated in {path}")
            defined.update(names)
    duplicates = (app_modules["mcdhf"] & app_modules["mcdhf_mpi"]) - APP_VARIANTS
    if duplicates:
        raise LayoutError(f"Unreviewed serial/MPI module copies: {sorted(duplicates)}")

    features = json.loads((build / "f2018-features.json").read_text())
    enabled = {"rmcdhf_common": True, "mcdhf": features["serial"], "mcdhf_mpi": features["mpi"]}
    for name, required in enabled.items():
        if (name in targets) != required:
            raise LayoutError(f"Build features disagree with target {name}")
        expected = sources[name] if required else set()
        if missing := expected - compiled[name]:
            raise LayoutError(f"{name} source not compiled: {sorted(map(str, missing))}")
        if extra := compiled[name] - expected:
            raise LayoutError(f"{name} unexpected source: {sorted(map(str, extra))}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source", type=Path)
    parser.add_argument("build", type=Path)
    args = parser.parse_args()
    try:
        check_layout(args.source.resolve(), args.build.resolve())
    except (KeyError, OSError, ValueError) as error:
        parser.exit(1, f"MCDHF source check failed: {error}\n")
    print("PASS: MCDHF import records, shared ownership and configured solver sources")
