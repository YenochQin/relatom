"""Check cross-build reuse and invalidation without compiling the Rust dependencies."""

import os
import shutil
import subprocess
import sys
import tempfile
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path


def main() -> None:
    root = Path(__file__).resolve().parents[1]
    with tempfile.TemporaryDirectory(dir=Path.cwd(), prefix="reader cache ") as temp:
        work = Path(temp)
        crate = work / "rust"
        shutil.copytree(root / "rust", crate, ignore=shutil.ignore_patterns("target"))
        (work / "CMakeLists.txt").write_text(
            """cmake_minimum_required(VERSION 3.31)
project(cache_test LANGUAGES Fortran)
set(CMAKE_ARCHIVE_OUTPUT_DIRECTORY "${CMAKE_BINARY_DIR}/lib")
add_subdirectory(rust)
"""
        )
        # Record actual compilation requests separately from version probes.
        cargo = work / "cargo"
        cargo.write_text(
            """#!/usr/bin/env python3
import sys
from pathlib import Path

args = sys.argv[1:]
if args == ["--version"]:
    print("cargo 1.100.0")
    sys.exit(0)
assert args[:2] == ["rustc", "--lib"] and "--offline" in args and "--locked" in args
target = Path(args[args.index("--target-dir") + 1])
output = target / args[args.index("--target") + 1] / "release"
output.mkdir(parents=True, exist_ok=True)
with (target.parent / "calls").open("a") as log:
    print(args[-1], file=log)
(output / "libcsf_descriptor.a").write_text(args[-1])
"""
        )
        cargo.chmod(0o755)
        cache = work / ".relatom-rust"
        calls = cache / "calls"
        release, debug = work / "release", work / "debug"

        def run(*args: str | Path, flags: str = "") -> str:
            result = subprocess.run(
                ["cmake", *args],
                cwd=work,
                check=False,
                env={**os.environ, "RUSTFLAGS": flags},
                stdout=subprocess.PIPE,
                stderr=subprocess.STDOUT,
                text=True,
                timeout=60,
            )
            assert result.returncode == 0, result.stdout
            return result.stdout

        def configure(directory: Path) -> str:
            return run(
                "-S",
                work,
                "-B",
                directory,
                f"-DCMAKE_Fortran_COMPILER={sys.argv[1]}",
                f"-DGRASP_RUSTC={sys.argv[2]}",
                f"-DGRASP_CARGO={cargo}",
                "-DGRASP_CSF_READER_OFFLINE=ON",
                f"-DCMAKE_BUILD_TYPE={directory.name.title()}",
            )

        def build(directory: Path, flags: str = "") -> str:
            run("--build", directory, "--target", "csf_descriptor_build", flags=flags)
            return (directory / "lib/libcsf_descriptor.a").read_text()

        assert "build on demand" in configure(release)
        configure(debug)
        assert not cache.exists()
        with ThreadPoolExecutor(max_workers=2) as pool:
            first, second = pool.map(build, (release, debug))
        assert first == second and len(calls.read_text().splitlines()) == 1
        assert "reuse" in configure(debug)
        run("--build", release, "--target", "clean")
        assert build(release) == first
        assert len(calls.read_text().splitlines()) == 1

        archive = next((cache / "archives").glob("*/libcsf_descriptor.a"))
        archive.write_text("corrupt")
        assert "build on demand" in configure(release)
        assert build(release) == first and archive.read_text() == first
        assert len(calls.read_text().splitlines()) == 2

        source = crate / "src/lib.rs"
        source.write_text(source.read_text() + "\n// changed after configure\n")
        changed = build(debug)
        assert changed != first
        assert build(release) == changed
        assert build(debug, "-Cdebuginfo=1") != changed
        assert build(debug) == changed
        assert len(calls.read_text().splitlines()) == 4


if __name__ == "__main__":
    main()
