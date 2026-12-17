# Native CSF descriptor reader in RelAtom

This Cargo package provides RelAtom's native Parquet and TOML reader and Unix
state file services. Fortran calls the Rust library through its C ABI.
CMake stages `libcsf_descriptor.a` in `<build>/lib/` and installs it in
`<prefix>/lib/`.

The initial implementation was copied from
[RelAtom CSF](https://github.com/YenochQin/relatom-csf), revision
`f17a862d77c45164a6d31ae1e9cfeb4efbd04cf6` (2026-11-17):

- The descriptor transport, reader, and C interface originate from that
  revision. Reader tests are in `src/tests.rs`.
- `include/rcsfs_descriptor.h` declares ABI 3 and exposes the accepted format
  through `rcsfs_descriptor_format_version`. The separate radial header entry point serves `wfn-estimator`.
  It shares the TOML parser and returns orbital metadata from the header alone.
- The manifest and lockfile originate from `native-reader/`; only the local
  package/library identity, source entry point, and library kinds are changed.
- The original MIT copyright and permission notice are retained in `LICENSE`.

Future reader fixes belong here and are tested with RelAtom. Review upstream
changes before importing them.

## Indexed V3 input

The TOML header starts with the exact line `csf_sha256 = "<64 lowercase hex digits>"`
followed by LF. The digest covers the entire Parquet file. The Parquet footer's
`source_header_sha256` covers every TOML byte after that first line. Opening
checks both digests, the ordered non-null Int8 schema (Parquet physical INT32),
and the explicit `[block_info].blocks` directory. Each entry supplies a zero-based
logical start, row count, physical `2J`, and parity. The entries cover the full
file in order. Optional `zero_order_counts` gives the length of each block's
zero-order prefix. Block selection uses the overlapping Parquet row groups and
limits decoding to the indexed rows.

Each peel subshell contributes occupation, physical seniority, subshell `2J + 1`,
and cumulative `2K + 1`, in header order. The last two channels hold total
`2J + 1` and parity. Rust validates the subshell states, cumulative couplings,
electron count, parity, and indexed symmetry as rows are read. The Fortran
adapter installs the validated rows in RelAtom's orbital order. The
header-only radial entry point instead reads the orbital table and electron
count from `[csf_info]` for `wfn-estimator`.

## C ABI

Open stores a Rust-owned handle in a caller-provided slot initialized to NULL.
Serialize operations on a handle. Close releases it and clears its slot.
Separate handles have independent cursors. Callers keep ownership of every data
and diagnostic buffer. Orbital and block capacities count records. Read
capacity counts bytes, with each row stored contiguously for Fortran's
`(channel, row)` layout.

Status calls return 0 on success or 1 on failure. A supplied diagnostic buffer
receives a NUL-terminated message on error. A failed read can advance the cursor
and leave partial output. The Fortran adapter clears its block outputs and
closes the handle on failure. [C interface](include/rcsfs_descriptor.h) ·
[Fortran reader](../src/lib/core/csf_descriptor_reader.f90)

## Build and test

Rust 1.99.0 or a newer release, Cargo, and a C compiler are needed at build time.
The lockfile pins third-party dependencies. CMake runs Cargo with `--locked`
and allows Cargo to download missing dependencies. Set
`-DGRASP_CSF_READER_OFFLINE=ON` to use the local dependency cache in offline mode.
The installed Fortran programs call the statically linked reader directly.
They run without Python or Rust tools.

By default, sibling CMake builds share `.relatom-rust/` in their parent directory.
Use `./configure.sh --rust-cache-dir PATH` or `-DGRASP_RUST_CACHE_DIR=PATH` to
select a trusted local cache. The [build guide](../manual/build.md) shows how to
build just `csf_descriptor_build` before configuring another Fortran profile.

[reader_cache.cmake](reader_cache.cmake) probes the cache at configuration and
checks it again at build time. Cargo uses `target/` for intermediate files.
`archives/<fingerprint>/` contains the release archive and its SHA-256 digest.
The fingerprint covers Rust sources, the manifest and lockfile, tool versions,
native target, features, Cargo configuration files and common Rust and C build
flags. The build lock serializes cache misses. Cleaning a Fortran tree leaves
these shared files intact. Use a fresh cache when changing system libraries
or other native inputs outside this fingerprint.

The Rust format, FFI, and lifecycle tests are registered as
`csf_descriptor_rust` in CTest. Run them independently from `relatom/` with Cargo.

```fish
cargo test --manifest-path rust/Cargo.toml \
    --target-dir ../temp/tests/csf-descriptor-cargo --release --locked --offline --jobs 4
```

The default and extended reader contracts are documented in
[native CSF inputs](../docs/implemented/design-0001-native-csf-descriptors.md).
