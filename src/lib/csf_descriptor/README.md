# Suite CSF descriptor reader

This directory owns the suite's native Parquet/header reader. CMake builds it
from these local sources and places `libcsf_descriptor.a` beside the other
suite libraries in `<build>/lib/`; installation copies it to `<prefix>/lib/`.
Neither an rCSFs checkout nor a prebuilt rCSFs library is used by this build.

The initial implementation was copied from
[rCSFs](https://github.com/YenochQin/relatom-csf), revision
`f17a862d77c45164a6d31ae1e9cfeb4efbd04cf6` (2026-11-17):

- The descriptor transport, reader, and C interface originate from that
  revision. The suite reader's tests are in `src/tests.rs`.
- `include/rcsfs_descriptor.h` declares ABI 3 and exposes the accepted format
  through `rcsfs_descriptor_format_version`. The separate radial header entry point serves `wfn-estimator`.
  It shares the TOML parser and returns orbital metadata from the header alone.
- The manifest and lockfile originate from `native-reader/`; only the local
  package/library identity, source entry point, and library kinds are changed.
- The original MIT copyright and permission notice are retained in `LICENSE`.

Future reader fixes belong here and are tested with the Suite. Review upstream
changes before importing them.

## Indexed V3 input

The TOML header starts with the exact line `descriptor_sha256 = "<64 lowercase hex digits>"`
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
adapter installs the validated rows in the Suite's orbital order. The
header-only radial entry point instead reads the orbital table and electron
count from `[header_info]` for `wfn-estimator`.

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
[Fortran reader](../core/csf_descriptor_reader.f90)

## Build and test

Rust 1.99.0 or a newer release, Cargo, and a C compiler are needed at build time.
The lockfile pins third-party dependencies. CMake runs Cargo with `--locked`
and allows Cargo to download missing dependencies. Set
`-DGRASP_CSF_READER_OFFLINE=ON` to use the local dependency cache in offline mode.
This does not fetch rCSFs. Runtime needs neither Python nor Rust tools.

The Rust format, FFI, and lifecycle tests are registered as
`csf_descriptor_rust` in CTest. They can also be run independently, from the
suite root:

```fish
cargo test --manifest-path src/lib/csf_descriptor/Cargo.toml \
    --target-dir ../temp/tests/csf-descriptor-cargo --release --locked --offline --jobs 4
```

The default and extended reader contracts are documented in
[native CSF inputs](../../../docs/implemented/design-0001-native-csf-descriptors.md).
