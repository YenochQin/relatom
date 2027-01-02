# jj2lsj_omp conversion regression

The tests use synthetic mixing vectors. `check.py` converts the small CSF fixtures
to V3 descriptors with `rcsfs` and writes matching `CSF--MIX` streams. Put the CLI
on PATH or set `RCSFS_TEST_CLI` to its absolute path. No atomic solver is required.

The `.c` fixtures were generated and expanded with the suite CSFG tools at base
revision `a4661441492e38beb99293182cb9257326d2dcef`:

| Fixture | Reference configurations | Maximum 2J | CSFs |
| --- | --- | --- | --- |
| even | 2p², 3p², 3d², 4d², 4f², 5f², 6h², 7h² | 12 | 82 |
| odd | 2p 3d, 4f 5g, 6h 7i | 12 | 60 |
| f3 | 4f³ | 9 | 29 |

Generator inputs use core option `0`, each listed configuration with `(N,i)`,
the listed orbital set, minimum 2J=0 (even/odd) or 1 (f3), zero excitations,
and `n` for another generation. The expanded ordinary CSFs are checked in.
The hand-written `d10.c` fixture has a single filled \(3d^{10}\) shell in the
peel and checks the label in both Nielson–Koster and seniority notation.

The [intermediate J regression](../../docs/archive/plan-0023-6-jj2lsj-transformation-storage.md#intermediate-j)
uses a closed 1s core, 2p and 3p with opposite partners missing, and a final 4s.
It swaps the partners, checks the printed jj couplings and signed LS components,
and requires bitwise equality when unused 2s and 5s orbitals are added.
The profile test requires `transform` and `jj_stdout` and rejects the retired `jcoup` phase.

Mixing vectors are either identity columns (complete transformation) or
normalized vectors concentrated in the first two jj-CSFs with small signed
components elsewhere. The latter ensure the other configurations survive
screening while the LS cumulative norm reaches its stopping threshold early.
They need not be physical eigenstates or mutually orthogonal in truncated cases.

`coefficients.f90` uses the production input reader, LS generator and conversion
dispatcher and dumps every signed double, including the truncated zero tail.
It uses the production [selected-root allocator](../../docs/archive/plan-0023-6-jj2lsj-transformation-storage.md#selected-ls-vectors)
and checks that the metadata spans all levels and exactly the selected slots
own vectors. The pointer tests cover sparse slots up to 1001, positive zero
in every row, partial allocation, non-unit lower bounds and repeated release.
The script compares scalar results with 1/2/4/4-thread launches, using separate
processes to exercise initially cold angular caches. Full identity columns also
check transformation orthonormality to `2e-12`; scalar/parallel comparisons have
no tolerance and must be bitwise identical. The even fixture has blocks larger
than both two- and four-thread batches and exercises partially filled last batches.

[`jj2lsj_f_index`](f_index.f90) scans all 19,115 f⁵, f⁶ and f⁷ records using
an independent linear reference. It checks original positions, integer payloads,
binary64 results, missing prefixes and missing partner keys. The f⁹ and f⁸
checks include the particle–hole phase on zero results.
The f-shell integration test verifies that a small two-column selection stays
linear and that larger f⁶ and f⁸ conversions build the f⁶ directory only once.

[`jj2lsj_f_index_failures`](check_f_index.py) runs a fresh process for each
empty table, split prefix, duplicate key and valid out-of-order directory.
The probe compiles the production range builder with private test tables.
On GNU Fortran/Linux with linker support for `--wrap=malloc`, three more
processes fail one real directory allocation each and rerun the exhaustive
checks. The test verifies one diagnostic event per table, warning counts,
directory sizes and first-match fallback. See the
[acceptance record](../../docs/archive/plan-0023-6-jj2lsj-transformation-storage.md#f-index-failures).

The [first-shell regression](../../docs/archive/plan-0023-6-jj2lsj-transformation-storage.md#first-shell-acceptance)
uses 4f⁶5p² and 4f⁸5p² at J=4. Each block has 602 rows and two dense
synthetic vectors. The coefficient driver accepts `--direct-first` to keep
the f-table index but disable first-shell reuse, and `--small-budget` to
force a fallback after directory sizing. The test compares the stopping
row and signed coefficient bytes for full and partial selections. It also
checks that only reached terms are filled. `--all-columns` disables both
candidate pruning and first-shell reuse.

[`jj2lsj_nine_j`](nine_j.f90) compares the ordered numerical 9j values and
status codes with direct evaluation, including a five-key collision in one
four-way bucket. It checks thread ownership, the worker budget and invalidation
on changes to rounding and underflow modes. In the multi-shell regression,
`--direct-nine-j` retains the first-shell table and disables only the row
workers' 9j tables. See the [5.7 results](../../docs/archive/plan-0023-6-jj2lsj-transformation-storage.md#nine-j-acceptance).

The [ranking workspace regression](../../docs/archive/plan-0023-6-jj2lsj-transformation-storage.md#ranking-workspace)
uses 1,004 closed-shell configurations. Column 1,004 has the largest weight,
including when only one column survives. The test independently sorts the jj
and LS weights, checks display indices across the 999/1,000 insertion boundary,
and requires zero weights and indices in unused LS display slots.

The [shared row kernel](../../docs/archive/plan-0023-6-jj2lsj-transformation-storage.md#shared-row-kernel)
also runs on an 18-row two-root fixture. With a zero component cutoff and
100% allowed omission, the second root is exactly at the boundary until its
first nonzero entry. The test checks stops at 1, 8, 9, 16, 17 and 18 with
one, two and four threads and forced serial execution. A nonzero contribution
just past each internal stop must leave the uncommitted tail bitwise zero.
Moving the same two vectors to slots 2 and 18 among 18 roots must preserve
each stop and the entire signed dump with one and four threads.
Since the two schedules now share arithmetic, also compare the digest below
with the independent frozen baseline under matching build conditions.

The [f-shell regression](check_f_shell.py) additionally requires the V3
`rcsfs csfsgenerate` command. It generates complete unexcited 4f⁶ and 4f⁸
bases for J = 0 through 12. The test driver's `--shell-keys` output identifies
each jj column by both partners' occupations, seniorities and doubled J values,
and each LS row by doubled J, term number, seniority, doubled L and doubled S.
It checks both Gram matrices and scalar pair creation to `2e-12`, and matches
complementary columns with their seniority-dependent signs. Serial and
four-thread coefficient dumps must agree byte for byte.

At J = 5, 6 and 7, the signed 3I3 and 3I4 anchors for the same 4f⁶ column
come from [Evidence 0148](../../docs/reviews/evidence-0148-jj2lsj-f6-f8-term-audit.md#production-fix).
Two orthogonal mixtures near equal weight must produce distinct leading labels
with the expected signed amplitudes in both label reports. This catches a
repeated term even when other fixtures and the historical digest still pass.

For [compact mixing](../../docs/archive/plan-0023-6-jj2lsj-transformation-storage.md#compact-mixing),
`--check-mixing` builds a rectangular reference for a small seven-block fixture.
It checks global bounds, offsets, every coefficient bit (including negative zero),
root identities, symmetries and energies. A directory-only case crosses 2³¹
elements without allocating the payload. The last block has root IDs 10, 2
and 5. The test selects positions 3 and 1, then exercises the opposite order
with `--reverse` because the parser sorts input. Empty blocks, invalid root IDs,
bad offsets, short payloads and positions outside the selected block must fail.

The same driver checks every mixing view after release before loading, after use
and on repeated release. The configuration test exercises candidate handoff
with and without a column map, including a zero-row group that still owns columns.

[`jj2lsj_zero_rows`](check_zero_rows.py) uses a [test input adapter](zero_rows.f90)
to change the second [4f⁵5s](f5s.c) block from J=3 to J=20 in memory after
validation. It checks the row kernel, deferred f⁵ preparation, rejection of an
empty selected block before its output, and skipping an unselected block.
The ranking fixture separately covers a nonempty basis below the print cutoff.
See the [acceptance record](../../docs/archive/plan-0023-6-jj2lsj-transformation-storage.md#cleanup-zero-rows).

The standalone [unique label tests](check_unique_io.py) compile the production
[jj2lsj_unique_labels module](../../src/apps/jj2lsj/jj2lsj_unique_labels.f90)
with runtime checks. They compare both output files, exercise repeated
collisions, ties, empty groups, nonfinite values, truncated records and the
10,000-level and 9,999-component limits. The component limit includes a
lookahead slot in the original 10,000-record budget. On Linux a 64 MiB
address-space cap allows four separate blocks but must reject the same
components in one oversized block without silently dropping any of them.

The tests cover default settings, full transformation, 25% maximum omitted norm,
selected levels in reverse order with skipped blocks, and unique labels. Full
conversion takes the d-shell convention immediately after the print cutoff.
Tests reject obsolete cache answers and check that old files stay untouched. Default `.expected.lbl` files were generated
with the original workspace GRASP executable, whose source snapshot is identified
in [the provenance manifest](../../docs/reference/jj2lsj/source-manifest.json).
The `even` and `f3` references omit suffixes for single-subshell terms with a unique
\((L,S)\) in the given occupation. Repeated terms such as \(4f^3\,{}^2D\) retain their suffixes.
Source and numerical behavior are described in [the implementation guide](../../docs/implemented/design-0028-jj2lsj-openmp.md).

From the suite root with the [configured build](../../AGENTS.md#environment-and-checks)

```fish
set build_dir "$PWD/../temp/tests/relatom-gf16"
cmake --build "$build_dir" --parallel 4 --target jj2lsj_omp test.jj2lsj_f_index test.jj2lsj_f_index_probe test.jj2lsj_nine_j test.jj2lsj_zero_rows test.jj2lsj_coefficients test.jj2lsj_ranking test.jj2lsj_pointer_defaults test.jj2lsj_configurations
ctest --test-dir "$build_dir" -V -R '^jj2lsj_' --output-on-failure
```

The regression prints a SHA-256 digest of the concatenated scalar `coefficients.raw`
files, including block headers and zero tails. The order is even, odd, f3, with
default, full, omitted and selected for each fixture. Compare with the
[frozen GNU baseline](../../docs/archive/plan-0023-6-jj2lsj-transformation-storage.md#direct-baseline)
under matching build conditions. The digest is diagnostic across toolchains.

Use `-DGRASP_JJ2LSJ_OPENMP=OFF` in a separate build to test the serial-only
configuration. Debug validation uses `-DCMAKE_Fortran_FLAGS_DEBUG='-g -fcheck=all -fbacktrace'`.
These tests establish numerical and file-format compatibility for the fixtures;
they are not a production performance benchmark or an atomic-accuracy study.


The coefficient driver checks the compact global indices against an independent
`pack` of the original mask. A separate identity fixture requests roots 22 and 1
in block 3, then root 4 in block 6. The parser orders them by root number.
The test checks global columns 25, 46 and 72 against the full expansion, and
checks block-local labels and counts. Other cases cover the joint cutoff at
equality, an empty mask in the first or a later block, and a root with zero
retained weight in a nonempty block. These cases do not change the frozen digest.

[`jj2lsj_configuration_groups`](configurations.f90) checks collision resolution,
first representatives, stable members, closed-shell exclusion from the key,
partner sums, J and parity, growth and budget fallback. The last synthetic
case gives the first group no allowed LS row and checks that the next group
fills row one with the same quantum numbers with and without the index.

The test driver accepts `--all-columns` to force the unindexed reference path.
Each of the 12 frozen cases also checks its signed doubles against this path.
[`threshold.c`](threshold.c) has two jj columns with the same 2p and 3d
couplings followed by 4s or 5s. At the cutoff the old kernel retains a nonzero
cross-configuration product. The regression derives the boundary from the
unrounded coefficient and checks both adjacent binary64 values, default settings,
zero omission and signed zeros. Candidate tests include a zero-row group, a
shared prefix, interleaved columns, and directed rounding when supported.

The postprocessing regression also checks `JJ2LSJ_PROFILE=1` on `jj2lsj_omp_diag`, exact
reported output sizes, serial versus parallel ASF ranking, and unchanged unique
labels. `test.jj2lsj_ranking` compares against an independent insertion-sort
oracle, including signed zeros, equal squares, nonexact sums and an 84,000-row
zero plateau. Nonfinite coefficients must fail explicitly. These tests preserve
the original LS-order norm accumulation and all original eigenvector entries.

In `[jj2lsj]`, `post_serial = true` disables only ranking concurrency. `serial = true`
disables both conversion and ranking concurrency. Both use the new stable sort.
The original executable is needed to compare against the old sorting algorithm.

## Downstream acceptance

[Plan 0023-6 §6](../../docs/archive/plan-0023-6-jj2lsj-transformation-storage.md#6-验收与回退)
checks the labels from the production converter against the consumer programs.
Run the following from the RelAtom root with a configured serial-app build.
The script creates synthetic mixing streams and does not invoke an atomic solver.
Each invocation needs a new output directory and preserves the inputs and logs.

```fish
set build_dir "$PWD/../temp/tests/relatom-gf16"
set -lx TMPDIR (mktemp -d "$PWD/../temp/tests/jj-consumers.XXXXXXXX")
set -lx RCSFS_TEST_CLI "$PWD/../relatom-workflows/.venv/bin/rcsfs"
set -lx OMP_NUM_THREADS 1
set -lx OPENBLAS_NUM_THREADS 1
set python_bin "$PWD/../relatom-workflows/.venv/bin/python"
cmake --build "$build_dir" --parallel 4 --target jj2lsj_omp energy-levels isotope-line-shift biorthtransform transition transition_phase
"$python_bin" test/jj2lsj/check_consumers.py "$build_dir/bin" "$TMPDIR/continuous"
"$python_bin" test/jj2lsj/check_consumers.py "$build_dir/bin" "$TMPDIR/sparse" --sparse-roots
```

The first invocation checks short and long state names, roots 1 and 2, isotope
line pairs and both transition CSV variants. The second isolates the
[nonconsecutive-root regression](../../docs/archive/plan-0023-6-jj2lsj-transformation-storage.md#sparse-root-mismatch).
It requires roots 1 and 3 to retain their labels in the exported table.
Both invocations should exit 0 with the physical-root matching fix in `35fb48a`.
On a mismatch, compare `combined.level` with the two `*.lsj.labels` files
under each source directory. These checks run separately from CTest.
