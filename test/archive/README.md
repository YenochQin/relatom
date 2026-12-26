# Historical Fortran acceptance checks

On 2026-12-26 these three checks left the default CTest suite. The scripts
here preserve the files from `5b1dc69` byte for byte. The original manifests,
declaration index and review history remain in [docs/reference](../../docs/reference/).
Use the [current source checks](../rmcdhf/README.md#source-checks) for new work.

| Archived test | Evidence | Revision for replay |
| --- | --- | --- |
| `plan_0009_compiled_scopes` | [Scope inventory](plan_0009_inventory.py), [declarations and references](../../docs/reference/plan_0009_compiled_scopes.tsv) and [recorded decisions](../../docs/reference/plan_0009_reconciliation.json) | `7a53c5b` · 655 source files and 1,684 scopes |
| `f2018_mcdhf_provenance` | [Source migration history](check_upstream.py), from the [original import](../../docs/reference/rmcdhf_upstream_snapshot.json) through the reviewed renames and edits | `1e87f38` · 104 imported records |
| `f2018_numeric_provenance` | [Negative checks](check_upstream_tamper.py) for the same file and digest history | `1e87f38` · clean copy followed by intentional mutations |

The replay revisions bind each check to its own source tree, inputs, helpers
and CMake registration. Later records, including the [SCF replay snapshot](../../docs/reference/rmcdhf_scf_snapshot_replay.json),
remain available for historical review. The earlier passes do not cover later
edits. The scope index records line numbers. The migration chain compares
whole-file digests. Neither check measures numerical agreement.

## Replay

Run from the RelAtom repository with the [GNU build prerequisites](../../AGENTS.md#environment-and-checks)
and both revisions available locally. Each export goes to a new directory.
The old CTest registrations run only the three Python checks. Configuring
CMake supplies the historical compile database. No atomic solver is run.

```fish
mkdir -p ../temp/tests
set -lx TMPDIR (mktemp -d "$PWD/../temp/tests/source-history.XXXXXXXX")
set -lx CARGO_TARGET_DIR "$TMPDIR/target"
set -lx FC (command -v gfortran)
set -lx OMPI_FC "$FC"
set -l tools (realpath ../relatom-workflows/.venv)/bin
for revision in 7a53c5b 1e87f38
    set -l tree "$TMPDIR/$revision"
    mkdir -p "$tree/source"
    git archive --format=tar "$revision" | tar -xf - -C "$tree/source"
    test "$pipestatus" = "0 0"; or break
    cmake -S "$tree/source" -B "$tree/build" -DGRASP_BUILD_SERIAL_APPS=ON \
        -DGRASP_ENABLE_MPI=ON -DGRASP_JJ2LSJ_OPENMP=ON -DGRASP_CSF_READER_OFFLINE=ON \
        -DCMAKE_Fortran_COMPILER="$FC" -DPython3_EXECUTABLE="$tools/python" \
        -DRCSFS_TEST_CLI="$tools/rcsfs"; or break
    set -l cases '^plan_0009_compiled_scopes$'
    if test "$revision" = 1e87f38
        set cases '^f2018_(mcdhf|numeric)_provenance$'
    end
    ctest --test-dir "$tree/build" -R "$cases" --no-tests=error --output-on-failure; or break
end
```
