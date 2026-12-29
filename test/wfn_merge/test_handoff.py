"""Check production file loads and a pre-existing V3 pair. No CSF generation or solver."""

import json
import shutil
import struct
import subprocess
import sys
import tempfile
import tomllib
from pathlib import Path

from test_projection import (
    Column,
    add,
    f,
    g,
    header,
    invoke,
    setup,
    store,
    table,
    u,
    v,
    w,
)
from test_select import decode

DATA = Path(__file__).resolve().parents[2] / "data"


def execute(root: Path, command: list[str | Path], code: int = 0) -> str:
    result = subprocess.run(
        command, cwd=root, text=True, capture_output=True, timeout=45, check=False
    )
    assert result.returncode == code, (command, result.stdout, result.stderr)
    return result.stdout


def check_quality(root: Path, quality: Path, state: str, prefix: str) -> None:
    before = (root / f"{state}.wfn").read_bytes()
    folder = root / ("quality-" + prefix)
    execute(
        root,
        [
            quality,
            "inspect",
            "--state",
            state,
            "--input-dir",
            ".",
            "--output-dir",
            folder,
        ],
    )
    assert before == (root / f"{state}.wfn").read_bytes()
    for ref, observed in zip(
        table(folder / "orbitals.csv"), table(root / "joint/orbitals.csv"), strict=True
    ):
        assert ref["integration_method"] == "production_quadrature"
        assert ref["label"] == observed["key"]
        assert ref["node_count"] == observed[prefix + "_nodes"]
        assert 1 + float(ref["norm_minus_one"]) == float(observed[prefix + "_norm2"])
        assert float(ref["mean_radius_bohr"]) == float(observed[prefix + "_r"])
        assert float(ref["mean_square_radius_bohr2"]) == float(observed[prefix + "_r2"])
    pairs = {
        (row["right"], row["left"]): float(row[prefix + "_overlap"])
        for row in table(root / "joint/readback_pairs.csv")
    }
    for row in table(folder / "overlaps.csv"):
        assert pairs[row["first_index"], row["second_index"]] == float(row["overlap"])


def read_paths(
    root: Path, binary: Path, quality: Path, reader: Path, mpi: list[str]
) -> None:
    setup(root)
    shutil.copyfile(root / "base", root / "base.wfn")
    shutil.copyfile(root / "target", root / "joint_header.toml")
    (root / "base_header.toml").write_text(
        '[csf_info]\ninactive_core=["1s"]\npeel_subshells=["2p-"]\nelectron_count=3\n'
    )
    report = invoke(binary, root, "joint", [("a", "7s=12s"), ("b", "7s=14s")])
    assert (
        json.loads((report / "summary.json").read_text())["production_readback"]
        == "serial_passed"
    )
    rows = table(report / "readback.csv")
    assert [x["reference"] for x in rows] == [
        "base_loaded",
        "merged_raw",
        "base_loaded",
        "merged_raw",
    ]
    assert all(row["within_budget"] == "true" for row in rows)
    for i in (0, 2):
        assert rows[i]["p_bit_differences"] == rows[i]["q_bit_differences"] == "0"
        assert rows[i]["origin_equal"] == rows[i]["energy_equal"] == "true"
    originals = {}
    for state in ("base", "joint"):
        path = root / (state + ".wfn")
        originals[path] = path.read_bytes()
        shutil.copyfile(path, root / (state + ".initial.wfn"))
    execute(root, [reader])
    prefixes = ["serial"]
    if mpi:
        ranks = int(mpi[0])
        execute(root, mpi[1:])
        prefixes.extend(f"mpi{ranks}-{rank}" for rank in range(ranks))
    for prefix in prefixes:
        for role in ("initial", "ci", "hfs"):
            for state in ("base", "joint"):
                stem = prefix + "-" + state + "-" + role
                for suffix in (".wfn", ".m1"):
                    actual = (root / (stem + suffix)).read_bytes()
                    assert (
                        actual
                        == (root / ("serial-" + state + "-ci" + suffix)).read_bytes()
                    ), stem
            base = decode((root / f"{prefix}-base-{role}.wfn").read_bytes())[1]
            joint = decode((root / f"{prefix}-joint-{role}.wfn").read_bytes())[1]
            assert base == [joint[0], joint[2]], (prefix, role)
            print(
                prefix,
                role,
                "protected WFN bit differences 0, full WFN and M1 equal serial CI",
            )
    assert all(path.read_bytes() == raw for path, raw in originals.items())
    m1 = (root / "serial-joint-hfs.m1").read_text().splitlines()
    for line, pair in zip(m1, table(report / "readback_pairs.csv"), strict=True):
        a, b, bits = line.split()
        assert [a, b] == [pair["left"], pair["right"]]
        assert struct.pack(">d", float(pair["loaded_m1"])) == bytes.fromhex(bits)
        assert pair["within_budget"] == "true"
    check_quality(root, quality, "joint", "raw")
    check_quality(root, quality, "serial-joint-ci", "loaded")


def handoff(root: Path, binary: Path) -> None:
    # Keep the repository V3 header and Parquet bytes intact. Only radial samples
    # are synthetic, with three s directions in the base and a fourth added.
    root.mkdir()
    header = root / "target"
    descriptor = root / "test_desc.parquet"
    shutil.copyfile(DATA / "test_header.toml", header)
    shutil.copyfile(DATA / "test_desc.parquet", descriptor)
    info = tomllib.loads(header.read_text())["csf_info"]
    basis: list[Column] = []
    counts: dict[int, int] = {}
    for label in info["inactive_core"] + info["peel_subshells"]:
        if label == "4s":
            continue
        l = "spdf".index(label[1])
        k = l if label.endswith("-") else -1 - l
        basis.append((int(label[0]), k, (u, v, w)[counts.get(k, 0)], 420))
        counts[k] = counts.get(k, 0) + 1
    z = ([-0.6 * t for t in g], [0.8 * t for t in g], 2.0)
    store(root / "base", *basis)
    store(root / "a", (7, -1, add(0.5, u, 0.9, z), 430))
    args = [
        binary,
        "verify",
        "--input",
        "result.wfn",
        "--header",
        "target",
        "--descriptor",
        descriptor,
        "--report-dir",
        "result",
    ]

    def verify(ok: bool) -> None:
        stdout = execute(root, args, 0 if ok else 3)
        assert ("WFN_MERGE_VERIFIED" in stdout.splitlines()) == ok

    report = invoke(binary, root, "result", [("a", "7s=4s")])
    verify(True)
    for name in (
        "summary.json",
        "handoff.sha256",
        "mapping.csv",
        "readback.csv",
        "orbitals.csv",
        "readback_pairs.csv",
    ):
        file = report / name
        raw = file.read_bytes()
        file.unlink()
        verify(False)
        file.write_bytes(raw + b" ")
        verify(False)
        file.write_bytes(raw)
    for path in (root / "result.wfn", header, descriptor):
        raw = path.read_bytes()
        path.write_bytes(raw[:-1] + bytes([raw[-1] ^ 1]))
        verify(False)
        path.write_bytes(raw)
    # Generate a valid merge against an ordered radial table whose body no longer
    # belongs to the descriptor. Both directions of the V3 binding must be checked.
    original = header.read_text()
    header.write_text(original.replace('"4s", "4p-"', '"4p-", "4s"'))
    assert header.read_text() != original
    verify(False)
    invoke(binary, root, "mismatch", [("a", "7s=4s")])
    args[3] = "mismatch.wfn"
    args[-1] = "mismatch"
    verify(False)
    args[3] = "result.wfn"
    args[-1] = "result"
    header.write_text(original)
    verify(True)
    for mode in ("select", "inspect"):
        if mode == "select":
            execute(
                root,
                [
                    binary,
                    mode,
                    "--input",
                    "result.wfn",
                    "--map",
                    "1s=1s",
                    "--output",
                    "one.wfn",
                    "--report-dir",
                    mode,
                ],
            )
        else:
            invoke(binary, root, mode, [("a", "7s=4s")], mode=mode)
        args[-1] = mode
        verify(False)


def rejected_readback(root: Path, binary: Path) -> None:
    # The pure-Q mother passes raw Gram checks, but the normal P-based tail
    # test removes all its samples on production loading.
    root.mkdir()
    zero = [0.0] * len(f)
    store(root / "base", (1, -1, (f, zero, 2.0), 420), (2, -1, (zero, f, 0.0), 420))
    store(root / "a", (7, -3, u, 420))
    header(root / "target", ["2s", "12d"])
    report = invoke(binary, root, "rejected", [("a", "7d=12d")], 4)
    summary = json.loads((report / "summary.json").read_text())
    assert summary["raw_readback"] == "bitwise_equal"
    assert summary["production_readback"] == "serial_rejected"
    assert summary["failed_key"] == "2s"
    assert not (report / "handoff.sha256").exists()
    assert table(report / "readback_pairs.csv")[2]["within_budget"] == "false"


def main() -> None:
    binary, quality, reader = map(Path, sys.argv[1:4])
    with tempfile.TemporaryDirectory(dir=Path.cwd()) as tmp:
        root = Path(tmp)
        read_paths(root, binary, quality, reader, sys.argv[4:])
        if not sys.argv[4:]:
            handoff(root / "binding", binary)
            rejected_readback(root / "negative", binary)


if __name__ == "__main__":
    main()
