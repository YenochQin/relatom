"""Synthetic radial spinors on the exact default finite-nucleus grid. No solver."""

import csv
import hashlib
import json
import math
import struct
import subprocess
import sys
import tempfile
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from relatom_config import config, write_config

from test_select import HEADER, META, decode

type Vector = tuple[list[float], list[float], float]
type Column = tuple[int, int, Vector, int]
H = 0.05
SCALE = 2e-6 / 48
R = [0.0]
factor = 1.0
for _ in range(439):
    factor *= math.exp(H)
    R.append(SCALE * (factor - 1))


def product(
    x: list[float],
    y: list[float],
    grid: list[float] = R,
    step: float = H,
    scale: float = SCALE,
) -> float:
    # Independent five-point reference for smooth functions regular at zero.
    # The fitted interval below grid[1] is negligible for these smooth fixtures.
    return math.fsum(
        a
        * b
        * (scale + r)
        * step
        / 720
        * (224 if i == 1 else [448, 1024, 384, 1024][(i - 1) % 4])
        for i, (a, b, r) in enumerate(zip(x, y, grid, strict=True))
        if i
    )


def unit(x: list[float]) -> list[float]:
    norm = math.sqrt(product(x, x))
    return [a / norm for a in x]


def add(a: float, x: Vector, b: float, y: Vector) -> Vector:
    def pair(k: int) -> list[float]:
        return [a * i + b * j for i, j in zip(x[k], y[k], strict=True)]

    return pair(0), pair(1), a * x[2] + b * y[2]


f = unit([r * math.exp(-r) for r in R])
rf = [r * t for r, t in zip(R, f, strict=True)]
mean = product(f, rf)
g = unit([(r - mean) * t for r, t in zip(R, f, strict=True)])
u: Vector = ([0.8 * t for t in f], [0.6 * t for t in f], 1.6)
v: Vector = ([-0.6 * t for t in f], [0.8 * t for t in f], -1.2)
w: Vector = ([0.8 * t for t in g], [0.6 * t for t in g], -2.7)
x = add(0.8, u, 0.6, v)
y = add(0.4, x, -0.9, w)


def store(path: Path, *cols: Column, grid: list[float] = R) -> None:
    rows = max(col[3] for col in cols)
    raw = bytearray(HEADER.pack(b"RAD--WFN", len(cols), rows))
    for n, k, vec, last in cols:
        raw.extend(META.pack(n, k, last, 0, 0.125 * n, vec[2]))
    raw.extend(struct.pack(f"<{rows}d", *grid[:rows]))
    for _, _, vec, last in cols:
        for samples in vec[:2]:
            raw.extend(struct.pack(f"<{last}d", *samples[:last]))
            raw.extend(bytes(8 * (rows - last)))
    path.write_bytes(raw)


def header(path: Path, labels: list[str], electrons: int = 3) -> None:
    path.write_text(
        '[csf_info]\ninactive_core = ["1s"]\npeel_subshells = '
        + json.dumps(labels)
        + f"\nelectron_count = {electrons}\n"
    )


def table(path: Path) -> list[dict[str, str]]:
    with path.open(newline="") as stream:
        return list(csv.DictReader(stream))


def invoke(
    binary: Path,
    root: Path,
    case: str,
    sources: list[tuple[str, str]],
    code: int = 0,
    mode: str = "merge",
    target: bool = True,
) -> Path:
    args: dict[str, object] = {
        "mode": mode,
        "base": "base",
        "sources": [{"path": name, "map": mapping} for name, mapping in sources],
        "report_dir": case,
    }
    if target:
        args["header"] = "target"
    if mode == "merge":
        args["output"] = case + ".wfn"
    write_config(root, config("case", "wfn-merge", **args))
    proc = subprocess.run(
        [binary], stdin=subprocess.DEVNULL,
        cwd=root,
        capture_output=True,
        text=True,
        check=False,
        timeout=10,
    )
    assert proc.returncode == code, (case, args, proc.stdout, proc.stderr)
    path = root / case
    output = root / (case + ".wfn")
    if code or mode == "inspect":
        assert not output.exists()
    if code in (0, 4):
        summary = json.loads((path / "summary.json").read_text())
        assert summary["budget_calibrated"]
        assert summary["publication_allowed"] == output.exists()
        assert summary["target_checked"] == target and not summary["ci_ready"]
        if output.exists():
            assert (
                summary["output_sha256"]
                == hashlib.sha256(output.read_bytes()).hexdigest()
            )
        if code == 4:
            assert summary["status"] == "rejected" and summary["reason"]
        else:
            assert "runtime warning" not in proc.stderr, proc.stderr
    return path


def spinors(path: Path) -> list[Vector]:
    result = []
    for metadata, p, q in decode(path.read_bytes())[1]:
        last = META.unpack(metadata)[2]

        def padded(samples: bytes, n: int = last) -> list[float]:
            return list(struct.unpack(f"<{n}d", samples)) + [0.0] * (len(R) - n)

        result.append((padded(p), padded(q), META.unpack(metadata)[5]))
    return result


def distance(a: Vector, b: Vector) -> float:
    return max(
        abs(a[2] - b[2]),
        max(abs(i - j) for k in range(2) for i, j in zip(a[k], b[k], strict=True)),
    )


def setup(root: Path) -> None:
    store(root / "base", (1, -1, u, 420), (2, 1, u, 419))
    store(root / "a", (7, -1, x, 440))
    store(root / "b", (7, -1, y, 416))
    header(root / "target", ["12s", "2p-", "14s"])


def inner(a: Vector, b: Vector) -> float:
    return product(a[0], b[0]) + product(a[1], b[1])


def validate(binary: Path, reader: Path, root: Path) -> None:
    setup(root)
    sources = [("a", "7s=12s"), ("b", "7s=14s")]
    report = invoke(binary, root, "joint", sources)
    summary = json.loads((report / "summary.json").read_text())
    tol = summary["gram_tolerance"]
    tail = summary["tail_cutoff"]
    output = spinors(root / "joint.wfn")
    assert distance(output[1], v) < tail
    assert distance(output[3], add(-1, w, 0, u)) < tail
    base = decode((root / "base").read_bytes())[1]
    saved = decode((root / "joint.wfn").read_bytes())[1]
    assert [saved[0], saved[2]] == base
    assert META.unpack(saved[1][0])[4] == META.unpack(saved[3][0])[4] == 7 * 0.125
    mapping = table(report / "mapping.csv")
    assert [row["processing_index"] for row in mapping] == ["1", "3", "2", "4"]
    assert [row["protected"] for row in mapping] == ["true", "false", "true", "false"]
    proj = table(report / "projection.csv")
    assert [row["against"] for row in proj] == ["1", "1", "1", "3", "1", "3"]
    assert abs(float(proj[0]["coefficient"]) - 0.8) < tol
    assert abs(float(proj[0]["eta"]) - 0.6) < tol
    assert float(proj[1]["coefficient"]) != float(proj[0]["coefficient"])
    assert int(proj[-1]["endpoint"]) == 420 > int(proj[-1]["trimmed_endpoint"])
    assert all(float(row["final_error"]) <= tol for row in proj)
    ranks = table(report / "rank.csv")
    assert [(r["group"], r["gram_rank"], r["svd_rank"]) for r in ranks] == [
        ("-1", "2", "2"),
        ("-1", "2", "2"),
        ("1", "1", "1"),
        ("2", "1", "1"),
    ]
    inspect = invoke(binary, root, "preview", sources, mode="inspect")
    for name in ("projection.csv", "rank.csv", "overlaps.csv"):
        assert (report / name).read_bytes() == (inspect / name).read_bytes()
    invoke(binary, root, "unbound", sources, mode="inspect", target=False)
    invoke(binary, root, "missing", sources, code=2, target=False)

    # Serial production interpolation, normalization and orthogonalization.
    subprocess.run([reader], cwd=root, check=True, timeout=10)
    loaded = spinors(root / "loaded.wfn")
    drift = max(distance(a, b) for a, b in zip(output, loaded, strict=True))
    print("serial production P/Q and origin max drift", drift)
    assert drift <= tol

    selected = []
    for path, key in sources:
        target = key.split("=")[1]
        write_config(root, config("case", "wfn-merge", mode="select", input=path, map=key,
                                  output=target, report_dir="selected-" + target))
        subprocess.run(
            [binary], stdin=subprocess.DEVNULL,
            cwd=root,
            check=True,
            capture_output=True,
            timeout=10,
        )
        selected.append((target, f"{target}={target}"))
    invoke(binary, root, "indirect", selected)
    assert (root / "joint.wfn").read_bytes() == (root / "indirect.wfn").read_bytes()

    # Reversing sources preserves the full subspace but changes the first direction.
    header(root / "target", ["14s", "2p-", "12s"])
    invoke(binary, root, "wrong-order", sources, 3)
    invoke(binary, root, "reverse", sources[::-1])
    reverse = spinors(root / "reverse.wfn")
    assert abs(inner(output[1], reverse[1])) < 0.5
    for i in (1, 3):
        assert abs(sum(inner(output[i], reverse[j]) ** 2 for j in (1, 3)) - 1) < tol
    store(root / "both", (7, -1, x, 440), (8, -1, y, 416))
    header(root / "target", ["12s", "2p-", "14s"])
    invoke(binary, root, "single-group", [("both", "7s=12s,8s=14s")])
    assert spinors(root / "single-group.wfn") == output
    invoke(binary, root, "split-group", [("both", "7s=12s"), ("both", "8s=14s")])
    assert (root / "single-group.wfn").read_bytes() == (
        root / "split-group.wfn"
    ).read_bytes()

    # Exactly dependent only after removing the mother direction.
    store(root / "dependent", (7, -1, x, 440), (8, -1, add(-0.3, u, 0.7, v), 440))
    bad = invoke(binary, root, "rankloss", [("dependent", "7s=12s,8s=14s")], 4)
    assert table(bad / "rank.csv")[0]["gram_rank"] == "1"
    assert all(row["accepted"] == "false" for row in table(bad / "projection.csv"))
    (root / "alias").hardlink_to(root / "a")
    invoke(binary, root, "repeat", [sources[0], ("alias", "7s=14s")], 3)
    invoke(binary, root, "collision", [("a", "7s=1s")], 3)
    invoke(binary, root, "no-source", [], 2)
    invoke(binary, root, "bad-count", sources[:1], 3)
    for idx, labels in enumerate([["2p-", "11s", "14s"], ["2p", "12s", "14s"]]):
        header(root / "target", labels)
        invoke(binary, root, f"mismatch{idx}", sources, 3)
    (root / "target").write_text(
        '[csf_info]\ninactive_core=["1s","12s"]\npeel_subshells=["2p-","14s"]\nelectron_count=5\n'
    )
    invoke(binary, root, "new-core", sources, 3)
    header(root / "target", ["2p-", "12s"])
    single = [("a", "7s=12s")]
    (root / "a").write_bytes(
        (root / "a").read_bytes()[:56]
        + struct.pack("<d", math.nextafter(R[1], math.inf))
        + (root / "a").read_bytes()[64:]
    )
    invoke(binary, root, "wrong-grid", single, 3)
    # The projected tail is nonzero even where the shorter candidate had no samples.
    store(root / "a", (7, -1, x, 379))
    long_tail = invoke(binary, root, "long-tail", single)
    trace = table(long_tail / "projection.csv")
    assert int(trace[-1]["trimmed_endpoint"]) > 379
    residual = spinors(root / "long-tail.wfn")[-1]
    c = sum(float(row["coefficient"]) for row in trace)
    for component in (0, 1):
        expected = -c * u[component][380] / float(trace[-1]["residual_norm"])
        assert abs(residual[component][380] - expected) < tol
    assert (
        abs(residual[2] - (x[2] - c * u[2]) / float(trace[-1]["residual_norm"])) < tol
    )
    store(root / "a", (7, -1, u, 420))
    invoke(binary, root, "duplicate", single, 4)
    store(root / "a", (7, -1, add(0, u, 0, v), 420))
    invoke(binary, root, "zero", single, 4)
    # An independent candidate in another symmetry needs no same-kappa subtraction.
    header(root / "target", ["2p-", "12d"])
    store(root / "a", (7, -3, add(-1, u, 0, v), 430))
    invoke(binary, root, "other-k", [("a", "7d=12d")])
    assert distance(spinors(root / "other-k.wfn")[-1], add(-1, u, 0, v)) < tail
    # P-only trimming would erase this independent Q component.
    store(root / "a", (7, -3, ([0.0] * len(R), f, 0.0), 430))
    invoke(binary, root, "lost-tail", [("a", "7d=12d")], 4)
    header(root / "target", ["2p-", "12s"])
    store(root / "a", (7, -1, x, 440))
    store(root / "base", (1, -1, x, 440), (2, -1, u, 420))
    invoke(binary, root, "bad-mothers", single, 4, mode="inspect", target=False)
    store(root / "base", (1, -1, add(2, u, 0, v), 420), (2, 1, u, 419))
    invoke(binary, root, "unnormalized", single, 4)
    setup(root)
    header(root / "target", ["2p-", "12s"])
    scan(binary, root, tol, summary["eta_floor"])
    point_grid(binary, reader, root / "point")


def point_grid(binary: Path, reader: Path, root: Path) -> None:
    root.mkdir()
    step = 0.0625
    scale = math.exp(-65 / 16) / 48
    grid = [0.0]
    factor = 1.0
    for _ in range(219):
        factor *= math.exp(step)
        grid.append(scale * (factor - 1))
    shape = [r * r * math.exp(-r) for r in grid]
    norm = math.sqrt(product(shape, shape, grid, step, scale))
    shape = [a / norm for a in shape]
    primary: Vector = ([0.8 * t for t in shape], [0.6 * t for t in shape], 0.8)
    other: Vector = ([-0.6 * t for t in shape], [0.8 * t for t in shape], -0.6)
    header(root / "target", ["12s"])
    store(root / "base", (1, -1, primary, 220), grid=grid)
    store(root / "a", (7, -1, other, 220), grid=grid)
    invoke(binary, root, "excess-electrons", [("a", "7s=12s")], 3)
    header(root / "target", ["12s"], electrons=2)
    for case, delta, code in (("joint", 0.4, 0), ("small", 1e-3, 0), ("loss", 1e-4, 4)):
        trial = add(1, primary, delta, other)
        store(root / "a", (7, -1, trial, 220), grid=grid)
        report = invoke(binary, root, case, [("a", "7s=12s")], code)
        summary = json.loads((report / "summary.json").read_text())
        assert summary["grid_family"] == "default_point_nucleus"
        if not code:
            vec = spinors(root / (case + ".wfn"))[-1]
            assert abs(vec[2] - other[2]) <= summary["gram_tolerance"]
            for k in (0, 1):
                assert (
                    max(abs(vec[k][j] - other[k][j]) for j in range(220))
                    < 2 * summary["tail_cutoff"]
                )
    subprocess.run([reader, "point"], cwd=root, check=True, timeout=10)
    a, b = spinors(root / "joint.wfn"), spinors(root / "loaded.wfn")
    drift = max(distance(left, right) for left, right in zip(a, b, strict=True))
    print("point grid serial P/Q and origin max drift", drift)
    assert drift <= summary["gram_tolerance"]


def scan(binary: Path, root: Path, tol: float, eta_floor: float) -> None:
    # Known directions in the complement, mixed into a nearly dependent column.
    for i, delta in enumerate(
        [1e-2, 1e-3, 2e-4, 1e-4, 5e-5, 2e-5, 1e-5, 5e-6, 2e-6, 1e-6]
    ):
        worst = 0.0
        for angle in range(0, 360, 15):
            z = add(math.cos(math.radians(angle)), v, math.sin(math.radians(angle)), w)
            store(root / "a", (7, -1, add(1, u, delta, z), 430))
            case = f"scan{i}-{angle}"
            accepted = delta / math.hypot(1, delta) > eta_floor
            report = invoke(binary, root, case, [("a", "7s=12s")], 0 if accepted else 4)
            rows = table(report / "projection.csv")
            assert (
                len(rows) == 2
                and abs(float(rows[1]["eta"]) - delta / math.hypot(1, delta)) < tol
            )
            if accepted:
                obs = spinors(root / (case + ".wfn"))[-1]
                last = int(rows[-1]["trimmed_endpoint"])
                error = max(
                    abs(obs[2] - z[2]),
                    max(abs(obs[k][j] - z[k][j]) for k in [0, 1] for j in range(last)),
                )
                worst = max(worst, error)
        print(
            "delta",
            delta,
            "accepted",
            accepted,
            "max retained error",
            worst if accepted else None,
        )
        assert worst <= tol
    # Place the production norm just below the boundary while trapezoidal dr is above it.
    store(root / "a", (7, -1, add(1, u, 0.9999 * math.sqrt(tol), v), 430))
    conflict = invoke(binary, root, "conflict", [("a", "7s=12s")], 4)
    row = table(conflict / "rank.csv")[0]
    assert row["gram_rank"] == "0" and row["svd_rank"] == "1"


if __name__ == "__main__":
    with tempfile.TemporaryDirectory(dir=Path.cwd()) as tmp:
        validate(Path(sys.argv[1]).resolve(), Path(sys.argv[2]).resolve(), Path(tmp))
