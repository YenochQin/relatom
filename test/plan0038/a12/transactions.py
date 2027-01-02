"""Exercise disposable serial child processes. No scheduler, global fault or quota changes."""

from __future__ import annotations

import os
import re
import signal
import subprocess
import time
from pathlib import Path

from audit import Row, catalog, check, matrix, save, sha
from ci_cache_maintenance import inventory
from driver import Run, config, install


def transactions(run: Run) -> None:
    def exercise(d: Path) -> Row:
        cache = run.cache / ("transactions-" + d.name)
        cache.mkdir()
        current = cache / "CURRENT"
        children: dict[str, subprocess.Popen[bytes]] = {}
        results: Row = {}

        def start(
            name: str, parts: str, event: str = "", write: bool = True, case: str = "ni"
        ) -> None:
            p = d / name
            p.mkdir()
            install(p, case, 0)
            env = dict(
                os.environ, RELATOM_CI_METRICS="1", RELATOM_CI_TRAVERSAL="sparse"
            )
            if event:
                env.update(
                    LD_PRELOAD=str(run.work / "faults.so"),
                    A12_PRIVATE=str(cache),
                    A12_EVENT=event,
                )
            (p / "relatom.toml").write_text(
                config(
                    case,
                    cache if parts != "off" else None,
                    parts,
                    write and parts != "off",
                    run.limit,
                )
            )
            with (p / "serial.log").open("wb") as f:
                proc = subprocess.Popen(
                    [str(run.bin / "ci-solver")],
                    cwd=p,
                    env=env,
                    stdin=subprocess.DEVNULL,
                    stdout=f,
                    stderr=subprocess.STDOUT,
                )
            children[name] = proc
            if event in ("interrupt", "reader", "writer"):
                until = time.monotonic() + 180
                while proc.poll() is None and time.monotonic() < until:
                    if (p / "barrier").is_file() and re.search(
                        r"State:\s+T", Path(f"/proc/{proc.pid}/status").read_text()
                    ):
                        return
                    time.sleep(0.02)
                raise RuntimeError(f"{name} did not reach {event} barrier, see {p}")

        def finish(name: str, control: Row | None = None) -> Row:
            proc = children[name]
            rc = proc.wait(timeout=300)
            path = d / name
            log = (path / "serial.log").read_text(errors="replace")
            rows = {}
            for key in ["restored", "added"]:
                match = re.search(
                    "CI " + key + r" Breit3:6/NMS/Vinti((?: +\d+){6})", log
                )
                rows[key] = [int(v) for v in match[1].split()] if match else []
            row = results[name] = dict(
                exit=rc, commit="CI commit generation=" in log, **rows
            )
            if name == "interrupted":
                check(rc == -signal.SIGKILL, "missing killed child")
            else:
                check(rc == 0 and "Calculation Completed" in log, path)
                row["identity"] = matrix(path, 1, False, True)
                if control:
                    check(row["identity"] == control["identity"], path)
            save(path / "result.json", row)
            return row

        try:
            start("cold", "off")
            ref = finish("cold")
            start("seed", "radial", case="seed")
            seed = finish("seed")
            check(seed["commit"], "no seed tables")
            original = catalog(cache, True)
            before = sha(current)
            save(d / "before.json", original)
            for name, event in [("enospc", "full"), ("interrupted", "interrupt")]:
                start(name, "radial", event)
                if event == "interrupt":
                    children[name].kill()
                result = finish(name, ref)
                if event == "full":
                    check(
                        "A12 injected ENOSPC" in (d / name / "serial.log").read_text(),
                        "injection not reached",
                    )
                check(
                    not result["commit"]
                    and sha(current) == before
                    and catalog(cache, True) == original,
                    name,
                )
            start("retry", "radial", write=False)
            retry = finish("retry", ref)
            check(
                retry["restored"] == seed["added"] and sum(retry["added"]) > 0,
                "no demand growth",
            )
            start("reader", "radial", "reader", False)
            start("grow", "radial", "writer")
            start("other", "pairs", "writer")
            check(sha(current) == before, "early publication")
            for name in ("grow", "other"):
                children[name].send_signal(signal.SIGCONT)
            grown = finish("grow", ref)
            other = finish("other", ref)
            after = catalog(cache, True)
            save(d / "after.json", after)
            check(
                grown["commit"]
                and other["commit"]
                and any(k.startswith("pairs/") for k in after),
                "lost concurrent commit",
            )
            check(
                original.keys() <= after.keys()
                and any(after[k][1] > v[1] for k, v in original.items()),
                "no enlarged tables",
            )
            children["reader"].send_signal(signal.SIGCONT)
            pinned = finish("reader", ref)
            check(
                pinned["restored"] == grown["restored"] == retry["restored"]
                and pinned["added"] == grown["added"] == retry["added"],
                "reader mixed generations",
            )
            start("replay", "radial", write=False)
            final = finish("replay", ref)
            check(
                final["added"] == [0] * 6
                and final["restored"]
                == [
                    a + b
                    for a, b in zip(grown["added"], grown["restored"], strict=True)
                ],
                "growth did not persist",
            )
            start("pairs", "pairs", write=False)
            finish("pairs", ref)
            check(
                "CI verified pairs " in (d / "pairs/serial.log").read_text(),
                "pair commit not readable",
            )
            save(d / "stale.json", inventory(cache))
            return {"steps": results, "cache": str(cache), "catalog": sha(current)}
        finally:
            for proc in children.values():
                if proc.poll() is None:
                    proc.kill()
                    proc.wait()

    run.step("transactions", exercise)
