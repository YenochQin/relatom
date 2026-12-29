"""Exercise staging, short writes, independent decoding and no-replace publication."""

import os
import resource
import select
import signal
import subprocess
import sys
import tempfile
from pathlib import Path


def limit_file() -> None:
    signal.signal(signal.SIGXFSZ, signal.SIG_IGN)
    resource.setrlimit(resource.RLIMIT_FSIZE, (4096, 4096))


def interrupt_write(writer: Path, work: Path, env: dict[str, str], mode: str) -> None:
    with subprocess.Popen(
        [writer, mode], cwd=work, env=env, stdin=subprocess.PIPE, stdout=subprocess.PIPE,
        stderr=subprocess.PIPE, text=True,
    ) as proc:
        try:
            assert proc.stdout and select.select([proc.stdout], [], [], 10)[0]
            name = proc.stdout.readline().strip()
            assert name.startswith(("blocked.part.", "records.part")) or name == "borrowed", name
            stage = work / name
            assert stage.read_bytes() == b"unpublished payload"
            if mode == "interrupt":
                proc.kill()
                proc.wait(timeout=10)
                assert stage.exists() and (work / "records").read_bytes() == b"old"
                return
            if mode in ("truncate", "borrowed"):
                with stage.open("r+b") as stream:
                    stream.truncate(1)
            else:
                (work / "blocked").mkdir()
            out, err = proc.communicate(input="1\n", timeout=10)
            if mode == "borrowed":
                assert proc.returncode == 0 and "Detected external truncation" in out, (out, err)
                assert stage.stat().st_size == 1
                return
            assert proc.returncode and ("Check file size" if mode == "truncate" else "Publish") in err, err
            assert not stage.exists()
        finally:
            if proc.poll() is None:
                proc.kill()


def check(writer: Path, reader: Path, swap: bool) -> None:
    env = os.environ.copy()
    if swap:
        env["GFORTRAN_CONVERT_UNIT"] = "big_endian"
    with tempfile.TemporaryDirectory() as folder:
        work = Path(folder)
        (work / "records").write_bytes(b"old")
        subprocess.run([writer, "deferred"], cwd=work, env=env, check=True, timeout=20)
        assert (work / "delayed").read_bytes() == b"peer"
        assert not (work / "unpublished").exists()
        interrupt_write(writer, work, env, "interrupt")
        subprocess.run([writer], cwd=work, env=env, check=True, timeout=20)
        subprocess.run([reader], cwd=work, check=True)
        result = subprocess.run(
            [writer, "limited"], cwd=work, env=env, preexec_fn=limit_file,
            capture_output=True, timeout=20,
        )
        assert result.returncode != 0, result
        subprocess.run([reader], cwd=work, check=True)
        if sys.platform == "linux" and Path("/dev/full").is_char_device():
            full = subprocess.run(
                [writer, "full"], cwd=work, env=env, capture_output=True, timeout=20, check=True,
            )
            assert b"Detected full device" in full.stdout
        sibling = subprocess.run(
            [writer, "sibling"], cwd=work, env=env, capture_output=True, timeout=20,
        )
        assert sibling.returncode != 0 and b"Non-finite" in sibling.stderr
        assert not list(work.glob("*.part*")) and not (work / "sibling").exists()
        subprocess.run([reader], cwd=work, check=True)
        rejected = subprocess.run(
            [writer, "nonfinite-wfn"], cwd=work, env=env, capture_output=True, timeout=20,
        )
        assert rejected.returncode != 0 and b"Non-finite" in rejected.stderr, rejected
        subprocess.run([reader], cwd=work, check=True)
        for mode in ("truncate", "blocked", "borrowed"):
            interrupt_write(writer, work, env, mode)
            subprocess.run([reader], cwd=work, check=True)
        assert (work / "blocked").is_dir()
        jobs = [
            subprocess.Popen([writer, "exclusive"], cwd=work, env=env, stderr=subprocess.PIPE)
            for _ in range(4)
        ]
        for job in jobs:
            job.communicate(timeout=20)
        assert sum(job.returncode == 0 for job in jobs) == 1
        assert (work / "winner").read_bytes() == b"published"
        assert not list(work.glob("*.part*"))


if __name__ == "__main__":
    for swap in (False, True):
        check(Path(sys.argv[1]), Path(sys.argv[2]), swap)
