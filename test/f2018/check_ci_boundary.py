"""Check CI block routing, both workspace profiles and storage-dependent widths."""

import os
import re
import subprocess
import sys


def main() -> None:
    for profile, extra in (("default", 80), ("compact", 40)):
        env = os.environ | {"RELATOM_DAVIDSON_PROFILE": profile}
        result = subprocess.run(
            [*sys.argv[1:], "boundary"],
            env=env,
            stdout=subprocess.PIPE,
            stderr=subprocess.STDOUT,
            text=True,
            timeout=50,
            check=False,
        )
        output = result.stdout
        assert result.returncode == 0 and "PASS CI root boundary" in output, output
        assert output.count(f"Davidson profile={profile} ") == 1, output
        assert "direct_limit=2000 initial_order=2000" in output, output
        # Only the two cases above 2000 and the two Zn-sized blocks iterate.
        assert re.findall(r"Davidson order=.*?budget=\d+", output) == [
            f"Davidson order=2001 roots=3 initial_limit=2000 subspace_limit={extra + 6} width=1 budget=600",
            f"Davidson order=2001 roots=2 initial_limit=2000 subspace_limit={extra + 4} width=2 budget=400",
            f"Davidson order=3066 roots=4 initial_limit=2000 subspace_limit={extra + 8} width=1 budget=800",
            f"Davidson order=4131 roots=2 initial_limit=2000 subspace_limit={extra + 4} width=1 budget=413",
        ], output
        print(profile, "PASS CI root boundary", flush=True)


if __name__ == "__main__":
    main()
