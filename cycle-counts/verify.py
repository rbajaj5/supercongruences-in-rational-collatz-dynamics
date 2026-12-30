"""Run the second paper's finite checks with Python 3.10+."""
import difflib
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent


def verify(name):
    script = ROOT / name
    saved = script.with_suffix(".txt")
    print(f"Checking {name}", flush=True)
    result = subprocess.run(
        [sys.executable, "-B", str(script)], check=True, text=True,
        stdout=subprocess.PIPE, cwd=ROOT,
    )
    expected = saved.read_text(encoding="utf-8")
    if result.stdout != expected:
        diff = difflib.unified_diff(
            expected.splitlines(True), result.stdout.splitlines(True),
            fromfile=saved.name, tofile="new output",
        )
        raise SystemExit("".join(diff))
    print(result.stdout, end="")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions for these checks.")
    for path in ("checks/check_full.py", "checks/check_counts.py",
                 "checks/check_coefficients.py", "experiments/check_one_five.py",
                 "checks/check_second_digit.py", "experiments/check_one_law.py"):
        verify(path)
    print("All six outputs match the saved results.")
