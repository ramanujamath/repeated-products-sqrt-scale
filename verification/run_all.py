"""Run every verification script in this folder and report the outcome."""

import subprocess
import sys
import time
from pathlib import Path

SCRIPTS = [
    "check_combinatorics.py",
    "check_main_term.py",
    "check_coefficient.py",
    "check_triple_algebra.py",
    "check_fourier.py",
]


def main():
    here = Path(__file__).resolve().parent
    failed = []
    for name in SCRIPTS:
        print(f"\n=== {name} ===", flush=True)
        t0 = time.time()
        res = subprocess.run([sys.executable, str(here / name)], cwd=here)
        print(f"--- {name}: {'ok' if res.returncode == 0 else 'FAILED'} ({time.time() - t0:.1f}s)")
        if res.returncode:
            failed.append(name)
    print("\nAll checks passed." if not failed else f"\nFailed: {', '.join(failed)}")
    sys.exit(1 if failed else 0)


if __name__ == "__main__":
    main()
