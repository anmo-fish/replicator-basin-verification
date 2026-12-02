"""Run the finite arithmetic checks from this repository."""

import subprocess
import sys
from pathlib import Path


def main() -> None:
    checks = Path(__file__).resolve().parent / "checks"
    scripts = (
        "check_three_row_clock.py",
        "check_three_row_dispatch.py",
        "check_three_row_steering.py",
        "check_three_row_column_bound.py",
        "check_square_game_terminal.py",
        "check_unique_equilibrium.py",
        "check_mwu_clock.py",
    )
    for name in scripts:
        print(f"Running {name}", flush=True)
        subprocess.run(
            [sys.executable, "-E", "-B", "-X", "utf8", str(checks / name)],
            check=True,
        )
    print("All checks passed.")


if __name__ == "__main__":
    main()
