"""
Recompute every result of the paper and check it against the published tables.

Runs the fits into outputs/ and compares each file with its counterpart in
tables/, which holds what the manuscript quotes. Numbers are compared to a
relative tolerance; the LaTeX rows of Table 1 must be identical. The figure is
then redrawn into figures/.

    python verify_results.py
"""

from __future__ import annotations

import csv
import math
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent
SCRIPTS = ROOT / "scripts"
OUT = ROOT / "outputs"
TABLES = ROOT / "tables"

RELATIVE_TOLERANCE = 1e-6
CSV_TABLES = ["model_comparison.csv", "hmg_basins.csv", "velocities.csv", "cosmological_halo.csv"]
TEX_TABLES = ["model_comparison_rows.tex"]


def same_cell(a: str, b: str) -> bool:
    try:
        x, y = float(a), float(b)
    except ValueError:
        return a == b
    if math.isinf(x) or math.isinf(y):
        return x == y
    return math.isclose(x, y, rel_tol=RELATIVE_TOLERANCE, abs_tol=0.0)


def compare_csv(name: str) -> str | None:
    with open(OUT / name, encoding="utf-8") as fh:
        produced = list(csv.reader(fh))
    with open(TABLES / name, encoding="utf-8") as fh:
        published = list(csv.reader(fh))
    if len(produced) != len(published):
        return f"{len(produced)} rows against {len(published)}"
    for i, (row_a, row_b) in enumerate(zip(produced, published)):
        if len(row_a) != len(row_b) or not all(same_cell(a, b) for a, b in zip(row_a, row_b)):
            return f"row {i}: {row_a} against {row_b}"
    return None


def run(script: str, *args: str) -> None:
    subprocess.run([sys.executable, str(SCRIPTS / script), *args], cwd=SCRIPTS, check=True)


def main() -> int:
    run("fit_models.py", "--out", str(OUT))
    failures = 0
    for name in CSV_TABLES:
        problem = compare_csv(name)
        print(f"{'ok  ' if problem is None else 'FAIL'} tables/{name}" + ("" if problem is None else f": {problem}"))
        failures += problem is not None
    for name in TEX_TABLES:
        identical = (OUT / name).read_bytes() == (TABLES / name).read_bytes()
        print(f"{'ok  ' if identical else 'FAIL'} tables/{name}")
        failures += not identical
    run("make_figure.py")
    print("all results reproduced" if failures == 0 else f"{failures} table(s) differ")
    return 1 if failures else 0


if __name__ == "__main__":
    sys.exit(main())
