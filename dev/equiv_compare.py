"""
equiv_compare.py

Compare the IsoMethSim (R) and Python generators of WP19 seed by seed in
distribution: for every scenario and statistic, the mean of each
generator over the seeds and the Welch 95 % confidence interval of the
difference R - Python. A statistic passes when the interval contains 0.

Usage: python equiv_compare.py OUT_DIR TABLE_TSV [METRICS_FILE
       VARIANT:SOURCE:PROCEDURE...]

Version: 1.0
Author: Adrian Berenguer-Agustí (I2SysBio-CSIC)
Date: 2026-11-17
"""

import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

# Metric columns of the benchmark tables that are compared.
METRICS = ["gene_fdp", "gene_tpr", "gene_fdp_dfi", "gene_tpr_dfi"]
# Label columns of stats.tsv: generator, then the scenario.
LABELS = ["label0", "label1", "label2", "label3", "label4"]


def read_runs(out_dir: Path, metrics_file: str | None,
              methods: list[str]) -> pd.DataFrame:
    """Read the statistics and benchmark metrics of every run.

    Args:
        out_dir: Folder with one subfolder per run and its stats.tsv.
        metrics_file: Benchmark table of every run, or None.
        methods: Rows of the benchmark table to keep, as
            ``variant:source:procedure``.

    Returns:
        One row per run: generator, scenario, seed and the values.
    """
    rows = []
    for stats_path in sorted(out_dir.glob("*/stats.tsv")):
        row = pd.read_csv(stats_path, sep="\t").iloc[0].to_dict()
        metrics_path = stats_path.parent / str(metrics_file)
        if metrics_file is not None and metrics_path.exists():
            table = pd.read_csv(metrics_path, sep="\t")
            for method in methods:
                variant, source, procedure = method.split(":")
                hit = table[(table["variant"] == variant)
                            & (table["source"] == source)
                            & (table["procedure"] == procedure)]
                if len(hit) == 1:
                    for metric in METRICS:
                        row[f"{variant}.{metric}"] = hit[metric].iloc[0]
        rows.append(row)
    result = pd.DataFrame(rows)

    return result


def compare(runs: pd.DataFrame) -> pd.DataFrame:
    """Welch interval of the R - Python difference of every statistic.

    Args:
        runs: Output of :func:`read_runs`.

    Returns:
        One row per scenario and statistic.
    """
    values = [c for c in runs.columns
              if c not in LABELS and pd.api.types.is_numeric_dtype(runs[c])]
    scenario_cols = LABELS[1:-1]
    runs = runs.assign(scenario=runs[scenario_cols].astype(str)
                       .agg("_".join, axis=1))
    rows = []
    for scenario, part in runs.groupby("scenario"):
        r_part = part[part["label0"] == "r"]
        py_part = part[part["label0"] == "py"]
        for value in values:
            x = r_part[value].dropna().to_numpy(dtype=float)
            y = py_part[value].dropna().to_numpy(dtype=float)
            if len(x) > 1 and len(y) > 1:
                diff = x.mean() - y.mean()
                se_x = x.var(ddof=1) / len(x)
                se_y = y.var(ddof=1) / len(y)
                se = np.sqrt(se_x + se_y)
                df = (se ** 4 / (se_x ** 2 / (len(x) - 1)
                                 + se_y ** 2 / (len(y) - 1))
                      if se > 0 else 1.0)
                half = stats.t.ppf(0.975, df) * se
                rows.append({
                    "scenario": scenario, "statistic": value,
                    "n_r": len(x), "n_py": len(y),
                    "py_mean": y.mean(), "r_mean": x.mean(),
                    "diff": diff, "ci_low": diff - half,
                    "ci_high": diff + half,
                    "rel_diff": diff / y.mean() if y.mean() else np.nan,
                    "passes": abs(diff) <= half,
                })
    result = pd.DataFrame(rows)

    return result


def main() -> None:
    """Write the comparison table and print the failures."""
    if len(sys.argv) < 3:
        raise SystemExit("Usage: python equiv_compare.py OUT_DIR TABLE_TSV "
                         "[METRICS_FILE METHOD...]")
    metrics_file = sys.argv[3] if len(sys.argv) > 3 else None
    runs = read_runs(Path(sys.argv[1]), metrics_file, sys.argv[4:])
    table = compare(runs)
    table.to_csv(sys.argv[2], sep="\t", index=False)
    print(f"runs {len(runs)} comparisons {len(table)} "
          f"passing {int(table['passes'].sum())}")
    failing = table[~table["passes"]]
    print(failing[["scenario", "statistic", "py_mean", "r_mean",
                   "rel_diff"]].to_string(index=False))


if __name__ == "__main__":
    main()
