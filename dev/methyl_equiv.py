"""
methyl_equiv.py

One equivalence run of WP19 for the methylation simulator: the dataset
comes from wp18p_sim.py (py) or from IsoMethSim (r, folder written by
sim_methyl.R). Both are summarised and tested with QB-trend and W-slope
as in WP18p (prior without the separated CpGs, deviance test), with
Benjamini-Hochberg at 5 %.

Usage: python methyl_equiv.py GEN N REGIME PROFILE SEED R_DIR OUT_TSV

Version: 1.0
Author: Adrian Berenguer-Agustí (I2SysBio-CSIC)
Date: 2026-11-17
"""

import sys
from pathlib import Path

import bb_fit
import numpy as np
import pandas as pd
import wp18p_sim
from wp18n_run import separated_classes

# Nominal false discovery rate of the calls.
FDR = 0.05


def bh_calls(p_values: np.ndarray, level: float) -> np.ndarray:
    """Benjamini-Hochberg calls.

    Args:
        p_values: P-values (NaN never called).
        level: Nominal false discovery rate.

    Returns:
        Whether each test is called.
    """
    p = np.where(np.isnan(p_values), 1.0, p_values)
    order = np.argsort(p)
    ranked = p[order] * len(p) / np.arange(1, len(p) + 1)
    passed = np.flatnonzero(ranked <= level)
    calls = np.zeros(len(p), dtype=bool)
    if len(passed) > 0:
        calls[order[:passed[-1] + 1]] = True
    result = calls

    return result


def r_dataset(r_dir: Path) -> dict:
    """Read the tables written by sim_methyl.R.

    Args:
        r_dir: Folder with meth.tsv.gz, design.tsv and truth.tsv.gz.

    Returns:
        ``y``, ``m``, ``in_b`` and ``truth``, as wp18p_sim.simulate.
    """
    meth = pd.read_csv(r_dir / "meth.tsv.gz", sep="\t")
    design = pd.read_csv(r_dir / "design.tsv", sep="\t")
    truth = pd.read_csv(r_dir / "truth.tsv.gz", sep="\t")
    samples = design["sample"].tolist()
    result = {
        "y": meth[[f"y_{s}" for s in samples]].to_numpy(),
        "m": meth[[f"m_{s}" for s in samples]].to_numpy(),
        "in_b": (design["group"] == "B").to_numpy(),
        "truth": truth.assign(dmc=truth["dmc"].astype(str) == "True"),
    }

    return result


def evaluate(data: dict) -> dict[str, float]:
    """Summary statistics and calls of QB-trend and W-slope.

    Args:
        data: ``y``, ``m``, ``in_b`` and ``truth``.

    Returns:
        Statistic name to value.
    """
    y, m, in_b = data["y"], data["m"], data["in_b"]
    dmc = data["truth"]["dmc"].to_numpy()
    p_hat = y / m
    group_a = ~in_b
    null = ~dmc
    # Excess variance of the level between samples of group A over the
    # binomial variance, for the null CpGs: (1 + (m - 1) rho) - 1.
    binomial = (p_hat[:, group_a].mean(axis=1)
                * (1 - p_hat[:, group_a].mean(axis=1))
                / m[:, group_a].mean(axis=1))
    ratio = p_hat[:, group_a].var(axis=1, ddof=1) / np.maximum(binomial,
                                                                1e-12)
    usable = null & (binomial > 0)
    design = np.column_stack([np.ones(len(in_b)), in_b.astype(float)])
    tested = np.array([1])
    separated = separated_classes(y, m, in_b)
    qb = bb_fit.fit_qb_usage(y, m, design, tested, "trend",
                             prior_units=~separated, test="lrt")
    slope, _ = bb_fit.fit_williams_usage(
        y, m, design, tested, rho_mode="slope", floor=False,
        prior_units=~separated, test="lrt")
    result = {
        "units_kept": len(dmc), "dmc_kept": int(dmc.sum()),
        "median_coverage": float(np.median(m)),
        "mean_level": float(p_hat[:, group_a].mean()),
        "median_var_ratio": float(np.median(ratio[usable])),
        "q90_var_ratio": float(np.quantile(ratio[usable], 0.9)),
        "separated_share": float(separated.mean()),
    }
    for label, fit in (("QB-trend", qb), ("W-slope", slope)):
        calls = bh_calls(fit.p_value, FDR)
        n_calls = int(calls.sum())
        result[f"{label}.fdp"] = (float((calls & ~dmc).sum() / n_calls)
                                  if n_calls else 0.0)
        result[f"{label}.tpr"] = float((calls & dmc).sum()
                                       / max(dmc.sum(), 1))

    return result


def main() -> None:
    """Evaluate one dataset and write its row."""
    if len(sys.argv) != 8 or sys.argv[1] not in ("py", "r"):
        raise SystemExit("Usage: python methyl_equiv.py py|r N REGIME "
                         "PROFILE SEED R_DIR OUT_TSV")
    gen, n, regime, profile = (sys.argv[1], int(sys.argv[2]), sys.argv[3],
                               sys.argv[4])
    seed = int(sys.argv[5])
    if gen == "py":
        data = wp18p_sim.simulate(regime, profile, n, seed, False,
                                  wp18p_sim.DEFAULT_UNITS)
    else:
        data = r_dataset(Path(sys.argv[6]))
    row = {"label0": gen, "label1": n, "label2": regime, "label3": profile,
           "label4": seed}
    row.update(evaluate(data))
    pd.DataFrame([row]).to_csv(sys.argv[7], sep="\t", index=False)


if __name__ == "__main__":
    main()
