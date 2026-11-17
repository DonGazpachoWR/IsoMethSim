"""
paired_equiv.py

One equivalence run of WP19 for the paired design: the dataset comes
from ``simulate`` of wp18pp_sim.py (py; beta-binomial classes with
logit pi_ij = mu_i + d_ij, no signal) or from IsoMethSim (r, folder
written by sim_paired.R). Both are summarised and fitted with the
design donor + type as in ``run_paired`` of wp18pp_sim.py: W-slope with
and without the dispersion floor and the plain quasi-binomial test,
with their null rejection rates.

Usage: python paired_equiv.py GEN DONORS TYPES RHO SEED UNITS R_DIR
       OUT_TSV

Version: 1.0
Author: Adrian Berenguer-Agustí (I2SysBio-CSIC)
Date: 2026-11-17
"""

import sys
from pathlib import Path

import bb_fit
import numpy as np
import pandas as pd
import wp18pp_sim
from pytappas.usage.model import fit_binary_usage


def python_dataset(donors: int, types: int, rho: float, seed: int,
                   units: int) -> dict:
    """Simulate one replicate with wp18pp_sim.simulate.

    Args:
        donors: Number of donors.
        types: Number of conditions (cell types).
        rho: Intra-class correlation.
        seed: Seed of the replicate.
        units: Number of classes.

    Returns:
        ``y`` and ``m`` (classes x samples) and the ``donor`` and
        ``type`` code of every sample.
    """
    rng = np.random.default_rng([wp18pp_sim.BASE_SEED, donors, types,
                                 seed])
    successes, totals = wp18pp_sim.simulate(rng, units, donors, types, rho,
                                            True)
    result = {"y": successes, "m": totals,
              "donor": np.repeat(np.arange(donors), types),
              "type": np.tile(np.arange(types), donors)}

    return result


def r_dataset(r_dir: Path) -> dict:
    """Read the tables written by sim_paired.R.

    Args:
        r_dir: Folder with methylated, coverage and samples tables.

    Returns:
        The same keys as :func:`python_dataset`.
    """
    y = pd.read_csv(r_dir / "methylated.tsv.gz", sep="\t", index_col=0)
    m = pd.read_csv(r_dir / "coverage.tsv.gz", sep="\t", index_col=0)
    samples = pd.read_csv(r_dir / "samples.tsv", sep="\t")
    result = {"y": y.to_numpy(float), "m": m.to_numpy(float),
              "donor": pd.factorize(samples["donor"])[0],
              "type": pd.factorize(samples["group"])[0]}

    return result


def paired_design(donor: np.ndarray, cell_type: np.ndarray) -> np.ndarray:
    """Treatment-coded design donor + type for any sample order.

    Args:
        donor: Donor code of every sample (0 to K - 1).
        cell_type: Type code of every sample (0 to T - 1).

    Returns:
        Design, samples x (1 + K - 1 + T - 1); the type columns are the
        last T - 1.
    """
    n_donors = donor.max() + 1
    n_types = cell_type.max() + 1
    result = np.column_stack([
        np.ones(len(donor)),
        (donor[:, None] == np.arange(1, n_donors)).astype(float),
        (cell_type[:, None] == np.arange(1, n_types)).astype(float),
    ])

    return result


def donor_correlation(data: dict) -> float:
    """Median correlation between the first two types across donors.

    The empirical logit of every class and sample is centred on the
    mean of its type; the correlation of the residuals of the first
    two types across donors measures the shared donor effect.

    Args:
        data: Output of :func:`python_dataset` or :func:`r_dataset`.

    Returns:
        Median correlation over the classes with variable residuals.
    """
    y, m = data["y"], data["m"]
    logit = np.log((y + 0.5) / (m - y + 0.5))
    parts = []
    for code in (0, 1):
        columns = np.flatnonzero(data["type"] == code)
        order = columns[np.argsort(data["donor"][columns])]
        block = logit[:, order]
        parts.append(block - block.mean(axis=1, keepdims=True))
    first, second = parts
    norm = np.sqrt((first ** 2).sum(axis=1) * (second ** 2).sum(axis=1))
    usable = norm > 0
    corr = (first * second).sum(axis=1)[usable] / norm[usable]
    result = float(np.median(corr))

    return result


def evaluate(data: dict, rho: float) -> dict[str, float]:
    """Descriptive statistics and null rejection rates.

    Args:
        data: Output of :func:`python_dataset` or :func:`r_dataset`.
        rho: True intra-class correlation.

    Returns:
        Statistic name to value.
    """
    y, m = data["y"], data["m"]
    design = paired_design(data["donor"], data["type"])
    n_types = data["type"].max() + 1
    tested = np.arange(design.shape[1] - n_types + 1, design.shape[1])
    slope, rho_hat = bb_fit.fit_williams_usage(y, m, design, tested,
                                               "trend", "slope", False)
    floored, _ = bb_fit.fit_williams_usage(y, m, design, tested, "trend",
                                           "slope", True)
    plain = fit_binary_usage(y, m, design, tested, "trend")
    result = {
        "median_total": float(np.median(m)),
        "mean_total": float(np.mean(m)),
        "mean_level": float(np.mean(y / m)),
        "donor_corr": donor_correlation(data),
        "rho_hat": float(np.median(rho_hat)),
        "rho_ratio": float(np.median(rho_hat)) / rho,
        "rho_mean": float(np.mean(rho_hat)),
        "rho_q25": float(np.quantile(rho_hat, 0.25)),
        "rho_q75": float(np.quantile(rho_hat, 0.75)),
        "df_prior": float(slope.df_prior),
    }
    result.update(wp18pp_sim.rejection_rates(slope.p_value, "slope"))
    result.update(wp18pp_sim.rejection_rates(floored.p_value,
                                             "slope_floor"))
    result.update(wp18pp_sim.rejection_rates(plain.p_value, "qb"))

    return result


def main() -> None:
    """Evaluate one dataset and write its row."""
    if len(sys.argv) != 9 or sys.argv[1] not in ("py", "r"):
        raise SystemExit("Usage: python paired_equiv.py py|r DONORS TYPES "
                         "RHO SEED UNITS R_DIR OUT_TSV")
    gen = sys.argv[1]
    donors, types = int(sys.argv[2]), int(sys.argv[3])
    rho, seed, units = float(sys.argv[4]), int(sys.argv[5]), int(sys.argv[6])
    if gen == "py":
        data = python_dataset(donors, types, rho, seed, units)
    else:
        data = r_dataset(Path(sys.argv[7]))
    row = {"label0": gen, "label1": donors, "label2": types, "label3": rho,
           "label4": seed}
    row.update(evaluate(data, rho))
    pd.DataFrame([row]).to_csv(sys.argv[8], sep="\t", index=False)


if __name__ == "__main__":
    main()
