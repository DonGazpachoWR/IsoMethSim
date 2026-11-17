"""
usage_stats.py

Summary statistics of one isoform usage dataset in the WP08 format, to
compare the datasets of wp08_sim.py and of IsoMethSim (SimIsoUsage):
sizes, truth, depth, library sizes, quantification overdispersion and
the negative binomial dispersion of the null transcripts.

Usage: python usage_stats.py SIM_DIR OUT_TSV LABEL...

Version: 1.0
Author: Adrian Berenguer-Agustí (I2SysBio-CSIC)
Date: 2026-11-17
"""

import sys
from pathlib import Path

import numpy as np
import pandas as pd

# Minimum mean count of a transcript in group A to enter the dispersion
# statistic, so that Poisson noise does not dominate it.
MIN_MEAN_DISP = 10.0


def dataset_stats(sim_dir: Path) -> dict[str, float]:
    """Compute the summary statistics of one dataset.

    Args:
        sim_dir: Folder written by wp08_sim.py or write_usage_dataset.

    Returns:
        Statistic name to value.

    Raises:
        FileNotFoundError: If a table of the dataset is missing.
    """
    for name in ("counts.tsv.gz", "tx.tsv.gz", "genes.tsv.gz",
                 "classes.tsv.gz"):
        if not (sim_dir / name).exists():
            raise FileNotFoundError(f"Missing {name} in {sim_dir}")
    counts = pd.read_csv(sim_dir / "counts.tsv.gz", sep="\t", index_col=0)
    tx = pd.read_csv(sim_dir / "tx.tsv.gz", sep="\t", index_col=0)
    genes = pd.read_csv(sim_dir / "genes.tsv.gz", sep="\t", index_col=0)
    classes = pd.read_csv(sim_dir / "classes.tsv.gz", sep="\t",
                          index_col=0)
    dtu = genes["dtu"].astype(str) == "True"
    group_a = counts.loc[:, counts.columns.str.startswith("A_")]
    gene_total = counts.mean(axis=1).groupby(tx["gene"]).sum()
    library = counts.sum(axis=0)
    null_tx = ~tx["gene"].map(dtu).to_numpy() & (
        genes["de_fold"].reindex(tx["gene"]).to_numpy() == 1)
    mean_a = group_a.mean(axis=1).to_numpy()
    var_a = group_a.var(axis=1, ddof=1).to_numpy()
    usable = null_tx & (mean_a >= MIN_MEAN_DISP)
    nb_disp = (var_a[usable] - mean_a[usable]) / mean_a[usable] ** 2
    result = {
        "transcripts": len(counts),
        "genes": len(genes),
        "dtu_genes": int(dtu.sum()),
        "classes": len(classes),
        "changed_classes": int((classes["delta_u"].abs() > 1e-9).sum()),
        "median_gene_total": float(gene_total.median()),
        "library_cv": float(library.std(ddof=1) / library.mean()),
        "median_od": float(tx["od"].median()),
        "median_nb_disp": float(np.median(nb_disp)),
        "q90_nb_disp": float(np.quantile(nb_disp, 0.9)),
    }

    return result


def main() -> None:
    """Write the statistics of one dataset with its labels."""
    if len(sys.argv) < 3:
        raise SystemExit("Usage: python usage_stats.py SIM_DIR OUT_TSV "
                         "LABEL...")
    stats = dataset_stats(Path(sys.argv[1]))
    row = {f"label{i}": label for i, label in enumerate(sys.argv[3:])}
    row.update(stats)
    pd.DataFrame([row]).to_csv(sys.argv[2], sep="\t", index=False)


if __name__ == "__main__":
    main()
