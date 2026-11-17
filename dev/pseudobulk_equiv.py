"""
pseudobulk_equiv.py

One equivalence run of WP19 for the pseudobulk simulator: the cells come
from wp12_pseudobulk_sim.py (py) or from IsoMethSim (r, folder written by
sim_pseudobulk.R), and both are evaluated as in the WP12 calibration:
the usage model on the pseudobulk counts and on the cells taken as
replicates, with the gene FDP and sensitivity.

Usage: python pseudobulk_equiv.py GEN DONORS SEED BASE_DIR R_DIR OUT_TSV

Version: 1.0
Author: Adrian Berenguer-Agustí (I2SysBio-CSIC)
Date: 2026-11-17
"""

import sys
from pathlib import Path

import numpy as np
import pandas as pd
import wp08_sim
import wp12_pseudobulk_sim as wp12
from pytappas.usage.analysis import run_usage
from pytappas.usage.incidence import expressed_isoforms, isoform_units
from pytappas.usage.pseudobulk import aggregate_cells
from scipy import io, sparse
from wp12_common import ZERO_TOL, gene_metrics, two_group_model


def python_cells(base_dir: Path, donors: int,
                 seed: int) -> tuple[sparse.csr_matrix, pd.DataFrame,
                                     pd.DataFrame]:
    """Simulate the cells as wp12_pseudobulk_sim.py.

    Args:
        base_dir: Folder with base_tx.tsv.gz.
        donors: Donors per group.
        seed: Seed of the dataset.

    Returns:
        Cells x transcripts counts, the cell table and the transcript
        table with ``gene``, ``prop`` and ``prop2``.
    """
    base = pd.read_csv(base_dir / "base_tx.tsv.gz", sep="\t", index_col=0)
    feats = pd.DataFrame({"feature": [], "gene": [], "cat": [], "tx": []},
                         dtype=str)
    wp08_sim.REPLICAS = wp12.REPLICAS
    tx, _ = wp08_sim.expand_base(base, feats)
    tx = wp08_sim.assign_dtu(tx, np.random.default_rng(seed))
    counts, cells = wp12.simulate_cells(
        tx, donors, np.random.default_rng([seed, donors, 93]))
    result = (counts, cells, tx)

    return result


def r_cells(r_dir: Path) -> tuple[sparse.csr_matrix, pd.DataFrame,
                                  pd.DataFrame]:
    """Read the cells written by sim_pseudobulk.R.

    Args:
        r_dir: Folder with counts.mtx, cells.tsv and tx.tsv.

    Returns:
        Cells x transcripts counts, the cell table and the transcript
        table, as :func:`python_cells`.
    """
    counts = sparse.csr_matrix(io.mmread(r_dir / "counts.mtx").T)
    cells = pd.read_csv(r_dir / "cells.tsv", sep="\t", index_col=0)
    cells["cell_type"] = "T"
    tx = pd.read_csv(r_dir / "tx.tsv", sep="\t", index_col=0)
    result = (counts, cells, tx)

    return result


def evaluate(counts: sparse.csr_matrix, cells: pd.DataFrame,
             tx: pd.DataFrame) -> dict[str, float]:
    """Evaluate pseudobulk and cells as the WP12 calibration.

    Args:
        counts: Cells x transcripts counts.
        cells: Cell table with ``sample`` and ``cell_type``.
        tx: Transcript table with ``gene``, ``prop`` and ``prop2``.

    Returns:
        Statistic name to value.
    """
    matrices, summary = aggregate_cells(counts, cells.index.to_numpy(),
                                        tx.index.to_numpy(), cells,
                                        wp12.MIN_CELLS)
    bulk = matrices["T"]
    isoforms = expressed_isoforms(bulk, tx["gene"])
    kept = tx.loc[isoforms.index]
    delta = (kept["prop2"] / kept.groupby("gene")["prop2"].transform("sum")
             - kept["prop"] / kept.groupby("gene")["prop"].transform("sum"))
    truth = delta.abs().groupby(kept["gene"]).max() > ZERO_TOL
    units = isoform_units(isoforms)
    n_a = int(summary["sample"].str.startswith("A").sum())
    pb = run_usage(bulk, isoforms, units,
                   two_group_model(n_a, len(bulk.columns) - n_a),
                   pd.Series([name[0] for name in bulk.columns]))
    pb_metrics = gene_metrics(pb.genes.set_index("gene")["significant"],
                              truth)
    columns = tx.index.get_indexer(isoforms.index)
    cell_counts = pd.DataFrame(counts[:, columns].T.toarray(),
                               index=isoforms.index, columns=cells.index)
    group = cells["sample"].str[0].to_numpy()
    sc = run_usage(cell_counts, isoforms, units,
                   two_group_model(int((group == "A").sum()),
                                   int((group == "B").sum())),
                   pd.Series(group))
    sc_metrics = gene_metrics(sc.genes.set_index("gene")["significant"],
                              truth)
    result = {
        "cells": len(cells), "true_genes": int(truth.sum()),
        "tested": pb_metrics["tested"],
        "median_gene_reads_per_cell": float(np.median(
            cell_counts.groupby(isoforms.to_numpy()).sum().mean(axis=1))),
        "pb_called": pb_metrics["called"], "pb_fdp": pb_metrics["fdp"],
        "pb_sensitivity": pb_metrics["sensitivity"],
        "cells_fdp": sc_metrics["fdp"],
        "cells_sensitivity": sc_metrics["sensitivity"],
    }

    return result


def main() -> None:
    """Evaluate one dataset and write its row."""
    if len(sys.argv) != 7 or sys.argv[1] not in ("py", "r"):
        raise SystemExit("Usage: python pseudobulk_equiv.py py|r DONORS "
                         "SEED BASE_DIR R_DIR OUT_TSV")
    gen, donors, seed = sys.argv[1], int(sys.argv[2]), int(sys.argv[3])
    if gen == "py":
        data = python_cells(Path(sys.argv[4]), donors, seed)
    else:
        data = r_cells(Path(sys.argv[5]))
    row = {"label0": gen, "label1": donors, "label2": "pb",
           "label3": "cells", "label4": seed}
    row.update(evaluate(*data))
    pd.DataFrame([row]).to_csv(sys.argv[6], sep="\t", index=False)


if __name__ == "__main__":
    main()
