"""
apa_equiv.py

One equivalence run of WP19 for the 3' end usage simulator: the dataset
comes from wp12_apa_sim.py (py, regenerated in memory with its
functions and seeds) or from IsoMethSim (r, folder written by
sim_end.R). Both are summarised (layout, artefacts, end metrics) and
analysed with ``run_apa`` of pytappas, as in WP12, with the filters
none, intrapriming and strict (A content threshold 60) and an oracle
that removes exactly the artefacts.

Usage: python apa_equiv.py GEN N ARTEFACTS SEED R_DIR POOL_DIR BASE_DIR
       OUT_TSV

Version: 1.0
Author: Adrian Berenguer-Agustí (I2SysBio-CSIC)
Date: 2026-11-17
"""

import sys
from pathlib import Path

import numpy as np
import pandas as pd
import wp12_apa_sim as apa
from pytappas.usage.ends import classify_ends, run_apa
from wp12_common import gene_metrics, simulate_base, two_group_model

# Filters compared: label, mode and A content threshold.
MODES = (("none", "none", 60.0), ("intrapriming", "intrapriming", 60.0),
         ("strict", "strict", 60.0), ("oracle", "none", 60.0))
# A content (%) from which an end counts as A-rich in the summaries.
A_RICH = 60.0


def python_dataset(n: int, artefacts: str, seed: int, pool_dir: Path,
                   base_dir: Path) -> dict:
    """Simulate one scenario with the functions of wp12_apa_sim.py.

    Args:
        n: Samples per group.
        artefacts: ``balanced`` or ``shifted``.
        seed: Seed of the scenario.
        pool_dir: Folder with the pools of end metrics.
        base_dir: Folder with ``base_tx.tsv.gz``.

    Returns:
        ``counts``, ``ends`` (end table), ``is_artefact``, ``cluster``,
        ``metrics`` and ``truth`` (true APA per gene).
    """
    pools = {name: pd.read_csv(pool_dir / f"{name}_ends.tsv.gz", sep="\t",
                               index_col=0)
             for name in ("true", "artefact")}
    tx, counts = simulate_base(base_dir, n, seed)
    layout = apa.assign_clusters(tx, np.random.default_rng([seed, 96]))
    truth = apa.apa_truth(tx, layout)
    counts, layout = apa.add_artefacts(
        counts, layout, n, artefacts == "shifted",
        np.random.default_rng([seed, n, 95]))
    metrics = apa.draw_metrics(layout, pools,
                               np.random.default_rng([seed, 94]))
    result = {"counts": counts, "ends": apa.end_table(layout),
              "is_artefact": layout["is_artefact"].astype(bool),
              "cluster": layout["cluster"], "metrics": metrics,
              "truth": truth}

    return result


def r_dataset(r_dir: Path) -> dict:
    """Read the tables written by sim_end.R.

    Args:
        r_dir: Folder with counts, ends and genes tables.

    Returns:
        The same keys as :func:`python_dataset`.
    """
    counts = pd.read_csv(r_dir / "counts.tsv.gz", sep="\t", index_col=0)
    table = pd.read_csv(r_dir / "ends.tsv.gz", sep="\t", index_col=0)
    genes = pd.read_csv(r_dir / "genes.tsv.gz", sep="\t", index_col=0)
    minus = (table["strand"] == "-").to_numpy()
    ends = pd.DataFrame({
        "gene": table["gene_id"].to_numpy(), "chrom": table["chrom"],
        "strand": table["strand"], "pas": table["pas"],
        "oriented": np.where(minus, -table["pas"], table["pas"]),
    }, index=table.index)
    metrics = table[["perc_a", "within_site", "site_distance", "motif"]]
    result = {"counts": counts, "ends": ends,
              "is_artefact": table["is_artefact"].astype(bool),
              "cluster": table["cluster"], "metrics": metrics,
              "truth": genes["apa"].astype(bool)}

    return result


def describe(data: dict, n: int) -> dict[str, float]:
    """Descriptive statistics of a simulated dataset.

    Args:
        data: Output of :func:`python_dataset` or :func:`r_dataset`.
        n: Samples per group.

    Returns:
        Statistic name to value.
    """
    counts = data["counts"]
    artefact = data["is_artefact"].reindex(counts.index).to_numpy()
    ends = data["ends"].reindex(counts.index)
    cluster = data["cluster"].reindex(counts.index)
    metrics = data["metrics"].reindex(counts.index)
    true_ends = ends[~artefact]
    n_clusters = (cluster[~artefact].groupby(true_ends["gene"]).max() + 1)
    oriented = true_ends["oriented"].groupby(true_ends["gene"])
    span = (oriented.max() - oriented.min())[n_clusters > 1]
    art_counts = counts[artefact]
    total = counts.to_numpy(float).sum()
    result = {
        "isoforms": int((~artefact).sum()),
        "genes": int(true_ends["gene"].nunique()),
        "apa_genes": int(data["truth"].sum()),
        "apa_share": float(data["truth"].mean()),
        "mean_clusters": float(n_clusters.mean()),
        "multi_cluster_share": float((n_clusters > 1).mean()),
        "mean_span": float(span.mean()),
        "artefacts": int(artefact.sum()),
        "count_per_sample": total / counts.shape[1],
        "artefact_count_share": float(art_counts.to_numpy(float).sum()
                                      / total),
        "artefact_log_fold": float(np.log(
            art_counts.iloc[:, n:].to_numpy(float).sum()
            / art_counts.iloc[:, :n].to_numpy(float).sum())),
        "artefact_zero_share": float((art_counts.to_numpy() == 0).mean()),
        "true_mean_perc_a": float(metrics["perc_a"][~artefact].mean()),
        "artefact_mean_perc_a": float(metrics["perc_a"][artefact].mean()),
        "true_a_rich": float((metrics["perc_a"][~artefact]
                              >= A_RICH).mean()),
        "artefact_site": float(metrics["within_site"][artefact]
                               .astype(bool).mean()),
    }

    return result


def evaluate(data: dict, n: int) -> dict[str, float]:
    """Run run_apa with every filter, as wp12_apa_sim.py.

    Args:
        data: Output of :func:`python_dataset` or :func:`r_dataset`.
        n: Samples per group.

    Returns:
        ``<mode>.<metric>`` for tested, called, FDP, sensitivity, true
        ends removed and artefacts kept.
    """
    counts = data["counts"]
    is_artefact = data["is_artefact"].reindex(counts.index)
    model = two_group_model(n)
    conditions = pd.Series(np.repeat(["A", "B"], n))
    result = {}
    for label, mode, max_perc_a in MODES:
        flags = classify_ends(data["metrics"], counts.index, mode,
                              max_perc_a)
        if label == "oracle":
            flags["kept"] = ~is_artefact.to_numpy()
        apa_result = run_apa(counts, data["ends"], flags, model,
                             conditions)
        genes = apa_result.usage.genes.set_index("gene")
        metrics = gene_metrics(genes["significant"], data["truth"])
        kept = flags["kept"].to_numpy()
        art = is_artefact.to_numpy()
        metrics["true_ends_removed"] = float((~kept & ~art).sum()
                                             / (~art).sum())
        metrics["artefacts_kept"] = float((kept & art).sum() / art.sum())
        result.update({f"{label}.{key}": value
                       for key, value in metrics.items()})

    return result


def main() -> None:
    """Summarise and evaluate one dataset and write its row."""
    if len(sys.argv) != 9 or sys.argv[1] not in ("py", "r"):
        raise SystemExit("Usage: python apa_equiv.py py|r N ARTEFACTS SEED "
                         "R_DIR POOL_DIR BASE_DIR OUT_TSV")
    gen, n, artefacts, seed = (sys.argv[1], int(sys.argv[2]), sys.argv[3],
                               int(sys.argv[4]))
    if gen == "py":
        data = python_dataset(n, artefacts, seed, Path(sys.argv[6]),
                              Path(sys.argv[7]))
    else:
        data = r_dataset(Path(sys.argv[5]))
    row = {"label0": gen, "label1": n, "label2": artefacts, "label3": "apa",
           "label4": seed}
    row.update(describe(data, n))
    row.update(evaluate(data, n))
    pd.DataFrame([row]).to_csv(sys.argv[8], sep="\t", index=False)


if __name__ == "__main__":
    main()
