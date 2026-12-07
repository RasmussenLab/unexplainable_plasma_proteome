#!/usr/bin/env python3
# File: abundance_by_correlation.py
# Purpose: relative abundance rank and proportion of samples below the limit of detection
#          for targets with versus without an Olink-SomaScan correlation (Supplementary
#          Figure 1c and 1d).
# Usage:   python abundance_by_correlation.py [--data-dir DIR]
# Outputs: results/abundance_by_correlation_stats.csv, results/abundance_by_correlation.csv

import argparse
from pathlib import Path
import sys

import pandas as pd
from scipy.stats import mannwhitneyu

sys.path.insert(0, str(Path(__file__).resolve().parent))
import analysis_common as ac

MEASURES = [
    ("abundance_rank_olink", "smp_quantile_in_olink", "Relative abundance rank (Olink)"),
    ("below_lod_pct", "missing_pct", "Samples below LOD [%]"),
]


def describe(values):
    return {"n": len(values), "median": values.median(),
            "q1": values.quantile(0.25), "q3": values.quantile(0.75)}


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--data-dir", default=None)
    args = p.parse_args()

    data_dir = ac.resolve_data_dir(args.data_dir)
    results_dir = ac.resolve_results_dir(data_dir)

    df = ac.load_assay_table(data_dir)
    # Targets with a SomaScan counterpart, so the correlation criterion is evaluable.
    df = df[df["olink_smpnorm_corr"].notna()].copy()
    df["soma_olink_correlated"] = ~df["no_corr"].astype(bool)
    print(f"Targets with SomaScan data: {len(df)}")

    rows = []
    for name, col, label in MEASURES:
        no_corr = df.loc[~df["soma_olink_correlated"], col].dropna()
        corr = df.loc[df["soma_olink_correlated"], col].dropna()
        stat, pval = mannwhitneyu(no_corr, corr, alternative="two-sided")
        a, b = describe(no_corr), describe(corr)
        rows.append({"measure": name, "label": label,
                     "n_no_corr": a["n"], "median_no_corr": a["median"],
                     "q1_no_corr": a["q1"], "q3_no_corr": a["q3"],
                     "n_correlated": b["n"], "median_correlated": b["median"],
                     "q1_correlated": b["q1"], "q3_correlated": b["q3"],
                     "mannwhitney_p": pval})
        print(f"\n{label}")
        print(f"  no SomaScan correlation  n = {a['n']:4d}  median {a['median']:.4g}"
              f"  IQR {a['q1']:.4g}-{a['q3']:.4g}")
        print(f"  correlated               n = {b['n']:4d}  median {b['median']:.4g}"
              f"  IQR {b['q1']:.4g}-{b['q3']:.4g}")
        print(f"  Mann-Whitney p = {pval:.3g}")

    pd.DataFrame(rows).to_csv(results_dir / "abundance_by_correlation_stats.csv", index=False)

    plot_df = df[["Assay", "soma_olink_correlated"] + [c for _, c, _ in MEASURES]]
    plot_df = plot_df.rename(columns={c: n for n, c, _ in MEASURES})
    plot_df.to_csv(results_dir / "abundance_by_correlation.csv", index=False)

    print("\nWritten to:")
    print(" ", results_dir / "abundance_by_correlation_stats.csv")
    print(" ", results_dir / "abundance_by_correlation.csv")


if __name__ == "__main__":
    main()
