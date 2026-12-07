#!/usr/bin/env python3
# File: abundance_and_lod.py
# Purpose: relative abundance rank and proportion of samples below the limit of detection,
#          grouped by core-set membership (Supplementary Figure 1c and 1d) and by
#          cross-platform correlation.
# Usage:   python abundance_and_lod.py [--data-dir DIR]
# Outputs: results/abundance_and_lod_stats.csv, results/abundance_and_lod.csv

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


def compare(df, flag, labels, grouping, rows):
    for name, col, label in MEASURES:
        a = df.loc[df[flag], col].dropna()
        b = df.loc[~df[flag], col].dropna()
        stat, pval = mannwhitneyu(a, b, alternative="two-sided")
        x, y = describe(a), describe(b)
        rows.append({"grouping": grouping, "measure": name, "label": label,
                     "group_1": labels[0], "n_1": x["n"], "median_1": x["median"],
                     "q1_1": x["q1"], "q3_1": x["q3"],
                     "group_2": labels[1], "n_2": y["n"], "median_2": y["median"],
                     "q1_2": y["q1"], "q3_2": y["q3"],
                     "mannwhitney_p": pval})
        print(f"\n{label}")
        print(f"  {labels[0]:<16s} n = {x['n']:4d}  median {x['median']:.4g}"
              f"  IQR {x['q1']:.4g}-{x['q3']:.4g}")
        print(f"  {labels[1]:<16s} n = {y['n']:4d}  median {y['median']:.4g}"
              f"  IQR {y['q1']:.4g}-{y['q3']:.4g}")
        print(f"  Mann-Whitney p = {pval:.3g}")


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--data-dir", default=None)
    args = p.parse_args()

    data_dir = ac.resolve_data_dir(args.data_dir)
    results_dir = ac.resolve_results_dir(data_dir)

    df = ac.load_assay_table(data_dir)
    no_pqtl, no_var, no_corr = ac.make_flags(df)
    df["in_core_96"] = no_pqtl & no_var & no_corr
    df["soma_olink_correlated"] = ~no_corr

    rows = []

    print(f"### Core set versus comparison set ({len(df)} targets)")
    compare(df, "in_core_96", ("Core 96", "Other targets"), "core_96", rows)

    # Restricted to targets with a SomaScan counterpart, so the correlation is evaluable.
    soma = df[df["olink_smpnorm_corr"].notna()].copy()
    soma["no_soma_olink_corr"] = ~soma["soma_olink_correlated"]
    print(f"\n### Cross-platform correlation ({len(soma)} targets with SomaScan data)")
    compare(soma, "no_soma_olink_corr", ("No correlation", "Correlated"),
            "cross_platform_correlation", rows)

    pd.DataFrame(rows).to_csv(results_dir / "abundance_and_lod_stats.csv", index=False)

    cols = ["Assay", "in_core_96", "soma_olink_correlated"] + [c for _, c, _ in MEASURES]
    plot_df = df[cols].rename(columns={c: n for n, c, _ in MEASURES})
    # Blank, not False, where the correlation criterion could not be evaluated.
    plot_df["soma_olink_correlated"] = plot_df["soma_olink_correlated"].astype(object)
    plot_df.loc[df["olink_smpnorm_corr"].isna(), "soma_olink_correlated"] = pd.NA
    plot_df.to_csv(results_dir / "abundance_and_lod.csv", index=False)

    print("\nWritten to:")
    print(" ", results_dir / "abundance_and_lod_stats.csv")
    print(" ", results_dir / "abundance_and_lod.csv")


if __name__ == "__main__":
    main()
