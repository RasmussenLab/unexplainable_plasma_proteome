#!/usr/bin/env python3
# File: abundance_core_vs_other.py
# Purpose: relative abundance rank and proportion of samples below the limit of detection
#          for the core 96 versus the comparison set (Supplementary Figure 1c and 1d).
# Usage:   python abundance_core_vs_other.py [--data-dir DIR]
# Outputs: results/abundance_core_vs_other_stats.csv, results/abundance_core_vs_other.csv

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
    no_pqtl, no_var, no_corr = ac.make_flags(df)
    df["in_core_96"] = no_pqtl & no_var & no_corr
    print(f"Core targets: {int(df['in_core_96'].sum())} of {len(df)}")

    rows = []
    for name, col, label in MEASURES:
        core = df.loc[df["in_core_96"], col].dropna()
        other = df.loc[~df["in_core_96"], col].dropna()
        stat, pval = mannwhitneyu(core, other, alternative="two-sided")
        a, b = describe(core), describe(other)
        rows.append({"measure": name, "label": label,
                     "n_core": a["n"], "median_core": a["median"],
                     "q1_core": a["q1"], "q3_core": a["q3"],
                     "n_other": b["n"], "median_other": b["median"],
                     "q1_other": b["q1"], "q3_other": b["q3"],
                     "mannwhitney_p": pval})
        print(f"\n{label}")
        print(f"  core   n = {a['n']:4d}  median {a['median']:.4g}"
              f"  IQR {a['q1']:.4g}-{a['q3']:.4g}")
        print(f"  other  n = {b['n']:4d}  median {b['median']:.4g}"
              f"  IQR {b['q1']:.4g}-{b['q3']:.4g}")
        print(f"  Mann-Whitney p = {pval:.3g}")

    pd.DataFrame(rows).to_csv(results_dir / "abundance_core_vs_other_stats.csv", index=False)

    plot_df = df[["Assay", "in_core_96"] + [c for _, c, _ in MEASURES]]
    plot_df = plot_df.rename(columns={c: n for n, c, _ in MEASURES})
    plot_df.to_csv(results_dir / "abundance_core_vs_other.csv", index=False)

    print("\nWritten to:")
    print(" ", results_dir / "abundance_core_vs_other_stats.csv")
    print(" ", results_dir / "abundance_core_vs_other.csv")


if __name__ == "__main__":
    main()
