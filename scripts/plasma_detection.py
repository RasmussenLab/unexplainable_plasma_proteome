#!/usr/bin/env python3
# File: plasma_detection.py
# Purpose: proportion of samples below the limit of detection for the core 96 versus the
#          comparison set (Pietzner et al. 2025a), and the Hartley et al. 2025 multi-tissue
#          below-LOD values for the core targets (Figure 1d).
# Usage:   python plasma_detection.py [--data-dir DIR]
# Outputs: results/plasma_detection_stats.csv

import argparse
from pathlib import Path
import sys

import pandas as pd
from scipy.stats import mannwhitneyu

sys.path.insert(0, str(Path(__file__).resolve().parent))
import analysis_common as ac

ANNOTATED = "olink_assay_summary_evidence_inaccuracies_annotated_with_evidence.xlsx"
HARTLEY_PREFIX = "hartle_"
HARTLEY_SUFFIX = "_percent_below_lod"


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--data-dir", default=None)
    args = p.parse_args()

    data_dir = ac.resolve_data_dir(args.data_dir)
    results_dir = ac.resolve_results_dir(data_dir)

    ann = pd.read_excel(Path(data_dir) / ANNOTATED)
    prox = ac.load_assay_table(data_dir)[["Assay", "missing_pct"]].drop_duplicates("Assay")
    df = ann.merge(prox, on="Assay", how="left")
    # Comparison set restricted to targets measured on both platforms.
    df = df[pd.to_numeric(df["olink_smpnorm_corr"], errors="coerce").notna()]
    is_core = df["core_all_true"].astype(bool)

    rows = []

    core = df.loc[is_core, "missing_pct"].dropna()
    other = df.loc[~is_core, "missing_pct"].dropna()
    stat, pval = mannwhitneyu(core, other, alternative="two-sided")
    rows.append({"source": "Pietzner et al. 2025a", "tissue": "plasma (UK Biobank)",
                 "n_core": len(core), "median_core": core.median(),
                 "n_other": len(other), "median_other": other.median(),
                 "mannwhitney_p": pval})
    print("Samples below LOD, core vs other (Pietzner et al. 2025a):")
    print(f"  core   n = {len(core):4d}  median {core.median():.2f}%")
    print(f"  other  n = {len(other):4d}  median {other.median():.2f}%")
    print(f"  Mann-Whitney p = {pval:.3g}")

    tissues = sorted(c for c in df.columns
                     if c.startswith(HARTLEY_PREFIX) and c.endswith(HARTLEY_SUFFIX))
    print("\nBelow LOD per tissue for the core targets (Hartley et al. 2025):")
    for col in tissues:
        tissue = col[len(HARTLEY_PREFIX):-len(HARTLEY_SUFFIX)]
        c = pd.to_numeric(df.loc[is_core, col], errors="coerce").dropna()
        o = pd.to_numeric(df.loc[~is_core, col], errors="coerce").dropna()
        rows.append({"source": "Hartley et al. 2025", "tissue": tissue,
                     "n_core": len(c), "median_core": c.median(),
                     "n_other": len(o), "median_other": o.median(),
                     "mannwhitney_p": pd.NA})
        print(f"  {tissue:9s} core n = {len(c):3d}  median {c.median():5.1f}%   "
              f"other n = {len(o):4d}  median {o.median():5.1f}%")

    out = pd.DataFrame(rows)
    out.to_csv(results_dir / "plasma_detection_stats.csv", index=False)
    print("\nWritten to:", results_dir / "plasma_detection_stats.csv")


if __name__ == "__main__":
    main()
