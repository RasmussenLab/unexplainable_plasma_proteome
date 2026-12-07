#!/usr/bin/env python3
# File: threshold_sensitivity.py
# Purpose: triple-intersection size across a grid of variance and correlation cutoffs,
#          with the pQTL criterion held fixed (Supplementary Figure 1b).
# Usage:   python threshold_sensitivity.py [--data-dir DIR]
#              [--var-cutoffs 0.95 0.98 0.99 0.995] [--corr-cutoffs 0.05 0.1 0.2]
# Outputs: results/threshold_sensitivity.csv
#          results/threshold_sensitivity_heatmap.png and .pdf

import argparse
from pathlib import Path
import sys

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

sys.path.insert(0, str(Path(__file__).resolve().parent))
import analysis_common as ac


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--data-dir", default=None)
    p.add_argument("--var-cutoffs", type=float, nargs="+", default=[0.95, 0.98, 0.99, 0.995])
    p.add_argument("--corr-cutoffs", type=float, nargs="+", default=[0.05, 0.1, 0.2])
    args = p.parse_args()

    data_dir = ac.resolve_data_dir(args.data_dir)
    results_dir = ac.resolve_results_dir(data_dir)
    df = ac.load_assay_table(data_dir)

    rows = []
    grid = pd.DataFrame(index=args.var_cutoffs, columns=args.corr_cutoffs, dtype=float)
    print("Triple-intersection size (pQTL criterion held fixed):")
    for var_c in args.var_cutoffs:
        for corr_c in args.corr_cutoffs:
            no_pqtl, no_var, no_corr = ac.make_flags(df, var_c, corr_c)
            n = int((no_pqtl & no_var & no_corr).sum())
            grid.loc[var_c, corr_c] = n
            published = (abs(var_c - ac.VAR_CUTOFF_DEFAULT) < 1e-9 and
                         abs(corr_c - ac.CORR_CUTOFF_DEFAULT) < 1e-9)
            rows.append({"var_cutoff": var_c, "corr_cutoff": corr_c,
                         "is_published_cutoff": published, "intersection_size": n})
            print(f"  residual variance >{var_c}, |Spearman| <{corr_c}: n = {n}"
                  f"{'   <-- published cutoffs' if published else ''}")

    pd.DataFrame(rows).to_csv(results_dir / "threshold_sensitivity.csv", index=False)
    print(f"Range across the grid: {int(grid.values.min())} to {int(grid.values.max())}")
    print("Grid written to:", results_dir / "threshold_sensitivity.csv")

    fig, ax = plt.subplots(figsize=(6.5, 4.5))
    im = ax.imshow(grid.values, cmap="Reds", aspect="auto")
    ax.set_xticks(range(len(args.corr_cutoffs)),
                  [f"<{c}" for c in args.corr_cutoffs])
    ax.set_yticks(range(len(args.var_cutoffs)),
                  [f">{v}" for v in args.var_cutoffs])
    ax.set_xlabel("Absolute Spearman correlation cutoff")
    ax.set_ylabel("Residual variance cutoff")
    for i in range(grid.shape[0]):
        for j in range(grid.shape[1]):
            val = grid.values[i, j]
            ax.text(j, i, f"{int(val)}", ha="center", va="center",
                    color="white" if val > grid.values.max() * 0.6 else "black",
                    fontweight="bold")
    fig.colorbar(im, ax=ax, label="Targets in intersection")
    fig.tight_layout()
    out_png = results_dir / "threshold_sensitivity_heatmap.png"
    fig.savefig(out_png, dpi=150)
    fig.savefig(out_png.with_suffix(".pdf"))
    plt.close(fig)
    print("Heatmap written to:", out_png)


if __name__ == "__main__":
    main()
