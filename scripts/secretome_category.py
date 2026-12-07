#!/usr/bin/env python3
# File: secretome_category.py
# Purpose: count the HPA secretome categories (hpa_secretome_category, added by
#          ms_qtl_overlap) in the core 96 and in the comparison set.
# Usage:   python secretome_category.py [--data-dir DIR]
# Outputs: results/category_counts.csv

import argparse
from pathlib import Path
import sys

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
import analysis_common as ac

ANNOTATED = "olink_assay_summary_evidence_inaccuracies_annotated_with_evidence.xlsx"


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--data-dir", default=None)
    p.add_argument("--annotated", default=ANNOTATED)
    args = p.parse_args()

    data_dir = ac.resolve_data_dir(args.data_dir)
    results_dir = ac.resolve_results_dir(data_dir)
    df = pd.read_excel(Path(data_dir) / args.annotated)
    is_core = df["core_all_true"].astype(bool)

    n_core, n_other = int(is_core.sum()), int((~is_core).sum())
    assert n_core == 96 and n_other == 2827, f"core {n_core}, other {n_other}"

    core = df.loc[is_core, "hpa_secretome_category"].value_counts()
    other = df.loc[~is_core, "hpa_secretome_category"].value_counts()
    out = pd.DataFrame({
        "category": ac.SECRETOME_CATEGORIES,
        "n_core": [int(core.get(c, 0)) for c in ac.SECRETOME_CATEGORIES],
        "n_other": [int(other.get(c, 0)) for c in ac.SECRETOME_CATEGORIES],
    })
    out["pct_core"] = 100 * out["n_core"] / n_core
    out["pct_other"] = 100 * out["n_other"] / n_other
    out["n_total"] = out["n_core"] + out["n_other"]
    assert out["n_total"].sum() == len(df)

    print(f"HPA secretome category, core (n={n_core}) vs other (n={n_other}):")
    for _, r in out.iterrows():
        print(f"  {r['category']:26s} core {r['n_core']:3d} ({r['pct_core']:4.1f}%)  "
              f"other {r['n_other']:4d} ({r['pct_other']:4.1f}%)  total {r['n_total']:4d}")

    out = out[["category", "n_core", "pct_core", "n_other", "pct_other", "n_total"]]
    out.to_csv(results_dir / "category_counts.csv", index=False)
    print("Written to:", results_dir / "category_counts.csv")


if __name__ == "__main__":
    main()
