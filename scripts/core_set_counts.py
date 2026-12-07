#!/usr/bin/env python3
# File: core_set_counts.py
# Purpose: the counts behind the core-set definition and Figure 1a-c, from the per-assay
#          table. Assays measured by more than one SomaScan aptamer are collapsed to one
#          representative row upstream (slice_max on olink_smpnorm_corr in
#          pqtl_overlap_and_plots.Rmd), so this table has one row per Olink assay.
# Usage:   python core_set_counts.py [--data-dir DIR]
# Outputs: results/core_set_counts.csv

import argparse
from pathlib import Path
import sys

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
import analysis_common as ac


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--data-dir", default=None)
    args = p.parse_args()

    data_dir = ac.resolve_data_dir(args.data_dir)
    results_dir = ac.resolve_results_dir(data_dir)
    df = ac.load_assay_table(data_dir)
    assert df["Assay"].is_unique, "the per-assay table must have one row per assay"

    no_pqtl, no_var, no_corr = ac.make_flags(df)
    has_soma = df["olink_smpnorm_corr"].notna()
    evaluable = ac.triple_universe_mask(df)

    counts = {
        "rows in per-assay table": len(df),
        "<1% variance explained": int(no_var.sum()),
        "no pQTL": int(no_pqtl.sum()),
        "<1% variance explained and no pQTL": int((no_var & no_pqtl).sum()),
        "targets with SomaScan data": int(has_soma.sum()),
        "all three criteria evaluable": int(evaluable.sum()),
        "<1% variance, no pQTL, with SomaScan data": int((no_var & no_pqtl & has_soma).sum()),
        "core (all three criteria)": int((no_pqtl & no_var & no_corr).sum()),
        "no SomaScan correlation plus >=1 other criterion":
            int((no_corr & (no_pqtl | no_var)).sum()),
        "Figure 1b: pQTL and/or >1% variance explained":
            int((evaluable & ~(no_pqtl & no_var)).sum()),
        "Figure 1b: neither": int((evaluable & no_pqtl & no_var).sum()),
    }
    bars = {
        "no SomaScan correlation only": int((no_corr & ~no_var & ~no_pqtl).sum()),
        "<1% variance explained only": int((no_var & ~no_corr & ~no_pqtl).sum()),
        "no pQTL only": int((no_pqtl & ~no_corr & ~no_var).sum()),
        "<1% variance explained + no pQTL": int((no_var & no_pqtl & ~no_corr).sum()),
        "no SomaScan correlation + <1% variance explained":
            int((no_corr & no_var & ~no_pqtl).sum()),
        "no SomaScan correlation + no pQTL": int((no_corr & no_pqtl & ~no_var).sum()),
        "all three": int((no_corr & no_var & no_pqtl).sum()),
    }

    missing_variance = sorted(df.loc[has_soma & df["residual_all"].isna(), "Assay"])

    print("Core-set definition:")
    for k, v in counts.items():
        print(f"  {k:52s} {v:6d}")
    print("Figure 1c intersection sets:")
    for k, v in bars.items():
        print(f"  {k:52s} {v:6d}  ({100 * v / len(df):.1f}%)")
    print("With SomaScan data but no variance estimate:", ", ".join(missing_variance))

    assert counts["core (all three criteria)"] == 96
    assert sum(bars.values()) == sum(
        int(m.sum()) for m in [no_corr | no_var | no_pqtl]), "bars must partition the union"

    out = pd.concat([
        pd.DataFrame({"set": list(counts), "n": list(counts.values()), "kind": "definition"}),
        pd.DataFrame({"set": list(bars), "n": list(bars.values()), "kind": "figure_1c"}),
    ])
    out.to_csv(results_dir / "core_set_counts.csv", index=False)
    print("Written to:", results_dir / "core_set_counts.csv")


if __name__ == "__main__":
    main()
