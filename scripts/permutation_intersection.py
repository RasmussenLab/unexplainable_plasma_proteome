#!/usr/bin/env python3
# File: permutation_intersection.py
# Purpose: permutation test of the triple-intersection size (Supplementary Figure 1a).
#          Each criterion is shuffled independently on the targets where all three are
#          evaluable, so each marginal count is preserved and only the dependence is broken.
# Usage:   python permutation_intersection.py [--data-dir DIR] [--n-perm 10000] [--seed 1]
# Outputs: results/permutation_intersection_results.csv
#          results/permutation_null_distribution.csv
#          results/permutation_null_distribution.png and .pdf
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


def run_permutation(flag_matrix, n_perm, seed):
    """Returns (observed, marginals, null_sizes) for n_perm independent shuffles."""
    rng = np.random.default_rng(seed)
    N = flag_matrix.shape[0]
    observed = int(np.all(flag_matrix, axis=1).sum())
    marginals = flag_matrix.sum(axis=0)

    null_sizes = np.empty(n_perm, dtype=int)
    cols = [flag_matrix[:, j].copy() for j in range(flag_matrix.shape[1])]
    for i in range(n_perm):
        inter = np.ones(N, dtype=bool)
        for col in cols:
            inter &= rng.permutation(col)
        null_sizes[i] = int(inter.sum())

    assert tuple(marginals) == tuple(flag_matrix.sum(axis=0)), "marginals changed in place"
    return observed, marginals, null_sizes


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--data-dir", default=None, help="path to data folder (default: repo/data)")
    p.add_argument("--n-perm", type=int, default=10000, help="number of permutations (>=10000)")
    p.add_argument("--seed", type=int, default=1, help="random seed")
    args = p.parse_args()

    data_dir = ac.resolve_data_dir(args.data_dir)
    results_dir = ac.resolve_results_dir(data_dir)

    df = ac.load_assay_table(data_dir)
    universe = ac.triple_universe_mask(df)
    sub = df[universe]

    flags = pd.DataFrame({
        "no_pqtl": sub["no_pqtl"].astype(bool).to_numpy(),
        "no_var": sub["no_var"].astype(bool).to_numpy(),
        "no_corr": sub["no_corr"].astype(bool).to_numpy(),
    })
    flag_matrix = flags.to_numpy()

    N = flag_matrix.shape[0]
    observed, marginals, null_sizes = run_permutation(flag_matrix, args.n_perm, args.seed)

    assert observed == 96, f"Expected observed triple intersection = 96, got {observed}"

    null_mean = float(null_sizes.mean())
    null_sd = float(null_sizes.std(ddof=1))
    expected_independent = float(np.prod(marginals) / (N ** (len(marginals) - 1)))

    n_ge = int((null_sizes >= observed).sum())
    p_upper = (n_ge + 1) / (args.n_perm + 1)
    dev = abs(observed - null_mean)
    n_two = int((np.abs(null_sizes - null_mean) >= dev).sum())
    p_two = (n_two + 1) / (args.n_perm + 1)

    print("Permutation test of the triple-intersection (no_pqtl & no_var & no_corr)")
    print(f"  Universe (all three flags evaluable): N = {N}")
    print(f"  Marginal counts preserved: no_pqtl={marginals[0]}, no_var={marginals[1]}, no_corr={marginals[2]}")
    print(f"  Observed triple intersection:        {observed}")
    print(f"  Null mean (permuted):                {null_mean:.3f}  (SD {null_sd:.3f})")
    print(f"  Analytic expectation if independent: {expected_independent:.3f}")
    print(f"  Null range across permutations:      [{int(null_sizes.min())}, {int(null_sizes.max())}]")
    print(f"  Permutations with size >= observed:  {n_ge} / {args.n_perm}")
    print(f"  Empirical p (upper tail):            {p_upper:.3g}")
    print(f"  Empirical p (two-sided, |dev|):      {p_two:.3g}")
    print(f"  Fold enrichment over null mean:      {observed / null_mean:.1f}x")

    res = pd.DataFrame([{
        "universe_n": N,
        "observed_intersection": observed,
        "n_perm": args.n_perm,
        "seed": args.seed,
        "marginal_no_pqtl": int(marginals[0]),
        "marginal_no_var": int(marginals[1]),
        "marginal_no_corr": int(marginals[2]),
        "null_mean": null_mean,
        "null_sd": null_sd,
        "expected_if_independent": expected_independent,
        "null_min": int(null_sizes.min()),
        "null_max": int(null_sizes.max()),
        "n_perm_ge_observed": n_ge,
        "p_empirical_upper": p_upper,
        "p_empirical_two_sided": p_two,
        "fold_enrichment_vs_null_mean": observed / null_mean,
    }])
    null_counts = (pd.Series(null_sizes).value_counts().sort_index()
                   .rename_axis("intersection_size").reset_index(name="n_permutations"))
    null_counts["observed_intersection"] = observed
    null_counts.to_csv(results_dir / "permutation_null_distribution.csv", index=False)
    print("Null distribution written to:", results_dir / "permutation_null_distribution.csv")

    out_csv = results_dir / "permutation_intersection_results.csv"
    res.to_csv(out_csv, index=False)
    print(f"\nResults table written to: {out_csv}")

    plt.figure(figsize=(7, 4.5))
    upper = max(int(null_sizes.max()), observed)
    bins = np.arange(0, upper + 2) - 0.5
    plt.hist(null_sizes, bins=bins, color="grey", alpha=0.85,
             label=f"Null (mean {null_mean:.1f})")
    plt.axvline(observed, color="#901b1e", linewidth=2,
                label=f"Observed = {observed}")
    plt.xlabel("Triple-intersection size per permutation")
    plt.ylabel("Number of permutations")
    plt.title(f"Permutation null vs observed\n(N={N}, {args.n_perm} permutations, "
              f"empirical p < {p_upper:.2g})")
    plt.legend()
    plt.tight_layout()
    out_png = results_dir / "permutation_null_distribution.png"
    plt.savefig(out_png, dpi=150)
    plt.savefig(out_png.with_suffix(".pdf"))
    plt.close()
    print(f"Null-distribution histogram written to: {out_png}")


if __name__ == "__main__":
    main()
