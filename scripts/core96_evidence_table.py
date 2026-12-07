#!/usr/bin/env python3
# File: core96_evidence_table.py
# Purpose: one row per core target with its selection criteria, plasma evidence,
#          measurement properties and evidence group.
# Usage:   python core96_evidence_table.py [--data-dir DIR]
# Outputs: results/core96_evidence.csv and .xlsx
#          results/core96_evidence_groups.csv

import argparse
from pathlib import Path
import sys

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
import analysis_common as ac

ANNOTATED = "olink_assay_summary_evidence_inaccuracies_annotated_with_evidence.xlsx"

GROUP_ORDER = [
    "G4_blood_secreted_unexplained",
    "G3_plasma_evidence_no_olink_signal",
    "G1_inducible_no_baseline_variation",
    "G2_no_plasma_evidence",
]

GROUP_LABELS = {
    "G1_inducible_no_baseline_variation":
        "Inducible signalling protein; low baseline level and little population variation "
        "expected, so the absent Olink signal is biological",
    "G2_no_plasma_evidence":
        "Not secreted to blood and no independent evidence of plasma presence (no SomaScan "
        "cis-pQTL, no MS pQTL, not detected in plasma by MS); no evidence of on-target plasma "
        "measurement by any platform, though most do carry a SomaScan trans-pQTL",
    "G3_plasma_evidence_no_olink_signal":
        "Not secreted to blood, but independent evidence that the protein is present in plasma "
        "(SomaScan cis-pQTL, MS pQTL, or plasma MS detection); the protein appears measurable "
        "in plasma while Olink captures no signal",
    "G4_blood_secreted_unexplained":
        "Annotated as secreted to blood and not inducible; low baseline levels are not the "
        "expected biology, so the absent Olink signal points to limited assay performance "
        "(CSH1 excepted, see note)",
}

NOTES = {
    "CSH1": "Placental lactogen; placenta-derived and not expected in plasma at quantifiable "
            "levels outside pregnancy",
}

COLUMNS = [
    "gene", "uniprot", "olink_panel",
    "evidence_group", "evidence_group_label", "plasma_evidence_type", "hpa_secretome_category",
    "variance_explained_pct", "variance_explained_ge_1pct",
    "pqtl_detected_olink", "soma_olink_correlated", "soma_olink_rho",
    "inducible_signalling", "hpa_secreted_to_blood",
    "plasma_ms_detected", "ms_plasma_pqtl",
    "somascan_cis_pqtl", "somascan_trans_pqtl", "olink_cis_pqtl", "olink_trans_pqtl",
    "below_lod_pct_olink", "plasma_below_lod_pct_hartley",
    "abundance_rank_olink", "abundance_rank_somascan",
    "gtex_tissue_enriched", "hpa_secretome_location", "hpa_secretome_function",
    "hpa_protein_classes", "note",
]


def _b(s):
    return s.fillna(False).astype(bool)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--data-dir", default=None)
    args = p.parse_args()

    data_dir = ac.resolve_data_dir(args.data_dir)
    results_dir = ac.resolve_results_dir(data_dir)

    ann = pd.read_excel(Path(data_dir) / ANNOTATED)
    prox = ac.load_assay_table(data_dir)[
        ["Assay", "missing_pct", "smp_quantile_in_olink", "smp_quantile_in_somascan"]
    ].drop_duplicates("Assay")
    core = ann.merge(prox, on="Assay", how="left")
    core = core[core["core_all_true"].astype(bool)].copy()
    assert len(core) == 96, f"expected 96 core targets, got {len(core)}"

    t = pd.DataFrame({
        "gene": core["Assay"],
        "uniprot": core["protein_id"],
        "olink_panel": core["Panel"],
        "hpa_secretome_category": core["hpa_secretome_category"],
        # all three criteria are false for the 96 by construction
        "variance_explained_ge_1pct": False,
        "pqtl_detected_olink": False,
        "soma_olink_correlated": False,
        "variance_explained_pct": (1.0 - pd.to_numeric(core["Residual...All"], errors="coerce")) * 100,
        "soma_olink_rho": pd.to_numeric(core["olink_smpnorm_corr"], errors="coerce"),
        "inducible_signalling": _b(core["inducible_signalling"]),
        "hpa_secreted_to_blood": core["hpa_secretome_location_str"].fillna("").str.contains("Secreted to blood"),
        "plasma_ms_detected": _b(core["in_plasma_evidence"]),
        "ms_plasma_pqtl": _b(core["pqtl_any_plasma"]),
        "somascan_cis_pqtl": _b(core["pqtl_cis_somascan"]),
        "somascan_trans_pqtl": _b(core["pqtl_trans_somascan"]),
        "olink_cis_pqtl": _b(core["pqtl_cis"]),
        "olink_trans_pqtl": _b(core["pqtl_trans"]),
        "below_lod_pct_olink": pd.to_numeric(core["missing_pct"], errors="coerce"),
        "plasma_below_lod_pct_hartley": pd.to_numeric(
            core.get("hartle_plasma_percent_below_lod"), errors="coerce"),
        "abundance_rank_olink": pd.to_numeric(core["smp_quantile_in_olink"], errors="coerce"),
        "abundance_rank_somascan": pd.to_numeric(core["smp_quantile_in_somascan"], errors="coerce"),
        "gtex_tissue_enriched": core["gtex_tissues"].fillna(""),
        "hpa_secretome_location": core["hpa_secretome_location_str"].fillna(""),
        "hpa_secretome_function": core["hpa_secretome_function_str"].fillna(""),
        "hpa_protein_classes": core["hpa_protein_classes_str"].fillna(""),
    }).reset_index(drop=True)

    ind = t["inducible_signalling"]
    blood = t["hpa_secreted_to_blood"] & ~ind
    has_cis, has_ms = t["somascan_cis_pqtl"], t["plasma_ms_detected"]
    plasma_ev = has_cis | has_ms | t["ms_plasma_pqtl"]
    rest = ~ind & ~blood

    t["evidence_group"] = ""
    t.loc[ind, "evidence_group"] = "G1_inducible_no_baseline_variation"
    t.loc[blood, "evidence_group"] = "G4_blood_secreted_unexplained"
    t.loc[rest & plasma_ev, "evidence_group"] = "G3_plasma_evidence_no_olink_signal"
    t.loc[rest & ~plasma_ev, "evidence_group"] = "G2_no_plasma_evidence"
    assert (t["evidence_group"] != "").all()
    t["evidence_group_label"] = t["evidence_group"].map(GROUP_LABELS)

    t["plasma_evidence_type"] = "none"
    t.loc[t["ms_plasma_pqtl"], "plasma_evidence_type"] = "ms_pqtl"
    t.loc[has_ms, "plasma_evidence_type"] = "ms_detection"
    t.loc[has_cis, "plasma_evidence_type"] = "cis_pqtl"
    t.loc[has_cis & has_ms, "plasma_evidence_type"] = "both"

    t["note"] = t["gene"].map(NOTES).fillna("")

    t["_o"] = t["evidence_group"].map({g: i for i, g in enumerate(GROUP_ORDER)})
    t = (t.sort_values(["_o", "abundance_rank_olink"], ascending=[True, False])
          .reset_index(drop=True)[COLUMNS])

    t.to_csv(results_dir / "core96_evidence.csv", index=False)
    t.to_excel(results_dir / "core96_evidence.xlsx", index=False)

    counts = t["evidence_group"].value_counts()
    print("Evidence groups:")
    for g in GROUP_ORDER:
        print(f"  {g:36s} n = {int(counts.get(g, 0)):3d}")
    print("Plasma evidence type:", t["plasma_evidence_type"].value_counts().to_dict())
    print("Group 4:", ", ".join(sorted(t.loc[t["evidence_group"] == GROUP_ORDER[0], "gene"])))
    print("Group 1:", ", ".join(sorted(t.loc[t["evidence_group"] == GROUP_ORDER[2], "gene"])))

    summary = (t.groupby("evidence_group")
                .agg(n_targets=("gene", "size"),
                     median_abundance_rank=("abundance_rank_olink", "median"),
                     median_below_lod_pct=("below_lod_pct_olink", "median"),
                     n_somascan_cis=("somascan_cis_pqtl", "sum"),
                     n_somascan_trans=("somascan_trans_pqtl", "sum"),
                     n_plasma_ms_detected=("plasma_ms_detected", "sum"),
                     genes=("gene", lambda g: ", ".join(sorted(g))))
                .reindex(GROUP_ORDER).reset_index())
    summary.to_csv(results_dir / "core96_evidence_groups.csv", index=False)
    print("Written to:", results_dir / "core96_evidence.csv",
          results_dir / "core96_evidence_groups.csv", sep="\n  ")


if __name__ == "__main__":
    main()
