#!/usr/bin/env python3
# File: supplementary_table.py
# Purpose: build the Supplementary Table: one sheet with every Olink Explore target and one
#          with the 96 core targets and their evidence groups.
# Usage:   python supplementary_table.py [--data-dir DIR] [--outfile FILE]
# Outputs: results/Supplementary_Table.xlsx

import argparse
from pathlib import Path
import sys

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
import analysis_common as ac

ANNOTATED = "olink_assay_summary_evidence_inaccuracies_annotated_with_evidence.xlsx"

# Names stored as dates by the spreadsheet that published them.
TARGET_NAME_FIXES = {"03/Sep": "SEPT3"}

TEXT_COLUMNS = ["Olink Assay", "UniProt", "Olink Panel", "OlinkID", "SomaScan seqid",
                "SomaScan target", "hpa_secretome_category", "gtex_tissues",
                "hpa_secretome_location", "hpa_secretome_function", "hpa_protein_classes",
                "evidence_group"]

SHEET1 = [
    ("Assay", "Olink Assay"),
    ("protein_id", "UniProt"),
    ("Panel", "Olink Panel"),
    ("OlinkID", "OlinkID"),
    ("olink_panelset", "Olink Panelset"),
    ("seqid", "SomaScan seqid"),
    ("target", "SomaScan target"),
    ("olink_smpnorm_corr", "Olink-SomaScan Spearman rho (Eldjarn et al., 2023)"),
    ("olink_smpnorm_pval", "Olink-SomaScan p-value (Eldjarn et al., 2023)"),
    ("Residual...All", "Residual variance, All (Pietzner et al. 2025a)"),
    ("missing_pct", "Samples below LOD [%] (Pietzner et al. 2025a)"),
    ("smp_quantile_in_olink", "Abundance rank in Olink (Eldjarn et al., 2023)"),
    ("smp_quantile_in_somascan", "Abundance rank in SomaScan (Eldjarn et al., 2023)"),
    ("variance_explained_ge_1pct", "variance_explained_ge_1pct"),
    ("pqtl_detected", "pqtl_detected"),
    ("soma_olink_correlated", "soma_olink_correlated"),
    ("core_all_true", "in_core_96"),
    ("hpa_secretome_category", "hpa_secretome_category"),
    ("pqtl_cis", "pqtl_cis_olink"),
    ("pqtl_trans", "pqtl_trans_olink"),
    ("pqtl_cis_somascan", "pqtl_cis_somascan"),
    ("pqtl_trans_somascan", "pqtl_trans_somascan"),
    ("pqtl_any_plasma", "pqtl_detected_ms_plasma"),
    ("pqtl_plasma_eldjarn", "pqtl_detected_somascan_plasma"),
    ("in_plasma_evidence", "plasma_peptideatlas_evidence"),
    ("in_gtex", "gtex_tissue_enriched"),
    ("gtex_tissues", "gtex_tissues"),
    ("hartle_plasma_percent_below_lod", "Plasma below LOD [%] (Hartley et al., 2025)"),
    ("hpa_secreted", "hpa_secreted"),
    ("hpa_secretome_location_str", "hpa_secretome_location"),
    ("hpa_secretome_function_str", "hpa_secretome_function"),
    ("hpa_protein_classes_str", "hpa_protein_classes"),
]

BOOL_COLUMNS = ["variance_explained_ge_1pct", "pqtl_detected", "soma_olink_correlated",
                "in_core_96", "pqtl_cis_olink", "pqtl_trans_olink", "pqtl_cis_somascan",
                "pqtl_trans_somascan", "pqtl_detected_ms_plasma",
                "pqtl_detected_somascan_plasma", "plasma_peptideatlas_evidence",
                "gtex_tissue_enriched", "hpa_secreted"]


def somascan_target_names(data_dir, seqid):
    """SomaScan target names read as text, with the date-corrupted names restored."""
    el = pd.read_csv(Path(data_dir) / "eldjarn_assay_correlation.txt", sep="\t", dtype=str)
    names = (el.assign(seqid=el["seqid"].str.strip())
               .drop_duplicates("seqid").set_index("seqid")["target"])
    return seqid.map(names).replace(TARGET_NAME_FIXES)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--data-dir", default=None)
    p.add_argument("--outfile", default="Supplementary_Table.xlsx")
    args = p.parse_args()

    data_dir = ac.resolve_data_dir(args.data_dir)
    results_dir = ac.resolve_results_dir(data_dir)

    ann = pd.read_excel(Path(data_dir) / ANNOTATED)
    prox = ac.load_assay_table(data_dir)[
        ["Assay", "missing_pct", "smp_quantile_in_olink", "smp_quantile_in_somascan"]
    ].drop_duplicates("Assay")
    ann = ann.merge(prox, on="Assay", how="left")
    assert len(ann) == 2923, f"expected 2,923 rows, got {len(ann)}"

    ann["seqid"] = ann["seqid"].astype(str).str.strip().replace({"nan": None})
    ann["target"] = somascan_target_names(data_dir, ann["seqid"])

    s1 = ann[[c for c, _ in SHEET1]].rename(columns=dict(SHEET1))
    for col in BOOL_COLUMNS:
        s1[col] = s1[col].astype("boolean").astype(object).where(s1[col].notna(), None)

    core = pd.read_csv(results_dir / "core96_evidence.csv")
    s1 = s1.merge(core[["gene", "evidence_group"]].rename(columns={"gene": "Olink Assay"}),
                  on="Olink Assay", how="left")

    for col in TEXT_COLUMNS:
        s1[col] = s1[col].astype(object).where(s1[col].notna(), None)
        s1[col] = s1[col].map(lambda v: None if v is None or str(v).strip() == "" else str(v))

    is_core = s1["in_core_96"] == True  # noqa: E712
    assert int(is_core.sum()) == 96
    assert s1.loc[~is_core, "evidence_group"].isna().all()
    assert s1["soma_olink_correlated"].isna().sum() == 1081

    out_path = results_dir / args.outfile
    with pd.ExcelWriter(out_path, engine="openpyxl") as w:
        s1.to_excel(w, sheet_name="olink_assay_summary", index=False)
        core.to_excel(w, sheet_name="core_96_targets", index=False)

    print(f"olink_assay_summary: {len(s1)} rows x {s1.shape[1]} columns")
    print(f"core_96_targets:     {len(core)} rows x {core.shape[1]} columns")
    print("Evidence groups:", s1.loc[is_core, "evidence_group"].value_counts().to_dict())
    print("Written to:", out_path)


if __name__ == "__main__":
    main()
