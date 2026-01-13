#!/usr/bin/env python3
"""
Compare tissue/organ coverage between the Hatlas and GTEx atlases.
For each matching organ name, report protein counts per atlas and overlap size.
"""

import argparse
import json
import re
from pathlib import Path
import pandas as pd

SPLIT_PATTERN = re.compile(r"[.;/|]")

def resolve_column(df, candidates):
    """Return the first matching column from `candidates` (case-insensitive, space/underscore agnostic)."""
    normalized = {
        re.sub(r"[\s_]+", "_", col.strip().lower()): col for col in df.columns
    }
    for cand in candidates:
        key = re.sub(r"[\s_]+", "_", cand.strip().lower())
        if key in normalized:
            return normalized[key]
    return None

def normalize_id(series):
    return (
        series.fillna("")
        .astype(str)
        .str.strip()
        .replace({"nan": ""})
        .str.upper()
    )

def iter_organs(raw_label, split_multi):
    if raw_label is None:
        return []
    label = str(raw_label).strip().lower()
    if not label or label == "nan":
        return []
    if split_multi:
        tokens = [tok.strip() for tok in SPLIT_PATTERN.split(label)]
        return [tok for tok in tokens if tok]
    return [label]

def build_sets(df, organ_col, id_col, split_multi=False, organ_filter=None):
    out = {}
    if df is None or organ_col not in df.columns or id_col not in df.columns:
        return out
    organ_series = df[organ_col]
    ids = normalize_id(df[id_col])
    for organ_value, protein in zip(organ_series, ids):
        if not protein:
            continue
        tokens = iter_organs(organ_value, split_multi)
        for organ in tokens:
            if organ_filter and not organ_filter(organ):
                continue
            out.setdefault(organ, set()).add(protein)
    return out

def build_sets_from_mapping(mapping):
    out = {}
    for organ, proteins in mapping.items():
        if not organ:
            continue
        organ_key = str(organ).strip().lower()
        if not organ_key:
            continue
        if isinstance(proteins, (list, tuple, set)):
            iterable = proteins
        else:
            iterable = [proteins]
        protein_set = {str(prot).strip().upper() for prot in iterable if str(prot).strip()}
        if protein_set:
            out[organ_key] = protein_set
    return out

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--data-dir", default="data", help="Directory containing hatlas.xlsx and gtex_tissue_enrichment.xlsx")
    ap.add_argument("--hatlas", default="hatlas.xlsx")
    ap.add_argument("--gtex", default="gtex_tissue_enrichment.xlsx")
    ap.add_argument("--out", default=None, help="Optional path to export summary table (CSV)")
    ap.add_argument("--hatlas-pairwise-out", default=None, help="Optional CSV for Hatlas intra-organ overlaps")
    ap.add_argument("--gtex-pairwise-out", default=None, help="Optional CSV for GTEx intra-organ overlaps")
    ap.add_argument("--hatlas-upset-out", default=None, help="Optional CSV for Hatlas organ combination counts")
    ap.add_argument("--gtex-upset-out", default=None, help="Optional CSV for GTEx organ combination counts")
    ap.add_argument("--hatlas-cross-out", default=None, help="Optional CSV for all Hatlas cross-tissue overlaps")
    ap.add_argument("--gtex-cross-out", default=None, help="Optional CSV for all GTEx cross-tissue overlaps")
    ap.add_argument("--custom-json", default=None, help="Path to a JSON tissue->protein mapping to analyze")
    ap.add_argument("--custom-label", default="custom", help="Label to use for the custom JSON dataset")
    ap.add_argument("--custom-pairwise-out", default=None, help="Optional CSV for custom pairwise overlaps")
    ap.add_argument("--custom-cross-out", default=None, help="Optional CSV for custom cross-tissue overlaps")
    args = ap.parse_args()

    data_dir = Path(args.data_dir).expanduser().resolve()
    hatlas_path = data_dir / args.hatlas
    gtex_path = data_dir / args.gtex

    if not hatlas_path.exists():
        raise FileNotFoundError(hatlas_path)
    if not gtex_path.exists():
        raise FileNotFoundError(gtex_path)

    hatlas = pd.read_excel(hatlas_path)
    gtex = pd.read_excel(gtex_path)

    hatlas_organ_col = resolve_column(hatlas, ["global_label", "Global label"])
    if hatlas_organ_col is None:
        raise KeyError("Could not find `global_label` column in Hatlas data")
    hatlas_sets = build_sets(hatlas, organ_col=hatlas_organ_col, id_col="uniprot_id", split_multi=True)

    enriched_col = "enriched" if "enriched" in gtex.columns else None
    if enriched_col:
        gtex = gtex[gtex[enriched_col].astype(str).str.lower().isin(["true", "t", "1", "yes", "y"])]
    gtex_sets = build_sets(gtex, organ_col="organ", id_col="uniprot_id")

    organs = sorted(set(hatlas_sets) | set(gtex_sets))
    rows = []
    for organ in organs:
        hatlas_ids = hatlas_sets.get(organ, set())
        gtex_ids = gtex_sets.get(organ, set())
        overlap = hatlas_ids & gtex_ids
        rows.append(
            {
                "organ": organ,
                "hatlas_proteins": len(hatlas_ids),
                "gtex_proteins": len(gtex_ids),
                "overlap": len(overlap),
                "hatlas_only": len(hatlas_ids - gtex_ids),
                "gtex_only": len(gtex_ids - hatlas_ids),
            }
        )

    summary = pd.DataFrame(rows).sort_values("overlap", ascending=False)

    if hatlas_sets:
        hatlas_focus = summary[summary["organ"].isin(hatlas_sets.keys())].sort_values(
            "overlap", ascending=False
        )
        print("Hatlas `global_label` tissues (unnested) — Hatlas vs GTEx overlap:")
        print(hatlas_focus.to_string(index=False))
    else:
        print("No Hatlas tissues were found using the `global_label` column.")

    print("\nCombined Hatlas + GTEx tissue overlap summary:")
    print(summary.to_string(index=False))

    if args.out:
        out_path = Path(args.out).expanduser().resolve()
        summary.to_csv(out_path, index=False)
        print("Summary written to", out_path)

    def pairwise_rows(label, organ_sets):
        rows = []
        keys = sorted(organ_sets)
        for i, organ_a in enumerate(keys):
            set_a = organ_sets[organ_a]
            for organ_b in keys[i:]:
                set_b = organ_sets[organ_b]
                rows.append(
                    {
                        "atlas": label,
                        "organ_a": organ_a,
                        "organ_b": organ_b,
                        "overlap": len(set_a & set_b),
                        "count_a": len(set_a),
                        "count_b": len(set_b),
                        "jaccard": (len(set_a & set_b) / len(set_a | set_b)) if (set_a or set_b) else 0.0,
                    }
                )
        return rows

    def display_pairwise(label, df, out_path, cross_out_path=None):
        if df.empty:
            print(f"\nNo overlaps computed for {label}.")
            return
        diff = df[df["organ_a"] != df["organ_b"]]
        if diff.empty:
            print(f"\nNo cross-tissue overlaps found for {label}.")
        else:
            print(f"\nTop cross-tissue overlaps ({label}):")
            print(diff.sort_values("overlap", ascending=False).head(10).to_string(index=False))
        if out_path:
            out_path = Path(out_path).expanduser().resolve()
            df.to_csv(out_path, index=False)
            print(f"{label} pairwise overlap table written to {out_path}")
        if cross_out_path and not diff.empty:
            cross_out_path = Path(cross_out_path).expanduser().resolve()
            cross_out_path.parent.mkdir(parents=True, exist_ok=True)
            diff.to_csv(cross_out_path, index=False)
            print(f"{label} cross-tissue overlap table written to {cross_out_path}")

    hatlas_pairwise = pd.DataFrame(pairwise_rows("hatlas", hatlas_sets))
    display_pairwise("Hatlas", hatlas_pairwise, args.hatlas_pairwise_out, args.hatlas_cross_out)

    gtex_pairwise = pd.DataFrame(pairwise_rows("GTEx", gtex_sets))
    display_pairwise("GTEx", gtex_pairwise, args.gtex_pairwise_out, args.gtex_cross_out)

    custom_sets = {}
    if args.custom_json:
        custom_path = Path(args.custom_json).expanduser().resolve()
        if not custom_path.exists():
            raise FileNotFoundError(custom_path)
        with custom_path.open() as fh:
            mapping = json.load(fh)
        if not isinstance(mapping, dict):
            raise ValueError(f"Expected a dict at {custom_path}, found {type(mapping)}")
        custom_sets = build_sets_from_mapping(mapping)
        custom_pairwise = pd.DataFrame(pairwise_rows(args.custom_label, custom_sets))
        display_pairwise(args.custom_label, custom_pairwise, args.custom_pairwise_out, args.custom_cross_out)

    def combination_counts(label, organ_sets):
        protein_to_organs = {}
        for organ, proteins in organ_sets.items():
            for protein in proteins:
                protein_to_organs.setdefault(protein, set()).add(organ)
        rows = []
        for organs in protein_to_organs.values():
            key = tuple(sorted(organs))
            rows.append(key)
        combo_df = (
            pd.Series(rows)
            .value_counts()
            .reset_index()
            .rename(columns={"index": "organs", 0: "count"})
        )
        combo_df["n_organs"] = combo_df["organs"].apply(len)
        combo_df["organs"] = combo_df["organs"].apply(lambda x: ";".join(x))
        return combo_df

    hatlas_upset = combination_counts("Hatlas", hatlas_sets)
    if not hatlas_upset.empty:
        print("\nHatlas top organ combinations (for UpSet):")
        print(hatlas_upset.head(15).to_string(index=False))
        if args.hatlas_upset_out:
            Path(args.hatlas_upset_out).expanduser().resolve().parent.mkdir(parents=True, exist_ok=True)
            hatlas_upset.to_csv(Path(args.hatlas_upset_out).expanduser().resolve(), index=False)
            print("Hatlas combination table written to", args.hatlas_upset_out)

    gtex_upset = combination_counts("GTEx", gtex_sets)
    if not gtex_upset.empty:
        print("\nGTEx top organ combinations (for UpSet):")
        print(gtex_upset.head(15).to_string(index=False))
        if args.gtex_upset_out:
            Path(args.gtex_upset_out).expanduser().resolve().parent.mkdir(parents=True, exist_ok=True)
            gtex_upset.to_csv(Path(args.gtex_upset_out).expanduser().resolve(), index=False)
            print("GTEx combination table written to", args.gtex_upset_out)

if __name__ == "__main__":
    main()
