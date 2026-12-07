#!/usr/bin/env python3
# File: analysis_common.py
# Purpose: shared loaders, cutoffs and helpers for the analysis scripts.
# Notes:   importable helper, not an entry point.
from pathlib import Path
import numpy as np
import pandas as pd

# Default primary input: the Olink assay summary with the precomputed no_pqtl flag and
# the raw Olink-SomaScan correlation / Pietzner residual columns the flags are built from.
DEFAULT_INFILE = "olink_assay_summary_evidence_inaccuracies.xlsx"

# Canonical cutoffs (must match pqtl_overlap_and_plots.Rmd and the manuscript):
#   no_var  : Residual (All) > 0.99   (<1% variance explained)
#   no_corr : |Olink-SomaScan Spearman| < 0.1
VAR_CUTOFF_DEFAULT = 0.99
CORR_CUTOFF_DEFAULT = 0.1

_TRUTHY = {"true", "t", "1", "yes", "y"}

# HPA secretome annotation (Human Protein Atlas v24).
INDUCIBLE_FUNCTIONS = {"interleukin", "cytokine", "interferon", "growth factor"}
SECRETOME_CATEGORIES = [
    "inducible_disease_context",
    "secreted_to_blood",
    "secreted_elsewhere",
    "not_annotated_secreted",
]


def resolve_data_dir(data_dir=None):
    """Resolve the repository data directory (mirrors ms_qtl_overlap's logic)."""
    if data_dir:
        d = Path(data_dir).expanduser().resolve()
        if not d.exists():
            raise FileNotFoundError(f"data folder not found: {d}")
        return d
    script_path = Path(__file__).resolve()
    for guess in (script_path.parents[1] / "data", script_path.parent / "data", Path.cwd() / "data"):
        if guess.exists():
            return guess
    raise FileNotFoundError("Could not locate a data/ folder relative to the script.")


def resolve_results_dir(data_dir):
    """Return (and create) the repository results/ directory next to data/."""
    results_dir = Path(data_dir).parent / "results"
    results_dir.mkdir(parents=True, exist_ok=True)
    return results_dir


def _to_bool(series):
    """Coerce a heterogeneous flag column (bool / 0-1 float / 'TRUE'/'FALSE') to bool."""
    if series.dtype == bool:
        return series
    def _b(v):
        if isinstance(v, bool):
            return v
        if v is None or (isinstance(v, float) and np.isnan(v)) or pd.isna(v):
            return False
        if isinstance(v, (int, float, np.integer, np.floating)):
            return float(v) != 0
        return str(v).strip().lower() in _TRUTHY
    return series.apply(_b)


def _parse_percent(series):
    """Parse strings like '73.24%' or '4.07' or '#VALUE!' into floats (percent units)."""
    return pd.to_numeric(
        series.astype(str).str.replace("%", "", regex=False).str.strip()
        .replace({"#VALUE!": np.nan, "nan": np.nan, "NaN": np.nan, "": np.nan}),
        errors="coerce",
    )


def load_assay_table(data_dir=None, infile=DEFAULT_INFILE):
    """
    Load the primary assay table and attach the raw measurements + abundance proxies.

    Returns a DataFrame (one row per assay, n=2,923) with at least:
      Assay, UniProt, Panel, seqid, olink_smpnorm_corr (float), residual_all (float),
      no_pqtl/no_var/no_corr (bool, as stored in the input file),
      missing_pct (Pietzner 'Missing [%]', UKB Olink below-LOD proxy),
      variance_technical_pct (Pietzner 'Variance technical [%]'),
      smp_quantile_in_olink, smp_quantile_in_somascan (Eldjarn abundance quantiles).
    """
    data_dir = resolve_data_dir(data_dir)
    df = pd.read_excel(Path(data_dir) / infile)

    df["olink_smpnorm_corr"] = pd.to_numeric(df["olink_smpnorm_corr"], errors="coerce")
    df["residual_all"] = pd.to_numeric(df["Residual...All"], errors="coerce")
    for col in ("no_pqtl", "no_var", "no_corr"):
        df[col] = _to_bool(df[col])

    # The no_corr column stored in the input workbook was computed on the signed correlation
    # (rho < 0.1) rather than the absolute criterion (|rho| < 0.1) given in the Methods and
    # used in pqtl_overlap_and_plots.Rmd. Recompute it so every analysis uses one definition.
    # The 96 core targets are unaffected (none has rho < -0.1); the marginal is 538, not 588.
    df["no_corr"] = (df["olink_smpnorm_corr"].abs() < CORR_CUTOFF_DEFAULT).fillna(False)

    # --- Pietzner abundance / technical-variance proxies (join on UniProt) ---
    pietzner_path = Path(data_dir) / "pietzner_protein_association.txt"
    if pietzner_path.exists():
        pz = pd.read_csv(pietzner_path, sep="\t", dtype=str)
        pz_small = pd.DataFrame({
            "UniProt": pz["UniProt"].astype(str).str.strip(),
            "missing_pct": _parse_percent(pz["Missing [%]"]),
            "variance_technical_pct": _parse_percent(pz["Variance technical [%]"]),
            "variance_modifiable_pct": _parse_percent(pz["Variance modifiable [%]"]),
            "variance_nonmodifiable_pct": _parse_percent(pz["Variance non-modifiable [%]"]),
        }).drop_duplicates(subset="UniProt")
        df = df.merge(pz_small, on="UniProt", how="left")

    # --- Eldjarn abundance quantiles (join on the exact SomaScan seqid already chosen) ---
    eldjarn_path = Path(data_dir) / "eldjarn_assay_correlation.txt"
    if eldjarn_path.exists() and "seqid" in df.columns:
        el = pd.read_csv(eldjarn_path, sep="\t", dtype=str)
        el_small = pd.DataFrame({
            "seqid": el["seqid"].astype(str).str.strip(),
            "smp_quantile_in_olink": pd.to_numeric(el["smp_quantile_in_olink"], errors="coerce"),
            "smp_quantile_in_somascan": pd.to_numeric(el["smp_quantile_in_somascan"], errors="coerce"),
        }).drop_duplicates(subset="seqid")
        df["seqid"] = df["seqid"].astype(str).str.strip()
        df = df.merge(el_small, on="seqid", how="left")

    return df


def make_flags(df, var_cutoff=VAR_CUTOFF_DEFAULT, corr_cutoff=CORR_CUTOFF_DEFAULT):
    """
    Recompute the three boolean flags from the raw columns at the given cutoffs.
    no_pqtl is taken as-stored (study-derived); no_var/no_corr are parameterised.
    NA correlation/residual yield False (not evaluable -> not flagged), matching the
    original pipeline; restrict to triple_universe_mask() for evaluable-only analyses.
    """
    no_pqtl = df["no_pqtl"].astype(bool)
    no_var = (df["residual_all"] > var_cutoff).fillna(False)
    no_corr = (df["olink_smpnorm_corr"].abs() < corr_cutoff).fillna(False)
    return no_pqtl, no_var, no_corr


def fisher_with_ci(a, b, c, d):
    """
    Fisher's exact test on [[a,b],[c,d]] returning (odds_ratio, ci_low, ci_high, p).
    Point estimate is the (unconditional) sample OR + Fisher two-sided p (as in
    ms_qtl_overlap); the 95% CI is the exact conditional interval. Mirrors safe_fisher
    so the new analysis scripts report odds ratios identically to the main annotator.
    """
    from scipy.stats import fisher_exact
    odds, p = fisher_exact([[a, b], [c, d]])
    ci_low, ci_high = np.nan, np.nan
    try:
        from scipy.stats.contingency import odds_ratio as _conditional_or
        ci = _conditional_or([[a, b], [c, d]]).confidence_interval(0.95)
        ci_low, ci_high = float(ci.low), float(ci.high)
    except Exception:
        pass
    return odds, ci_low, ci_high, p


def triple_universe_mask(df):
    """
    Boolean mask of assays where all three flags are evaluable: a SomaScan correlation
    AND a Pietzner residual are available. This is the ~1,838 SomaScan-overlapping
    target universe used for the permutation / sensitivity / independence analyses.
    """
    return df["olink_smpnorm_corr"].notna() & df["residual_all"].notna()


def annotation_tokens(value):
    """Split a ';'-joined annotation string into a lower-cased token set."""
    if value is None or (isinstance(value, float) and pd.isna(value)):
        return set()
    return {t.strip().lower() for t in str(value).split(";")
            if t.strip() and t.strip().lower() != "nan"}


def is_inducible(function_str):
    """HPA secretome function is an inducible signalling class."""
    return bool(annotation_tokens(function_str) & INDUCIBLE_FUNCTIONS)


def secretome_category(function_str, location_str):
    """
    One HPA secretome category per target, first match wins:
      inducible_disease_context -> secreted_to_blood -> secreted_elsewhere
      -> not_annotated_secreted
    """
    if is_inducible(function_str):
        return "inducible_disease_context"
    loc = annotation_tokens(location_str)
    if "secreted to blood" in loc:
        return "secreted_to_blood"
    if any(t.startswith("secreted") for t in loc):
        return "secreted_elsewhere"
    return "not_annotated_secreted"


def bh_qvalues(pvals):
    """Benjamini-Hochberg q-values, NaN-safe."""
    p = pd.Series(pvals, dtype=float)
    q = pd.Series(np.nan, index=p.index, dtype=float)
    ok = p.notna()
    if ok.any():
        from scipy.stats import false_discovery_control
        q.loc[ok] = false_discovery_control(p[ok].to_numpy(), method="bh")
    return q
