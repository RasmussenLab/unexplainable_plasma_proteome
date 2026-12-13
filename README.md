# unexplainable_plasma_proteome

Code and input data for *Separating target biology from assay limitations in large-scale
plasma proteomics*.

Olink Explore targets with <1% of their variance explained in Pietzner et al. 2025a are
intersected with published pQTL studies and with Olink–SomaScan correlations. 96 of 2,923
panel targets (3.3%) meet all three criteria; these are annotated with tissue, peptide and
pQTL evidence and assigned to four evidence groups.

## Definitions

Per-assay table, one row per Olink assay (n = 2,923). Assays measured by more than one
SomaScan aptamer are collapsed to one representative row, keeping the aptamer with the
highest Olink–SomaScan correlation (`slice_max` in `pqtl_overlap_and_plots.Rmd`).

| Criterion | Definition |
|---|---|
| <1% variance explained | residual variance ("All", Pietzner et al. 2025a) > 0.99 |
| No pQTL | no cis- or trans-pQTL in Sun 2023, Eldjarn 2023, Hawkes 2025, Dhindsa 2023 or Cai 2025 |
| No SomaScan correlation | absolute Olink–SomaScan Spearman rho < 0.1 (Eldjarn et al. 2023) |

Core set = all three true (n = 96). Targets without SomaScan data cannot be in the core
set, so the enrichment tests compare the core set with the remaining 1,746 assays measured
on both platforms (`--comparison-universe both-platforms`); passing `all` instead uses all
2,827 remaining assays.

Odds ratios are from Fisher's exact tests with exact conditional 95% confidence intervals
and two-sided p-values. Benjamini-Hochberg q-values are reported for the GTEx tissue tests.

## Setup

```
pip install pandas numpy scipy openpyxl matplotlib xlrd
Rscript scripts/setup_r_packages.R
unzip -d data data/dhindas_exwas_pqtl_trim.txt.zip
```

## Run order

```
python scripts/ms_qtl_overlap --comparison-universe both-platforms   # annotates the assay table, writes the enrichment report
python scripts/core_set_counts.py
python scripts/permutation_intersection.py
python scripts/threshold_sensitivity.py
python scripts/secretome_category.py
python scripts/core96_evidence_table.py
python scripts/plasma_detection.py
python scripts/abundance_and_lod.py
python scripts/supplementary_table.py
Rscript scripts/plot_permutation_threshold.R
Rscript scripts/plot_abundance_core_vs_other.R
Rscript -e 'rmarkdown::render("scripts/pqtl_overlap_and_plots.Rmd")'
```

Every script writes to `results/` and prints its key numbers.

## Analyses

| Script | What it does | Outputs |
|---|---|---|
| `ms_qtl_overlap` | Maps every evidence source onto the assay table by UniProt ID (gene symbol as fallback); splits cis- and trans-pQTLs by platform; assigns the HPA secretome category; runs the core-vs-other Fisher tests and the GTEx tissue tests | `data/..._annotated_with_evidence.xlsx`, `results/enrichment_report.csv` |
| `core_set_counts.py` | Counts behind the core-set definition and the Figure 1a–c intersection sets | `results/core_set_counts.csv` |
| `permutation_intersection.py` | Shuffles each criterion independently 10,000 times on the 1,838 targets where all three are evaluable, preserving each marginal count, and compares the triple-intersection size with the observed 96. Seed 1 | `results/permutation_intersection_results.csv`, `results/permutation_null_distribution.csv`, `.png`/`.pdf` |
| `threshold_sensitivity.py` | Triple-intersection size over residual-variance cutoffs (>0.95, 0.98, 0.99, 0.995) and absolute Spearman cutoffs (<0.05, 0.1, 0.2), pQTL criterion fixed | `results/threshold_sensitivity.csv`, heatmap `.png`/`.pdf` |
| `secretome_category.py` | Counts the HPA secretome categories in the core set and the comparison set | `results/category_counts.csv` |
| `core96_evidence_table.py` | One row per core target with its criteria, plasma evidence, measurement properties and evidence group | `results/core96_evidence.csv`/`.xlsx`, `results/core96_evidence_groups.csv` |
| `plasma_detection.py` | Below-LOD percentage, core versus comparison set (Mann-Whitney), and the Hartley et al. 2025 multi-tissue values for the core targets | `results/plasma_detection_stats.csv` |
| `abundance_and_lod.py` | Relative abundance rank and below-LOD percentage (Mann-Whitney), grouped by core-set membership and, separately, by cross-platform correlation | `results/abundance_and_lod_stats.csv`, `results/abundance_and_lod.csv` |
| `supplementary_table.py` | Builds the Supplementary Table | `results/Supplementary_Table.xlsx` |
| `plot_permutation_threshold.R` | Supplementary Figure 1a and 1b | `results/permutation_null_distribution_R.pdf`, `results/threshold_sensitivity_R.pdf` |
| `plot_abundance_core_vs_other.R` | Supplementary Figure 1c and 1d | `results/abundance_rank_R.pdf`, `results/below_lod_core_vs_other_R.pdf` |
| `pqtl_overlap_and_plots.Rmd` | Figure 1a–d and the count reconciliation | figures, printed counts |
| `analysis_common.py` | Shared loaders, cutoffs, secretome rules and the Fisher helper. Imported, not run | – |

### Evidence groups

Each core target is assigned to exactly one group, first match wins:

1. `G1_inducible_no_baseline_variation` (n = 13) — HPA secretome function is Interleukin,
   Cytokine, Interferon or Growth factor.
2. `G4_blood_secreted_unexplained` (n = 3) — not inducible, annotated as secreted to blood.
3. `G3_plasma_evidence_no_olink_signal` (n = 31) — independent plasma evidence: plasma MS
   detection (PeptideAtlas), an MS-based pQTL, or a SomaScan cis-pQTL.
4. `G2_no_plasma_evidence` (n = 49) — none of the above.

## Supplementary Table

`results/Supplementary_Table.xlsx`, two sheets. Boolean columns are TRUE/FALSE; **a blank
cell means the evidence could not be evaluated for that target** (for example
`soma_olink_correlated` is blank for the 1,081 targets without SomaScan data).

`olink_assay_summary`, all 2,923 panel targets:

| Column | Content |
|---|---|
| `Olink Assay`, `UniProt`, `Olink Panel`, `OlinkID`, `Olink Panelset` | Olink target identifiers |
| `SomaScan seqid`, `SomaScan target` | matched SomaScan aptamer (Eldjarn et al. 2023) |
| `Olink-SomaScan Spearman rho`, `Olink-SomaScan p-value` | cross-platform correlation |
| `Residual variance, All` | variance left unexplained (Pietzner et al. 2025a) |
| `Samples below LOD [%]` | below-LOD rate in the UK Biobank (Pietzner et al. 2025a) |
| `Abundance rank in Olink`, `Abundance rank in SomaScan` | relative abundance (Eldjarn et al. 2023) |
| `variance_explained_ge_1pct`, `pqtl_detected`, `soma_olink_correlated` | the three criteria, stated positively |
| `in_core_96` | target is in the core set |
| `hpa_secretome_category` | `inducible_disease_context`, `secreted_to_blood`, `secreted_elsewhere` or `not_annotated_secreted` |
| `pqtl_cis_olink`, `pqtl_trans_olink`, `pqtl_cis_somascan`, `pqtl_trans_somascan` | locus type by platform |
| `pqtl_detected_ms_plasma`, `pqtl_detected_somascan_plasma` | plasma pQTL by platform; MS pQTLs are not resolved into cis and trans in the source studies |
| `plasma_peptideatlas_evidence` | detected in the plasma PeptideAtlas |
| `gtex_tissue_enriched`, `gtex_tissues` | GTEx tissue enrichment |
| `Plasma below LOD [%] (Hartley et al., 2025)` | below-LOD rate in plasma in the multi-tissue dataset |
| `hpa_secreted`, `hpa_secretome_location`, `hpa_secretome_function`, `hpa_protein_classes` | Human Protein Atlas annotations |
| `evidence_group` | evidence group; blank outside the core set |

`core_96_targets`, the 96 core targets ordered by group and then by Olink abundance rank.
It repeats the identifiers, criteria, secretome category, evidence group and measurement
columns above, and adds `evidence_group_label` (the group in words), `plasma_evidence_type`
(`both`, `cis_pqtl`, `ms_detection`, `ms_pqtl` or `none`), `variance_explained_pct`,
`soma_olink_rho`, `inducible_signalling`, `hpa_secreted_to_blood`, `plasma_ms_detected`,
`ms_plasma_pqtl` and `note`.

## Data versions

| Source | Version |
|---|---|
| Human Plasma PeptideAtlas | release 2025.08 (`canonical_plasma_proteome.xls`, `ms_plasma_coordinate_mapping.xlsx`) |
| Human Protein Atlas | v24 (`hpa_24.tsv`, `hatlas.xlsx`) |
| GTEx Portal | accessed 12/01/2025 (`gtex_tissue_enrichment.xlsx`); male and female reproductive tissues merged into one category, giving 19 categories |
| Variance decomposition, below-LOD | Pietzner et al. 2025a (`pietzner_protein_association.txt`, `pietzner_et_al_medrxiv_2025.xlsx`, `pietzner_et_al_id_mapping.xlsx`) |
| Olink–SomaScan correlation, abundance ranks, SomaScan pQTLs | Eldjarn et al. 2023 (`eldjarn_assay_correlation.txt`, `eldjarn_et_al_nature_2023.xlsx`) |
| Olink pQTLs | Sun et al. 2023 (`sun_*_pqtl.txt`), Hawkes et al. 2025 (`hawkes_cis_pqtl.txt`, `hawkes_trans_pqtl.txt`), Dhindsa et al. 2023 (`dhindas_exwas_pqtl_trim.txt.zip`), Cai et al. 2025 (`cai_non_eur_pqtl.txt`) |
| MS-based plasma pQTLs | Niu et al. 2025 (`niu_et_al_2025_nat_genetics.xlsx`), Suhre et al. 2024 (`suhre_et_al_2024_nat_comms_2.xlsx`, `_3.xlsx`), Suhre et al. 2025 (`suhr_et_al_2025_nat_genetics.xlsx`), Xu et al. 2023 (`xu_et_al_nat_comms.xlsx`), Pietzner et al. 2025b |
| Multi-tissue Olink below-LOD | Hartley et al. 2025 (`hartley_et_al_2025_biorxivxlsx.xlsx`, `hartley_lod_plot_data.csv`) |
| Olink panel | `olink_assay_1013`, `olink_assay_summary_evidence_inaccuracies.xlsx` |

Two SomaScan target names are stored as dates in the published source
(`03/Sep` for SEPT3, and `14-3-3`). `supplementary_table.py` writes all name columns as
text and restores `SEPT3`.

## License

MIT, see [LICENSE](LICENSE).
