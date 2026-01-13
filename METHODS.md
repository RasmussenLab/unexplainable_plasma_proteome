# Methods: Protein Evidence Annotation and Enrichment Analysis

## Overview
We developed a comprehensive annotation pipeline to characterize plasma proteins from the Olink Explore assay panel with respect to existing pQTL evidence, tissue expression patterns, secretome properties, and protein functional classes. The analysis compared proteins lacking pQTL, genetic variation, and correlation evidence ("core" unexplained proteins) against all other proteins in the panel.

## Input Data

### Primary Dataset
- **Olink Assay Summary**: Excel file containing Olink Explore protein panel with UniProt IDs, gene symbols, and three boolean flags:
  - `no_pqtl`: No protein quantitative trait loci evidence
  - `no_var`: No genetic variation associated with protein levels
  - `no_corr`: No correlation with known factors
- **Core proteins**: Defined as proteins with all three flags set to TRUE (n=96)
- **Other proteins**: All remaining proteins in the panel (n=2,827)

### Evidence Sources

#### Tissue Expression (GTEx)
- GTEx tissue enrichment data (`gtex_tissue_enrichment.xlsx`)
- Tissue-specific protein expression patterns across 20 tissues
- Binary enrichment annotations per tissue

#### Plasma Proteome Evidence (Plasma Peptide Atlas)
- **MS-based plasma mapping**: Mass spectrometry coordinate mapping data (`ms_plasma_coordinate_mapping.xlsx`)
- **Canonical plasma proteome**: Reference plasma proteome dataset (`canonical_plasma_proteome.xls`)
- Both sources from the Plasma Peptide Atlas project
- Combined to create a union of MS-detected plasma proteins

#### Plasma pQTL Studies
- **Niu et al. 2025** (Nature Genetics): UniProt-based pQTL mapping
- **Suhre et al. 2024** (Nature Communications): Two supplementary tables combined (sheets 2 and 3)
- **Suhre et al. 2025** (Nature Genetics): Additional pQTL study analyzed separately
- **Pietzner et al. 2025** (medRxiv): Seer ID-based assay mapped to UniProt via separate mapping file
- **Xu et al.** (Nature Communications): UniProt IDs with gene suffix (format: UniProtID.Gene)
- **Eldjarn et al. 2023** (Nature): SomaScan-based pQTL data

#### Tissue pQTL Studies
- **Fan/Fang et al. 2025** (medRxiv): Tissue-specific pQTL data, mapped via Ensembl IDs with fallback to gene symbols

#### Limit of Detection Analysis
- **Hartle et al. 2025** (bioRxiv): Tissue-specific percent below limit of detection (% below LOD)
  - Analyzed tissues: plasma, aorta, liver, mammary, muscle
  - Gene-based mapping to calculate tissue-specific detection rates
- **Hartle pQTL data**: Tissue-specific pQTL annotations for the same tissues

#### Human Protein Atlas (HPA v24)
- Tab-separated file with comprehensive protein annotations:
  - **Secretome location**: Subcellular secretion sites (e.g., "Secreted to blood")
  - **Secretome function**: Functional classification of secreted proteins (e.g., Interleukin, Enzyme, Cytokine)
  - **Protein class**: Comma-separated list of protein classifications (e.g., "Plasma proteins", "Enzymes", "Predicted intracellular proteins")
- Proteins mapped by both UniProt ID and gene symbol

## Data Processing Pipeline

### 1. Identifier Normalization
All protein identifiers were normalized to facilitate cross-dataset matching:
- **UniProt IDs**: Converted to uppercase, whitespace trimmed
- **Gene symbols**: Converted to uppercase, whitespace trimmed
- **Ensembl IDs**: Version suffixes removed (e.g., ENSG00000123456.7 → ENSG00000123456)
- Multi-value fields split on common delimiters (semicolon, comma)
- Special handling for UniProt.Gene format (suffix after period removed when specified)

### 2. Evidence Mapping Strategy

#### GTEx Tissue Mapping
- Matched proteins to enriched tissues using UniProt IDs
- For each protein, recorded:
  - Binary flag for any GTEx tissue presence
  - Semicolon-separated list of all enriched tissues
  - Count of unique enriched tissues

#### Plasma Evidence Integration
- Created union set from MS plasma mapping and canonical plasma proteome
- Binary annotation for presence in either source

#### pQTL Evidence Aggregation
- Each study mapped independently using study-specific identifiers
- **Pietzner study**: Required two-step mapping via Seer ID intermediate
- **Xu study**: Suffix removal applied to handle UniProt.Gene format
- **Fan study**: Primary mapping via Ensembl IDs with Ensembl→UniProt conversion; gene symbol fallback for unmapped entries
- Composite flag created for "any plasma pQTL" evidence across: Niu, Suhre (2024 & 2025), Pietzner, and Xu studies

#### Hartle LOD Analysis
- Gene symbol-based matching (case-insensitive)
- Numeric % below LOD values extracted per tissue
- Generated tissue-specific histograms comparing core vs. other proteins
- Created combined density plots across all tissues

#### HPA Annotation Strategy
- Dual identifier matching: UniProt ID OR gene symbol
- **Secreted protein classification**: Protein marked as secreted if it has:
  - Non-empty "Secretome location" field (e.g., "Secreted to blood"), OR
  - Non-empty "Secretome function" field (e.g., "Interleukin", "Cytokine")
  - Note: A protein is considered secreted if EITHER field is populated (inclusive OR logic)
- **Protein class handling**: Comma-separated values split and stored as sets
  - Each protein can belong to multiple classes
  - Stored as both set (for analysis) and semicolon-delimited string (for export)

### 3. Statistical Analysis

#### Proportion Comparisons
For each binary evidence type, calculated:
- Proportion in core proteins: `p_core = n_positive_core / n_core`
- Proportion in other proteins: `p_other = n_positive_other / n_other`
- Odds ratio (OR) using Fisher's exact test
- Two-tailed p-value from Fisher's exact test
- FDR-adjusted p-value (Benjamini-Hochberg method, applied within analysis group)

#### Continuous Variable Comparisons
For numeric features (e.g., % below LOD, number of tissues):
- Mean values calculated for core and other protein groups
- Sample sizes reported for each group

#### Tissue-Specific Enrichment
- Conducted for each GTEx tissue individually
- **Tissue grouping**: Male and Female reproductive tissues combined into a single "Reproductive" category to avoid double-counting and increase statistical power
- Fisher's exact test comparing tissue presence rates: core vs. other
- Results sorted by total protein count per tissue

#### HPA Protein Class Enrichment
- Analyzed top 30 most frequent protein classes
- For each class, compared prevalence: core vs. other proteins
- Fisher's exact test with OR and p-value reported
- Proteins can contribute to multiple classes

#### HPA Secretome Function Enrichment
- Analyzed all unique secretome function categories
- Compared function prevalence: core vs. other proteins
- Fisher's exact test for each function category
- Sorted by total protein count

### 4. Visualization Outputs

#### Hartle LOD Distributions
- **Individual tissue histograms**: 
  - Overlaid density histograms (core proteins in red, other proteins in blue)
  - 30 bins or adaptive binning for small sample sizes
  - Saved as PNG (150 DPI)
- **Combined density plot**:
  - Line plots for all tissues on single figure
  - Solid lines for "other" proteins, dashed lines for "core" proteins
  - Color-coded by tissue
- **Plot data export**: CSV file with tissue, group (core/other), and % below LOD values for reproducibility

## Output Files

### Annotated Dataset
Excel file with original data plus additional columns:
- `core_all_true`: Boolean indicating core protein status
- `gene_symbol`, `gene_symbol_norm`: Original and normalized gene symbols
- `in_gtex`, `gtex_tissues`, `gtex_n_tissues`: GTEx presence and tissue annotations
- `in_plasma_evidence`: Plasma Peptide Atlas detection flag (MS mapping OR canonical)
- `pqtl_plasma_*`: Individual study pQTL flags (niu, suhr, suhr_2025, pietzner, xu, eldjarn)
- `pqtl_any_plasma`: Composite plasma pQTL flag
- `pqtl_tissue_fan`: Tissue pQTL evidence
- `hartle_*_percent_below_lod`: Numeric LOD values per tissue
- `pqtl_hartle_*`: Tissue-specific pQTL flags from Hartle data
- `hpa_secreted`: Boolean secretome annotation
- `hpa_secretome_location`, `hpa_secretome_location_str`: Secretion location sets and strings
- `hpa_secretome_function`, `hpa_secretome_function_str`: Secretome function sets and strings
- `hpa_protein_classes`, `hpa_protein_classes_str`, `hpa_n_classes`: Protein class annotations

### Console Report
Printed summary including:
- Core vs. other proportions for all binary features
- Odds ratios, Fisher exact p-values, and FDR-adjusted p-values
- Mean values for continuous features
- Tissue-specific enrichment analysis (GTEx) with FDR correction
- Top 30 protein class enrichments (HPA) with FDR correction
- All secretome function enrichments (HPA) with FDR correction

### Visualization Files
- `hartle_plots/[tissue]_lod_hist.png`: Per-tissue LOD histograms
- `hartle_plots/hartle_lod_combined_density.png`: Combined density plot
- `hartle_plots/hartle_lod_plot_data.csv`: Raw plotting data

## Software and Dependencies
- Python 3.x
- pandas: Data manipulation and Excel I/O
- numpy: Numerical operations
- matplotlib: Visualization
- scipy: Fisher's exact test (optional, graceful degradation if unavailable)

## Key Methodological Considerations

1. **Multiple identifier matching**: Proteins matched by UniProt ID as primary key, with gene symbol as fallback to maximize mapping success

2. **Missing data handling**: 
   - Empty/NaN values normalized to empty strings
   - "nan" string literals treated as missing
   - Missing values excluded from numeric calculations

3. **Multiple testing correction**: Benjamini-Hochberg FDR correction applied separately to four analysis groups:
   - Boolean annotations (pQTL, plasma evidence, HPA secreted, etc.)
   - GTEx tissue-specific enrichments
   - HPA protein class enrichments  
   - HPA secretome function enrichments
   - FDR correction performed using scipy.stats.false_discovery_control (or statsmodels.stats.multitest.multipletests as fallback)
   - Both raw p-values and FDR-adjusted p-values reported

4. **Enrichment directionality**: Odds ratios >1 indicate enrichment in core proteins; <1 indicate depletion

5. **Set-based operations**: Protein class and secretome function analyses allow proteins to belong to multiple categories simultaneously
