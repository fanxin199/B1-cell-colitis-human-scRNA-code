# Data S1: Analysis Code for Breg scRNA-seq Reanalysis

This archive contains all analysis code used in the computational reanalysis
of human colonic single-cell RNA-seq data to characterize a transcriptionally
defined IL10+CXCR4+ regulatory B-cell-like population in inflammatory bowel disease.

---

## Data Sources

All data used in this analysis are publicly available:

1. **Smillie et al. (2019)** — Human colon immune cells
   - Source: UCSC Cell Browser
   - URL: https://cells.ucsc.edu/human-colon/immune/
   - Reference: Smillie CS et al. *Cell*. 2019;178(2):372–386.e17.
     DOI: 10.1016/j.cell.2019.06.029

2. **CellxGene Census (version 2025-11-08)** — IBD intestinal cells
   - Source: Chan Zuckerberg Initiative CellxGene
   - URL: https://cellxgene.cziscience.com/
   - Disease filter: ulcerative colitis, Crohn disease, inflammatory bowel disease
   - Tissue filter: colon, large intestine, intestine, small intestine
   - Contributing datasets:
     - Oliver et al. (2024) *Nature*. DOI: 10.1038/s41586-024-07571-1
     - Kong et al. (2023) *Immunity*. DOI: 10.1016/j.immuni.2023.01.002
     - Elmentaite et al. (2021) *Nature*. DOI: 10.1038/s41586-021-03852-1
     - Elmentaite et al. (2020) *Dev Cell*. DOI: 10.1016/j.devcel.2020.11.010

---

## Software Requirements

### Python (version 3.11.14)

Install dependencies:
```bash
pip install -r environment/requirements_python.txt
```

Key packages (confirmed versions from original analysis):
- `cellxgene-census==1.17.0`
- `scanpy==1.11.4`
- `anndata==0.12.1`
- `numpy==2.1.0`, `pandas==2.3.3`, `scipy==1.15.0`
- `magic-impute` — version not logged; install latest: `pip install magic-impute`

### R (version 4.4.2)

See `environment/session_info_R.txt` for full package list.

Key packages (confirmed versions):
- `ggplot2 4.0.2`, `dplyr 1.2.0`, `tidyr 1.3.2`
- `ggpubr 0.6.3`, `patchwork 1.3.2`
- `CellChat v2` (jinworks/CellChat, GitHub) — version not logged
- `svglite` — for SVG output (optional; PNG fallback is built in)

Install R packages:
```r
install.packages(c("ggplot2", "dplyr", "tidyr", "ggpubr", "patchwork", "svglite"))
if (!requireNamespace("devtools")) install.packages("devtools")
devtools::install_github("jinworks/CellChat")
```

---

## Complete File Manifest

| # | File | Lang | Description |
|---|------|------|-------------|
| 1 | `01_census_query/01_cellxgene_census_query.py` | Python | Download IBD cells from CellxGene Census (35 genes, 13 source annotations plus the derived Breg-like population); normalize and export CellChat inputs |
| 2 | `02_magic_cellchat_prep/02_magic_imputation.py` | Python | Selective MAGIC imputation of sparse pathway-related genes while retaining receiver-defining receptor genes at original log-normalized values |
| 3 | `03_cellchat/03_cellchat_pipeline.R` | R | CellChat v2 CXCL pathway analysis on 184,906 cells; export significant interactions |
| 4 | `04_smillie2019/04_smillie2019_breg_analysis.py` | Python | Download Smillie 2019; gate IL10+CXCR4+ Breg cells; normalize; compute apoptosis module scores |
| 5 | `05_statistics/05_wilcoxon_tests.R` | R | Pairwise Wilcoxon tests + BH correction for IL10, apoptosis score, net apoptosis score |
| 6 | `06_figures/figure8a_breg_frequency.R` | R | Figure 8A: group-aggregated Breg-like frequency bar chart generated from upstream counts |
| 7 | `06_figures/figure8b_cxcl12_breg_sender_ranking.R` | R | Figure 8B: single-panel CXCL12→Breg communication probability bar chart |
| 8 | `06_figures/figure8c_cxcl12_breg_vs_other_bcells.R` | R | Figure 8C: comparison of CXCL12 probability to Breg vs other B cells |
| 9 | `06_figures/figure8d_apoptosis_score.R` | R | Figure 8D: apoptosis module score violin plots with BH-adjusted labels for the tested scores |
| 10 | `06_figures/figureS10a_interaction_heatmap.R` | R | Figure S10A: CellChat CXCL pathway interaction heatmap |
| 11 | `06_figures/figureS10b_il10_violin.R` | R | Figure S10B: IL10 expression violin plot with BH-adjusted Wilcoxon labels |
| 12 | `06_figures/figureS10c_apoptosis_dotplot.R` | R | Figure S10C: apoptosis gene dot plot (reads figureS10c_dotplot_data.tsv) |
| 13 | `06_figures/figureS10d_il12family_dotplot.R` | R | Figure S10D: IL-12 family dot plot (reads figureS10d_dotplot_data.tsv) |
| 14 | `07_dotplot_data/07a_figureS10d_dotplot_data.py` | Python | Generate figureS10d_dotplot_data.tsv: Census download (11 genes) + MAGIC + per-cell-type dot plot statistics |
| 15 | `07_dotplot_data/07b_figureS10c_dotplot_data.py` | Python | Generate figureS10c_dotplot_data.tsv: Smillie 2019 download + Breg gate + per-gene × Health dot plot statistics |
| — | `environment/requirements_python.txt` | — | Python package version list |
| — | `environment/session_info_R.txt` | — | R package version list and install instructions |

---

## Execution Order and Input/Output Dependencies

Scripts must be run in the order shown. Scripts at the same step number are
independent of each other and can be run in any order within that step.

### Step 1 — CellxGene Census download (CellChat pipeline)

| Script | Inputs | Outputs |
|--------|--------|---------|
| `01_census_query/01_cellxgene_census_query.py` | CellxGene Census (online) | `/workspace/cellchat_input/expression.mtx` (genes × cells) |
| | | `/workspace/cellchat_input/genes.txt` |
| | | `/workspace/cellchat_input/barcodes.txt` |
| | | `/workspace/cellchat_input/cell_metadata.tsv` |
| | | `/workspace/cellchat_input/X_lognorm.npy` |
| | | `/workspace/cellchat_input/gene_names.npy` |
| | | `/workspace/cellchat_input/obs_metadata.tsv` |

### Step 2 — MAGIC imputation

| Script | Inputs | Outputs |
|--------|--------|---------|
| `02_magic_cellchat_prep/02_magic_imputation.py` | `/workspace/cellchat_input/X_lognorm.npy` | `/workspace/cellchat_input/expression_magic.mtx` |
| | `/workspace/cellchat_input/gene_names.npy` | |
| | `/workspace/cellchat_input/obs_metadata.tsv` | |

### Step 3 — CellChat pipeline

| Script | Inputs | Outputs |
|--------|--------|---------|
| `03_cellchat/03_cellchat_pipeline.R` | `/workspace/cellchat_input/expression_magic.mtx` | `/mnt/results/cellchat_significant_interactions.tsv` |
| | `/workspace/cellchat_input/genes.txt` | `/workspace/cellchat_output/cellchat_object.rds` |
| | `/workspace/cellchat_input/barcodes.txt` | |
| | `/workspace/cellchat_input/cell_metadata.tsv` | |

### Step 4 — Smillie 2019 analysis

| Script | Inputs | Outputs |
|--------|--------|---------|
| `04_smillie2019/04_smillie2019_breg_analysis.py` | UCSC Cell Browser (online) | `/mnt/results/breg_celllevel_data.tsv` (225 cells × scores) |
| | | `/mnt/results/breg_group_frequency.tsv` (three disease-group frequencies) |
| | | `/workspace/smillie2019/breg_il10_cxcr4.tsv` |
| | | `/workspace/smillie2019/all_bcells.tsv` |

### Step 5 — Statistics

| Script | Inputs | Outputs |
|--------|--------|---------|
| `05_statistics/05_wilcoxon_tests.R` | `/mnt/results/breg_celllevel_data.tsv` | `/mnt/results/breg_statistics.tsv` (9 comparisons) |

### Step 6 — Dot plot data generation (independent of CellChat pipeline)

These two scripts are independent Census/Smillie queries that generate the
intermediate TSV files consumed by the figure scripts. They can be run in
parallel with steps 1–3 if desired.

| Script | Inputs | Outputs |
|--------|--------|---------|
| `07_dotplot_data/07a_figureS10d_dotplot_data.py` | CellxGene Census (online) | `/mnt/results/figureS10d_dotplot_data.tsv` (126 rows × 5 cols) |
| `07_dotplot_data/07b_figureS10c_dotplot_data.py` | UCSC Cell Browser (online) | `/mnt/results/figureS10c_dotplot_data.tsv` (33 rows × 6 cols) |

### Step 7 — Figure generation

All figure scripts can be run in any order once their inputs are available.

| Script | Inputs | Outputs |
|--------|--------|---------|
| `06_figures/figure8a_breg_frequency.R` | `breg_group_frequency.tsv` | `figure8a_breg_frequency.svg/.png` |
| `06_figures/figure8b_cxcl12_breg_sender_ranking.R` | `cellchat_significant_interactions.tsv` | `figure8b_cxcl12_breg_sender_ranking.svg/.png` plus `_immunity` aliases |
| `06_figures/figure8c_cxcl12_breg_vs_other_bcells.R` | `cellchat_significant_interactions.tsv` | `figure8c_cxcl12_breg_vs_other_bcells.svg/.png` |
| `06_figures/figure8d_apoptosis_score.R` | `breg_celllevel_data.tsv`, `breg_statistics.tsv` | `figure8d_apoptosis_score.svg/.png` |
| `06_figures/figureS10a_interaction_heatmap.R` | `cellchat_significant_interactions.tsv` | `figureS10a_interaction_heatmap.svg/.png` |
| `06_figures/figureS10b_il10_violin.R` | `breg_celllevel_data.tsv`, `breg_statistics.tsv` | `figureS10b_il10_violin.svg/.png` |
| `06_figures/figureS10c_apoptosis_dotplot.R` | `figureS10c_dotplot_data.tsv` | `figureS10c_apoptosis_dotplot.svg/.png` |
| `06_figures/figureS10d_il12family_dotplot.R` | `figureS10d_dotplot_data.tsv` | `figureS10d_il12family_dotplot.svg/.png` |

> All figure output paths are under `/mnt/results/`. All intermediate workspace
> files are under `/workspace/` and are not required after the figures are saved.

---

## Key Analysis Parameters

### Breg Gating (Smillie 2019)
- B cell clusters: Follicular, GC, Cycling B, Plasma
- Gate: IL10 > 0 AND CXCR4 > 0 (raw UMI counts)
- Result: 225 cells (Healthy=68, Non-inflamed=59, Inflamed=98)

### Breg Gating (CellxGene Census — CellChat and Figure S10D)
- Gate: IL10 > 0 AND CXCR4 > 0 in log1p CP10K values
  (equivalent to raw UMI > 0 since log1p(0) = 0)
- Result: 494 cells across IBD cohort

### Normalization
- Smillie 2019: log₂(count / nUMI × 10,000 + 1)
- CellxGene Census: log1p counts per 10,000 (CP10K; scanpy
  `normalize_total` target_sum=10⁴ + `log1p`)

### MAGIC Imputation
- **CellChat pipeline (script 02)**: selected sparse pathway-related genes —
  IL12A, IL12B, IL23A, CXCL12, EBI3, and IL27RA. Receptor genes used to
  define CellChat receivers (IL12RB1, IL12RB2, IL23R, and CXCR4) are not
  imputed. Because CellChat is restricted to the CXCL pathway, CXCL12 is the
  imputed ligand that contributes directly to the reported communication analysis.
- **Figure S10D dot plot (script 07a)**: all sparse genes — IL12A, IL12B, IL23A, EBI3,
  IL27RA, IL12RB1, IL12RB2, IL23R. IL6ST is dense and is NOT imputed.
  Receptors are imputed here because the goal is visual expression display,
  not communication probability inference.
- Parameters (both): t=3, knn=10, random_state=42, n_jobs=4

### CellChat
- Database: CellChatDB.human, CXCL pathway
- 14 cell types (13 Census types + IL10+CXCR4+ Breg)
- 132 significant interactions (p < 0.05)

### Statistical Tests
- Pairwise Wilcoxon rank-sum tests (two-sided)
- Multiple testing correction: Benjamini-Hochberg (BH) FDR
- Variables: IL10_norm, apop_score, net_apop_score

---

## Notes

- **CellChat version**: not logged during the original analysis. Install from
  `jinworks/CellChat` (v2.x) and verify compatibility with R 4.4.x.
- **magic-impute version**: not logged. Install the latest compatible release from PyPI.
- **Gene italicization**: plotting scripts use plotmath italic formatting for
  human gene symbols in generated SVG/PNG labels where the labels denote
  genes/transcripts. Any additional manual assembly in vector graphics software
  should preserve these italicized gene labels without changing data values.
- **MAGIC scope difference**: scripts 02 and 07a use different MAGIC gene sets
  by design — see "MAGIC Imputation" section above.
- **Final manuscript numbering**: figure-generating scripts and output files
  are named directly by the final manuscript panels, Figure 8A-D and Figure S10A-D.
- Any additional information required to reanalyze the data is available from
  the lead contact upon request.
