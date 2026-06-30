"""
Script 07a: Generate figureS10d_dotplot_data.tsv
==========================================
Downloads IBD intestinal cells from CellxGene Census (11 IL-12 family genes),
applies MAGIC imputation to selected sparse pathway-related genes, then computes per-cell-type
mean expression and % expressing cells for the Figure S10D dot plot.

This script is independent of the CellChat pipeline (scripts 01–03). It uses
a smaller gene set (11 genes vs 35) and human-readable cell type labels
(e.g. "GI LP Macrophage") rather than CellChat dot-notation labels.

Input:  CellxGene Census (online, version 2025-11-08)

Output: /mnt/results/figureS10d_dotplot_data.tsv
          126 rows × 5 columns:
            cell_type  -- human-readable label (14 types)
            gene       -- one of 9 dot-plot genes
            n_cells    -- cells in that type
            mean_expr  -- mean log1p CP10K (MAGIC-imputed for sparse genes)
            pct_expr   -- % cells with raw lognorm > 0

Runtime estimate: ~15–30 min (Census download + MAGIC on ~184,906 cells)

Software requirements:
  cellxgene-census==1.17.0
  scanpy==1.11.4
  anndata==0.12.1
  magic-impute  (install: pip install magic-impute)
  numpy==2.1.0
  pandas==2.3.3
  scipy==1.15.0

Note: magic-impute version was not logged during the original analysis.
      Install the latest version from PyPI: pip install magic-impute
"""

import cellxgene_census
import numpy as np
import pandas as pd
import scipy.sparse as sp
import anndata as ad
import scanpy as sc
import magic
import warnings
warnings.filterwarnings("ignore")

# ── Gene list ─────────────────────────────────────────────────────────────────
# 9 dot-plot genes + IL10 and CXCR4 for Breg gating (not shown in dot plot)
target_genes = [
    "EBI3", "IL27RA", "IL6ST",
    "IL12A", "IL12B", "IL23A",
    "IL12RB1", "IL23R", "IL12RB2",
    "IL10", "CXCR4"
]

# Genes to impute with MAGIC (sparse ligands/receptors)
# IL6ST is dense and is NOT imputed
sparse_genes = ["IL12A", "IL12B", "IL23A", "EBI3", "IL27RA",
                "IL12RB1", "IL12RB2", "IL23R"]

# Genes shown in the dot plot (display order)
dot_genes = ["EBI3", "IL27RA", "IL6ST", "IL12A", "IL12B",
             "IL23A", "IL12RB1", "IL23R", "IL12RB2"]

# ── Cell types ────────────────────────────────────────────────────────────────
all_cell_types = [
    "gastrointestinal tract (lamina propria) macrophage",
    "TREM2-positive macrophage", "inflammatory macrophage", "macrophage",
    "fibroblast", "myofibroblast cell", "pericyte", "stromal cell", "endothelial cell",
    "naive B cell", "memory B cell", "germinal center B cell", "B cell",
]

# Human-readable label map (used in dot plot axis)
# Note: uses plain spaces, not dot-notation (different from CellChat pipeline)
celltype_map = {
    "gastrointestinal tract (lamina propria) macrophage": "GI LP Macrophage",
    "TREM2-positive macrophage":   "TREM2 Macrophage",
    "inflammatory macrophage":     "Inflammatory Macrophage",
    "macrophage":                  "Macrophage",
    "fibroblast":                  "Fibroblast",
    "myofibroblast cell":          "Myofibroblast",
    "pericyte":                    "Pericyte",
    "stromal cell":                "Stromal",
    "endothelial cell":            "Endothelial",
    "naive B cell":                "Naive B",
    "memory B cell":               "Memory B",
    "germinal center B cell":      "GC B",
    "B cell":                      "B cell",
}

# Display order for dot plot rows
ct_order = [
    "GI LP Macrophage", "TREM2 Macrophage", "Inflammatory Macrophage", "Macrophage",
    "IL10+CXCR4+ Breg",
    "Memory B", "GC B", "Naive B", "B cell",
    "Fibroblast", "Myofibroblast", "Stromal", "Endothelial", "Pericyte"
]

# ── Step 1: Download from CellxGene Census ────────────────────────────────────
print("Opening CellxGene Census (version 2025-11-08)...")
census = cellxgene_census.open_soma(census_version="2025-11-08")

ct_filter = " or ".join([f"cell_type == '{ct}'" for ct in all_cell_types])

print("Downloading IBD intestinal cells (11 genes)...")
adata = cellxgene_census.get_anndata(
    census=census,
    organism="Homo sapiens",
    obs_value_filter=(
        f"disease in ['ulcerative colitis','Crohn disease','inflammatory bowel disease'] and "
        f"tissue_general in ['colon','large intestine','intestine','small intestine'] and "
        f"({ct_filter})"
    ),
    var_value_filter=f"feature_name in {target_genes}",
    obs_column_names=["cell_type", "disease", "tissue_general", "dataset_id", "donor_id"],
    var_column_names=["feature_name", "feature_id"]
)

ibd_diseases = ['ulcerative colitis', 'Crohn disease', 'inflammatory bowel disease']
adata = adata[adata.obs["disease"].isin(ibd_diseases)].copy()
adata.var_names = adata.var["feature_name"].values
adata.var_names_make_unique()
print(f"Downloaded: {adata.shape[0]:,} cells × {adata.shape[1]} genes")
print(f"Genes: {list(adata.var_names)}")

# ── Step 2: Normalize (log1p counts per 10,000; CP10K) ────────────────────────
adata.layers["counts"] = adata.X.copy()
sc.pp.normalize_total(adata, target_sum=1e4)
sc.pp.log1p(adata)
X_lognorm = adata.X.toarray() if sp.issparse(adata.X) else np.array(adata.X)
gene_names = list(adata.var_names)
print("Normalized (log1p CP10K).")

# ── Step 3: Gate IL10+CXCR4+ Breg-like cells ─────────────────────────────────
# Gate uses lognorm values (> 0 equivalent to raw UMI > 0 since log1p(0) = 0)
il10_idx  = gene_names.index("IL10")
cxcr4_idx = gene_names.index("CXCR4")
bcell_types = {"naive B cell", "memory B cell", "germinal center B cell", "B cell"}
bcell_mask = adata.obs["cell_type"].isin(bcell_types).values
breg_mask  = (X_lognorm[:, il10_idx] > 0) & (X_lognorm[:, cxcr4_idx] > 0) & bcell_mask
print(f"IL10+CXCR4+ Breg-like cells: {breg_mask.sum():,}")

# ── Step 4: Annotate cell types ───────────────────────────────────────────────
adata.obs["celltype"] = adata.obs["cell_type"].map(celltype_map).astype(str)
adata.obs.loc[breg_mask, "celltype"] = "IL10+CXCR4+ Breg"
print(f"\nCell type counts:\n{adata.obs['celltype'].value_counts().to_string()}")

# ── Step 5: MAGIC imputation (sparse ligands/receptors only) ──────────────────
sparse_present = [g for g in sparse_genes if g in gene_names]
print(f"\nApplying MAGIC to {len(sparse_present)} sparse genes: {sparse_present}")
print("IL6ST is dense and is NOT imputed.")

adata_magic_in = ad.AnnData(
    X=X_lognorm,
    obs=adata.obs[["celltype"]].copy(),
    var=pd.DataFrame(index=gene_names)
)

# Parameters: t=3, knn=10, random_state=42, n_jobs=4
magic_op = magic.MAGIC(t=3, knn=10, random_state=42, n_jobs=4, verbose=False)
adata_magic_out = magic_op.fit_transform(adata_magic_in, genes=sparse_present)

# Merge imputed values back into full matrix
X_magic = X_lognorm.copy()
for g in sparse_present:
    if g in list(adata_magic_out.var_names):
        src_idx = list(adata_magic_out.var_names).index(g)
        dst_idx = gene_names.index(g)
        X_magic[:, dst_idx] = np.array(adata_magic_out.X[:, src_idx]).flatten()

print("\nSparsity before → after MAGIC:")
for g in sparse_present:
    idx = gene_names.index(g)
    orig = np.mean(X_lognorm[:, idx] > 0) * 100
    imp  = np.mean(X_magic[:, idx] > 0) * 100
    print(f"  {g}: {orig:.2f}% → {imp:.2f}%")
il6st_idx = gene_names.index("IL6ST")
print(f"  IL6ST (dense, not imputed): {np.mean(X_lognorm[:, il6st_idx] > 0)*100:.2f}%")

# ── Step 6: Compute dot plot statistics ───────────────────────────────────────
# mean_expr: MAGIC-imputed for sparse genes; raw lognorm for IL6ST
# pct_expr:  always raw lognorm > 0 (pre-imputation)
celltypes = adata.obs["celltype"].values
records = []
for ct in ct_order:
    ct_mask = celltypes == ct
    n_cells = int(ct_mask.sum())
    for gene in dot_genes:
        idx = gene_names.index(gene)
        mean_val = float(X_magic[ct_mask, idx].mean()) if gene in sparse_present \
                   else float(X_lognorm[ct_mask, idx].mean())
        pct_val  = float((X_lognorm[ct_mask, idx] > 0).mean() * 100)
        records.append({
            "cell_type": ct,
            "gene":      gene,
            "n_cells":   n_cells,
            "mean_expr": round(mean_val, 4),
            "pct_expr":  round(pct_val, 2)
        })

dot_df7 = pd.DataFrame(records)

# ── Step 7: Display and save ──────────────────────────────────────────────────
print("\n=== Figure S10D dot plot data (mean_expr | pct_expr%) ===")
for ct in ct_order:
    sub = dot_df7[dot_df7["cell_type"] == ct]
    vals = " | ".join([f"{r.gene}:{r.mean_expr:.2f}({r.pct_expr:.0f}%)"
                       for _, r in sub.iterrows()])
    print(f"  {ct:30s}: {vals}")

dot_df7.to_csv("/mnt/results/figureS10d_dotplot_data.tsv", sep="\t", index=False)
print(f"\nSaved: /mnt/results/figureS10d_dotplot_data.tsv  ({len(dot_df7)} rows)")
print("Next step: run 06_figures/figureS10d_il12family_dotplot.R")
