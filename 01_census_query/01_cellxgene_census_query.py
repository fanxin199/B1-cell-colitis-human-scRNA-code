"""
Script 01: CellxGene Census Query and Download
===============================================
Downloads IBD intestinal macrophage, B cell, and stromal cell expression data
from CellxGene Census (version 2025-11-08) for CellChat analysis.

Input:  CellxGene Census (online, version 2025-11-08)
Output: /workspace/cellchat_input/expression.mtx   -- genes × cells sparse matrix
        /workspace/cellchat_input/genes.txt         -- gene names
        /workspace/cellchat_input/barcodes.txt      -- cell barcodes
        /workspace/cellchat_input/cell_metadata.tsv -- cell type / disease metadata

Runtime estimate: ~10–20 min (network-dependent)

Software requirements:
  cellxgene-census==1.17.0
  anndata==0.12.1
  scanpy==1.11.4
  scipy==1.15.0
  numpy==2.1.0
  pandas==2.3.3
"""

import cellxgene_census
import numpy as np
import pandas as pd
import scipy.sparse as sp
import scipy.io
import anndata as ad
import scanpy as sc
import os
import warnings
warnings.filterwarnings("ignore")

os.makedirs("/workspace/cellchat_input", exist_ok=True)

# ── Gene list: CellChat CXCL pathway genes + IL10 for Breg identification ─────
clean_genes = [
    "ACKR1", "ACKR3", "CD74", "CXCL1", "CXCL10", "CXCL11", "CXCL12", "CXCL13",
    "CXCL16", "CXCL2", "CXCL3", "CXCL5", "CXCL6", "CXCL8", "CXCL9",
    "CXCR1", "CXCR2", "CXCR3", "CXCR4", "CXCR5", "CXCR6",
    "EBI3", "IL10", "IL12A", "IL12B", "IL12RB1", "IL12RB2", "IL23A", "IL23R",
    "IL27RA", "IL6ST", "MIF", "PF4", "PF4V1", "PPBP"
]
print(f"Gene list: {len(clean_genes)} genes")

# ── Cell types: macrophages + B cells + stromal cells ─────────────────────────
all_cell_types = [
    # Macrophage senders
    "gastrointestinal tract (lamina propria) macrophage",
    "TREM2-positive macrophage",
    "inflammatory macrophage",
    "macrophage",
    # Stromal CXCL12 senders
    "fibroblast",
    "myofibroblast cell",
    "pericyte",
    "stromal cell",
    "endothelial cell",
    # B cell receivers
    "naive B cell",
    "memory B cell",
    "germinal center B cell",
    "B cell",
]

# ── CellChat cell type label mapping ──────────────────────────────────────────
celltype_map = {
    "gastrointestinal tract (lamina propria) macrophage": "GI.LP.Macrophage",
    "TREM2-positive macrophage":                          "TREM2.Macrophage",
    "inflammatory macrophage":                            "Inflammatory.Macrophage",
    "macrophage":                                         "Macrophage",
    "fibroblast":                                         "Fibroblast",
    "myofibroblast cell":                                 "Myofibroblast",
    "pericyte":                                           "Pericyte",
    "stromal cell":                                       "Stromal",
    "endothelial cell":                                   "Endothelial",
    "naive B cell":                                       "Naive.B",
    "memory B cell":                                      "Memory.B",
    "germinal center B cell":                             "GC.B",
    "B cell":                                             "B.cell",
}

ct_filter = " or ".join([f"cell_type == '{ct}'" for ct in all_cell_types])

# ── Download from CellxGene Census ────────────────────────────────────────────
print("Opening CellxGene Census (version 2025-11-08)...")
census = cellxgene_census.open_soma(census_version="2025-11-08")

print("Downloading expression matrix from CellxGene Census...")
adata_cc = cellxgene_census.get_anndata(
    census=census,
    organism="Homo sapiens",
    obs_value_filter=(
        f"disease in ['ulcerative colitis', 'Crohn disease', 'inflammatory bowel disease'] and "
        f"tissue_general in ['colon', 'large intestine', 'intestine', 'small intestine'] and "
        f"({ct_filter})"
    ),
    var_value_filter=f"feature_name in {clean_genes}",
    obs_column_names=["cell_type", "disease", "tissue_general", "dataset_id",
                      "assay", "sex", "donor_id"],
    var_column_names=["feature_name", "feature_id"]
)

# Filter to IBD diseases only
ibd_diseases = ['ulcerative colitis', 'Crohn disease', 'inflammatory bowel disease']
adata_cc = adata_cc[adata_cc.obs["disease"].isin(ibd_diseases)].copy()
adata_cc.var_names = adata_cc.var["feature_name"].values
adata_cc.var_names_make_unique()

print(f"Downloaded: {adata_cc.shape[0]:,} cells × {adata_cc.shape[1]} genes")
print(f"Cell type distribution:\n{adata_cc.obs['cell_type'].value_counts().to_string()}")
print(f"Disease distribution:\n{adata_cc.obs['disease'].value_counts().to_string()}")

# ── Annotate CellChat cell type labels ────────────────────────────────────────
adata_cc.obs["cellchat_type"] = adata_cc.obs["cell_type"].map(celltype_map).astype(str)

# ── Identify IL10+CXCR4+ Breg-like cells ─────────────────────────────────────
# Use raw counts (before normalization) for gating
X_raw = adata_cc.X.toarray() if sp.issparse(adata_cc.X) else np.array(adata_cc.X)
gene_names = list(adata_cc.var_names)

il10_idx  = gene_names.index("IL10")
cxcr4_idx = gene_names.index("CXCR4")

b_cell_types = {"Naive.B", "Memory.B", "GC.B", "B.cell"}
is_bcell = adata_cc.obs["cellchat_type"].isin(b_cell_types).values
is_il10_pos  = X_raw[:, il10_idx]  > 0
is_cxcr4_pos = X_raw[:, cxcr4_idx] > 0
is_breg = is_bcell & is_il10_pos & is_cxcr4_pos

print(f"\nIL10+CXCR4+ Breg-like cells: {is_breg.sum():,}")
adata_cc.obs.loc[is_breg, "cellchat_type"] = "IL10.CXCR4.Breg"
print(f"CellChat cell type counts:\n{adata_cc.obs['cellchat_type'].value_counts().to_string()}")

# ── Normalize: log1p counts per 10,000 (CP10K) ────────────────────────────────
adata_cc.layers["counts"] = adata_cc.X.copy()
sc.pp.normalize_total(adata_cc, target_sum=1e4)
sc.pp.log1p(adata_cc)
X_lognorm = adata_cc.X.toarray() if sp.issparse(adata_cc.X) else np.array(adata_cc.X)
print(f"\nNormalization complete (log1p CP10K). Matrix shape: {X_lognorm.shape}")

# ── Export for CellChat (R) ───────────────────────────────────────────────────
# Expression matrix: genes × cells (CellChat convention)
X_for_r = sp.csr_matrix(X_lognorm.T)
scipy.io.mmwrite("/workspace/cellchat_input/expression.mtx", X_for_r)
print(f"Expression matrix saved: {X_for_r.shape} (genes × cells)")

with open("/workspace/cellchat_input/genes.txt", "w") as f:
    f.write("\n".join(gene_names))
print(f"Gene names saved: {len(gene_names)}")

cell_ids = list(adata_cc.obs_names)
with open("/workspace/cellchat_input/barcodes.txt", "w") as f:
    f.write("\n".join(cell_ids))
print(f"Cell barcodes saved: {len(cell_ids)}")

# Metadata
with open("/workspace/cellchat_input/cell_metadata.tsv", "w") as f:
    f.write("cell_id\tcellchat_type\tdisease\tcell_type\tdataset_id\n")
    for idx, row in adata_cc.obs.iterrows():
        f.write(f"{idx}\t{row['cellchat_type']}\t{row['disease']}\t"
                f"{row['cell_type']}\t{row['dataset_id']}\n")
print(f"Metadata saved: {adata_cc.n_obs:,} rows")

# Save lognorm matrix for downstream scripts
np.save("/workspace/cellchat_input/X_lognorm.npy", X_lognorm)
np.save("/workspace/cellchat_input/gene_names.npy", np.array(gene_names))
adata_cc.obs.to_csv("/workspace/cellchat_input/obs_metadata.tsv", sep="\t")
print("\nAll files saved to /workspace/cellchat_input/")
print("Next step: run 02_magic_imputation.py")
