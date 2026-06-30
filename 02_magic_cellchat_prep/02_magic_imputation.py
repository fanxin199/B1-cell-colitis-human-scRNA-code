"""
Script 02: Selective MAGIC Imputation for CellChat Input
=========================================================
Applies MAGIC imputation selectively to sparse pathway-related genes
(IL12A, IL12B, IL23A, CXCL12, EBI3, IL27RA). The receptor genes used to
define CellChat receivers are kept at their original log-normalized values.

Input:  /workspace/cellchat_input/X_lognorm.npy       -- log1p CP10K matrix (cells × genes)
        /workspace/cellchat_input/gene_names.npy       -- gene names
        /workspace/cellchat_input/obs_metadata.tsv     -- cell metadata
        /workspace/cellchat_input/expression.mtx       -- genes × cells (from script 01)
        /workspace/cellchat_input/genes.txt
        /workspace/cellchat_input/barcodes.txt
        /workspace/cellchat_input/cell_metadata.tsv

Output: /workspace/cellchat_input/expression_magic.mtx -- MAGIC-imputed genes × cells
        (replaces sender ligand columns with MAGIC values; receptor columns unchanged)

Runtime estimate: ~15–30 min (MAGIC on 184,906 cells)

Software requirements:
  magic-impute (version used in original analysis; install: pip install magic-impute)
  anndata==0.12.1
  numpy==2.1.0
  pandas==2.3.3
  scipy==1.15.0

Note: magic-impute version was not logged during the original analysis.
      Install the latest version from PyPI: pip install magic-impute
"""

import numpy as np
import pandas as pd
import scipy.sparse as sp
import scipy.io
import anndata as ad
import magic
import os

# ── Load data from script 01 ──────────────────────────────────────────────────
print("Loading data from script 01...")
X_lognorm  = np.load("/workspace/cellchat_input/X_lognorm.npy")
gene_names = list(np.load("/workspace/cellchat_input/gene_names.npy", allow_pickle=True))
obs_meta   = pd.read_csv("/workspace/cellchat_input/obs_metadata.tsv", sep="\t", index_col=0)

print(f"Matrix: {X_lognorm.shape[0]:,} cells × {X_lognorm.shape[1]} genes")
print(f"Genes: {gene_names}")

# ── Selective MAGIC: sparse pathway-related genes ─────────────────────────────
# The CellChat analysis is restricted to the CXCL pathway; among these genes,
# CXCL12 is the imputed ligand that contributes directly to that analysis.
# Do NOT impute receptor genes (IL12RB1, IL12RB2, IL23R, CXCR4) — keep original
# log-normalized values to avoid inflating receiver signal.
sparse_genes_to_impute = ["IL12A", "IL12B", "IL23A", "CXCL12", "EBI3", "IL27RA"]
sparse_genes_present   = [g for g in sparse_genes_to_impute if g in gene_names]
print(f"\nApplying MAGIC to selected sparse genes: {sparse_genes_present}")
print("Receptor genes (IL12RB1, IL12RB2, IL23R, CXCR4) are NOT imputed.")

# Sparsity before MAGIC
print("\nSparsity before MAGIC:")
for g in sparse_genes_present:
    idx = gene_names.index(g)
    pct = np.mean(X_lognorm[:, idx] > 0) * 100
    print(f"  {g}: {pct:.2f}% expressing")

# Build AnnData for MAGIC (requires AnnData or DataFrame input with gene names)
adata_magic_in = ad.AnnData(
    X=X_lognorm,
    obs=obs_meta[["cellchat_type"]].copy(),
    var=pd.DataFrame(index=gene_names)
)

# Run MAGIC
# Parameters: t=3 (diffusion time), knn=10 (k-nearest neighbors),
#             random_state=42, n_jobs=4
print(f"\nRunning MAGIC (t=3, knn=10, random_state=42, n_jobs=4)...")
magic_op = magic.MAGIC(t=3, knn=10, random_state=42, n_jobs=4, verbose=False)
adata_magic_out = magic_op.fit_transform(adata_magic_in, genes=sparse_genes_present)

# Build final matrix: start from log-normalized, replace only sender ligands
X_final = X_lognorm.copy()
for g in sparse_genes_present:
    if g in list(adata_magic_out.var_names):
        src_idx = list(adata_magic_out.var_names).index(g)
        dst_idx = gene_names.index(g)
        X_final[:, dst_idx] = np.array(adata_magic_out.X[:, src_idx]).flatten()

# Sparsity after MAGIC
print("\nSparsity before → after selective MAGIC (sender ligands only):")
for g in sparse_genes_present:
    idx = gene_names.index(g)
    orig = np.mean(X_lognorm[:, idx] > 0) * 100
    imp  = np.mean(X_final[:, idx] > 0) * 100
    print(f"  {g}: {orig:.2f}% → {imp:.2f}%")

print("\nReceptor genes (unchanged — original log-norm values):")
for g in ["IL12RB1", "IL12RB2", "IL23R", "CXCR4", "ACKR3"]:
    if g in gene_names:
        idx = gene_names.index(g)
        pct = np.mean(X_lognorm[:, idx] > 0) * 100
        print(f"  {g}: {pct:.2f}% (unchanged)")

# ── Export MAGIC-imputed matrix for CellChat ──────────────────────────────────
# CellChat convention: genes × cells
X_magic_sparse = sp.csr_matrix(X_final.T)
scipy.io.mmwrite("/workspace/cellchat_input/expression_magic.mtx", X_magic_sparse)
print(f"\nMAGIC-imputed expression matrix saved: {X_magic_sparse.shape} (genes × cells)")
print("File: /workspace/cellchat_input/expression_magic.mtx")
print("\nNext step: run 03_cellchat_pipeline.R")
