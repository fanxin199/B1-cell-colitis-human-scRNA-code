"""
Script 04: Smillie 2019 Breg Analysis
======================================
Downloads Smillie et al. (2019) human colon immune cell data from the UCSC
Cell Browser, gates IL10+CXCR4+ Breg-like cells, normalizes expression, and
computes apoptosis module scores.

Source: https://cells.ucsc.edu/human-colon/immune/
Reference: Smillie et al. (2019) Cell 178:372-386.e17
           DOI: 10.1016/j.cell.2019.06.029

Input:  UCSC Cell Browser (online)
Output: /mnt/results/breg_celllevel_data.tsv  -- 225 Breg cells × scores
        /mnt/results/breg_group_frequency.tsv -- group-level Breg frequencies
        /workspace/smillie2019/breg_il10_cxcr4.tsv  -- Breg cell data with all genes
        /workspace/smillie2019/all_bcells.tsv        -- all B cells

Runtime estimate: ~5–15 min (downloads 221 MB expression matrix)

Software requirements:
  numpy==2.1.0
  pandas==2.3.3
"""

import urllib.request
import gzip
import io
import os
import numpy as np
import pandas as pd

os.makedirs("/workspace/smillie2019", exist_ok=True)

# ── Target genes ──────────────────────────────────────────────────────────────
TARGET_GENES = [
    "IL10", "CXCR4",                           # Breg gate
    "BAX", "CASP3", "FAS", "BCL2L11",          # pro-apoptotic
    "CASP8", "CASP9", "CYCS", "BBC3", "BAD",   # pro-apoptotic
    "BCL2", "BCL2L1"                            # anti-apoptotic
]

META_URL = "https://cells.ucsc.edu/human-colon/immune/meta.tsv"
EXPR_URL = "https://cells.ucsc.edu/human-colon/immune/exprMatrix.tsv.gz"

# ── Step 1: Download metadata ─────────────────────────────────────────────────
print("Downloading metadata...")
req = urllib.request.Request(META_URL, headers={"User-Agent": "Mozilla/5.0"})
with urllib.request.urlopen(req, timeout=60) as r:
    meta_bytes = r.read()

meta = pd.read_csv(io.BytesIO(meta_bytes), sep="\t", index_col=0)
print(f"Metadata: {meta.shape} | Columns: {list(meta.columns)}")
print(f"Health distribution:\n{meta['Health'].value_counts().to_string()}")
print(f"Cluster distribution:\n{meta['Cluster'].value_counts().to_string()}")

# ── Step 2: Stream expression matrix, extract target genes ────────────────────
# The UCSC exprMatrix.tsv.gz format: rows=genes, cols=cells
# First row = header (cell barcodes), first col = gene name
# File is 221 MB compressed — stream to avoid loading all genes into memory
print(f"\nStreaming expression matrix for {len(TARGET_GENES)} genes...")
print("(This streams the 221 MB file without loading all genes into memory)")

req2 = urllib.request.Request(EXPR_URL, headers={"User-Agent": "Mozilla/5.0"})
found_genes = {}
header_cells = None

with urllib.request.urlopen(req2, timeout=300) as r:
    with gzip.GzipFile(fileobj=r) as gz:
        # Read header line (cell barcodes)
        header_line = gz.readline().decode("utf-8").rstrip("\n")
        header_cells = header_line.split("\t")[1:]  # skip "gene" column
        print(f"  Matrix has {len(header_cells):,} cells")

        for line in gz:
            line = line.decode("utf-8").rstrip("\n")
            parts = line.split("\t")
            gene = parts[0]
            if gene in TARGET_GENES:
                vals = np.array(parts[1:], dtype=np.float32)
                found_genes[gene] = vals
                print(f"  Found: {gene}")
                if len(found_genes) == len(TARGET_GENES):
                    print("All target genes found!")
                    break

missing = set(TARGET_GENES) - set(found_genes.keys())
if missing:
    print(f"WARNING: Missing genes: {missing}")

# ── Step 3: Build merged expression + metadata dataframe ─────────────────────
print("\nBuilding merged dataframe...")
expr_df = pd.DataFrame(found_genes, index=header_cells)
df = expr_df.join(meta[["Cluster", "nUMI", "Health"]])
print(f"Merged: {df.shape}")

# ── Step 4: Gate B cells ──────────────────────────────────────────────────────
b_clusters = ["Follicular", "GC", "Cycling B", "Plasma"]
b_cells = df[df["Cluster"].isin(b_clusters)].copy()
print(f"\nB cells: {len(b_cells):,}")
print(f"B cell clusters:\n{b_cells['Cluster'].value_counts().to_string()}")

# ── Step 5: Gate IL10+CXCR4+ Breg-like cells (raw UMI > 0) ──────────────────
# Expression values are raw UMI counts (integers from the matrix)
# Gate: any expression = UMI >= 1 (standard for sparse scRNA-seq)
breg = b_cells[(b_cells["IL10"] > 0) & (b_cells["CXCR4"] > 0)].copy()
print(f"\nIL10+CXCR4+ Breg-like cells: {len(breg)}")
print(f"By Health:\n{breg['Health'].value_counts().to_string()}")
print(f"By Cluster:\n{breg['Cluster'].value_counts().to_string()}")

# Breg frequency (% of B cells per health group)
total_b  = b_cells.groupby("Health").size()
breg_cnt = breg.groupby("Health").size()
freq_pct = (breg_cnt / total_b * 100).round(4)
print(f"\nBreg frequency (% of B cells):")
print(pd.DataFrame({"total_B": total_b, "breg_n": breg_cnt, "pct": freq_pct}).to_string())

health_order = ["Healthy", "Non-inflamed", "Inflamed"]
freq_df = pd.DataFrame({
    "total_B": total_b,
    "breg_n": breg_cnt
}).reindex(health_order).fillna(0)
freq_df["total_B"] = freq_df["total_B"].astype(int)
freq_df["breg_n"] = freq_df["breg_n"].astype(int)
freq_df["pct_breg"] = freq_df["breg_n"] / freq_df["total_B"] * 100
freq_df.index.name = "Health"

# ── Step 6: log2(TP10K+1) normalization ──────────────────────────────────────
# Normalize: log2(count / nUMI × 10,000 + 1)
# This matches the Smillie 2019 normalization convention
gene_cols = TARGET_GENES
for g in gene_cols:
    breg[g + "_norm"] = np.log2(breg[g] / breg["nUMI"] * 1e4 + 1)
    b_cells[g + "_norm"] = np.log2(b_cells[g] / b_cells["nUMI"] * 1e4 + 1)

# ── Step 7: Apoptosis module scores ──────────────────────────────────────────
# Pro-apoptotic: mean of 9 genes (log2 TP10K+1)
# Anti-apoptotic: mean of 2 genes (log2 TP10K+1)
# Net = pro − anti
pro_apop  = ["BAX", "CASP3", "FAS", "BCL2L11", "CASP8", "CASP9", "CYCS", "BBC3", "BAD"]
anti_apop = ["BCL2", "BCL2L1"]

breg["apop_score"]      = breg[[g + "_norm" for g in pro_apop]].mean(axis=1)
breg["anti_apop_score"] = breg[[g + "_norm" for g in anti_apop]].mean(axis=1)
breg["net_apop_score"]  = breg["apop_score"] - breg["anti_apop_score"]

print(f"\n=== IL10 log2(TP10K+1) by Health ===")
print(breg.groupby("Health")["IL10_norm"].describe().round(3).to_string())

print(f"\n=== Apoptosis score by Health ===")
print(breg.groupby("Health")[["apop_score", "anti_apop_score", "net_apop_score"]]
      .describe().round(3).to_string())

# ── Step 8: Save outputs ──────────────────────────────────────────────────────
# Cell-level data for R plotting
out = breg[["Health", "IL10_norm", "apop_score", "anti_apop_score", "net_apop_score"]].copy()
out.index.name = "cell_id"
out.to_csv("/mnt/results/breg_celllevel_data.tsv", sep="\t")
print(f"\nSaved {len(out)} cells to /mnt/results/breg_celllevel_data.tsv")

freq_df.to_csv("/mnt/results/breg_group_frequency.tsv", sep="\t")
print("Saved group frequencies to /mnt/results/breg_group_frequency.tsv")

# Full Breg data for statistics script
breg.to_csv("/workspace/smillie2019/breg_il10_cxcr4.tsv", sep="\t")
b_cells.to_csv("/workspace/smillie2019/all_bcells.tsv", sep="\t")
print("Saved full Breg and B cell data to /workspace/smillie2019/")
print("\nNext step: run 05_wilcoxon_tests.R")
