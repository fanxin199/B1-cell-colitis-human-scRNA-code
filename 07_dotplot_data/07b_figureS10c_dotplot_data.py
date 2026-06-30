"""
Script 07b: Generate figureS10c_dotplot_data.tsv
============================================
Downloads Smillie et al. (2019) human colon immune cell data from the UCSC
Cell Browser, gates IL10+CXCR4+ Breg-like cells, normalizes expression to
log2(TP10K+1), and computes per-gene × per-Health-group mean expression and
% expressing cells for the Figure S10C apoptosis dot plot.

This script is independent of 04_smillie2019_breg_analysis.py. It uses the
same Smillie 2019 source and the same Breg gate, but computes dot-plot
statistics (mean expression and % expressing per Health group) rather than
cell-level scores.

Input:  UCSC Cell Browser (online)
          https://cells.ucsc.edu/human-colon/immune/meta.tsv
          https://cells.ucsc.edu/human-colon/immune/exprMatrix.tsv.gz

Output: /mnt/results/figureS10c_dotplot_data.tsv
          33 rows × 6 columns:
            gene      -- one of 11 apoptosis genes
            group     -- Health group (Healthy / Non-inflamed / Inflamed)
            n_cells   -- Breg cells in that group
            mean_expr -- mean log2(TP10K+1) expression
            pct_expr  -- % cells with raw UMI > 0
            category  -- Pro-apoptotic or Anti-apoptotic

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

# ── Target genes ──────────────────────────────────────────────────────────────
# IL10 and CXCR4 are used for Breg gating only (not in dot plot)
TARGET_GENES = [
    "IL10", "CXCR4",                           # Breg gate
    "BAX", "CASP3", "FAS", "BCL2L11",          # pro-apoptotic
    "CASP8", "CASP9", "CYCS", "BBC3", "BAD",   # pro-apoptotic
    "BCL2", "BCL2L1"                            # anti-apoptotic
]

# Genes shown in the dot plot (display order)
APOP_GENES = ["BAX", "CASP3", "FAS", "BCL2L11", "CASP8",
              "CASP9", "CYCS", "BBC3", "BAD",   # pro-apoptotic
              "BCL2", "BCL2L1"]                  # anti-apoptotic

META_URL = "https://cells.ucsc.edu/human-colon/immune/meta.tsv"
EXPR_URL = "https://cells.ucsc.edu/human-colon/immune/exprMatrix.tsv.gz"

# ── Step 1: Download metadata ─────────────────────────────────────────────────
print("Downloading Smillie 2019 metadata...")
req = urllib.request.Request(META_URL, headers={"User-Agent": "Mozilla/5.0"})
with urllib.request.urlopen(req, timeout=60) as r:
    meta_bytes = r.read()

meta = pd.read_csv(io.BytesIO(meta_bytes), sep="\t", index_col=0)
print(f"Metadata: {meta.shape} | Columns: {list(meta.columns)}")
print(f"Health distribution:\n{meta['Health'].value_counts().to_string()}")

# ── Step 2: Stream expression matrix, extract target genes ────────────────────
# The UCSC exprMatrix.tsv.gz format: rows=genes, cols=cells
# First row = header (cell barcodes), first col = gene name
# File is 221 MB compressed — stream to avoid loading all genes into memory
print(f"\nStreaming expression matrix for {len(TARGET_GENES)} genes...")
print("(Streams the 221 MB file without loading all genes into memory)")

req2 = urllib.request.Request(EXPR_URL, headers={"User-Agent": "Mozilla/5.0"})
found_genes = {}
header_cells = None

with urllib.request.urlopen(req2, timeout=300) as r:
    with gzip.GzipFile(fileobj=r) as gz:
        # Read header line (cell barcodes)
        header_line = gz.readline().decode("utf-8").rstrip("\n")
        header_cells = header_line.split("\t")[1:]   # skip "gene" column
        print(f"  Matrix has {len(header_cells):,} cells")

        line_count = 0
        for line in gz:
            line = line.decode("utf-8").rstrip("\n")
            parts = line.split("\t")
            gene = parts[0]
            if gene in TARGET_GENES:
                vals = np.array(parts[1:], dtype=np.float32)
                found_genes[gene] = vals
                print(f"  Found: {gene}  (non-zero: {np.sum(vals > 0):,})")
            line_count += 1
            if line_count % 2000 == 0:
                print(f"  Scanned {line_count:,} genes, "
                      f"found {len(found_genes)}/{len(TARGET_GENES)}...")
            if len(found_genes) == len(TARGET_GENES):
                print("  All target genes found — stopping early.")
                break

missing = set(TARGET_GENES) - set(found_genes.keys())
if missing:
    print(f"WARNING: Missing genes: {missing}")

# ── Step 3: Build expression DataFrame and merge with metadata ────────────────
expr_df = pd.DataFrame(found_genes, index=header_cells)
print(f"\nExpression matrix: {expr_df.shape}")

common_cells = expr_df.index.intersection(meta.index)
print(f"Common cells: {len(common_cells):,}")
expr_df  = expr_df.loc[common_cells]
meta_sub = meta.loc[common_cells]
df = pd.concat([meta_sub, expr_df], axis=1)
print(f"Merged: {df.shape}")

# ── Step 4: Gate B cells and IL10+CXCR4+ Breg-like cells ─────────────────────
b_clusters = ["Follicular", "GC", "Cycling B", "Plasma"]
b_cells = df[df["Cluster"].isin(b_clusters)].copy()
print(f"\nB cells: {len(b_cells):,}")

# Gate: raw UMI > 0 for both IL10 and CXCR4
breg = b_cells[(b_cells["IL10"] > 0) & (b_cells["CXCR4"] > 0)].copy()
print(f"IL10+CXCR4+ Breg-like cells: {len(breg)}")
print(f"By Health:\n{breg['Health'].value_counts().to_string()}")

# ── Step 5: log2(TP10K+1) normalization ──────────────────────────────────────
# normalized = log2(count / nUMI × 10,000 + 1)
for g in APOP_GENES:
    breg[g + "_norm"] = np.log2(breg[g] / breg["nUMI"] * 1e4 + 1)

# ── Step 6: Compute dot plot statistics per gene × Health group ───────────────
# mean_expr: mean of normalized values
# pct_expr:  % cells with raw UMI > 0 (pre-normalization)
records = []
for gene in APOP_GENES:
    norm_col = gene + "_norm"
    for health in ["Healthy", "Non-inflamed", "Inflamed"]:
        sub = breg[breg["Health"] == health]
        n = len(sub)
        mean_expr = float(sub[norm_col].mean())
        pct_expr  = float((sub[gene] > 0).mean() * 100)   # raw UMI > 0
        records.append({
            "gene":      gene,
            "group":     health,
            "n_cells":   n,
            "mean_expr": round(mean_expr, 4),
            "pct_expr":  round(pct_expr, 2),
            "category":  "Anti-apoptotic" if gene in ["BCL2", "BCL2L1"]
                         else "Pro-apoptotic"
        })

dot_df = pd.DataFrame(records)

# ── Step 7: Display and save ──────────────────────────────────────────────────
print("\n=== Figure S10C dot plot data ===")
print(dot_df.to_string(index=False))

dot_df.to_csv("/mnt/results/figureS10c_dotplot_data.tsv", sep="\t", index=False)
print(f"\nSaved: /mnt/results/figureS10c_dotplot_data.tsv  ({len(dot_df)} rows)")
print("Next step: run 06_figures/figureS10c_apoptosis_dotplot.R")
