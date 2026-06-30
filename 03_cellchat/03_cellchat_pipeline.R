# Script 03: CellChat v2 Communication Analysis
# ==============================================
# Runs the full CellChat v2 pipeline on IBD intestinal immune/stromal cells
# to identify CXCL pathway ligand-receptor interactions.
#
# Input:  /workspace/cellchat_input/expression_magic.mtx  -- MAGIC-imputed genes × cells
#         /workspace/cellchat_input/genes.txt              -- gene names
#         /workspace/cellchat_input/barcodes.txt           -- cell barcodes
#         /workspace/cellchat_input/cell_metadata.tsv      -- cell type labels
#
# Output: /mnt/results/cellchat_significant_interactions.tsv  -- 132 significant interactions
#         /workspace/cellchat_output/cellchat_object.rds      -- full CellChat object
#
# Runtime estimate: ~30–60 min (184,906 cells, 14 cell types)
#
# Software requirements:
#   R >= 4.4.0
#   CellChat v2 (install: devtools::install_github("jinworks/CellChat"))
#   Matrix, dplyr, ggplot2
#
# Note: CellChat version was not logged during the original analysis.
#       Install from jinworks/CellChat (v2.x) and verify compatibility.
#       Original analysis used CellChatDB.human, CXCL pathway only.

options(repos = c(CRAN = "https://cloud.r-project.org"))

suppressPackageStartupMessages({
  library(CellChat)
  library(Matrix)
  library(dplyr)
})

cat("CellChat version:", as.character(packageVersion("CellChat")), "\n")

# ── 1. Load expression data ───────────────────────────────────────────────────
cat("Loading expression matrix...\n")
expr_mtx <- readMM("/workspace/cellchat_input/expression_magic.mtx")  # genes × cells

gene_names <- readLines("/workspace/cellchat_input/genes.txt")
barcodes   <- readLines("/workspace/cellchat_input/barcodes.txt")

rownames(expr_mtx) <- gene_names
colnames(expr_mtx) <- barcodes
cat(sprintf("Expression matrix: %d genes × %d cells\n", nrow(expr_mtx), ncol(expr_mtx)))

# ── 2. Load cell metadata ─────────────────────────────────────────────────────
meta <- read.table("/workspace/cellchat_input/cell_metadata.tsv",
                   sep = "\t", header = TRUE, row.names = 1,
                   stringsAsFactors = FALSE)
meta <- meta[barcodes, ]  # ensure same order as expression matrix
cat(sprintf("Metadata: %d cells\n", nrow(meta)))
cat("Cell type distribution:\n")
print(table(meta$cellchat_type))

# ── 3. Create CellChat object ─────────────────────────────────────────────────
cat("\nCreating CellChat object...\n")
cellchat <- createCellChat(
  object   = expr_mtx,
  meta     = meta,
  group.by = "cellchat_type"
)

# ── 4. Set CellChat database (CXCL pathway only) ─────────────────────────────
cat("Setting CellChatDB (CXCL pathway)...\n")
CellChatDB <- CellChatDB.human

# Subset to CXCL pathway
CellChatDB_use <- subsetDB(CellChatDB, search = "CXCL", key = "pathway_name")
cat(sprintf("CXCL pathway interactions: %d\n", nrow(CellChatDB_use$interaction)))

cellchat@DB <- CellChatDB_use

# ── 5. Preprocessing ──────────────────────────────────────────────────────────
cat("Preprocessing expression data...\n")
cellchat <- subsetData(cellchat)
cellchat <- identifyOverExpressedGenes(cellchat)
cellchat <- identifyOverExpressedInteractions(cellchat)

# ── 6. Compute communication probabilities ────────────────────────────────────
cat("Computing communication probabilities...\n")
cellchat <- computeCommunProb(
  cellchat,
  type       = "truncatedMean",
  trim       = 0.1,
  nboot      = 100,
  seed.use   = 42
)

# Filter out interactions with too few cells
cellchat <- filterCommunication(cellchat, min.cells = 10)

# ── 7. Compute pathway-level communication ────────────────────────────────────
cat("Computing pathway-level communication...\n")
cellchat <- computeCommunProbPathway(cellchat)

# ── 8. Aggregate network ──────────────────────────────────────────────────────
cat("Aggregating network...\n")
cellchat <- aggregateNet(cellchat)

# ── 9. Export significant interactions ────────────────────────────────────────
cat("Exporting significant interactions...\n")
df_net <- subsetCommunication(cellchat)

# Filter to significant interactions (p < 0.05)
df_sig <- df_net[df_net$pval < 0.05, ]
cat(sprintf("Significant interactions: %d\n", nrow(df_sig)))

# Save
dir.create("/mnt/results", showWarnings = FALSE, recursive = TRUE)
write.table(df_sig,
            "/mnt/results/cellchat_significant_interactions.tsv",
            sep = "\t", row.names = FALSE, quote = FALSE)
cat("Saved: /mnt/results/cellchat_significant_interactions.tsv\n")

# ── 10. Save CellChat object ──────────────────────────────────────────────────
dir.create("/workspace/cellchat_output", showWarnings = FALSE)
saveRDS(cellchat, "/workspace/cellchat_output/cellchat_object.rds")
cat("CellChat object saved: /workspace/cellchat_output/cellchat_object.rds\n")

# ── Summary ───────────────────────────────────────────────────────────────────
cat("\n=== Summary ===\n")
cat(sprintf("Total significant interactions: %d\n", nrow(df_sig)))
cat(sprintf("Pathways: %s\n", paste(unique(df_sig$pathway_name), collapse = ", ")))
cat(sprintf("Senders: %s\n", paste(sort(unique(df_sig$source)), collapse = ", ")))
cat(sprintf("Receivers: %s\n", paste(sort(unique(df_sig$target)), collapse = ", ")))
cat("\nNext step: run 04_smillie2019_breg_analysis.py\n")
