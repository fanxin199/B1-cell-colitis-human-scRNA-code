# Script 05: Wilcoxon Rank-Sum Tests for Breg Cell Comparisons
# =============================================================
# Performs pairwise Wilcoxon rank-sum tests comparing IL10 expression and
# apoptosis module scores across Health groups (Healthy, Non-inflamed, Inflamed)
# in IL10+CXCR4+ Breg-like cells from Smillie 2019.
# Multiple testing correction: Benjamini-Hochberg (BH) FDR.
#
# Input:  /mnt/results/breg_celllevel_data.tsv  -- 225 Breg cells × scores
#
# Output: /mnt/results/breg_statistics.tsv  -- 9 pairwise comparisons
#
# Runtime estimate: < 1 min
#
# Software requirements:
#   R >= 4.4.0
#   dplyr >= 1.2.0

suppressPackageStartupMessages(library(dplyr))

# ── Load data ─────────────────────────────────────────────────────────────────
breg <- read.table("/mnt/results/breg_celllevel_data.tsv",
                   sep = "\t", header = TRUE, stringsAsFactors = FALSE)
cat(sprintf("Loaded %d Breg cells\n", nrow(breg)))
cat("Health distribution:\n")
print(table(breg$Health))

# ── Pairwise Wilcoxon tests ───────────────────────────────────────────────────
variables  <- c("IL10_norm", "apop_score", "net_apop_score")
comparisons <- list(
  c("Healthy",      "Non-inflamed"),
  c("Healthy",      "Inflamed"),
  c("Non-inflamed", "Inflamed")
)

results <- list()

for (var in variables) {
  for (comp in comparisons) {
    g1 <- comp[1]
    g2 <- comp[2]
    x1 <- breg[[var]][breg$Health == g1]
    x2 <- breg[[var]][breg$Health == g2]

    wt <- wilcox.test(x1, x2, exact = FALSE)

    results[[length(results) + 1]] <- data.frame(
      variable = var,
      group1   = g1,
      group2   = g2,
      n1       = length(x1),
      n2       = length(x2),
      median1  = round(median(x1), 4),
      median2  = round(median(x2), 4),
      p.value  = wt$p.value,
      stringsAsFactors = FALSE
    )
  }
}

stats_df <- do.call(rbind, results)

# ── BH multiple testing correction ───────────────────────────────────────────
# Correct within each variable separately
stats_df <- stats_df %>%
  group_by(variable) %>%
  mutate(p.adj = p.adjust(p.value, method = "BH")) %>%
  ungroup()

# ── Significance labels ───────────────────────────────────────────────────────
stats_df$sig <- cut(
  stats_df$p.adj,
  breaks = c(-Inf, 0.001, 0.01, 0.05, Inf),
  labels = c("***", "**", "*", "ns"),
  right  = TRUE
)

# ── Display results ───────────────────────────────────────────────────────────
cat("\n=== Wilcoxon test results (BH-corrected) ===\n")
print(stats_df %>%
  mutate(p.value = formatC(p.value, format = "e", digits = 3),
         p.adj   = formatC(p.adj,   format = "e", digits = 3)),
  n = Inf)

# ── Save ──────────────────────────────────────────────────────────────────────
write.table(stats_df,
            "/mnt/results/breg_statistics.tsv",
            sep = "\t", row.names = FALSE, quote = FALSE)
cat("\nSaved: /mnt/results/breg_statistics.tsv\n")
cat("Next step: run scripts in 06_figures/\n")
