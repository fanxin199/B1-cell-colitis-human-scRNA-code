# Script 06e: Figure S10B — IL10 Expression Violin Plot
# ======================================================
# Generates a violin + jitter plot showing IL10 expression (log2 TP10K+1)
# in IL10+CXCR4+ Breg-like cells across Health groups.
# BH-adjusted Wilcoxon significance labels from breg_statistics.tsv are overlaid.
#
# Input:  /mnt/results/breg_celllevel_data.tsv
#         /mnt/results/breg_statistics.tsv
#
# Output: /mnt/results/figureS10b_il10_violin.svg
#         /mnt/results/figureS10b_il10_violin.png
#
# Runtime estimate: < 1 min
#
# Software requirements:
#   R >= 4.4.0
#   ggplot2 >= 4.0.2
#   dplyr >= 1.2.0
#   ggpubr >= 0.6.0
#   svglite (install: install.packages("svglite"))

suppressPackageStartupMessages({
  library(ggplot2)
  library(dplyr)
  library(ggpubr)
})

use_svglite <- requireNamespace("svglite", quietly = TRUE)
if (use_svglite) library(svglite)

# ── Load data ─────────────────────────────────────────────────────────────────
breg  <- read.table("/mnt/results/breg_celllevel_data.tsv",
                    sep = "\t", header = TRUE, stringsAsFactors = FALSE)
stats <- read.table("/mnt/results/breg_statistics.tsv",
                    sep = "\t", header = TRUE, stringsAsFactors = FALSE)

breg$Health <- factor(breg$Health, levels = c("Healthy", "Non-inflamed", "Inflamed"))

# ── Color palette ─────────────────────────────────────────────────────────────
health_cols <- c(
  "Healthy"      = "#2196F3",
  "Non-inflamed" = "#FF9800",
  "Inflamed"     = "#F44336"
)

# ── Significance labels from statistics ──────────────────────────────────────
il10_stats <- stats %>%
  filter(variable == "IL10_norm") %>%
  mutate(
    y.position = max(breg$IL10_norm, na.rm = TRUE) +
      seq_len(n()) * 0.12 * diff(range(breg$IL10_norm, na.rm = TRUE))
  )

# ── Plot ──────────────────────────────────────────────────────────────────────
p10 <- ggplot(breg, aes(x = Health, y = IL10_norm, fill = Health)) +
  geom_violin(trim = FALSE, alpha = 0.7, colour = "black", linewidth = 0.4) +
  geom_jitter(width = 0.15, size = 0.8, alpha = 0.5, colour = "black") +
  geom_boxplot(width = 0.12, fill = "white", colour = "black",
               linewidth = 0.4, outlier.shape = NA) +
  stat_pvalue_manual(
    il10_stats,
    label       = "sig",
    xmin        = "group1",
    xmax        = "group2",
    y.position  = "y.position",
    tip.length  = 0.01,
    size        = 3.5,
    inherit.aes = FALSE
  ) +
  scale_fill_manual(values = health_cols, guide = "none") +
  scale_y_continuous(expand = expansion(mult = c(0.05, 0.35))) +
  labs(
    x = NULL,
    y = expression(italic("IL10") ~ "expression (log"[2] ~ "TP10K+1)"),
    title = expression(italic("IL10") ~ "in" ~ italic("IL10")^"+" *
                         italic("CXCR4")^"+" ~ "Breg-like cells")
  ) +
  theme_classic(base_size = 11) +
  theme(
    plot.title   = element_text(size = 10, face = "bold"),
    axis.title.y = element_text(size = 9),
    axis.text    = element_text(size = 9, colour = "black"),
    axis.line    = element_line(colour = "black", linewidth = 0.4),
    axis.ticks   = element_line(colour = "black", linewidth = 0.4),
    plot.margin  = margin(8, 12, 8, 8)
  )

# ── Save ──────────────────────────────────────────────────────────────────────
if (use_svglite) {
  ggsave("/mnt/results/figureS10b_il10_violin.svg",
         p10, width = 4, height = 4.5, device = svglite)
} else {
  ggsave("/mnt/results/figureS10b_il10_violin.svg",
         p10, width = 4, height = 4.5)
}
ggsave("/mnt/results/figureS10b_il10_violin.png",
       p10, width = 4, height = 4.5, dpi = 300)
cat("Figure S10B saved.\n")
