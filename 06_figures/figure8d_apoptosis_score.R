# Script 06f: Figure 8D — Apoptosis Module Score Violin Plot
# ===========================================================
# Generates violin + jitter plots showing pro-apoptotic, anti-apoptotic,
# and net apoptosis module scores in IL10+CXCR4+ Breg-like cells
# across Health groups. BH-adjusted Wilcoxon significance labels are overlaid
# for the pro-apoptotic and net apoptosis scores. The anti-apoptotic score is
# displayed descriptively and was not included in Table S2.
#
# Input:  /mnt/results/breg_celllevel_data.tsv
#         /mnt/results/breg_statistics.tsv
#
# Output: /mnt/results/figure8d_apoptosis_score.svg
#         /mnt/results/figure8d_apoptosis_score.png
#
# Runtime estimate: < 1 min
#
# Software requirements:
#   R >= 4.4.0
#   ggplot2 >= 4.0.2
#   dplyr >= 1.2.0
#   ggpubr >= 0.6.0
#   patchwork >= 1.3.0
#   svglite (install: install.packages("svglite"))

suppressPackageStartupMessages({
  library(ggplot2)
  library(dplyr)
  library(ggpubr)
  library(patchwork)
})

use_svglite <- requireNamespace("svglite", quietly = TRUE)
if (use_svglite) library(svglite)

# ── Load data ─────────────────────────────────────────────────────────────────
breg <- read.table("/mnt/results/breg_celllevel_data.tsv",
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

# ── Helper function ───────────────────────────────────────────────────────────
make_violin <- function(data, yvar, ytitle, title_text, stats_var = NULL) {
  p <- ggplot(data, aes_string(x = "Health", y = yvar, fill = "Health")) +
    geom_violin(trim = FALSE, alpha = 0.7, colour = "black", linewidth = 0.4) +
    geom_jitter(width = 0.15, size = 0.8, alpha = 0.5, colour = "black") +
    geom_boxplot(width = 0.12, fill = "white", colour = "black",
                 linewidth = 0.4, outlier.shape = NA) +
    scale_fill_manual(values = health_cols, guide = "none") +
    scale_y_continuous(expand = expansion(mult = c(0.05, 0.35))) +
    labs(x = NULL, y = ytitle, title = title_text) +
    theme_classic(base_size = 10) +
    theme(
      plot.title   = element_text(size = 9, face = "bold"),
      axis.title.y = element_text(size = 8),
      axis.text    = element_text(size = 8, colour = "black"),
      axis.line    = element_line(colour = "black", linewidth = 0.4),
      axis.ticks   = element_line(colour = "black", linewidth = 0.4),
      plot.margin  = margin(6, 10, 6, 6)
    )

  if (!is.null(stats_var)) {
    value_range <- diff(range(data[[yvar]], na.rm = TRUE))
    if (value_range == 0) value_range <- 1
    annotations <- stats %>%
      filter(variable == stats_var) %>%
      mutate(
        y.position = max(data[[yvar]], na.rm = TRUE) +
          seq_len(n()) * 0.12 * value_range
      )
    p <- p + stat_pvalue_manual(
      annotations,
      label       = "sig",
      xmin        = "group1",
      xmax        = "group2",
      y.position  = "y.position",
      tip.length  = 0.01,
      size        = 3.2,
      inherit.aes = FALSE
    )
  }

  p
}

# ── Three panels ──────────────────────────────────────────────────────────────
pA <- make_violin(breg, "apop_score",
                  "Pro-apoptotic score\n(mean log\u2082 TP10K+1)",
                  "Pro-apoptotic module",
                  "apop_score")

pB <- make_violin(breg, "anti_apop_score",
                  "Anti-apoptotic score\n(mean log\u2082 TP10K+1)",
                  "Anti-apoptotic module")

pC <- make_violin(breg, "net_apop_score",
                  "Net apoptosis score\n(pro \u2212 anti)",
                  "Net apoptosis score",
                  "net_apop_score")

p11 <- pA + pB + pC + plot_layout(ncol = 3)

# ── Save ──────────────────────────────────────────────────────────────────────
if (use_svglite) {
  ggsave("/mnt/results/figure8d_apoptosis_score.svg",
         p11, width = 10, height = 4.5, device = svglite)
} else {
  ggsave("/mnt/results/figure8d_apoptosis_score.svg",
         p11, width = 10, height = 4.5)
}
ggsave("/mnt/results/figure8d_apoptosis_score.png",
       p11, width = 10, height = 4.5, dpi = 300)
cat("Figure 8D saved.\n")
