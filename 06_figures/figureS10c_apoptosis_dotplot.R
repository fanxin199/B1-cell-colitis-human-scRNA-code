# Script 06g: Figure S10C — Apoptosis Gene Dot Plot (Smillie 2019 Breg cells)
# ===========================================================================
# Generates a dot plot showing pro- and anti-apoptotic gene expression
# in IL10+CXCR4+ Breg-like cells across Health groups (Smillie 2019).
# Mean expression uses log2(TP10K+1); % expressing uses raw UMI > 0.
#
# Input:  /mnt/results/figureS10c_dotplot_data.tsv
#
# Output: /mnt/results/figureS10c_apoptosis_dotplot.svg
#         /mnt/results/figureS10c_apoptosis_dotplot.png
#
# Runtime estimate: < 1 min
#
# Software requirements:
#   R >= 4.4.0
#   ggplot2 >= 4.0.2
#   dplyr >= 1.2.0
#   svglite (install: install.packages("svglite"))

suppressPackageStartupMessages({
  library(ggplot2)
  library(dplyr)
})

use_svglite <- requireNamespace("svglite", quietly = TRUE)
if (use_svglite) library(svglite)

# ── Load data ─────────────────────────────────────────────────────────────────
dot_df <- read.table("/mnt/results/figureS10c_dotplot_data.tsv",
                     sep = "\t", header = TRUE, stringsAsFactors = FALSE)

# ── Display order ─────────────────────────────────────────────────────────────
gene_order <- c("BAX", "CASP3", "FAS", "BCL2L11", "CASP8",
                "CASP9", "CYCS", "BBC3", "BAD",    # pro-apoptotic
                "BCL2", "BCL2L1")                   # anti-apoptotic

group_order <- c("Healthy", "Non-inflamed", "Inflamed")

dot_df <- dot_df %>%
  mutate(
    gene  = factor(gene,  levels = gene_order),
    group = factor(group, levels = group_order)
  )

# ── Color scale ───────────────────────────────────────────────────────────────
col_low  <- "#FFF5F0"
col_high <- "#A50F15"

# ── Plot ──────────────────────────────────────────────────────────────────────
p12 <- ggplot(dot_df, aes(x = gene, y = group)) +
  geom_point(aes(size = pct_expr, colour = mean_expr)) +
  # Vertical line separating pro- and anti-apoptotic genes
  geom_vline(xintercept = 9.5, linetype = "dashed",
             colour = "grey50", linewidth = 0.4) +
  scale_colour_gradient(
    low  = col_low,
    high = col_high,
    name = "Mean expression\n(log\u2082 TP10K+1)"
  ) +
  scale_size_continuous(
    range  = c(0.5, 7),
    name   = "% expressing",
    breaks = c(10, 30, 50, 70, 90)
  ) +
  scale_x_discrete(position = "top") +
  # Annotation for gene categories
  annotate("text", x = 5, y = 3.7, label = "Pro-apoptotic",
           size = 3, colour = "grey30", fontface = "italic") +
  annotate("text", x = 10.5, y = 3.7, label = "Anti-apoptotic",
           size = 3, colour = "grey30", fontface = "italic") +
  labs(x = NULL, y = NULL) +
  theme_classic(base_size = 10) +
  theme(
    axis.text.x      = element_text(size = 8, angle = 45, hjust = 0,
                                    colour = "black", face = "italic"),
    axis.text.y      = element_text(size = 9, colour = "black"),
    axis.line        = element_blank(),
    axis.ticks       = element_blank(),
    panel.border     = element_rect(colour = "black", fill = NA, linewidth = 0.5),
    panel.grid.major = element_line(colour = "grey92", linewidth = 0.3),
    legend.title     = element_text(size = 8),
    legend.text      = element_text(size = 7),
    legend.key.size  = unit(0.35, "cm"),
    plot.margin      = margin(8, 8, 8, 8)
  )

# ── Save ──────────────────────────────────────────────────────────────────────
if (use_svglite) {
  ggsave("/mnt/results/figureS10c_apoptosis_dotplot.svg",
         p12, width = 7, height = 3.5, device = svglite)
} else {
  ggsave("/mnt/results/figureS10c_apoptosis_dotplot.svg",
         p12, width = 7, height = 3.5)
}
ggsave("/mnt/results/figureS10c_apoptosis_dotplot.png",
       p12, width = 7, height = 3.5, dpi = 300)
cat("Figure S10C saved.\n")
