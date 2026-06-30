# Script 06b: Figure S10D — IL-12 Family Dot Plot (CellxGene Census IBD cells)
# ===========================================================================
# Generates a dot plot showing IL-12 family ligand and receptor expression
# across IBD intestinal cell types from CellxGene Census.
# Mean expression uses MAGIC-imputed values for sparse ligands;
# % expressing uses raw log-normalized values.
#
# Input:  /mnt/results/figureS10d_dotplot_data.tsv
#
# Output: /mnt/results/figureS10d_il12family_dotplot.svg
#         /mnt/results/figureS10d_il12family_dotplot.png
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
dot_df <- read.table("/mnt/results/figureS10d_dotplot_data.tsv",
                     sep = "\t", header = TRUE, stringsAsFactors = FALSE)

# ── Display order ─────────────────────────────────────────────────────────────
ct_order <- c(
  "GI LP Macrophage", "TREM2 Macrophage", "Inflammatory Macrophage", "Macrophage",
  "IL10+CXCR4+ Breg",
  "Memory B", "GC B", "Naive B", "B cell",
  "Fibroblast", "Myofibroblast", "Stromal", "Endothelial", "Pericyte"
)

gene_order <- c("EBI3", "IL27RA", "IL6ST", "IL12A", "IL12B",
                "IL23A", "IL12RB1", "IL23R", "IL12RB2")

cell_type_labels <- setNames(paste0("\"", ct_order, "\""), ct_order)
cell_type_labels["IL10+CXCR4+ Breg"] <-
  "italic(\"IL10\")^\"+\" * italic(\"CXCR4\")^\"+\" ~ \"Breg\""

# Gene category annotations
gene_category <- data.frame(
  gene     = gene_order,
  category = c("IL-27 ligand", "IL-27 receptor", "IL-27 receptor",
               "IL-12/23 ligand", "IL-12/23 ligand", "IL-23 ligand",
               "IL-12/23 receptor", "IL-23 receptor", "IL-12 receptor"),
  stringsAsFactors = FALSE
)

dot_df <- dot_df %>%
  mutate(
    cell_type = factor(cell_type, levels = rev(ct_order)),
    gene      = factor(gene, levels = gene_order)
  )

# ── Color scale ───────────────────────────────────────────────────────────────
# Blue gradient for mean expression
col_low  <- "#F7FBFF"
col_high <- "#08306B"

# ── Plot ──────────────────────────────────────────────────────────────────────
p7 <- ggplot(dot_df, aes(x = gene, y = cell_type)) +
  geom_point(aes(size = pct_expr, colour = mean_expr)) +
  scale_colour_gradient(
    low  = col_low,
    high = col_high,
    name = "Mean expression\n(log1p CP10K)"
  ) +
  scale_size_continuous(
    range  = c(0.5, 6),
    name   = "% expressing",
    breaks = c(5, 20, 40, 60, 80)
  ) +
  scale_x_discrete(position = "top") +
  scale_y_discrete(labels = function(x) parse(text = unname(cell_type_labels[x]))) +
  labs(x = NULL, y = NULL) +
  theme_classic(base_size = 10) +
  theme(
    axis.text.x      = element_text(size = 8, angle = 45, hjust = 0,
                                    colour = "black", face = "italic"),
    axis.text.y      = element_text(size = 8, colour = "black"),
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
  ggsave("/mnt/results/figureS10d_il12family_dotplot.svg",
         p7, width = 6, height = 5, device = svglite)
} else {
  ggsave("/mnt/results/figureS10d_il12family_dotplot.svg",
         p7, width = 6, height = 5)
}
ggsave("/mnt/results/figureS10d_il12family_dotplot.png",
       p7, width = 6, height = 5, dpi = 300)
cat("Figure S10D saved.\n")
