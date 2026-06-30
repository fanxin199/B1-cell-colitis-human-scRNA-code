# Script 06a: Figure 8C — CXCL12 Sender Ranking Comparison
# =========================================================
# Generates a horizontal bar chart showing CXCL12→CXCR4 communication
# probability from each sender cell type to IL10+CXCR4+ Breg-like cells,
# with a secondary panel showing mean probability to other B cell subtypes.
#
# Input:  /mnt/results/cellchat_significant_interactions.tsv
#
# Output: /mnt/results/figure8c_cxcl12_breg_vs_other_bcells.svg
#         /mnt/results/figure8c_cxcl12_breg_vs_other_bcells.png
#
# Runtime estimate: < 1 min
#
# Software requirements:
#   R >= 4.4.0
#   ggplot2 >= 4.0.2
#   dplyr >= 1.2.0
#   patchwork >= 1.3.0
#   svglite (install: install.packages("svglite"))

suppressPackageStartupMessages({
  library(ggplot2)
  library(dplyr)
  library(patchwork)
})

# Use svglite if available, otherwise fall back to cairo_svg
use_svglite <- requireNamespace("svglite", quietly = TRUE)
if (use_svglite) library(svglite)

# ── Load data ─────────────────────────────────────────────────────────────────
df_all <- read.table("/mnt/results/cellchat_significant_interactions.tsv",
                     sep = "\t", header = TRUE, stringsAsFactors = FALSE)

df_cxcl12 <- df_all %>% filter(ligand == "CXCL12", receptor == "CXCR4")

# ── Panel A: Breg-targeting interactions ─────────────────────────────────────
breg_data <- df_cxcl12 %>%
  filter(target == "IL10.CXCR4.Breg") %>%
  mutate(
    prob_scaled = prob * 1e4,
    sender_label = recode(source,
      "Fibroblast"       = "Fibroblast",
      "GI.LP.Macrophage" = "GI LP Macrophage",
      "Endothelial"      = "Endothelial",
      "Macrophage"       = "Macrophage",
      "Stromal"          = "Stromal",
      "Myofibroblast"    = "Myofibroblast",
      "TREM2.Macrophage" = "TREM2 Macrophage"
    ),
    lineage = case_when(
      source %in% c("Fibroblast", "Stromal", "Myofibroblast") ~ "Stromal/Fibroblast",
      source %in% c("GI.LP.Macrophage", "Macrophage", "TREM2.Macrophage",
                    "Inflammatory.Macrophage") ~ "Myeloid",
      source == "Endothelial" ~ "Endothelial",
      TRUE ~ "Other"
    )
  ) %>%
  arrange(desc(prob_scaled)) %>%
  mutate(sender_label = factor(sender_label, levels = rev(sender_label)))

# ── Panel B: Mean probability to other B cell subtypes ───────────────────────
b_targets <- c("B.cell", "GC.B", "Memory.B", "Naive.B")
mean_other <- df_cxcl12 %>%
  filter(target %in% b_targets) %>%
  group_by(source) %>%
  summarise(prob_other_mean = mean(prob) * 1e4, .groups = "drop") %>%
  filter(source %in% breg_data$source) %>%
  mutate(
    sender_label = recode(source,
      "Fibroblast"       = "Fibroblast",
      "GI.LP.Macrophage" = "GI LP Macrophage",
      "Endothelial"      = "Endothelial",
      "Macrophage"       = "Macrophage",
      "Stromal"          = "Stromal",
      "Myofibroblast"    = "Myofibroblast",
      "TREM2.Macrophage" = "TREM2 Macrophage"
    ),
    sender_label = factor(sender_label, levels = levels(breg_data$sender_label))
  )

# ── Color palette ─────────────────────────────────────────────────────────────
lineage_cols <- c(
  "Stromal/Fibroblast" = "#4A7FB5",
  "Myeloid"            = "#C0392B",
  "Endothelial"        = "#E8A838"
)

# ── Plot Panel A ──────────────────────────────────────────────────────────────
pA <- ggplot(breg_data, aes(x = prob_scaled, y = sender_label, fill = lineage)) +
  geom_col(width = 0.65, colour = "black", linewidth = 0.3) +
  scale_fill_manual(values = lineage_cols, name = "Cell lineage") +
  scale_x_continuous(expand = expansion(mult = c(0, 0.08))) +
  labs(
    x = expression("Communication probability (\u00d710"^{-4}*")"),
    y = NULL,
    title = expression(italic("CXCL12") ~ "\u2192" ~ italic("CXCR4") ~ ":" ~
                         italic("IL10")^"+" * italic("CXCR4")^"+" ~ "Bregs")
  ) +
  theme_classic(base_size = 11) +
  theme(
    plot.title       = element_text(size = 10, face = "bold"),
    axis.title.x     = element_text(size = 9),
    axis.text        = element_text(size = 8, colour = "black"),
    axis.line        = element_line(colour = "black", linewidth = 0.4),
    axis.ticks       = element_line(colour = "black", linewidth = 0.4),
    legend.title     = element_text(size = 8, face = "bold"),
    legend.text      = element_text(size = 7),
    legend.key.size  = unit(0.35, "cm"),
    panel.grid.major.x = element_line(colour = "grey90", linewidth = 0.3),
    plot.margin      = margin(8, 12, 8, 8)
  )

# ── Plot Panel B ──────────────────────────────────────────────────────────────
pB <- ggplot(mean_other, aes(x = prob_other_mean, y = sender_label)) +
  geom_col(width = 0.65, fill = "grey60", colour = "black", linewidth = 0.3) +
  scale_x_continuous(expand = expansion(mult = c(0, 0.08))) +
  labs(
    x = expression("Mean probability (\u00d710"^{-4}*")"),
    y = NULL,
    title = expression(italic("CXCL12") ~ "\u2192" ~ italic("CXCR4") ~
                         ": Other B cells (mean)")
  ) +
  theme_classic(base_size = 11) +
  theme(
    plot.title       = element_text(size = 10, face = "bold"),
    axis.title.x     = element_text(size = 9),
    axis.text.y      = element_blank(),
    axis.ticks.y     = element_blank(),
    axis.text.x      = element_text(size = 8, colour = "black"),
    axis.line        = element_line(colour = "black", linewidth = 0.4),
    axis.ticks.x     = element_line(colour = "black", linewidth = 0.4),
    panel.grid.major.x = element_line(colour = "grey90", linewidth = 0.3),
    plot.margin      = margin(8, 12, 8, 4)
  )

# ── Combine panels ────────────────────────────────────────────────────────────
p_combined <- pA + pB + plot_layout(widths = c(2, 1), guides = "collect")

# ── Save ──────────────────────────────────────────────────────────────────────
if (use_svglite) {
  ggsave("/mnt/results/figure8c_cxcl12_breg_vs_other_bcells.svg",
         p_combined, width = 8, height = 3.5, device = svglite)
} else {
  ggsave("/mnt/results/figure8c_cxcl12_breg_vs_other_bcells.svg",
         p_combined, width = 8, height = 3.5)
}
ggsave("/mnt/results/figure8c_cxcl12_breg_vs_other_bcells.png",
       p_combined, width = 8, height = 3.5, dpi = 300)
cat("Figure 8C saved.\n")
