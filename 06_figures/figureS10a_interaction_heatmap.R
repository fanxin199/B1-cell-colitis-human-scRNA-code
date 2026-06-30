# Script 06c: Figure S10A — CellChat Interaction Heatmap
# =======================================================
# Generates a heatmap of CXCL pathway communication probabilities
# between all sender and receiver cell types.
#
# Input:  /mnt/results/cellchat_significant_interactions.tsv
#
# Output: /mnt/results/figureS10a_interaction_heatmap.svg
#         /mnt/results/figureS10a_interaction_heatmap.png
#
# Runtime estimate: < 1 min
#
# Software requirements:
#   R >= 4.4.0
#   ggplot2 >= 4.0.2
#   dplyr >= 1.2.0
#   tidyr >= 1.3.0
#   svglite (install: install.packages("svglite"))

suppressPackageStartupMessages({
  library(ggplot2)
  library(dplyr)
  library(tidyr)
})

use_svglite <- requireNamespace("svglite", quietly = TRUE)
if (use_svglite) library(svglite)

# ── Load data ─────────────────────────────────────────────────────────────────
df_all <- read.table("/mnt/results/cellchat_significant_interactions.tsv",
                     sep = "\t", header = TRUE, stringsAsFactors = FALSE)

# ── Aggregate: sum of communication probabilities per sender-receiver pair ────
agg <- df_all %>%
  group_by(source, target) %>%
  summarise(total_prob = sum(prob), n_interactions = n(), .groups = "drop")

# ── Cell type order ───────────────────────────────────────────────────────────
sender_order <- c("Fibroblast", "GI.LP.Macrophage", "Endothelial",
                  "Macrophage", "Stromal", "Myofibroblast",
                  "TREM2.Macrophage", "Inflammatory.Macrophage",
                  "Pericyte")

receiver_order <- c("IL10.CXCR4.Breg", "Naive.B", "Memory.B", "GC.B", "B.cell")

# Clean labels
clean_labels <- c(
  "Fibroblast"            = "Fibroblast",
  "GI.LP.Macrophage"      = "GI LP Macrophage",
  "Endothelial"           = "Endothelial",
  "Macrophage"            = "Macrophage",
  "Stromal"               = "Stromal",
  "Myofibroblast"         = "Myofibroblast",
  "TREM2.Macrophage"      = "TREM2 Macrophage",
  "Inflammatory.Macrophage" = "Inflammatory Macrophage",
  "Pericyte"              = "Pericyte",
  "IL10.CXCR4.Breg"       = "IL10+CXCR4+ Breg",
  "Naive.B"               = "Naive B",
  "Memory.B"              = "Memory B",
  "GC.B"                  = "GC B",
  "B.cell"                = "B cell"
)

receiver_plot_labels <- c(
  "IL10+CXCR4+ Breg" = "italic(\"IL10\")^\"+\" * italic(\"CXCR4\")^\"+\" ~ \"Breg\"",
  "Naive B"          = "\"Naive B\"",
  "Memory B"         = "\"Memory B\"",
  "GC B"             = "\"GC B\"",
  "B cell"           = "\"B cell\""
)

agg <- agg %>%
  filter(source %in% sender_order, target %in% receiver_order) %>%
  mutate(
    source_label = factor(recode(source, !!!clean_labels),
                          levels = rev(clean_labels[sender_order])),
    target_label = factor(recode(target, !!!clean_labels),
                          levels = clean_labels[receiver_order])
  )

# ── Plot ──────────────────────────────────────────────────────────────────────
p8 <- ggplot(agg, aes(x = target_label, y = source_label, fill = total_prob * 1e4)) +
  geom_tile(colour = "white", linewidth = 0.5) +
  geom_text(aes(label = sprintf("%.1f", total_prob * 1e4)),
            size = 2.5, colour = "black") +
  scale_fill_gradient(
    low  = "#F7FBFF",
    high = "#08519C",
    name = expression("Prob. (\u00d710"^{-4}*")")
  ) +
  scale_x_discrete(position = "top",
                   labels = function(x) parse(text = unname(receiver_plot_labels[x]))) +
  labs(x = "Receiver", y = "Sender") +
  theme_classic(base_size = 10) +
  theme(
    axis.text.x      = element_text(size = 8, angle = 45, hjust = 0, colour = "black"),
    axis.text.y      = element_text(size = 8, colour = "black"),
    axis.line        = element_blank(),
    axis.ticks       = element_blank(),
    panel.border     = element_rect(colour = "black", fill = NA, linewidth = 0.5),
    legend.title     = element_text(size = 8),
    legend.text      = element_text(size = 7),
    legend.key.size  = unit(0.4, "cm"),
    plot.margin      = margin(8, 8, 8, 8)
  )

# ── Save ──────────────────────────────────────────────────────────────────────
if (use_svglite) {
  ggsave("/mnt/results/figureS10a_interaction_heatmap.svg",
         p8, width = 6, height = 5, device = svglite)
} else {
  ggsave("/mnt/results/figureS10a_interaction_heatmap.svg",
         p8, width = 6, height = 5)
}
ggsave("/mnt/results/figureS10a_interaction_heatmap.png",
       p8, width = 6, height = 5, dpi = 300)
cat("Figure S10A saved.\n")
