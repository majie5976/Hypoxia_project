library(data.table)
library(ggplot2)

# ---- 1. Load enrichment and top20 IDs ----
all_enrich <- fread("Full_JASPAR_enrichment_all_cancers.tsv")
top20 <- c("MA0137.4","MA0518.2","MA1624.2","MA1646.2","MA0136.4",
           "MA0144.3","MA1637.2","MA1967.2","MA0117.3","MA1604.2",
           "MA0463.3","MA0502.3","MA0754.3","MA1625.2","MA0667.1",
           "MA0520.2","MA0508.4","MA0002.3","MA0676.1","MA0598.4")

# ---- 2. Map motif IDs to TF names ----
meme_file <- "JASPAR2024_CORE_vertebrates_non-redundant_pfms_meme.txt"
meme_lines <- readLines(meme_file)
motif_lines <- grep("^MOTIF ", meme_lines, value = TRUE)
motif_map <- data.table(
  motif_id = sub("^MOTIF (\\S+) .*", "\\1", motif_lines),
  motif_name = sub("^MOTIF \\S+ (.*)", "\\1", motif_lines)
)
motif_map[, tf_name := sub(" .*", "", motif_name)]

# ---- 3. Prepare heatmap data ----
plot_data <- all_enrich[motif %in% top20]
plot_data <- merge(plot_data, motif_map, by.x = "motif", by.y = "motif_id", all.x = TRUE)
plot_data[is.na(tf_name), tf_name := motif]

# Create a signed significance score: -log10(p) * sign(OR-1)
plot_data[, signed_logP := -log10(pval) * sign(OR - 1)]
# Truncate extreme values for color scale
max_abs <- quantile(abs(plot_data$signed_logP), 0.99, na.rm = TRUE)
plot_data[signed_logP > max_abs, signed_logP := max_abs]
plot_data[signed_logP < -max_abs, signed_logP := -max_abs]

# Mark significant (FDR < 0.05 and OR > 1)
plot_data[, sig_label := ifelse(padj < 0.05 & OR > 1, "*", "")]

# Order TFs by median OR
tf_order <- plot_data[, .(medOR = median(OR)), by = tf_name][order(-medOR), tf_name]
plot_data[, tf_name := factor(tf_name, levels = rev(tf_order))]

# ---- 4. Heatmap ----
p <- ggplot(plot_data, aes(x = Cancer, y = tf_name, fill = signed_logP)) +
  geom_tile(color = "white", size = 0.5) +
  geom_text(aes(label = sig_label), size = 6, color = "black", vjust = 0.7) +
  scale_fill_gradient2(low = "#377EB8", mid = "white", high = "#E41A1C", midpoint = 0,
                       name = "Enrichment\n(-log10(p) × sign(OR-1))") +
  labs(title = "Top 20 enriched JASPAR motifs in cancer-specific TEs",
       x = "", y = "") +
  theme_bw(base_size = 12) +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1, face = "bold", color = "black"),
    axis.text.y = element_text(face = "bold", color = "black", size = 9),
    legend.title = element_text(face = "bold", color = "black"),
    legend.text = element_text(face = "bold", color = "black"),
    plot.title = element_text(face = "bold", size = 14, hjust = 0.5),
    panel.grid = element_blank()
  )

# Save
ggsave("Fig2B_Top20_motifs_heatmap.pdf", p, width = 8, height = 7)
ggsave("Fig2B_Top20_motifs_heatmap.svg", p, width = 8, height = 7)
ggsave("Fig2B_Top20_motifs_heatmap.png", p, width = 8, height = 7, dpi = 300)
