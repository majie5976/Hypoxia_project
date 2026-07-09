library(data.table)
library(ggplot2)

# ---- 1. Read HIF FIMO (for target motif MA0259.2) ----
fimo_hif <- as.data.table(read.table(
  "CancerSpecific_TE_Gene_Analysis/Balanced_Candidate_Filter/FIMO_HIF_locus_level/HeadNeck_foreground/fimo.tsv",
  header = TRUE, sep = "\t", comment.char = "#", stringsAsFactors = FALSE
))
fimo_hif <- fimo_hif[, .(motif = motif_id, seqname = sequence_name)]
fimo_hif[, TE_base := sub("\\|.*", "", seqname)]

# Extract TEs that have MA0259.2
hif_present <- fimo_hif[motif == "MA0259.2", unique(TE_base)]
target_presence <- data.table(TE_base = unique(fimo_hif$TE_base))
target_presence[, MA0259.2 := ifelse(TE_base %in% hif_present, 1, 0)]

# ---- 2. Read full JASPAR FIMO (for partner motifs) ----
fimo_all <- as.data.table(read.table(
  "CancerSpecific_TE_Gene_Analysis/Balanced_Candidate_Filter/FIMO_All_JASPAR_locus_level/HeadNeck_foreground/fimo.tsv",
  header = TRUE, sep = "\t", comment.char = "#", stringsAsFactors = FALSE
))
fimo_all <- fimo_all[, .(motif = motif_id, seqname = sequence_name)]
fimo_all[, TE_base := sub("\\|.*", "", seqname)]

# ---- 3. Build presence matrix for partner motifs ----
partner_motifs <- c(
  "MA0667.1", "MA0676.1", "MA0598.4", "MA1637.2",
  "MA0137.4", "MA0144.3", "MA0518.2", "MA0463.3",
  "MA1624.2", "MA0136.4"
)

# Which of these are actually in the full FIMO?
available_partners <- intersect(partner_motifs, unique(fimo_all$motif))
cat("Partner motifs found in full JASPAR FIMO:", paste(available_partners, collapse = ", "), "\n")

if (length(available_partners) == 0) {
  stop("No partner motifs found in the full JASPAR FIMO file.")
}

# Create presence table (TEs x motifs)
partner_presence <- dcast(fimo_all[motif %in% available_partners],
                          TE_base ~ motif, fun.aggregate = length, value.var = "motif")
partner_presence[, (available_partners) := lapply(.SD, function(x) ifelse(x > 0, 1, 0)),
                  .SDcols = available_partners]

# ---- 4. Merge target and partner matrices ----
combined <- merge(target_presence, partner_presence, by = "TE_base", all = TRUE)
# TEs not in one source get 0 for those motifs
for (j in names(combined)[-1]) {
  set(combined, which(is.na(combined[[j]])), j, 0)
}

# ---- 5. Co-occurrence tests ----
results <- rbindlist(lapply(available_partners, function(partner) {
  target_vec <- combined[["MA0259.2"]]
  partner_vec <- combined[[partner]]
  
  a <- sum(target_vec == 1 & partner_vec == 1)
  b <- sum(target_vec == 1 & partner_vec == 0)
  c <- sum(target_vec == 0 & partner_vec == 1)
  d <- sum(target_vec == 0 & partner_vec == 0)
  
  if (a + b + c + d == 0) return(NULL)
  
  mat <- matrix(c(a, b, c, d), nrow = 2)
  ft <- fisher.test(mat)
  
  data.table(
    partner_motif = partner,
    a = a, b = b, c = c, d = d,
    OR = ft$estimate,
    p_value = ft$p.value
  )
}))

if (nrow(results) == 0) {
  cat("No co-occurrence results. Possibly MA0259.2 never co-occurs with any partner.\n")
  quit()
}

results[, padj := p.adjust(p_value, method = "BH")]
fwrite(results, "ARNT_cooccurrence_results_combined.tsv", sep = "\t")
print(results)

# ---- 6. Heatmap ----
motif_names <- c(
  "MA0667.1" = "CREB1", "MA0676.1" = "BHLHE40", "MA0598.4" = "BHLHE41",
  "MA1637.2" = "BACH2", "MA0137.4" = "STAT1", "MA0144.3" = "STAT3",
  "MA0518.2" = "NFKB1", "MA0463.3" = "KLF4", "MA1624.2" = "FOXA2",
  "MA0136.4" = "ELF5"
)
results[, tf_name := motif_names[partner_motif]]
results[, sig := ifelse(padj < 0.01, "**", ifelse(padj < 0.05, "*", ""))]

p <- ggplot(results, aes(x = reorder(tf_name, OR), y = "ARNT::HIF1A", fill = OR)) +
  geom_tile(color = "white", linewidth = 0.5) +
  geom_text(aes(label = sig), size = 6, color = "black") +
  scale_fill_gradient2(low = "#377EB8", mid = "white", high = "#E41A1C", midpoint = 1,
                       name = "Odds Ratio") +
  labs(x = "ARNT partner motif", y = "", title = "Co-occurrence with ARNT::HIF1A motif") +
  theme_classic(base_size = 14) +
  theme(axis.text.y = element_text(face = "bold", color = "black"),
        axis.text.x = element_text(face = "bold", color = "black", angle = 45, hjust = 1),
        legend.title = element_text(face = "bold", color = "black"),
        legend.text = element_text(face = "bold", color = "black"))

ggsave("ARNT_cooccurrence_heatmap_combined.pdf", p, width = 10, height = 4)
ggsave("ARNT_cooccurrence_heatmap_combined.png", p, width = 10, height = 4, dpi = 300)
