library(data.table)
library(ggplot2)

# ---- 1. Read the balanced candidate summary ----
summ <- fread("CancerSpecific_TE_Gene_Analysis/Balanced_Candidate_Filter/CancerSpecific_BalancedCandidate_Summary.tsv")
cancers_keep <- c("Breast","Colorectal","HeadNeck","Kidney","Liver","Lung","Ovarian","Prostate","Thyroid")
summ <- summ[Cancer %in% cancers_keep]

cat("Balanced foreground TE-gene pairs and unique TEs:\n")
print(summ[, .(Cancer, Candidate_TE_gene_pairs, Unique_TEs)])

# ---- 2. Reshape for grouped bar plot ----
plot_dt <- melt(summ, id.vars = "Cancer",
                measure.vars = c("Candidate_TE_gene_pairs", "Unique_TEs"),
                variable.name = "Metric", value.name = "Count")

# ---- 3. Nature-style theme ----
theme_nature <- theme_classic(base_size = 14) +
  theme(
    plot.title   = element_text(face = "bold", size = 16, color = "black", hjust = 0.5),
    axis.title   = element_text(face = "bold", color = "black"),
    axis.text    = element_text(face = "bold", color = "black"),
    legend.title = element_blank(),
    panel.grid   = element_blank(),
    legend.position = c(0.85, 0.85),
    legend.background = element_rect(fill = "white", color = "black", linewidth = 0.3)
  )

# ---- 4. Bar plot ----
p <- ggplot(plot_dt, aes(x = Cancer, y = Count, fill = Metric)) +
  geom_bar(stat = "identity", position = position_dodge(0.8), width = 0.7,
           color = "black", linewidth = 0.3) +
  scale_fill_manual(values = c("Candidate_TE_gene_pairs" = "#E41A1C",
                               "Unique_TEs" = "#377EB8"),
                    labels = c("Candidate_TE_gene_pairs" = "TE–gene pairs",
                               "Unique_TEs" = "Unique TEs")) +
  labs(y = "Count", x = "",
       title = "Cis-regulatory TE–gene associations (balanced set)") +
  theme_nature +
  theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 12))

# ---- 5. Save ----
ggsave("Fig2A_balanced_summary.pdf", p, width = 7, height = 6)
ggsave("Fig2A_balanced_summary.png", p, width = 7, height = 6, dpi = 300)
ggsave("Fig2A_balanced_summary.svg", p, width = 7, height = 6)
