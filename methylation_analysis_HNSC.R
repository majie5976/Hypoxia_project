library(data.table)
library(ggplot2)

# ---- 1. Load methylation beta matrix ----
beta <- fread("TCGA-HNSC.methylation450.tsv.gz", header = TRUE)
setnames(beta, 1, "probe_id")
sample_ids <- names(beta)[-1]

# ---- 2. Load probe-TE overlaps ----
fg_ov <- fread("fg_probe_te_overlap.tsv", header = FALSE,
               col.names = c("p_chr","p_start","p_end","probe_id",
                             "te_chr","te_start","te_end","te_name"))
bg_ov <- fread("bg_probe_te_overlap.tsv", header = FALSE,
               col.names = c("p_chr","p_start","p_end","probe_id",
                             "te_chr","te_start","te_end","te_name"))

# ---- 3. Attach beta values and compute per-TE mean methylation ----
beta_long <- melt(beta, id.vars = "probe_id", variable.name = "sample", value.name = "beta")

fg_merged <- merge(fg_ov, beta_long, by = "probe_id", allow.cartesian = TRUE)
bg_merged <- merge(bg_ov, beta_long, by = "probe_id", allow.cartesian = TRUE)

fg_te_methyl <- fg_merged[, .(mean_beta = mean(beta, na.rm = TRUE)), by = .(te_name, sample)]
bg_te_methyl <- bg_merged[, .(mean_beta = mean(beta, na.rm = TRUE)), by = .(te_name, sample)]

fg_summary <- fg_te_methyl[, .(mean_beta = mean(mean_beta, na.rm = TRUE)), by = te_name]
bg_summary <- bg_te_methyl[, .(mean_beta = mean(mean_beta, na.rm = TRUE)), by = te_name]

fg_summary$set <- "Foreground"
bg_summary$set <- "Background"
methyl_all <- rbind(fg_summary, bg_summary)

# ---- 4. Diagnostic output ----
fg_total <- nrow(fg_bed <- fread("../CancerSpecific_TE_Gene_Analysis/Balanced_Candidate_Filter/ChIP_Overlap_Input/HeadNeck_foreground_TEs.chr.bed",
                                 col.names = c("chr","start","end","te_name"), select = 1:4))
bg_total <- nrow(bg_bed <- fread("../CancerSpecific_TE_Gene_Analysis/Balanced_Candidate_Filter/ChIP_Overlap_Input/HeadNeck_background_TEs.chr.bed",
                                 col.names = c("chr","start","end","te_name"), select = 1:4))

cat(sprintf("Foreground TEs with methylation data: %d / %d\n", nrow(fg_summary), fg_total))
cat(sprintf("Background TEs with methylation data: %d / %d\n", nrow(bg_summary), bg_total))
cat(sprintf("Median beta (Foreground): %.4f\n", median(fg_summary$mean_beta, na.rm = TRUE)))
cat(sprintf("Median beta (Background): %.4f\n", median(bg_summary$mean_beta, na.rm = TRUE)))

# ---- 5. Boxplot ----
ggplot(methyl_all, aes(x = set, y = mean_beta, fill = set)) +
  geom_boxplot(outlier.size = 0.5, alpha = 0.8) +
  scale_fill_manual(values = c("Foreground" = "#E41A1C", "Background" = "#377EB8")) +
  labs(y = "Mean DNA methylation (beta)", x = "",
       title = "Hypomethylation of cancer-specific TEs (HNSC)") +
  theme_classic(base_size = 14) +
  theme(axis.text = element_text(face = "bold", color = "black"),
        axis.title = element_text(face = "bold", color = "black"),
        legend.position = "none")
ggsave("HNSC_TE_methylation_boxplot.pdf", width = 6, height = 5)
ggsave("HNSC_TE_methylation_boxplot.png", width = 6, height = 5, dpi = 300)

# ---- 6. Wilcoxon test ----
wt <- wilcox.test(fg_summary$mean_beta, bg_summary$mean_beta, alternative = "less")
cat(sprintf("Foreground TEs are hypomethylated: p = %.3g\n", wt$p.value))

# ---- 7. Save tables for later inspection ----
fwrite(fg_summary, "foreground_TE_methylation.tsv", sep = "\t")
fwrite(bg_summary, "background_TE_methylation.tsv", sep = "\t")
