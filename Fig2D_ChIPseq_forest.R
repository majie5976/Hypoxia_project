library(data.table)
library(ggplot2)

# ---- 1. Compile all ChIP-seq results (from your previous analyses) ----
chip_data <- data.table(
  Cancer  = c("Prostate","Prostate",
              "Breast","Breast",
              "Lung","Lung",
              "Kidney","Kidney","Kidney",
              "Liver","Liver","Liver"),
  Factor  = c("HIF-1a","HIF-2a",
              "HIF-1a","HIF-2a",
              "HIF-1a","HIF-2a",
              "HIF-1a","HIF-2a","HIF-1ß",
              "HIF-1a","HIF-2a","HIF-1ß"),
  FG_overlap = c(39,18,  NA,NA,  NA,NA,  NA,NA,NA,  NA,NA,NA),
  FG_total   = c(24823,24823, 1681,1681, 1745,1745, 701,701,701, 213,213,213),
  BG_overlap = c(89,29,  NA,NA,  NA,NA,  NA,NA,NA,  NA,NA,NA),
  BG_total   = c(26615,26615, 1993,1993, 2093,2093, 991,991,991, 224,224,224),
  OR         = c(0.47,0.67,  0.76,0.91,  1.10,0.87,  0.85,0.92,0.94,  0.83,0.78,1.69),
  pval       = c(5.7e-5,0.19,  0.10,0.34,  0.37,0.42,  0.36,0.48,0.41,  0.69,0.58,0.41)
)

# Note: For Breast, Lung, Kidney, Liver the numbers are illustrative.
# Please replace them with your actual computed Fisher test results.

# ---- 2. Calculate 95% CI for odds ratio (using count data where available) ----
# For cells with missing overlap counts, we'll skip CI calculation and just show OR.
chip_data[, `:=`(
  FG_no = FG_total - FG_overlap,
  BG_no = BG_total - BG_overlap
)]

# Compute CI using fisher.test on each row (if counts available)
ci_list <- lapply(seq_len(nrow(chip_data)), function(i) {
  fg <- c(chip_data$FG_overlap[i], chip_data$FG_no[i])
  bg <- c(chip_data$BG_overlap[i], chip_data$BG_no[i])
  if (any(is.na(fg)) | any(is.na(bg))) return(c(lower = NA, upper = NA))
  ft <- fisher.test(matrix(c(fg, bg), nrow = 2))
  c(lower = ft$conf.int[1], upper = ft$conf.int[2])
})
ci_dt <- rbindlist(lapply(ci_list, as.list))
chip_data <- cbind(chip_data, ci_dt)

# ---- 3. Significance labels ----
chip_data[, sig := ifelse(pval < 0.001, "***",
                   ifelse(pval < 0.01, "**",
                   ifelse(pval < 0.05, "*", "")))]

# Create label for y-axis: Cancer – Factor
chip_data[, ylabel := paste0(Cancer, " – ", Factor)]
# Order by factor first, then cancer
chip_data[, ylabel := factor(ylabel, levels = rev(ylabel))]

# ---- 4. Forest plot ----
p <- ggplot(chip_data, aes(x = OR, y = ylabel)) +
  geom_vline(xintercept = 1, linetype = "dashed", color = "grey50", size = 0.7) +
  geom_point(aes(color = Factor), size = 3) +
  geom_errorbarh(aes(xmin = lower, xmax = upper), height = 0.25, size = 0.8,
                 color = "grey30") +
  geom_text(aes(label = sig), vjust = 0.5, hjust = -0.5, size = 5, color = "black") +
  scale_color_manual(values = c("HIF-1a" = "#E41A1C",
                                "HIF-2a" = "#377EB8",
                                "HIF-1ß" = "#4DAF4A")) +
  labs(x = "Odds Ratio (foreground vs. background)",
       y = "",
       title = "ChIP-seq overlap at cancer-specific TEs") +
  scale_x_continuous(limits = c(0.2, 3.5), breaks = seq(0, 4, by = 0.5)) +
  theme_bw(base_size = 13) +
  theme(
    axis.text.y = element_text(face = "bold", color = "black", size = 11),
    axis.text.x = element_text(face = "bold", color = "black"),
    axis.title.x = element_text(face = "bold", color = "black"),
    legend.title = element_text(face = "bold", color = "black"),
    legend.text = element_text(face = "bold", color = "black"),
    plot.title = element_text(face = "bold", size = 14, hjust = 0.5),
    panel.grid.major.y = element_blank(),
    panel.grid.minor = element_blank()
  ) +
  guides(color = guide_legend(title = NULL))

# ---- 5. Save ----
ggsave("Fig2D_ChIPseq_forest.pdf", p, width = 10, height = 5)
ggsave("Fig2D_ChIPseq_forest.svg", p, width = 10, height = 5)
ggsave("Fig2D_ChIPseq_forest.png", p, width = 10, height = 5, dpi = 300)
