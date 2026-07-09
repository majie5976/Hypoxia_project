# ============================================================
# Figure 3 - Head & Neck multi-omic validation (STARS ABOVE BARS)
# Panels: A) enrichment bar  B) forest plot
#          C) FaDu ATAC FG   D) FaDu H3K27ac FG
#          E) RPMI ATAC FG   F) RPMI ATAC BG
# ============================================================
library(data.table)
library(ggplot2)
library(cowplot)

# ---- Nature theme (large, bold, black) ----
theme_nature <- theme_classic(base_size = 16) +
  theme(
    plot.title   = element_text(face = "bold", size = 18, color = "black", hjust = 0.5),
    axis.title   = element_text(face = "bold", color = "black", size = 15),
    axis.text    = element_text(face = "bold", color = "black", size = 13),
    legend.title = element_text(face = "bold", color = "black"),
    legend.text  = element_text(face = "bold", color = "black", size = 12),
    panel.grid   = element_blank(),
    plot.margin  = margin(0.5, 0.5, 0.5, 0.5, "cm"),
    legend.background = element_rect(fill = "white", color = "black", linewidth = 0.3),
    axis.ticks.length = unit(0.3, "cm")
  )

col_fg   <- "#E41A1C"
col_bg   <- "#377EB8"
col_hyp_fg <- "#E41A1C"
col_norm_fg <- "#4DAF4A"
col_hyp_bg <- "#377EB8"
col_norm_bg <- "#984EA3"

# ---- 1. Panel A – Enrichment bar chart (stars above bars) ----
assays <- c("ATAC (RPMI-2650)", "ATAC (FaDu)",
            "H3K27ac (FaDu)", "H3K4me1 (FaDu)", "H3K4me3 (FaDu)")
fg_pct <- c(474/68799*100, 1782/68799*100, 1110/68799*100, 12582/68799*100, 725/68799*100)
bg_pct <- c(280/73566*100, 1485/73566*100, 841/73566*100, 12570/73566*100, 638/73566*100)
pvals  <- c(1.1e-15, 6.9e-13, 2.7e-14, 3.0e-9, 3.2e-4)

df_bar <- data.table(
  Assay      = factor(assays, levels = assays),
  Foreground = fg_pct,
  Background = bg_pct,
  pvalue     = pvals
)

df_long <- melt(df_bar, id.vars = c("Assay", "pvalue"),
                variable.name = "Set", value.name = "Percent")
df_long[, star := fcase(
  pvalue < 0.001, "***",
  pvalue < 0.01,  "**",
  pvalue < 0.05,  "*",
  default = ""
)]

pA <- ggplot(df_long, aes(x = Assay, y = Percent, fill = Set)) +
  geom_bar(stat = "identity", position = position_dodge(0.8), width = 0.7,
           color = "black", linewidth = 0.4) +
  geom_text(aes(label = star, y = Percent + 0.4),
            position = position_dodge(0.8), vjust = 0, size = 6, color = "black",
            data = df_long[Set == "Foreground"]) +
  scale_fill_manual(values = c("Foreground" = col_fg, "Background" = col_bg)) +
  labs(y = "Overlap (%)", x = "",
       title = "Enrichment in hypoxia-specific peaks") +
  theme_nature +
  theme(axis.text.x = element_text(angle = 30, hjust = 1, size = 12),
        legend.position = "top", legend.title = element_blank())

# ---- 2. Panel B – Forest plot (stars beside OR) ----
OR <- c(1.82, 1.29, 1.42, 1.09, 1.22)
lo <- c(1.56, 1.20, 1.29, 1.06, 1.09)
hi <- c(2.11, 1.38, 1.55, 1.12, 1.36)

df_forest <- data.table(
  Assay = factor(assays, levels = rev(assays)),
  OR = OR, low = lo, high = hi,
  pvalue = pvals,
  star = fcase(
    pvals < 0.001, "***",
    pvals < 0.01,  "**",
    pvals < 0.05,  "*",
    default = ""
  )
)

pB <- ggplot(df_forest, aes(x = OR, y = Assay)) +
  geom_vline(xintercept = 1, linetype = "dashed", color = "grey50", linewidth = 0.7) +
  geom_errorbar(aes(xmin = low, xmax = high), width = 0.3, linewidth = 1, color = "grey30") +
  geom_point(size = 5, color = "firebrick") +
  geom_text(aes(label = star), vjust = 0.5, hjust = -0.8, size = 6, color = "black") +
  labs(x = "Odds Ratio (foreground vs. background)", y = "",
       title = "Enrichment odds ratios") +
  scale_x_continuous(limits = c(0.7, 2.5), breaks = seq(0.5, 2.5, by = 0.5)) +
  theme_nature +
  theme(panel.grid.major.y = element_blank())

# ---- 3. Exact reader and summariser from your reference script ----
read_deeptools_matrix <- function(file) {
  lines <- readLines(file)
  n_meta <- sum(grepl("^#", lines))
  skip <- n_meta + 2
  mat <- read.table(file, skip = skip, header = FALSE,
                    comment.char = "", stringsAsFactors = FALSE)
  as.matrix(mat[, -(1:6)])
}

summarise_mat <- function(mat, flank) {
  means <- colMeans(mat, na.rm = TRUE)
  n_bins <- length(means)
  pos <- seq(-flank, flank, length.out = n_bins)
  data.frame(position = pos, mean = means)
}

# ---- Panel C – FaDu ATAC foreground (5 kb flank, legend bottom-right) ----
base_fadu <- "/public/home/maji_gibh/global_hypo_project/TE_results_clean/deepTools_matrices"

fg_hyp_atac <- read_deeptools_matrix(file.path(base_fadu, "ATAC_hypoxia_fg.tab"))
fg_norm_atac <- read_deeptools_matrix(file.path(base_fadu, "ATAC_normoxia_fg.tab"))

df_fg_atac_h <- summarise_mat(fg_hyp_atac, 5000); df_fg_atac_h$condition <- "Hypoxia"
df_fg_atac_n <- summarise_mat(fg_norm_atac, 5000); df_fg_atac_n$condition <- "Normoxia"
df_fg_atac <- rbind(df_fg_atac_h, df_fg_atac_n)

pC <- ggplot(df_fg_atac, aes(x = position, y = mean, color = condition)) +
  geom_line(size = 1) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "black") +
  scale_color_manual(values = c("Hypoxia" = col_hyp_fg, "Normoxia" = col_norm_fg)) +
  labs(x = "Distance from TE center (bp)", y = "ATAC signal",
       title = "ATAC-seq - Foreground TEs (FaDu)") +
  theme_nature +
  theme(legend.position = c(0.85, 0.15), legend.title = element_blank())

# ---- Panel D – FaDu H3K27ac foreground (2 kb flank, legend bottom-right) ----
fg_hyp_k27 <- read_deeptools_matrix(file.path(base_fadu, "H3K27ac_hypoxia_fg.tab"))
fg_norm_k27 <- read_deeptools_matrix(file.path(base_fadu, "H3K27ac_normoxia_fg.tab"))

df_fg_k27_h <- summarise_mat(fg_hyp_k27, 2000); df_fg_k27_h$condition <- "Hypoxia"
df_fg_k27_n <- summarise_mat(fg_norm_k27, 2000); df_fg_k27_n$condition <- "Normoxia"
df_fg_k27 <- rbind(df_fg_k27_h, df_fg_k27_n)

pD <- ggplot(df_fg_k27, aes(x = position, y = mean, color = condition)) +
  geom_line(size = 1) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "black") +
  scale_color_manual(values = c("Hypoxia" = col_hyp_fg, "Normoxia" = col_norm_fg)) +
  labs(x = "Distance from TE center (bp)", y = "H3K27ac signal",
       title = "H3K27ac - Foreground TEs (FaDu)") +
  theme_nature +
  theme(legend.position = c(0.85, 0.15), legend.title = element_blank())

# ---- 5. RPMI matrix reader (auto-detect) ----
read_rpmi_matrix <- function(file) {
  lines <- readLines(file)
  n_meta <- sum(grepl("^#", lines))
  skip <- n_meta + 2
  mat <- read.table(file, skip = skip, header = FALSE,
                    comment.char = "", stringsAsFactors = FALSE)
  first_col <- mat[, 1]
  if (is.character(first_col) || is.factor(first_col)) {
    signal <- as.matrix(mat[, -(1:6)])
  } else {
    signal <- as.matrix(mat)
  }
  return(signal)
}

base_rpmi <- "/public/home/maji_gibh/global_hypo_project/TE_results_clean/deepTools_RPMI_matrices_FIXED"

# ---- Panel E – RPMI ATAC foreground (5 kb flank, legend bottom-right) ----
fg_rpmi <- read_rpmi_matrix(file.path(base_rpmi, "FG_mean_meta_5kb.tab"))
bins_rpmi <- ncol(fg_rpmi) / 2
flank_rpmi <- 5000
fg_hyp_rpmi <- colMeans(fg_rpmi[, 1:bins_rpmi], na.rm = TRUE)
fg_norm_rpmi <- colMeans(fg_rpmi[, (bins_rpmi + 1):(2 * bins_rpmi)], na.rm = TRUE)
pos_rpmi <- seq(-flank_rpmi, flank_rpmi, length.out = bins_rpmi)
df_fg_rpmi <- rbind(
  data.frame(position = pos_rpmi, mean = fg_hyp_rpmi, condition = "Hypoxia"),
  data.frame(position = pos_rpmi, mean = fg_norm_rpmi, condition = "Normoxia")
)

pE <- ggplot(df_fg_rpmi, aes(x = position, y = mean, color = condition)) +
  geom_line(size = 1) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "black") +
  scale_color_manual(values = c("Hypoxia" = col_hyp_fg, "Normoxia" = col_norm_fg)) +
  labs(x = "Distance from TE center (bp)", y = "ATAC signal",
       title = "ATAC-seq - Foreground TEs (RPMI-2650)") +
  theme_nature +
  theme(legend.position = c(0.85, 0.15), legend.title = element_blank())

# ---- Panel F – RPMI ATAC background (5 kb flank, legend bottom-right) ----
bg_rpmi <- read_rpmi_matrix(file.path(base_rpmi, "BG_mean_meta_5kb.tab"))
bins_rpmi_bg <- ncol(bg_rpmi) / 2
bg_hyp_rpmi <- colMeans(bg_rpmi[, 1:bins_rpmi_bg], na.rm = TRUE)
bg_norm_rpmi <- colMeans(bg_rpmi[, (bins_rpmi_bg + 1):(2 * bins_rpmi_bg)], na.rm = TRUE)
df_bg_rpmi <- rbind(
  data.frame(position = pos_rpmi, mean = bg_hyp_rpmi, condition = "Hypoxia"),
  data.frame(position = pos_rpmi, mean = bg_norm_rpmi, condition = "Normoxia")
)

pF <- ggplot(df_bg_rpmi, aes(x = position, y = mean, color = condition)) +
  geom_line(size = 1) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "black") +
  scale_color_manual(values = c("Hypoxia" = col_hyp_bg, "Normoxia" = col_norm_bg)) +
  labs(x = "Distance from TE center (bp)", y = "ATAC signal",
       title = "ATAC-seq - Background TEs (RPMI-2650)") +
  theme_nature +
  theme(legend.position = c(0.85, 0.15), legend.title = element_blank())

# ---- 6. Assemble and save ----
top_row <- plot_grid(pA, pB, ncol = 2, rel_widths = c(1, 0.9), labels = c("A", "B"))
mid_row <- plot_grid(pC, pD, ncol = 2, labels = c("C", "D"))
bot_row <- plot_grid(pE, pF, ncol = 2, labels = c("E", "F"))
final <- plot_grid(top_row, mid_row, bot_row, ncol = 1, rel_heights = c(1, 1, 1))

ggsave("Fig3_HeadNeck_ATAC_Histone_FINAL.pdf", final, width = 20, height = 20, device = "pdf")
ggsave("Fig3_HeadNeck_ATAC_Histone_FINAL.svg", final, width = 20, height = 20, device = "svg")
ggsave("Fig3_HeadNeck_ATAC_Histone_FINAL.png", final, width = 20, height = 20, dpi = 300)
