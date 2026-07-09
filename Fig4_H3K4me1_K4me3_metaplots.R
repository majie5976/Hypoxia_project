# ============================================================
# Figure 4 - H3K4me1 & H3K4me3 metaplots in FaDu
# Panels: A) H3K4me1 FG  B) H3K4me1 BG
#          C) H3K4me3 FG  D) H3K4me3 BG
#          E-F) IGV screenshots (add manually after generation)
# ============================================================
library(data.table)
library(ggplot2)
library(cowplot)

# ---- Nature theme (identical to Fig3) ----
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

col_hyp_fg <- "#E41A1C"
col_norm_fg <- "#4DAF4A"
col_hyp_bg <- "#377EB8"
col_norm_bg <- "#984EA3"

# ---- Matrix reader (same as Fig3) ----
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

# ---- Base path for FaDu matrices ----
base_fadu <- "/public/home/maji_gibh/global_hypo_project/TE_results_clean/deepTools_matrices"

# ---- Panel A – H3K4me1 Foreground (2 kb flank) ----
fg_hyp_k4me1 <- read_deeptools_matrix(file.path(base_fadu, "H3K4me1_hypoxia_fg.tab"))
fg_norm_k4me1 <- read_deeptools_matrix(file.path(base_fadu, "H3K4me1_normoxia_fg.tab"))
df_fg_k4me1 <- rbind(
  cbind(summarise_mat(fg_hyp_k4me1, 2000), condition = "Hypoxia"),
  cbind(summarise_mat(fg_norm_k4me1, 2000), condition = "Normoxia")
)
pA <- ggplot(df_fg_k4me1, aes(x = position, y = mean, color = condition)) +
  geom_line(size = 1) + geom_vline(xintercept = 0, linetype = "dashed", color = "black") +
  scale_color_manual(values = c("Hypoxia" = col_hyp_fg, "Normoxia" = col_norm_fg)) +
  labs(x = "Distance from TE center (bp)", y = "H3K4me1 signal",
       title = "H3K4me1 - Foreground TEs") +
  theme_nature + theme(legend.position = c(0.85, 0.15), legend.title = element_blank())

# ---- Panel B – H3K4me1 Background (2 kb flank) ----
bg_hyp_k4me1 <- read_deeptools_matrix(file.path(base_fadu, "H3K4me1_hypoxia_bg.tab"))
bg_norm_k4me1 <- read_deeptools_matrix(file.path(base_fadu, "H3K4me1_normoxia_bg.tab"))
df_bg_k4me1 <- rbind(
  cbind(summarise_mat(bg_hyp_k4me1, 2000), condition = "Hypoxia"),
  cbind(summarise_mat(bg_norm_k4me1, 2000), condition = "Normoxia")
)
pB <- ggplot(df_bg_k4me1, aes(x = position, y = mean, color = condition)) +
  geom_line(size = 1) + geom_vline(xintercept = 0, linetype = "dashed", color = "black") +
  scale_color_manual(values = c("Hypoxia" = col_hyp_bg, "Normoxia" = col_norm_bg)) +
  labs(x = "Distance from TE center (bp)", y = "H3K4me1 signal",
       title = "H3K4me1 - Background TEs") +
  theme_nature + theme(legend.position = c(0.85, 0.15), legend.title = element_blank())

# ---- Panel C – H3K4me3 Foreground (2 kb flank) ----
fg_hyp_k4me3 <- read_deeptools_matrix(file.path(base_fadu, "H3K4me3_hypoxia_fg.tab"))
fg_norm_k4me3 <- read_deeptools_matrix(file.path(base_fadu, "H3K4me3_normoxia_fg.tab"))
df_fg_k4me3 <- rbind(
  cbind(summarise_mat(fg_hyp_k4me3, 2000), condition = "Hypoxia"),
  cbind(summarise_mat(fg_norm_k4me3, 2000), condition = "Normoxia")
)
pC <- ggplot(df_fg_k4me3, aes(x = position, y = mean, color = condition)) +
  geom_line(size = 1) + geom_vline(xintercept = 0, linetype = "dashed", color = "black") +
  scale_color_manual(values = c("Hypoxia" = col_hyp_fg, "Normoxia" = col_norm_fg)) +
  labs(x = "Distance from TE center (bp)", y = "H3K4me3 signal",
       title = "H3K4me3 - Foreground TEs") +
  theme_nature + theme(legend.position = c(0.85, 0.15), legend.title = element_blank())

# ---- Panel D – H3K4me3 Background (2 kb flank) ----
bg_hyp_k4me3 <- read_deeptools_matrix(file.path(base_fadu, "H3K4me3_hypoxia_bg.tab"))
bg_norm_k4me3 <- read_deeptools_matrix(file.path(base_fadu, "H3K4me3_normoxia_bg.tab"))
df_bg_k4me3 <- rbind(
  cbind(summarise_mat(bg_hyp_k4me3, 2000), condition = "Hypoxia"),
  cbind(summarise_mat(bg_norm_k4me3, 2000), condition = "Normoxia")
)
pD <- ggplot(df_bg_k4me3, aes(x = position, y = mean, color = condition)) +
  geom_line(size = 1) + geom_vline(xintercept = 0, linetype = "dashed", color = "black") +
  scale_color_manual(values = c("Hypoxia" = col_hyp_bg, "Normoxia" = col_norm_bg)) +
  labs(x = "Distance from TE center (bp)", y = "H3K4me3 signal",
       title = "H3K4me3 - Background TEs") +
  theme_nature + theme(legend.position = c(0.85, 0.15), legend.title = element_blank())

# ---- Save separate panels in all three formats ----
# Panel A
ggsave("Figure4A_H3K4me1_FG.pdf", pA, width = 7.5, height = 6, device = "pdf")
ggsave("Figure4A_H3K4me1_FG.svg", pA, width = 7.5, height = 6, device = "svg")
ggsave("Figure4A_H3K4me1_FG.png", pA, width = 7.5, height = 6, dpi = 300)

# Panel B
ggsave("Figure4B_H3K4me1_BG.pdf", pB, width = 7.5, height = 6, device = "pdf")
ggsave("Figure4B_H3K4me1_BG.svg", pB, width = 7.5, height = 6, device = "svg")
ggsave("Figure4B_H3K4me1_BG.png", pB, width = 7.5, height = 6, dpi = 300)

# Panel C
ggsave("Figure4C_H3K4me3_FG.pdf", pC, width = 9, height = 6, device = "pdf")
ggsave("Figure4C_H3K4me3_FG.svg", pC, width = 9, height = 6, device = "svg")
ggsave("Figure4C_H3K4me3_FG.png", pC, width = 9, height = 6, dpi = 300)

# Panel D
ggsave("Figure4D_H3K4me3_BG.pdf", pD, width = 9, height = 6, device = "pdf")
ggsave("Figure4D_H3K4me3_BG.svg", pD, width = 9, height = 6, device = "svg")
ggsave("Figure4D_H3K4me3_BG.png", pD, width = 9, height = 6, dpi = 300)

cat("All individual panels (A–D) saved as PDF, SVG, and PNG.\n")

# ---- (Optional) Combine metaplots into a grid ----
# meta_grid <- plot_grid(pA, pB, pC, pD, ncol = 2, labels = c("A", "B", "C", "D"))
# 
# # Placeholder for IGV images ----
# # After you export IGV screenshots, place them in the working directory and uncomment the lines below.
# # igv1 <- ggdraw() + draw_image("IGV_BNIP3_locus.png")
# # igv2 <- ggdraw() + draw_image("IGV_KLF7_locus.png")
# # bottom_row <- plot_grid(igv1, igv2, ncol = 2, labels = c("E", "F"))
# # final <- plot_grid(meta_grid, bottom_row, ncol = 1, rel_heights = c(2, 1))
# 
# # For now, save only the metaplot grid (panels A-D)
# final <- meta_grid
# 
# ggsave("Fig4_H3K4me1_K4me3_metaplots.pdf", final, width = 18, height = 12, device = "pdf")
# ggsave("Fig4_H3K4me1_K4me3_metaplots.svg", final, width = 18, height = 12, device = "svg")
# ggsave("Fig4_H3K4me1_K4me3_metaplots.png", final, width = 18, height = 12, dpi = 300)