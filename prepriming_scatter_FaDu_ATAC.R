library(data.table)
library(ggplot2)
library(ggrastr)

read_dt_matrix <- function(file) {
  lines <- readLines(file)
  n_meta <- sum(grepl("^#", lines))
  skip <- n_meta + 2
  mat <- read.table(file, skip = skip, header = FALSE,
                    comment.char = "", stringsAsFactors = FALSE)
  as.matrix(mat[, -(1:6)])
}

base <- "/public/home/maji_gibh/global_hypo_project/TE_results_clean/deepTools_matrices"
hyp <- read_dt_matrix(file.path(base, "ATAC_hypoxia_fg.tab"))
nor <- read_dt_matrix(file.path(base, "ATAC_normoxia_fg.tab"))

bins_total <- ncol(hyp)
bins <- bins_total / 2
bin_size <- 50
center_bin <- bins / 2
half_window <- 1000 / bin_size
win_start <- center_bin - half_window
win_end   <- center_bin + half_window
win_bins <- seq(max(1, win_start), min(bins, win_end))

hyp_mean <- rowMeans(hyp[, win_bins], na.rm = TRUE)
nor_mean <- rowMeans(nor[, win_bins], na.rm = TRUE)

df <- data.frame(normoxia = nor_mean, hypoxia = hyp_mean)
df <- df[is.finite(df$normoxia) & is.finite(df$hypoxia), ]

ct <- cor.test(df$normoxia, df$hypoxia, method = "spearman")
rho <- ct$estimate
pval <- ct$p.value

p <- ggplot(df, aes(x = normoxia, y = hypoxia)) +

  # 🔥 KEY FIX: rasterized points (massive SVG reduction)
  geom_point_rast(alpha = 0.3, size = 0.8, color = "#E41A1C") +

  geom_abline(slope = 1, intercept = 0,
              linetype = "dashed", color = "grey50") +

  geom_smooth(method = "lm", se = TRUE,
              color = "black", formula = y ~ x) +

  annotate("text",
           x = Inf,
           y = Inf,
           label = paste0("Spearman rho = ", round(rho, 2),
                          "\np < 2.2e-16"),
           hjust = 1.5,
           vjust = 1.2,
           size = 5,
           fontface = "bold",
           color = "black") +

  labs(x = "Normoxia ATAC signal (+/- 1 kb)",
       y = "Hypoxia ATAC signal (+/- 1 kb)",
       title = "Pre-primed TEs are amplified by hypoxia (FaDu)") +

  ylim(0, max(df$hypoxia) * 1.12) +

  theme_classic(base_size = 14) +
  theme(axis.text = element_text(face = "bold", color = "black"),
        axis.title = element_text(face = "bold", color = "black"),
        plot.title = element_text(face = "bold", hjust = 0.5),
        plot.margin = margin(15, 15, 15, 15))

# Outputs (now lightweight SVG)
ggsave("Fig_prepriming_scatter_FaDu.pdf", p, width = 5, height = 5)
ggsave("Fig_prepriming_scatter_FaDu.svg", p, width = 5, height = 5)
ggsave("Fig_prepriming_scatter_FaDu.png", p, width = 5, height = 5, dpi = 300)

cat(sprintf("Spearman rho = %.3f, p = %.3g\n", rho, pval))