library(data.table)
library(ggplot2)

# Nature theme (same as before)
theme_nature <- theme_classic(base_size = 14) +
  theme(
    plot.title   = element_text(face = "bold", size = 16, color = "black", hjust = 0.5),
    axis.title   = element_text(face = "bold", color = "black", size = 13),
    axis.text    = element_text(face = "bold", color = "black", size = 11),
    legend.title = element_text(face = "bold", color = "black"),
    legend.text  = element_text(face = "bold", color = "black", size = 10),
    panel.grid   = element_blank(),
    plot.margin  = margin(0.5, 0.5, 0.5, 0.5, "cm"),
    legend.background = element_rect(fill = "white", color = "black", linewidth = 0.3),
    axis.ticks.length = unit(0.3, "cm")
  )

read_dt_matrix <- function(file) {
  lines <- readLines(file)
  n_meta <- sum(grepl("^#", lines))
  skip <- n_meta + 2
  mat <- read.table(file, skip = skip, header = FALSE, comment.char = "", stringsAsFactors = FALSE)
  as.matrix(mat[, -(1:6)])
}

# Load the FULL foreground matrix (all 3,517 TEs)
signal <- read_dt_matrix("ATAC_ovary_ev_overlap/ovary_fg_matrix.tab")
bins <- ncol(signal) / 2
flank <- 5000
bin_size <- 50

hyp <- signal[, 1:bins]
nor <- signal[, (bins+1):(2*bins)]

# Mean profiles
pos <- seq(-flank, flank, length.out = bins)
df <- rbind(
  data.frame(position = pos, mean = colMeans(hyp, na.rm = TRUE), condition = "Hypoxia"),
  data.frame(position = pos, mean = colMeans(nor, na.rm = TRUE), condition = "Normoxia")
)

# Paired test on central signal
center_bin <- bins/2
half_win <- 1000 / bin_size
win_bins <- seq(max(1, center_bin - half_win), min(bins, center_bin + half_win))
hyp_m <- rowMeans(hyp[, win_bins], na.rm = TRUE)
nor_m <- rowMeans(nor[, win_bins], na.rm = TRUE)
pval <- wilcox.test(hyp_m, nor_m, paired = TRUE)$p.value

p <- ggplot(df, aes(x = position, y = mean, color = condition)) +
  geom_line(size = 1) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "black") +
  scale_color_manual(values = c("Hypoxia" = "#E41A1C", "Normoxia" = "#4DAF4A")) +
  labs(x = "Distance from TE center (bp)", y = "ATAC signal",
       title = "All foreground TEs (SKOV3, n=3,517)") +
  annotate("text", x = -3000, y = max(df$mean)*0.9,
           label = paste0("Paired p = ", format.pval(pval, digits = 2)),
           size = 5, fontface = "bold", color = "black", hjust = 0) +
  theme_nature + theme(legend.position = c(0.85, 0.15), legend.title = element_blank())

ggsave("FigS_ovary_all_fg_metaplot.pdf", p, width = 7, height = 5)
ggsave("FigS_ovary_all_fg_metaplot.png", p, width = 7, height = 5, dpi = 300)
