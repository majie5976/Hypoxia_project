# File: make_Figure7_TE_cancer_specificity_separate_panels.R

library(dplyr)
library(tidyr)
library(ggplot2)
library(pheatmap)
library(UpSetR)
library(scales)
library(patchwork)
library(png)
library(grid)

# -----------------------------
# SAFE NATURE STYLE THEME
# -----------------------------
base_theme <- theme(
  text = element_text(color = "black", face = "bold"),
  axis.title = element_text(color = "black", face = "bold"),
  axis.text = element_text(color = "black", face = "bold"),
  plot.title = element_text(color = "black", face = "bold"),
  legend.text = element_text(color = "black", face = "bold"),
  legend.title = element_text(color = "black", face = "bold")
)

# -----------------------------
# INPUT DATA (unchanged)
# -----------------------------
indir <- "DESeq2_results_discoveryTEs"
files <- list.files(indir, pattern = "_DETE_discovery.tsv$", full.names = TRUE)
all_sig <- list()

for(f in files){
  cancer <- gsub("_DETE_discovery.tsv", "", basename(f))
  dat <- read.delim(f, check.names = FALSE)
  sig <- dat %>%
    filter(Discovery_status %in% c("Up", "Down")) %>%
    select(TE, Discovery_status)
  if(nrow(sig) == 0) next
  sig$Cancer <- cancer
  all_sig[[cancer]] <- sig
}

sig_df <- bind_rows(all_sig)

# Presence matrix
presence <- sig_df %>%
  mutate(Present = 1) %>%
  select(TE, Cancer, Present) %>%
  distinct() %>%
  pivot_wider(names_from = Cancer, values_from = Present, values_fill = 0)

cancer_cols <- colnames(presence)[-1]
presence_mat <- as.matrix(presence[, cancer_cols])
rownames(presence_mat) <- presence$TE

# -----------------------------
# PANEL A: UpSet plot
# -----------------------------
upset_list <- lapply(cancer_cols, function(c){
  rownames(presence_mat)[presence_mat[,c] == 1]
})
names(upset_list) <- cancer_cols

# Save in all three formats
png("Figure7A.png", width = 2400, height = 2400, res = 300)
upset(fromList(upset_list),
      order.by = "freq",
      main.bar.color = "#d73027",
      matrix.color = "black",
      sets.bar.color = "#4575b4",
      text.scale = c(3, 2.5, 2.5, 2.5, 3, 2.5))
dev.off()

pdf("Figure7A.pdf", width = 8, height = 8)
upset(fromList(upset_list),
      order.by = "freq",
      main.bar.color = "#d73027",
      matrix.color = "black",
      sets.bar.color = "#4575b4",
      text.scale = c(3, 2.5, 2.5, 2.5, 3, 2.5))
dev.off()

svg("Figure7A.svg", width = 8, height = 8)
upset(fromList(upset_list),
      order.by = "freq",
      main.bar.color = "#d73027",
      matrix.color = "black",
      sets.bar.color = "#4575b4",
      text.scale = c(3, 2.5, 2.5, 2.5, 3, 2.5))
dev.off()

cat("Panel A saved.\n")

# -----------------------------
# PANEL B and C data
# -----------------------------
unique_per_cancer <- data.frame(
  Cancer = cancer_cols,
  Unique_TEs = sapply(cancer_cols, function(c){
    sum(presence[[c]] == 1 & rowSums(presence_mat) == 1)
  }),
  Total_TEs = sapply(cancer_cols, function(c){
    sum(presence[[c]] == 1)
  })
)
unique_per_cancer$Shared_TEs <- unique_per_cancer$Total_TEs - unique_per_cancer$Unique_TEs
unique_per_cancer$Unique_Fraction <- unique_per_cancer$Unique_TEs / unique_per_cancer$Total_TEs

plot_df <- unique_per_cancer %>%
  select(Cancer, Unique_TEs, Shared_TEs) %>%
  pivot_longer(cols = c(Unique_TEs, Shared_TEs),
               names_to = "Category",
               values_to = "Count")

# -----------------------------
# PANEL B
# -----------------------------
pB <- ggplot(plot_df,
             aes(x = reorder(Cancer, Count),
                 y = Count,
                 fill = Category)) +
  geom_col(width = 0.8) +
  coord_flip() +
  scale_fill_manual(values = c("Unique_TEs" = "#d73027",
                               "Shared_TEs" = "#4575b4"),
                    labels = c("Cancer-specific TEs", "Shared TEs")) +
  theme_bw(base_size = 18) +
  labs(title = "Cancer-specific vs Shared TEs",
       x = "Cancer type",
       y = "Number of TEs") +
  base_theme +
  theme(legend.position = "bottom")

ggsave("Figure7B.png", plot = pB, width = 10, height = 8, dpi = 300)
ggsave("Figure7B.pdf", plot = pB, width = 10, height = 8)
ggsave("Figure7B.svg", plot = pB, width = 10, height = 8)

cat("Panel B saved.\n")

# -----------------------------
# PANEL C
# -----------------------------
pC <- ggplot(unique_per_cancer,
             aes(x = reorder(Cancer, Unique_Fraction),
                 y = Unique_Fraction,
                 fill = Unique_Fraction)) +
  geom_col(width = 0.75) +
  coord_flip() +
  scale_y_continuous(labels = percent_format()) +
  scale_fill_gradient(low = "#91bfdb", high = "#d73027") +
  theme_bw(base_size = 18) +
  labs(title = "Fraction of cancer-specific TEs",
       x = "Cancer type",
       y = "Cancer-specific fraction") +
  base_theme +
  theme(legend.position = "none")

ggsave("Figure7C.png", plot = pC, width = 10, height = 8, dpi = 300)
ggsave("Figure7C.pdf", plot = pC, width = 10, height = 8)
ggsave("Figure7C.svg", plot = pC, width = 10, height = 8)

cat("Panel C saved.\n")

# -----------------------------
# PANEL D: pheatmap
# -----------------------------
jaccard <- matrix(0, nrow = length(cancer_cols), ncol = length(cancer_cols))
rownames(jaccard) <- colnames(jaccard) <- cancer_cols

for(i in cancer_cols){
  for(j in cancer_cols){
    set_i <- rownames(presence_mat)[presence_mat[, i] == 1]
    set_j <- rownames(presence_mat)[presence_mat[, j] == 1]
    jaccard[i, j] <- ifelse(length(union(set_i, set_j)) == 0, 0,
                            length(intersect(set_i, set_j)) /
                            length(union(set_i, set_j)))
  }
}

# Save directly using pheatmap's filename argument
pheatmap(jaccard,
         color = colorRampPalette(c("white", "#91bfdb", "#2166ac"))(120),
         cluster_rows = TRUE,
         cluster_cols = TRUE,
         display_numbers = TRUE,
         number_format = "%.2f",
         fontsize = 14,
         fontsize_number = 12,
         number_color = "black",
         main = "Jaccard similarity",
         filename = "Figure7D.png",
         width = 10,
         height = 10,
         dpi = 300)

pheatmap(jaccard,
         color = colorRampPalette(c("white", "#91bfdb", "#2166ac"))(120),
         cluster_rows = TRUE,
         cluster_cols = TRUE,
         display_numbers = TRUE,
         number_format = "%.2f",
         fontsize = 14,
         fontsize_number = 12,
         number_color = "black",
         main = "Jaccard similarity",
         filename = "Figure7D.pdf",
         width = 10,
         height = 10)

pheatmap(jaccard,
         color = colorRampPalette(c("white", "#91bfdb", "#2166ac"))(120),
         cluster_rows = TRUE,
         cluster_cols = TRUE,
         display_numbers = TRUE,
         number_format = "%.2f",
         fontsize = 14,
         fontsize_number = 12,
         number_color = "black",
         main = "Jaccard similarity",
         filename = "Figure7D.svg",
         width = 10,
         height = 10)

cat("Panel D saved.\n")

# -----------------------------
# OPTIONAL: combined figure (uncomment if still needed)
# -----------------------------
# grob_A <- wrap_elements(grid::rasterGrob(png::readPNG("Figure7A.png")))
# grob_D <- wrap_elements(full = pheatmap(jaccard, silent = TRUE)$gtable)
# layout <- (grob_A + pB) / (pC + grob_D) +
#   plot_layout(widths = c(1,1), heights = c(1,1)) +
#   plot_annotation(tag_levels = "A") &
#   theme(plot.tag = element_text(size = 28, face = "bold", color = "black"))
# ggsave("Figure7_combined.png", plot = layout, width = 22, height = 18, dpi = 300)

cat("All separate panels (A–D) have been saved in PNG, PDF, and SVG formats.\n")