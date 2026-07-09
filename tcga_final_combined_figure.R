# ============================================================
# FINAL TCGA Combined Figure – Panels A–D
# ============================================================
library(data.table)
library(dplyr)
library(tidyr)
library(ggplot2)
library(survival)
library(survminer)
library(cowplot)

# ---- 1. Load expression & map to HUGO ----
raw_expr <- fread("/public/home/maji_gibh/global_hypo_project/TE_results_clean/tcga_analysis/data/tcga_RSEM_gene_tpm")
gene_ids <- raw_expr[[1]]
sample_ids <- names(raw_expr)[-1]
expr_mat <- transpose(raw_expr[, -1])
colnames(expr_mat) <- gene_ids
expr_mat <- cbind(sample = sample_ids, expr_mat)
expr <- as.data.table(expr_mat)
for (col in gene_ids) set(expr, j = col, value = as.numeric(expr[[col]]))

ensembl_map <- fread("/public/home/maji_gibh/global_hypo_project/TE_results_clean/tcga_analysis/data/ensembl_to_hugo.tsv.gz",
                     col.names = c("ensembl_gene_id", "hgnc_symbol"))
ensembl_map <- ensembl_map[hgnc_symbol != ""]
ensembl_no_ver <- gsub("\\.\\d+$", "", names(expr)[-1])
ensembl_with_ver <- names(expr)[-1]
map_dt <- data.table(ensembl_no_ver = ensembl_no_ver, ensembl_with_ver = ensembl_with_ver)
map_dt <- merge(map_dt, ensembl_map, by.x = "ensembl_no_ver", by.y = "ensembl_gene_id",
                all.x = TRUE, allow.cartesian = TRUE)
map_dt <- map_dt[!is.na(hgnc_symbol) & !duplicated(ensembl_with_ver)]
keep_cols <- map_dt$ensembl_with_ver
expr_hugo <- expr[, c("sample", keep_cols), with = FALSE]
setnames(expr_hugo, keep_cols, map_dt$hgnc_symbol)
expr_hugo <- expr_hugo[, unique(names(expr_hugo)), with = FALSE]
expr <- expr_hugo
cat("HUGO matrix ready:", nrow(expr), "samples x", ncol(expr)-1, "genes\n")

# ---- 2. Load survival, disease mapping, map cancers ----
surv_raw <- fread("/public/home/maji_gibh/global_hypo_project/TE_results_clean/tcga_analysis/data/Survival_SupplementalTable_S1_20171025_xena_sp.tsv")
surv <- surv_raw[, .(patient = `_PATIENT`, OS, OS.time)]
surv <- surv[!is.na(OS) & !is.na(OS.time) & OS.time > 0]

disease_map <- fread("/public/home/maji_gibh/global_hypo_project/TE_results_clean/tcga_analysis/data/TCGA_phenotype_disease.tsv.gz")
disease_map <- disease_map[, .(sample, `_primary_disease`)]
setnames(disease_map, "_primary_disease", "disease")

expr[, sample := trimws(toupper(sample))]
disease_map[, sample := trimws(toupper(sample))]
common_samples <- intersect(expr$sample, disease_map$sample)
if (length(common_samples) == 0) {
  expr[, sample_short := substr(sample, 1, 15)]
  disease_map[, sample_short := substr(sample, 1, 15)]
  merged_expr <- merge(expr, disease_map[, .(sample_short, disease)], by = "sample_short", all.x = FALSE)
} else {
  merged_expr <- merge(expr, disease_map[, .(sample, disease)], by = "sample")
}

map_disease <- function(d) {
  d <- tolower(d)
  if (grepl("brain|glioma|glioblastoma", d)) return("Brain")
  if (grepl("breast", d)) return("Breast")
  if (grepl("colon|rectum|colorectal", d)) return("Colorectal")
  if (grepl("lung", d)) return("Lung")
  if (grepl("ovarian|ovary", d)) return("Ovarian")
  if (grepl("prostate", d)) return("Prostate")
  if (grepl("thyroid", d)) return("Thyroid")
  if (grepl("head and neck|squamous cell carcinoma of head|oral cavity|larynx|pharynx|head & neck", d)) return("HeadNeck")
  if (grepl("liver|hepatocellular", d)) return("Liver")
  if (grepl("pancreatic", d)) return("Pancreatic")
  if (grepl("kidney|renal", d)) return("Kidney")
  return(NA_character_)
}
merged_expr[, cancer := sapply(disease, map_disease)]
merged_expr <- merged_expr[!is.na(cancer)]
merged_expr[, patient := substr(sample, 1, 12)]

# ---- 3. Load correlation table & background pairs (already computed) ----
cor_dt <- fread("/public/home/maji_gibh/global_hypo_project/TE_results_clean/tcga_analysis/correlation_table.csv")

# ---- 4. Nature-style theme ----
nature_theme <- theme_classic(base_size = 14) +
  theme(plot.title = element_text(face = "bold", size = 14, color = "black"),
        axis.title = element_text(face = "bold", color = "black"),
        axis.text = element_text(face = "bold", color = "black"),
        legend.title = element_text(face = "bold", color = "black"),
        legend.text = element_text(face = "bold", color = "black"),
        strip.text = element_text(face = "bold", color = "black"),
        plot.margin = margin(0.5, 0.5, 0.5, 0.5, "cm"))

# ---- 5. Panel A – Boxplot (foreground vs background) ----
pA <- ggplot(cor_dt, aes(x = cancer, y = rho, fill = set)) +
  geom_boxplot(outlier.size = 0.2, alpha = 0.9, width = 0.7) +
  scale_fill_manual(values = c("foreground" = "#E41A1C", "background" = "#377EB8")) +
  labs(y = "Spearman rho with hypoxia", x = "", title = "A  TE-linked genes & tumour hypoxia") +
  nature_theme +
  theme(axis.text.x = element_text(angle = 45, hjust = 1),
        legend.position = c(0.88, 0.9))

# ---- 6. Panel B – Per-cancer median foreground rho ----
fg_median <- cor_dt[set == "foreground", .(median_rho = median(rho, na.rm = TRUE), n = .N), by = cancer]
fg_median <- fg_median[order(median_rho)]
pB <- ggplot(fg_median, aes(x = median_rho, y = factor(cancer, levels = cancer))) +
  geom_col(fill = "#E41A1C", width = 0.6) +
  geom_text(aes(label = sprintf("%.2f", median_rho)), hjust = -0.2, size = 4, color = "black", fontface = "bold") +
  labs(x = "Median Spearman rho (foreground)", y = "", title = "B  Per-cancer hypoxia association") +
  nature_theme +
  xlim(0, max(fg_median$median_rho) * 1.2)

# ---- 7. Compute composite hypoxia-TE score (same as before) ----
fg_cor <- cor_dt[set == "foreground"]
top_genes_per_cancer <- fg_cor[, .(median_rho = median(rho)), by = .(cancer, gene)]
top_genes_per_cancer <- top_genes_per_cancer[order(-median_rho), .SD[1:min(10, .N)], by = cancer]
signature_genes <- unique(top_genes_per_cancer$gene)
expr_patient <- merged_expr[!duplicated(patient)]
available_genes <- intersect(signature_genes, names(expr_patient))
expr_patient[, composite_score := rowMeans(as.matrix(.SD), na.rm = TRUE), .SDcols = available_genes]
merged_surv <- merge(expr_patient[, .(patient, cancer, composite_score)], surv, by = "patient")
merged_surv <- merged_surv[!is.na(OS) & !is.na(OS.time) & OS.time > 0]
merged_surv[, z_score := scale(composite_score), by = cancer]

# ---- 8. Panel C – Pan-cancer forest plot (HR per cancer + overall) ----
cancers <- unique(merged_surv$cancer)
forest_data <- list()
for (canc in cancers) {
  sub <- merged_surv[cancer == canc]
  if (nrow(sub) < 20) next
  cox_uni <- coxph(Surv(OS.time, OS) ~ z_score, data = sub)
  summ <- summary(cox_uni)
  hr <- summ$conf.int[1, "exp(coef)"]
  lower <- summ$conf.int[1, "lower .95"]
  upper <- summ$conf.int[1, "upper .95"]
  p <- summ$coefficients[1, "Pr(>|z|)"]
  forest_data[[length(forest_data)+1]] <- data.table(cancer = canc, HR = hr, ci_low = lower, ci_high = upper, p = p)
}
forest_dt <- rbindlist(forest_data)

# Overall HR from stratified Cox model (hardcoded from previous run)
overall_hr <- 1.199
overall_ci_low <- 1.147
overall_ci_high <- 1.254
overall_p <- 1.47e-15
forest_dt <- rbind(forest_dt,
                   data.table(cancer = "Overall (stratified)", HR = overall_hr, ci_low = overall_ci_low, ci_high = overall_ci_high, p = overall_p),
                   fill = TRUE)
forest_dt[, cancer := factor(cancer, levels = rev(cancer))]

pC <- ggplot(forest_dt, aes(x = HR, y = cancer)) +
  geom_vline(xintercept = 1, linetype = "dashed", color = "grey50") +
  geom_point(shape = 15, size = 3, color = "#E41A1C") +
  geom_errorbarh(aes(xmin = ci_low, xmax = ci_high), height = 0.2, color = "black") +
  labs(x = "Hazard Ratio (high vs. low hypoxia-TE score)", y = "",
       title = "C  Prognostic impact of hypoxia-TE signature") +
  nature_theme +
  theme(plot.title = element_text(face = "bold", hjust = 0.5))

# ---- 9. Panel D – Pan-cancer Kaplan-Meier curve ----
merged_surv[, group := ifelse(z_score > median(z_score, na.rm = TRUE), "High", "Low")]
fit <- survfit(Surv(OS.time, OS) ~ group, data = merged_surv)
logrank <- survdiff(Surv(OS.time, OS) ~ group, data = merged_surv)
pval_km <- 1 - pchisq(logrank$chisq, 1)
km_plot <- ggsurvplot(fit, data = merged_surv, pval = TRUE,
                      title = paste0("D  Pan-cancer OS (p = ", format.pval(pval_km, digits = 2), ")"),
                      risk.table = FALSE,
                      palette = c("#E41A1C", "#377EB8"),
                      legend = "none",
                      ggtheme = nature_theme)
pD <- km_plot$plot + theme(plot.title = element_text(face = "bold", hjust = 0.5))

# ---- 10. Combine and save ----
# Arrange: top row = A + B, bottom row = C + D
top_row <- plot_grid(pA, pB, ncol = 2, rel_widths = c(1, 0.8))
bottom_row <- plot_grid(pC, pD, ncol = 2, rel_widths = c(1, 1))
final_fig <- plot_grid(top_row, bottom_row, ncol = 1, rel_heights = c(1, 1))

outdir <- "/public/home/maji_gibh/global_hypo_project/TE_results_clean/tcga_analysis/figures"
dir.create(outdir, showWarnings = FALSE, recursive = TRUE)

ggsave(file.path(outdir, "Fig5_TCGA_PanCancer.pdf"), plot = final_fig, width = 16, height = 12, device = "pdf")
ggsave(file.path(outdir, "Fig5_TCGA_PanCancer.svg"), plot = final_fig, width = 16, height = 12, device = "svg")
ggsave(file.path(outdir, "Fig5_TCGA_PanCancer.png"), plot = final_fig, width = 16, height = 12, dpi = 300)

# Also save individual panels for supplementary flexibility
ggsave(file.path(outdir, "PanelA_boxplot.pdf"), pA, width = 10, height = 6)
ggsave(file.path(outdir, "PanelB_forest.pdf"), pB, width = 8, height = 6)
ggsave(file.path(outdir, "PanelC_HR_forest.pdf"), pC, width = 8, height = 6)
ggsave(file.path(outdir, "PanelD_KM.pdf"), pD, width = 6, height = 6)

cat("Combined TCGA figure saved in", outdir, "\n")
