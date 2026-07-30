library(oncoPredict)
library(data.table)
library(gtools)
library(reshape2)
library(ggpubr)
library(TCGAbiolinks)
library(dplyr)
library(tidyverse)
library(GSVA)
library(clusterProfiler)
library(org.Hs.eg.db)
library(corrplot)
library(pheatmap)
library(survival)
library(survminer)
library(ggsci)
library(caret)
library(glmnet)
library(pROC)
library(msigdbr)
library(readxl)
library(AnnotationDbi)

setwd("C:/Users/LOGIN/Desktop/LIHCDRUG/GDSC")
out_dir <- "calcPhenotype_Output"
if (!dir.exists(out_dir)) dir.create(out_dir)


result <- read.csv(file.path(out_dir,"TCGADrugPredictions.csv"), header = T , stringsAsFactors = F, check.names = F)
names(result)[1] <- "submitter_id.samples"


saveRDS(result, file.path(out_dir,"TCGA_Drug_Prediction_Full.rds"))


phe = fread("TCGA-LIHC.clinical.tsv.gz", header = T, sep = '\t', data.table = F)

LIHC.fkpm = fread("TCGA-LIHC.star_fpkm.tsv.gz",header = T, sep = '\t', data.table = F)

LIHC.pro = fread("gencode.v36.annotation.gtf.gene.probemap",header = T, sep = '\t',data.table = F)
LIHC.pro = LIHC.pro[, c(1,2)]
LIHC.fkpm.pro = merge(x = LIHC.pro, y = LIHC.fkpm, by.y = "Ensembl_ID", by.x = "id" )
LIHC.fkpm.pro = distinct(LIHC.fkpm.pro,gene,.keep_all = T)
LIHC.fkpm.pro <- column_to_rownames(LIHC.fkpm.pro, "gene")
LIHC.fkpm.pro = LIHC.fkpm.pro[,-1]


phe_test <- phe[,c("sample", "age_at_index.demographic")]
phe_test$age <- case_when(
  as.numeric(phe_test$age_at_index.demographic) >= 60 ~ '>60',
  as.numeric(phe_test$age_at_index.demographic) >= 35 ~ "35-60",
  TRUE ~ "<35"
)
phe_test$age <- factor(phe_test$age, levels = c('<35','35-60','>60'))
phe_test <- na.omit(phe_test)
names(phe_test)[1]<-"submitter_id.samples"


LIHC_FPKM_drug <- result %>% inner_join(phe_test, by = "submitter_id.samples")

# ======================== ========================
library(tidyverse)
library(GSVA)
library(clusterProfiler)
library(msigdbr)
library(ComplexHeatmap)
library(circlize)
library(readxl)
library(org.Hs.eg.db)
library(AnnotationDbi)


# -----------------------------
tcga_expr_raw <- read.delim(
  "TCGA-LIHC.gene_expression_TPM.tsv",
  check.names = FALSE,
  header = TRUE
)
colnames(tcga_expr_raw)[1] <- "SYMBOL"


tcga_expr_all <- tcga_expr_raw %>%
  drop_na(SYMBOL) %>%
  group_by(SYMBOL) %>%
  summarise(across(where(is.numeric), ~mean(.x, na.rm = TRUE)), .groups = "drop") %>%
  column_to_rownames("SYMBOL")


tcga_drug_raw <- read.csv("TCGADrugPredictions.csv", check.names = FALSE, row.names = 1)

tcga_drug_raw_t <- as.data.frame(t(tcga_drug_raw))
tcga_drug_ic50 <- as.matrix(tcga_drug_raw_t)

# --------------- 
clean_sample <- function(x) str_replace_all(tolower(x), "[^a-z0-9]", "")

expr_sample_ids <- colnames(tcga_expr_all)

drug_sample_ids <- rownames(tcga_drug_ic50)

expr_short <- str_sub(clean_sample(expr_sample_ids), 1, 12)
drug_short <- str_sub(clean_sample(drug_sample_ids), 1, 12)


match_flag <- expr_short %in% drug_short
common_origin_samples <- expr_sample_ids[match_flag]



tcga_expr <- tcga_expr_all[, common_origin_samples, drop = FALSE]

common_short_ids <- str_sub(clean_sample(common_origin_samples), 1, 12)
drug_index <- match(common_short_ids, drug_short)
tcga_drug_ic50 <- tcga_drug_ic50[drug_index, , drop = FALSE]


tcga_drug_names <- colnames(tcga_drug_ic50)



ch_path <- "my_hallmark_FINAL.gmt"


read_cancer_hallmark <- function(file_path) {
  ch_lines <- readLines(file_path)
  ch_lines <- ch_lines[ch_lines != ""]
  pathway_list <- list()
  for (line in ch_lines) {
    parts <- strsplit(line, "\t")[[1]]
    pathway_name <- gsub(" ", "_", parts[1])
    pathway_genes <- parts[-1]
    pathway_genes <- pathway_genes[pathway_genes != ""]
    pathway_list[[pathway_name]] <- pathway_genes
  }
  return(pathway_list)
}

pathway_gene_list <- read_cancer_hallmark(ch_path)


# GSVA
gsva_param <- gsvaParam(
  exprData = as.matrix(tcga_expr),
  geneSets = pathway_gene_list,
  kcdf = "Gaussian"
)
gsva_result <- gsva(param = gsva_param, verbose = FALSE)
tcga_pathway_activity <- as.data.frame(t(gsva_result))


# --------------- FDR----------------

n_path <- ncol(tcga_pathway_activity)
n_drug <- ncol(tcga_drug_ic50)

pathway_drug_corr <- matrix(NA, nrow = n_path, ncol = n_drug,
                            dimnames = list(colnames(tcga_pathway_activity), colnames(tcga_drug_ic50)))
pathway_drug_p <- matrix(NA, nrow = n_path, ncol = n_drug,
                         dimnames = list(colnames(tcga_pathway_activity), colnames(tcga_drug_ic50)))

for (i in 1:n_path) {
  pathway_vec <- as.numeric(tcga_pathway_activity[, i])
  for (j in 1:n_drug) {
    drug_vec <- as.numeric(tcga_drug_ic50[, j])
    valid_pair <- sum(!is.na(pathway_vec) & !is.na(drug_vec))
    if (valid_pair >= 15) {
      corr_res <- cor.test(pathway_vec, drug_vec, method = "pearson", use = "pairwise.complete.obs")
      pathway_drug_corr[i, j] <- corr_res$estimate
      pathway_drug_p[i, j] <- corr_res$p.value
    }
  }
}


pathway_drug_fdr <- matrix(NA, nrow = n_path, ncol = n_drug, dimnames = dimnames(pathway_drug_p))
for (j in seq_len(n_drug)) {
  p_col <- pathway_drug_p[, j]
  valid_p <- which(!is.na(p_col))
  if (length(valid_p) == 0) next
  p_adj <- p.adjust(p_col[valid_p], method = "BH")
  pathway_drug_fdr[valid_p, j] <- p_adj
}


corr_raw_origin <- pathway_drug_corr
p_raw_origin <- pathway_drug_p
fdr_raw_origin <- pathway_drug_fdr

# |R|>0.3 & FDR<0.05
sig_logic <- (abs(corr_raw_origin) > 0.3) & (fdr_raw_origin < 0.05)


sig_markers <- matrix("", nrow = n_path, ncol = n_drug, dimnames = dimnames(corr_raw_origin))
for (i in 1:n_path) {
  for (j in 1:n_drug) {
    r_abs <- abs(corr_raw_origin[i, j])
    fdr_val <- fdr_raw_origin[i, j]
    if (!is.na(r_abs) && !is.na(fdr_val) && r_abs > 0.3) {
      if (fdr_val < 0.0001) sig_markers[i, j] <- "***"
      else if (fdr_val < 0.01) sig_markers[i, j] <- "**"
      else if (fdr_val < 0.05) sig_markers[i, j] <- "*"
    }
  }
}


row_keep <- apply(sig_logic, 1, any, na.rm = TRUE)
col_keep <- apply(sig_logic, 2, any, na.rm = TRUE)

corr_final_plot <- corr_raw_origin[row_keep, col_keep, drop = FALSE]
mark_final <- sig_markers[row_keep, col_keep, drop = FALSE]
corr_final_origin <- corr_raw_origin[row_keep, col_keep, drop = FALSE]
p_final <- p_raw_origin[row_keep, col_keep, drop = FALSE]
fdr_final <- fdr_raw_origin[row_keep, col_keep, drop = FALSE]



drug_mean <- colMeans(corr_final_origin, na.rm = TRUE)
drug_order <- names(sort(drug_mean))
corr_final_plot <- corr_final_plot[, drug_order, drop = FALSE]
mark_final <- mark_final[, drug_order, drop = FALSE]
corr_final_origin <- corr_final_origin[, drug_order, drop = FALSE]
p_final <- p_final[, drug_order, drop = FALSE]
fdr_final <- fdr_final[, drug_order, drop = FALSE]


drug_target_df <- read.delim("drug_targets.txt", sep = "\t", header = TRUE)
drug_target_unique <- distinct(drug_target_df, drug_name, gene_name)
drug_target_count <- drug_target_unique %>%
  group_by(drug_name) %>%
  summarise(Target_Num = n(), .groups = "drop")

heat_drugs <- colnames(corr_final_plot)
target_count_vec <- rep(0, length(heat_drugs))
names(target_count_vec) <- heat_drugs
for (d in heat_drugs) {
  hit <- filter(drug_target_count, drug_name == d)
  if (nrow(hit) > 0) target_count_vec[d] <- hit$Target_Num
}


corr_vals <- na.omit(as.vector(corr_final_plot))
max_r <- round(max(abs(range(corr_vals, na.rm = TRUE))), 2)
col_fun <- colorRamp2(c(-max_r, 0, max_r), c("#2166AC", "white", "#B2182B"))


top_bar_anno <- HeatmapAnnotation(
  TargetCount = anno_barplot(
    x = target_count_vec,
    bar_width = 0.7,
    gp = gpar(fill = "#6699CC", col = "white"),
    axis = TRUE
  ),
  annotation_name_side = "left",
  annotation_name_gp = gpar(fontsize = 11, face = "bold")
)

if (nrow(corr_final_plot) > 0 && ncol(corr_final_plot) > 0) {
  cairo_pdf(
    file.path(out_dir, "09_TCGA_DrugTarget_PathwayCorr_Composite.pdf"),
    width = 42,
    height = 22
  )
  ht <- Heatmap(
    matrix = corr_final_plot,
    name = "Pearson r",
    col = col_fun,
    top_annotation = top_bar_anno,
    top_annotation_height = unit(25, "mm"),
    show_row_names = TRUE,
    show_column_names = TRUE,
    cluster_rows = FALSE,
    cluster_columns = FALSE,
    rect_gp = gpar(col = "gray", lwd = 0.4),
    cell_fun = function(j, i, x, y, width, height, fill) {
      txt <- mark_final[i, j]
      if (!is.na(txt) && txt != "") {
        grid.text(txt, x, y, gp = gpar(fontsize = 14, fontface = "bold", col = "black"))
      }
    },
    column_title = "TCGA Liver Cancer: Hallmark Pathway vs Predicted Drug IC50 Correlation\n|R|>0.3 & FDR<0.05",
    column_title_gp = gpar(fontsize = 11),
    heatmap_legend_param = list(
      at = c(max_r, 0, -max_r),
      labels = c(as.character(max_r), "0", as.character(-max_r)),
      legend_direction = "vertical",
      title_position = "topcenter",
      labels_gp = gpar(fontsize = 10)
    ),
    width = ncol(corr_final_plot) * unit(26, "mm"),
    height = nrow(corr_final_plot) * unit(20, "mm"),
    column_names_rot = 45,
    row_names_gp = gpar(fontsize = 9),
    column_names_gp = gpar(fontsize = 8)
  )
  draw(ht)
  dev.off()

} 


write.csv(corr_final_origin, file.path(out_dir, "05_Filtered_Significant_Subset_Correlation.csv"), row.names = TRUE)
write.csv(p_final, file.path(out_dir, "05_Filtered_Significant_Subset_Pvalue.csv"), row.names = TRUE)
write.csv(fdr_final, file.path(out_dir, "05_Filtered_Significant_Subset_FDR.csv"), row.names = TRUE)
write.csv(mark_final, file.path(out_dir, "05_Filtered_Significant_Subset_Sign_Marker.csv"), row.names = TRUE)

write.csv(corr_raw_origin, file.path(out_dir, "05_All_Original_Full_Correlation.csv"), row.names = TRUE)
write.csv(p_raw_origin, file.path(out_dir, "05_All_Original_Full_Pvalue.csv"), row.names = TRUE)
write.csv(fdr_raw_origin, file.path(out_dir, "05_All_Original_Full_FDR.csv"), row.names = TRUE)