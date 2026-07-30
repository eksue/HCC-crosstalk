# ============================================================================
setwd("C:/Users/LOGIN/Desktop/shujulaiyuan/TCGA consistency")
rm(list = ls())
options(stringsAsFactors = FALSE)

library(tidyr)
library(limma)
library(ggplot2)
library(pheatmap)
library(dplyr)
library(tibble)
library(clusterProfiler)
library(org.Hs.eg.db)
library(ggrepel)
library(stringr)
library(ggpubr)
library(RColorBrewer)
library(survival)
library(survminer)
library(corrplot)
library(reshape2)
library(ConsensusClusterPlus)
library(maftools)
library(aPEAR)
library(cols4all)


out_dir <- "./out"
cache_dir <- "./data_cache"
if (!dir.exists(out_dir)) dir.create(out_dir, recursive = TRUE)
if (!dir.exists(cache_dir)) dir.create(cache_dir, recursive = TRUE)
clust_dir <- file.path(out_dir, "ConsensusCluster")
if (!dir.exists(clust_dir)) dir.create(clust_dir, recursive = TRUE)

# ===================== 0：load LIHC-TCGA =====================
cli_all <- read.table("D:/TCGA_20220305/clinical/pancancer-clinical.txt", header = T, sep = "\t", quote = "")
cli_lihc <- cli_all[cli_all$cancertype == "LIHC", ]

cli_lihc$sampleID <- gsub("-", ".", cli_lihc$sampleID)
cli_filter <- cli_lihc

cli_filter$patient_id <- sub("^(TCGA\\..*\\..*)\\..*$", "\\1", cli_filter$sampleID)
cli_filter$patient_id <- gsub("\\.", "-", cli_filter$patient_id)
valid_patient_ids <- str_trim(unique(cli_filter$patient_id))

# ===================== 1. load gene =====================
gene_90_all <- readLines("./gene_list.txt")
gene_90_all <- str_trim(gene_90_all)
gene_90_all <- gene_90_all[gene_90_all != ""]
gene_90_all <- gene_90_all[-1] 



df <- read.table("C:/Users/LOGIN/Desktop/shujulaiyuan/TCGA/TCGA-LIHC.star_tpm.tsv", sep = "\t", row.names = 1, header = TRUE, check.names = FALSE)
col_patient_id <- sub("^(TCGA-[0-9A-Z]{2}-[0-9A-Z]{4})-.*", "\\1", colnames(df))
col_patient_id <- str_trim(col_patient_id)
df <- df[, col_patient_id %in% valid_patient_ids, drop = FALSE]
if(ncol(df) == 0) stop("❌ ")

# ENSG->GeneSymbol
ensg_ids <- sub("\\..*", "", rownames(df))
symbol_map <- mapIds(org.Hs.eg.db, keys = ensg_ids, keytype = "ENSEMBL", column = "SYMBOL", multiVals = "first")
keep_gene <- !is.na(symbol_map)
df <- df[keep_gene, ]
df$Gene_Symbol <- symbol_map[keep_gene]

exprSet_gene <- df %>%
  group_by(Gene_Symbol) %>%
  summarise(across(everything(), mean, na.rm = TRUE)) %>%
  ungroup() %>%
  column_to_rownames("Gene_Symbol")
exprSet_final <- na.omit(exprSet_gene)


TCGA_gset <- as.data.frame(exprSet_final)

colnames(TCGA_gset) <- gsub("-", ".", colnames(TCGA_gset))

colnames(TCGA_gset) <- substr(colnames(TCGA_gset), 1, 16)

dup_cols <- duplicated(colnames(TCGA_gset))
if (any(dup_cols)) {
  unique_names <- unique(colnames(TCGA_gset))
  TCGA_gset <- sapply(unique_names, function(nm) {
    rowMeans(TCGA_gset[, colnames(TCGA_gset) == nm, drop = FALSE], na.rm = TRUE)
  })
  TCGA_gset <- as.data.frame(TCGA_gset)
}
TCGA_gset[1:4, 1:4]

TCGA_gset <- log2(TCGA_gset + 1)

exp <- TCGA_gset[, substring(colnames(TCGA_gset), 14, 15) < 10]

a <- ncol(exp) * 0.5
exp <- exp[rowSums(exp > 0) > a, ]
dim(exp)
exp[1:4, 1:4]

write.table(exp, file = 'LIHC_tumor_exp.txt', sep = "\t", quote = F, row.names = T)



# ===================== 1. =====================

all_gene_q25 <- apply(exprSet_final, 1, function(x) quantile(x, probs = 0.25, na.rm = TRUE))
in_90 <- rownames(exprSet_final) %in% gene_90_all
q25_pass <- all_gene_q25 > 0

first_filter_genes <- rownames(exprSet_final)[in_90 & q25_pass]


if (length(first_filter_genes) < 5) {
  warning("⚠️ ")
  all_gene_q10 <- apply(exprSet_final, 1, function(x) quantile(x, probs = 0.1, na.rm = TRUE))
  q10_pass <- all_gene_q10 > 0
  first_filter_genes <- rownames(exprSet_final)[in_90 & q10_pass]

  
  if (length(first_filter_genes) < 5) {
    warning("⚠️ ")
    first_filter_genes <- rownames(exprSet_final)[in_90]
    cat("final gene", length(first_filter_genes), "个\n")
  }
}

if (length(first_filter_genes) < 3) {
  stop("❌ ")
}

expr_1 <- exprSet_final[first_filter_genes, , drop = FALSE]
cat("final gene：", length(first_filter_genes), "\n")
writeLines(first_filter_genes, file.path(out_dir, "filtered_25q_genes.txt"))

final_gene_set <- first_filter_genes

sample_type <- substr(colnames(expr_1), 14, 15)
group <- ifelse(sample_type %in% c("01","02","03","04","05","06","07","08","09"), "Tumor", "Normal")
group <- factor(group, levels = c("Normal", "Tumor"))
tumor_samples <- colnames(expr_1)[group == "Tumor"]
exp_90_tumor <- expr_1[final_gene_set, tumor_samples, drop = FALSE]
cat("最终分型使用基因数：", length(final_gene_set), "\n")

# ===================== 5. 【01_filtered_gene_tumor_heatmap.pdf】 =====================
zscore_mat <- t(scale(t(exp_90_tumor)))
zscore_mat[zscore_mat > 3] <- 3
zscore_mat[zscore_mat < -3] <- -3
sample_num <- ncol(zscore_mat)
annotation_col <- data.frame(SampleType = rep("Tumor", sample_num), row.names = colnames(zscore_mat))
pheatmap(
  zscore_mat, scale = "none", color = colorRampPalette(c("blue", "white", "red"))(100),
  cluster_rows = TRUE, cluster_cols = TRUE, show_colnames = FALSE, fontsize_row = 9,
  main = "Filtered Gene Expression (Z-score) TCGA-LIHC Tumor",
  filename = file.path(out_dir, "01_filtered_gene_tumor_heatmap.pdf"), width = 12, height = 8
)

# ===================== 6. 03_filtered_gene_correlation.pdf】 =====================
cor_mat <- cor(t(exp_90_tumor), method = "spearman")

keep_genes <- names(which(apply(abs(cor_mat) > 0.5, 1, sum) > 1))
plot_cor_mat <- cor_mat[keep_genes, keep_genes]

pdf(file.path(out_dir, "03_filtered_gene_correlation.pdf"), width = 10, height = 10)
col_corr <- colorRampPalette(c("#2166AC", "#67A9CF", "#F7F7F7", "#EF8A62", "#B2182B"))(200)
corrplot(
  plot_cor_mat, 
  method = "color", 
  type = "upper", 
  col = col_corr,
  tl.col = "black", 
  tl.cex = 0.7, 
  tl.srt = 45,
  addCoef.col = "black", 
  number.cex = 0.5, 
  diag = FALSE,
  na.label = " ",
  title = paste0("Filtered Gene Spearman Correlation (|r| > 0.5, ", length(keep_genes), " genes)"), 
  mar = c(1,1,3,1)
)
dev.off()


# ===================== 8. consistency =====================
df_clust <- exp_90_tumor
mads <- apply(df_clust, 1, mad)
df_clust <- df_clust[rev(order(mads)), ]
df_clust <- sweep(df_clust, 1, apply(df_clust, 1, median, na.rm = TRUE))
df_clust <- as.matrix(df_clust)
maxK <- 6
results <- ConsensusClusterPlus(df_clust,
                                maxK = maxK, reps = 1000, pItem = 0.8, pFeature = 1,
                                clusterAlg = "pam", distance = "pearson",
                                title = clust_dir, plot = "pdf")
Kvec <- 2:maxK
x1 <- 0.1; x2 <- 0.9
PAC <- rep(NA, length(Kvec))
for (i in Kvec) {
  M <- results[[i]]$consensusMatrix
  Fn <- ecdf(M[lower.tri(M[upper.tri(M)])])
  PAC[i-1] <- Fn(x2) - Fn(x1)
}
optK <- Kvec[which.min(PAC)]
optK <- 2

group_clust <- results[[optK]]$consensusClass
group_df <- data.frame(
  sampleID_orig = names(group_clust),
  Cluster = paste0("C", group_clust)
)
group_df$sampleID <- gsub("\\.", "-", group_df$sampleID_orig)

saveRDS(results, file.path(clust_dir, "consensus_results.rds"))
write.table(group_df, file.path(out_dir, "cluster_assignment.txt"), quote = F, sep = "\t", row.names = F)
print(table(group_df$Cluster))
if(sum(is.na(group_df$Cluster)) > 0){
  warning("！")
}


top20_sig_genes <- final_gene_set
if(length(top20_sig_genes) > 20) top20_sig_genes <- head(top20_sig_genes, 20)


clust_anno <- data.frame(
  sampleID = group_df$sampleID_orig,
  Cluster = group_df$Cluster,
  stringsAsFactors = FALSE
)


clust_anno$sampleID <- gsub("-", ".", clust_anno$sampleID)
rownames(clust_anno) <- clust_anno$sampleID


colnames(exp_90_tumor) <- gsub("-", ".", colnames(exp_90_tumor))


common_samps <- intersect(colnames(exp_90_tumor), rownames(clust_anno))
exp_90_tumor <- exp_90_tumor[, common_samps, drop = FALSE]
clust_anno <- clust_anno[common_samps, ]




get_fdr_star <- function(fdr_val){
  if(is.na(fdr_val)) return("")
  if(fdr_val < 0.001) return("***")
  else if(fdr_val < 0.01) return("**")
  else if(fdr_val < 0.05) return("*")
  else return("ns")
}

# ========== 07_01_Cluster_C1C2_Combined_log2TPM_FDRstar.pdf  ==========
exp_log2 <- log2(exp_90_tumor + 0.01)
gene_mean_log2 <- rowMeans(exp_log2, na.rm = TRUE)

exp_cutoff <- 1
keep_genes <- names(gene_mean_log2)[gene_mean_log2 > exp_cutoff]

cat(">>> gene：", nrow(exp_90_tumor), "\n")
cat(">>> ave log2(TPM+0.01) >", exp_cutoff, "的基因数：", length(keep_genes), "\n")

if (length(keep_genes) < 3) {
  warning("⚠️ ")
} else {
  
  expr_sig_log2 <- exp_log2[keep_genes, ] %>%
    as.data.frame() %>%
    rownames_to_column("Gene") %>%
    pivot_longer(cols = -Gene, names_to = "Sample", values_to = "log2_TPM")
  
  expr_sig_log2$Cluster <- clust_anno[match(expr_sig_log2$Sample, rownames(clust_anno)), "Cluster"]
  expr_sig_log2 <- expr_sig_log2[!is.na(expr_sig_log2$Cluster), ]
  expr_sig_log2$Cluster <- factor(expr_sig_log2$Cluster, levels = c("C1", "C2"))
  
  # ---------- FDR----------
  gene_log_wilcox <- data.frame(
    Gene = character(),
    P_raw = numeric(),
    stringsAsFactors = FALSE
  )
  
  for(g in unique(expr_sig_log2$Gene)){
    sub <- expr_sig_log2[expr_sig_log2$Gene == g, ]
    c1_exp <- sub$log2_TPM[sub$Cluster == "C1"]
    c2_exp <- sub$log2_TPM[sub$Cluster == "C2"]
    
    if(length(c1_exp) < 2 || length(c2_exp) < 2){
      p_raw <- NA
    } else {
      p_raw <- wilcox.test(c1_exp, c2_exp)$p.value
    }
    gene_log_wilcox <- rbind(gene_log_wilcox, data.frame(Gene = g, P_raw = p_raw))
  }
  
  gene_log_wilcox$FDR <- NA
  valid_idx <- !is.na(gene_log_wilcox$P_raw)
  if (any(valid_idx)) {
    gene_log_wilcox$FDR[valid_idx] <- p.adjust(gene_log_wilcox$P_raw[valid_idx], method = "BH")
  }
  gene_log_wilcox$Signif <- sapply(gene_log_wilcox$FDR, get_fdr_star)
  

  sig_genes <- gene_log_wilcox$Gene[gene_log_wilcox$FDR < 0.05 & !is.na(gene_log_wilcox$FDR)]
  cat(">>> FDR gene：", length(sig_genes), "\n")
  
  if (length(sig_genes) < 3) {
    warning("⚠️ ")
  } else {
    
    sig_mean <- gene_mean_log2[sig_genes]
    ordered_genes <- names(sort(sig_mean, decreasing = TRUE))
    
   
    expr_plot <- expr_sig_log2[expr_sig_log2$Gene %in% sig_genes, ]
    expr_plot$Gene <- factor(expr_plot$Gene, levels = ordered_genes)
    
    sig_stats <- gene_log_wilcox[gene_log_wilcox$Gene %in% sig_genes, ]
    sig_stats$Gene <- factor(sig_stats$Gene, levels = ordered_genes)
    sig_stats <- sig_stats[order(sig_stats$Gene), ]
    
    y_max_log <- max(expr_plot$log2_TPM, na.rm = TRUE)
    star_y_log <- y_max_log * 1.05
    
    p_clust_comb <- ggplot(expr_plot, aes(x = Gene, y = log2_TPM, fill = Cluster)) +
      geom_violin(
        scale = "width", 
        width = 0.7, 
        alpha = 0.6, 
        position = position_dodge(0.9),
        trim = TRUE,
        adjust = 0.6
      ) +
      geom_boxplot(
        width = 0.12, 
        outlier.size = 0.2, 
        outlier.alpha = 0.2, 
        position = position_dodge(0.9)
      ) +
      scale_fill_manual(values = c(C1 = "#3498db", C2 = "#e74c3c")) +
      geom_text(
        data = sig_stats, 
        aes(x = Gene, label = Signif, y = star_y_log), 
        inherit.aes = FALSE, 
        size = 3.2
      ) +
      labs(
        x = "", 
        y = "log2(TPM + 0.01)", 
        title = paste0("Significant Genes (mean log2TPM > ", exp_cutoff, ", FDR < 0.05): C1 vs C2"),
        caption = "Note: Wilcoxon rank-sum test, FDR adjusted; * FDR<0.05, ** FDR<0.01, *** FDR<0.001"
      ) +
      theme_bw() +
      theme(
        axis.text.x = element_text(angle = 90, hjust = 1, size = 8),
        legend.position = "top", 
        plot.title = element_text(hjust = 0.5, size = 14),
        plot.margin = margin(t=10, r=10, b=30, l=14), 
        plot.caption = element_text(hjust = 0.5, size = 9)
      ) +
      coord_cartesian(ylim = c(-1.5, star_y_log * 1.05))
    
    ggsave(
      file.path(out_dir, "07_01_Cluster_C1C2_Combined_log2TPM_FDRstar.pdf"), 
      p_clust_comb, width = 18, height = 7, dpi = 300
    )
    
    write.table(sig_stats, file.path(out_dir, "significant_genes_FDR_sorted.txt"), 
                sep = "\t", quote = FALSE, row.names = FALSE)
    
  }
}

# ========== 07_02_Cluster_C1C2_SigGene_Heatmap.pdf  ==========

colnames(exp_90_tumor) <- gsub("-", ".", colnames(exp_90_tumor))
subtype_group <- factor(clust_anno$Cluster, levels = c("C1", "C2"))
names(subtype_group) <- rownames(clust_anno)

design_sub <- model.matrix(~ 0 + subtype_group)
colnames(design_sub) <- c("C1", "C2")
rownames(design_sub) <- rownames(clust_anno)

exp_for_deg <- exp_90_tumor[, rownames(design_sub), drop = FALSE]

contrast_sub <- makeContrasts(C2 - C1, levels = design_sub)
fit_sub <- lmFit(exp_for_deg, design_sub)
fit_sub <- contrasts.fit(fit_sub, contrast_sub)
fit_sub <- eBayes(fit_sub)

deg_res <- topTable(fit_sub, number = Inf, adjust = "fdr") %>% 
  rownames_to_column("Gene")

colnames(deg_res)[colnames(deg_res) == "adj.P.Val"] <- "FDR"

sig_gene_all <- deg_res %>% filter(FDR < 0.05)

top_n <- min(50, nrow(sig_gene_all))
sig_gene_top <- sig_gene_all %>% arrange(FDR) %>% slice_head(n = top_n)

gene_up_C2 <- sig_gene_top %>% filter(logFC > 0) %>% arrange(desc(logFC)) %>% pull(Gene)
gene_up_C1 <- sig_gene_top %>% filter(logFC < 0) %>% arrange(logFC) %>% pull(Gene)
fixed_gene_order <- c(gene_up_C2, gene_up_C1)

# Z-score
zscore_clust <- t(scale(t(exp_for_deg[fixed_gene_order, ])))

z_limit <- 3
zscore_clust[zscore_clust > z_limit] <- z_limit
zscore_clust[zscore_clust < -z_limit] <- -z_limit
zscore_clust[is.na(zscore_clust)] <- 0

c1_samp <- rownames(clust_anno)[clust_anno$Cluster == "C1"]
c2_samp <- rownames(clust_anno)[clust_anno$Cluster == "C2"]

c1_samp <- intersect(c1_samp, colnames(zscore_clust))
c2_samp <- intersect(c2_samp, colnames(zscore_clust))


c1_mean_z <- colMeans(zscore_clust[gene_up_C1, c1_samp, drop = FALSE])
c1_samp <- names(sort(c1_mean_z, decreasing = TRUE))

c2_mean_z <- colMeans(zscore_clust[gene_up_C2, c2_samp, drop = FALSE])
c2_samp <- names(sort(c2_mean_z, decreasing = TRUE))

samp_order <- c(c1_samp, c2_samp)
zscore_clust <- zscore_clust[, samp_order, drop = FALSE]


anno_col <- data.frame(
  Subtype = clust_anno[samp_order, "Cluster"],
  row.names = samp_order
)
ann_color <- list(Subtype = c(C1 = "#3498db", C2 = "#e74c3c"))

pdf(file.path(out_dir, "07_02_Cluster_C1C2_SigGene_Heatmap.pdf"), width = 13, height = 9)
pheatmap(
  mat = zscore_clust, 
  scale = "none", 
  color = colorRampPalette(c("#0000cc", "#6699ff", "white", "#ff7777", "#cc0000"))(200),
  cluster_rows = FALSE, 
  cluster_cols = FALSE, 
  annotation_col = anno_col, 
  annotation_colors = ann_color,
  gaps_col = length(c1_samp),
  show_colnames = FALSE, 
  fontsize_row = 7.5, 
  treeheight_col = 0, 
  treeheight_row = 0,
  main = "Differential Genes Z-score Heatmap (C1 vs C2 Subtype, FDR < 0.05)",
  border_color = NA
)
dev.off()

write.csv(deg_res, file.path(out_dir, "C1_C2_Subtype_Differential_Gene.csv"), row.names = FALSE)

# ========== 07_03_Cluster_Total_ViolinBox_log2TPM_FDRstar.pdf ==========
df_clust_total <- pivot_longer(exp_90_tumor, cols = everything(), names_to = "Sample", values_to = "Expression")
df_clust_total$Cluster <- clust_anno[match(df_clust_total$Sample, rownames(clust_anno)), "Cluster"]
df_clust_total$Cluster <- factor(df_clust_total$Cluster, levels = c("C1", "C2"))
df_clust_total$log2_TPM <- log2(df_clust_total$Expression + 0.01)

c1_all <- df_clust_total$log2_TPM[df_clust_total$Cluster == "C1"]
c2_all <- df_clust_total$log2_TPM[df_clust_total$Cluster == "C2"]
p_raw_total <- wilcox.test(c1_all, c2_all)$p.value

fdr_total <- p.adjust(p_raw_total, method = "BH")
star_total <- get_fdr_star(fdr_total)

y_max_total <- max(df_clust_total$log2_TPM, na.rm = T)
star_y_total <- y_max_total * 1.05

p_clust_total <- ggplot(df_clust_total, aes(x = Cluster, y = log2_TPM, fill = Cluster)) +
  geom_violin(scale = "width", width = 0.7, alpha = 0.6, position = position_dodge(0.9)) +
  geom_boxplot(width = 0.12, outlier.size = 0.5, outlier.alpha = 0.3, position = position_dodge(0.9)) +
  scale_fill_manual(values = c(C1 = "#3498db", C2 = "#e74c3c")) +
  geom_text(aes(x = 1.5, y = star_y_total, label = star_total), inherit.aes = F, size = 5) +
  labs(x = "Subtype Cluster", y = "log2(TPM + 0.01)",
       title = "All Filtered Genes: Overall Expression Distribution C1 vs C2",
       caption = "Note: Wilcoxon rank-sum test, FDR adjusted; * FDR<0.05, ** FDR<0.01, *** FDR<0.001") +
  theme_bw(base_size = 12) + theme(legend.position = "none", plot.caption = element_text(hjust = 0.5, size = 10))
ggsave(file.path(out_dir, "07_03_Cluster_Total_ViolinBox_log2TPM_FDRstar.pdf"), p_clust_total, width = 6, height = 8, dpi=300)



# ===================== 9. 【04_survival_curve_final.pdf】 =====================
cli_surv <- cli_filter[, c("sampleID", "vital_status", "time")]
colnames(cli_surv) <- c("sampleID", "status", "time")


group_df$patient_id <- substr(group_df$sampleID_orig, 1, 12)
group_df$patient_id <- gsub("\\.", "-", group_df$patient_id)  

cli_surv$patient_id <- substr(cli_surv$sampleID, 1, 12)
cli_surv$patient_id <- gsub("\\.", "-", cli_surv$patient_id)  


target_patients <- unique(group_df$patient_id)
cli_surv_filter <- cli_surv[cli_surv$patient_id %in% target_patients, ]

cli_merged <- merge(
  group_df[, c("patient_id", "Cluster")],
  cli_surv_filter[, c("patient_id", "status", "time")],
  by = "patient_id"
)

# 去重+去空
cli_merged <- unique(na.omit(cli_merged))

# -------------------
if (is.character(cli_merged$status) || is.factor(cli_merged$status)) {
  cli_merged$status <- ifelse(tolower(cli_merged$status) %in% c("dead", "1", "deceased"), 1, 0)
}
cli_merged$time <- as.numeric(cli_merged$time)


if (nrow(cli_merged) < 10) {
  warning("⚠️ ")
} else {
  
  fit <- survfit(Surv(time, status) ~ Cluster, data = cli_merged)
  cutoff_day <- 4000
  
  pdf(file.path(out_dir, "04_survival_curve_final.pdf"), width = 8, height = 8)
  p_surv <- ggsurvplot(
    fit, 
    pval = TRUE, 
    conf.int = TRUE, 
    palette = c("#3498db", "#e74c3c"),  
    surv.median.line = "hv",
    risk.table = TRUE, 
    risk.table.y.text.col = TRUE,       
    risk.table.fontsize = 3,
    ggtheme = theme_bw(), 
    xlim = c(0, cutoff_day), 
    break.x.by = 1000,
    legend = "top",
    legend.title = "Subtype",
    legend.labs = c("C1", "C2")        
  )
  print(p_surv)
  dev.off()
  
  surv_p <- surv_pvalue(fit)
  write.table(surv_p, file.path(out_dir, "survival_pvalue_final.txt"), 
              quote = FALSE, sep = "\t", row.names = FALSE)
}

# ===================== 10 Oncoplot=====================
maf <- read.maf("D:/TCGA_20220305/TCGA/mutation/LIHC.txt")
genes_mut <- intersect(final_gene_set, getGeneSummary(maf)$Hugo_Symbol)
pdf(file.path(out_dir, "05_all_oncoplot.pdf"), width = 12, height = 8)
oncoplot(maf, top = 30, fontSize = 0.7)
dev.off()
pdf(file.path(out_dir, "06_filtered_gene_oncoplot.pdf"), width = 12, height = 6)
oncoplot(maf, genes = genes_mut, fontSize = 0.7)
dev.off()

# ===================== 11 CNV =====================
cnv_raw <- read.table("D:/TCGA_20220305/TCGA/cnv/LIHC.txt", header = T, sep = "\t", check.names = F)
rownames(cnv_raw) <- cnv_raw$`Gene Symbol`
cnv_raw$`Gene Symbol` <- NULL

cnv_90 <- cnv_raw[intersect(final_gene_set, rownames(cnv_raw)), , drop = FALSE]

cnv_freq <- data.frame(
  Gene = rownames(cnv_90),
  Amp = rowSums(cnv_90 > 0.2, na.rm = TRUE),
  Del = rowSums(cnv_90 < -0.2, na.rm = TRUE),
  Total = rowSums(!is.na(cnv_90))
)

cnv_freq$Amp_pct <- cnv_freq$Amp / cnv_freq$Total * 100
cnv_freq$Del_pct <- cnv_freq$Del / cnv_freq$Total * 100
cnv_freq <- cnv_freq[order(cnv_freq$Amp_pct + cnv_freq$Del_pct, decreasing = TRUE), ]

cnv_plot <- head(cnv_freq, 30)

cnv_melt <- cnv_plot %>%
  dplyr::select(Gene, Total, Amp_pct, Del_pct) %>%
  pivot_longer(cols = c(Amp_pct, Del_pct), names_to = "variable", values_to = "value")

# 08_CNV_frequency.pdf
p_cnv <- ggplot(cnv_melt, aes(x = reorder(Gene, value), y = value, fill = variable)) +
  geom_bar(stat = "identity", width = 0.7) +
  scale_fill_manual(values = c("Amp_pct"="#E41A1C", "Del_pct"="#377EB8"), labels = c("Amplification","Deletion")) +
  coord_flip() + labs(x = "Gene", y = "Frequency (%)", fill = "CNV Type") + theme_bw()
ggsave(file.path(out_dir, "08_CNV_frequency.pdf"), p_cnv, width = 10, height = 7)

# 08_CNV_dodge_bar.pdf
p_dodge <- ggplot(cnv_melt, aes(x = reorder(Gene, value), y = value, fill = variable)) +
  geom_bar(stat = "identity", width = 0.7, position = position_dodge(0.8)) +
  scale_fill_manual(values = c("Amp_pct"="#E41A1C", "Del_pct"="#377EB8"), labels = c("Amplification","Deletion")) +
  coord_flip() + labs(x = "Gene", y = "Frequency (%)", fill = "CNV Type") + theme_bw()
ggsave(file.path(out_dir, "08_CNV_dodge_bar.pdf"), p_dodge, width = 11, height = 7)

# 08_CNV_global_pie.pdf
total_amp <- sum(cnv_freq$Amp)
total_del <- sum(cnv_freq$Del)
pie_df <- data.frame(Type = c("Amplification","Deletion"), Count = c(total_amp, total_del))
p_pie <- ggplot(pie_df, aes(x="", y=Count, fill=Type)) +
  geom_col() + coord_polar("y", start=0) +
  scale_fill_manual(values = c("Amplification"="#E41A1C","Deletion"="#377EB8")) +
  labs(x="",y="") + theme_void() +
  geom_text(aes(label = paste0(round(Count/sum(Count)*100,1),"%")), position = position_stack(vjust = 0.5), size=5)
ggsave(file.path(out_dir, "08_CNV_global_pie.pdf"), p_pie, width = 6, height = 6)

# 08_CNV_bubble.pdf
cnv_bubble <- head(cnv_freq,30)
p_bubble <- ggplot(cnv_bubble, aes(x = Amp_pct, y = Del_pct)) +
  geom_point(aes(size = Amp+Del), color = "#222222", alpha=0.7) +
  geom_text(aes(label = Gene), size=3, check_overlap = TRUE) +
  labs(x = "Amplification (%)", y = "Deletion (%)", size = "Total CNV Events") + theme_bw()
ggsave(file.path(out_dir, "08_CNV_bubble.pdf"), p_bubble, width = 9, height = 7)

# 08_CNV_bidirectional_bar.pdf
cnv_bidir <- cnv_plot
cnv_bidir$Del_pct <- -cnv_bidir$Del_pct

cnv_bidir_melt <- cnv_bidir %>%
  dplyr::select(Gene, Total, Amp_pct, Del_pct) %>%
  pivot_longer(cols = c(Amp_pct, Del_pct), names_to = "variable", values_to = "value")

p_bidir <- ggplot(cnv_bidir_melt, aes(x = reorder(Gene, value), y = value, fill = variable)) +
  geom_bar(stat="identity", width=0.7) +
  scale_fill_manual(values = c("Amp_pct"="#E41A1C", "Del_pct"="#377EB8"), labels = c("Amplification","Deletion")) +
  coord_flip() + geom_hline(yintercept = 0, linewidth=0.3, color="black") +
  labs(x="Gene", y="CNV Frequency (%)", fill="Type") + theme_bw()
ggsave(file.path(out_dir, "08_CNV_bidirectional_bar.pdf"), p_bidir, width = 10, height = 7)

write.table(cnv_freq, file.path(out_dir, "CNV_frequency.txt"), quote = F, sep = "\t", row.names = F)



# ===================== =====================
cnv_col_ids <- colnames(cnv_90)
cnv_patient_ids <- substr(gsub("-", ".", cnv_col_ids), 1, 12)
names(cnv_patient_ids) <- cnv_col_ids


clust_patient_ids <- substr(rownames(clust_anno), 1, 12)
names(clust_patient_ids) <- rownames(clust_anno)


common_patients <- intersect(cnv_patient_ids, clust_patient_ids)


cnv_match_idx <- match(common_patients, cnv_patient_ids)
clust_match_idx <- match(common_patients, clust_patient_ids)

cnv_90_match <- cnv_90[, cnv_match_idx, drop = FALSE]
colnames(cnv_90_match) <- common_patients  

clust_patient_df <- data.frame(
  patient = clust_patient_ids,
  Cluster = clust_anno$Cluster,
  stringsAsFactors = FALSE
)
clust_patient_df <- clust_patient_df[!duplicated(clust_patient_df$patient), ]

c1_patients <- clust_patient_df$patient[clust_patient_df$Cluster == "C1"]
c2_patients <- clust_patient_df$patient[clust_patient_df$Cluster == "C2"]
c1_patients <- intersect(c1_patients, colnames(cnv_90_match))
c2_patients <- intersect(c2_patients, colnames(cnv_90_match))

cnv_c1 <- cnv_90_match[, c1_patients, drop = FALSE]
cnv_c2 <- cnv_90_match[, c2_patients, drop = FALSE]


calc_cnv_freq <- function(mat){
  res <- data.frame(
    Gene = rownames(mat),
    Amp = rowSums(mat > 0.2, na.rm = TRUE),
    Del = rowSums(mat < -0.2, na.rm = TRUE),
    Total = rowSums(!is.na(mat))
  )
  res$Amp_pct <- res$Amp / res$Total * 100
  res$Del_pct <- res$Del / res$Total * 100
  return(res)
}

freq_c1 <- calc_cnv_freq(cnv_c1)
freq_c2 <- calc_cnv_freq(cnv_c2)

freq_subtype <- merge(
  freq_c1[, c("Gene", "Amp_pct", "Del_pct", "Total")], 
  freq_c2[, c("Gene", "Amp_pct", "Del_pct", "Total")],
  by = "Gene", suffixes = c("_C1", "_C2")
)

cnv_diff_res <- data.frame(Gene = character(), Amp_P = numeric(), Del_P = numeric(), stringsAsFactors = FALSE)
for(g in freq_subtype$Gene){
  amp_c1 <- freq_subtype$Amp_pct_C1[freq_subtype$Gene==g]/100 * freq_subtype$Total_C1[freq_subtype$Gene==g]
  no_amp_c1 <- freq_subtype$Total_C1[freq_subtype$Gene==g] - amp_c1
  amp_c2 <- freq_subtype$Amp_pct_C2[freq_subtype$Gene==g]/100 * freq_subtype$Total_C2[freq_subtype$Gene==g]
  no_amp_c2 <- freq_subtype$Total_C2[freq_subtype$Gene==g] - amp_c2
  p_amp <- chisq.test(matrix(c(amp_c1, no_amp_c1, amp_c2, no_amp_c2), 2, 2))$p.value
  
  del_c1 <- freq_subtype$Del_pct_C1[freq_subtype$Gene==g]/100 * freq_subtype$Total_C1[freq_subtype$Gene==g]
  no_del_c1 <- freq_subtype$Total_C1[freq_subtype$Gene==g] - del_c1
  del_c2 <- freq_subtype$Del_pct_C2[freq_subtype$Gene==g]/100 * freq_subtype$Total_C2[freq_subtype$Gene==g]
  no_del_c2 <- freq_subtype$Total_C2[freq_subtype$Gene==g] - del_c2
  p_del <- chisq.test(matrix(c(del_c1, no_del_c1, del_c2, no_del_c2), 2, 2))$p.value
  
  cnv_diff_res <- rbind(cnv_diff_res, data.frame(Gene = g, Amp_P = p_amp, Del_P = p_del))
}
cnv_diff_res$Amp_FDR <- p.adjust(cnv_diff_res$Amp_P, method = "BH")
cnv_diff_res$Del_FDR <- p.adjust(cnv_diff_res$Del_P, method = "BH")

freq_subtype <- merge(freq_subtype, cnv_diff_res, by = "Gene")
write.csv(freq_subtype, file.path(out_dir, "C1C2_Subtype_CNV_Frequency_Diff_FDR.csv"), row.names = FALSE)

freq_subtype$min_FDR <- pmin(freq_subtype$Amp_FDR, freq_subtype$Del_FDR)
top_cnv_genes <- freq_subtype %>% arrange(min_FDR) %>% slice_head(n = 25) %>% pull(Gene)

plot_bidir <- freq_subtype %>% filter(Gene %in% top_cnv_genes)
bidir_long <- plot_bidir %>%
  dplyr::select(Gene, Amp_pct_C1, Del_pct_C1, Amp_pct_C2, Del_pct_C2) %>%
  pivot_longer(cols = -Gene, names_to = c("CNV_Type", "Subtype"), names_sep = "_pct_", values_to = "value") %>%
  mutate(value = ifelse(CNV_Type == "Del", -value, value))

p_cnv_bidir_sub <- ggplot(bidir_long, aes(x = reorder(Gene, value), y = value, fill = CNV_Type)) +
  geom_bar(stat = "identity", width = 0.7) +
  facet_wrap(~Subtype, nrow = 1, labeller = labeller(Subtype = c("C1"="C1 Subtype", "C2"="C2 Subtype"))) +
  scale_fill_manual(
    values = c("Amp"="#E41A1C", "Del"="#377EB8"), 
    labels = c("Amplification","Deletion")
  ) +
  coord_flip() +
  geom_hline(yintercept = 0, linewidth = 0.3, color = "black") +
  labs(x = "Gene", y = "CNV Frequency (%)", fill = "CNV Type",
       title = "CNV Frequency Comparison: C1 vs C2 Subtype") +
  theme_bw() +
  theme(
    legend.position = "top",
    plot.title = element_text(hjust = 0.5, size = 12),
    strip.background = element_rect(fill = "grey90")
  )
ggsave(file.path(out_dir, "08_06_Subtype_CNV_Bidirectional.pdf"), 
       p_cnv_bidir_sub, width = 13, height = 9, dpi = 300)

group_long <- freq_subtype %>%
  filter(Gene %in% top_cnv_genes) %>%
  dplyr::select(Gene, Amp_pct_C1, Del_pct_C1, Amp_pct_C2, Del_pct_C2) %>%
  pivot_longer(cols = -Gene, names_to = c("CNV_Type", "Subtype"), names_sep = "_pct_", values_to = "Frequency")

p_cnv_group <- ggplot(group_long, aes(x = reorder(Gene, Frequency), y = Frequency, fill = CNV_Type)) +
  geom_bar(stat = "identity", width = 0.7, position = "stack") +
  facet_wrap(~Subtype, nrow = 2, scales = "free_y") +
  scale_fill_manual(
    values = c("Amp"="#E41A1C", "Del"="#377EB8"), 
    labels = c("Amplification","Deletion")
  ) +
  coord_flip() +
  labs(x = "Gene", y = "CNV Frequency (%)", fill = "CNV Type") +
  theme_bw() +
  theme(legend.position = "top", strip.background = element_rect(fill = "grey90"))
ggsave(file.path(out_dir, "08_07_Subtype_CNV_Group_Stack.pdf"), 
       p_cnv_group, width = 11, height = 10, dpi = 300)




# ===================== 12. Tumor vs Normal 差异全套图【09 / 10 完整规范版】 =====================
design_tn <- model.matrix(~ 0 + group)
colnames(design_tn) <- levels(group)
contrast_tn <- makeContrasts(Tumor - Normal, levels = design_tn)

fit_tn <- lmFit(expr_1, design_tn)
fit_tn <- contrasts.fit(fit_tn, contrast_tn)
fit_tn <- eBayes(fit_tn, trend = TRUE)

deg_all_tn <- topTable(fit_tn, number = Inf, adjust = "fdr") %>% 
  rownames_to_column("Gene_Symbol")

deg_all_tn <- deg_all_tn %>% mutate(
  change = case_when(
    adj.P.Val < 0.05 & logFC >= 1 ~ "Up",
    adj.P.Val < 0.05 & logFC <= -1 ~ "Down",
    TRUE ~ "Stable"
  )
)

deg_significant_tn <- deg_all_tn %>% filter(adj.P.Val < 0.05, abs(logFC) >= 1)

## ========== 09_filtered_gene_volcano.pdf  ==========
volcano_plot <- ggplot(deg_all_tn, aes(x = logFC, y = -log10(adj.P.Val), color = change)) +
  geom_point(alpha = 0.6, size = 1.5) +
  scale_color_manual(values = c("Up" = "red","Down" = "blue","Stable" = "gray")) +
  geom_vline(xintercept = c(-1,1), linetype = "dashed", linewidth = 0.4) +
  geom_hline(yintercept = -log10(0.05), linetype = "dashed", linewidth = 0.4) +
  geom_text_repel(
    data = deg_significant_tn %>% slice_min(adj.P.Val, n = 30),
    aes(label = Gene_Symbol), size = 2.5, max.overlaps = 25
  ) +
  labs(
    title = "Filtered Gene Volcano Plot (Tumor vs Normal)",
    x = "log2(Fold Change)",
    y = "-log10(Adjusted P-value)"
  ) +
  theme_bw() +
  theme(plot.title = element_text(hjust = 0.5))

ggsave(
  filename = file.path(out_dir, "09_filtered_gene_volcano.pdf"),
  plot = volcano_plot,
  width = 10,
  height = 8,
  dpi = 300
)


## ========== 10_filtered_gene_DEG_heatmap.pdf TopDEG==========
if (nrow(deg_significant_tn) >= 10) {
  top50_deg <- deg_significant_tn %>% 
    arrange(desc(abs(logFC))) %>% 
    slice_head(n = 50)
  
  heat_gene_mat <- expr_1[top50_deg$Gene_Symbol, ]
  heat_z <- t(scale(t(heat_gene_mat)))
  heat_z[heat_z > 3] <- 3
  heat_z[heat_z < -3] <- -3
  heat_z[is.na(heat_z)] <- 0
  
  sample_info <- data.frame(Sample = colnames(expr_1), Group = group)
  rownames(sample_info) <- sample_info$Sample
  norm_samp <- sample_info$Sample[sample_info$Group == "Normal"]
  tum_samp <- sample_info$Sample[sample_info$Group == "Tumor"]
  
  if (length(norm_samp) >= 2) {
    norm_ord <- hclust(dist(t(heat_z[, norm_samp, drop = FALSE])))$order
    norm_samp <- norm_samp[norm_ord]
  }
  if (length(tum_samp) >= 2) {
    tum_ord <- hclust(dist(t(heat_z[, tum_samp, drop = FALSE])))$order
    tum_samp <- tum_samp[tum_ord]
  }
  
  final_col_order <- c(norm_samp, tum_samp)
  heat_z <- heat_z[, final_col_order, drop = FALSE]
  
  anno_col_df <- data.frame(
    Group = sample_info[final_col_order, "Group"],
    row.names = final_col_order
  )
  anno_color_list <- list(Group = c(Normal = "#4DBBD5", Tumor = "#E64B35"))
  
  pdf(file.path(out_dir, "10_filtered_gene_DEG_heatmap.pdf"), width = 14, height = 10)
  pheatmap(
    mat = heat_z,
    scale = "none",
    color = colorRampPalette(c("blue", "white", "red"))(100),
    cluster_rows = TRUE,
    cluster_cols = FALSE,
    annotation_col = anno_col_df,
    annotation_colors = anno_color_list,
    show_colnames = FALSE,
    show_rownames = TRUE,
    fontsize_row = 8,
    treeheight_col = 12,
    main = "Top Differentially Expressed Genes (Normal vs Tumor)"
  )
  dev.off()

} else {
  warning("⚠️ ")
}


write.csv(deg_all_tn, file.path(out_dir, "Tumor_Normal_ALL_DEG.csv"), row.names = FALSE)

#===================== GO/KEGG =====================
if(nrow(deg_significant_tn) > 5){
  go <- enrichGO(
    gene = deg_significant_tn$Gene_Symbol, 
    OrgDb = org.Hs.eg.db, 
    keyType = "SYMBOL", 
    ont = "BP", 
    pAdjustMethod = "fdr", 
    qvalueCutoff = 0.05
  )
  if(!is.null(go) && nrow(go@result) > 0){
    go_df <- as.data.frame(go) %>% arrange(pvalue) %>% slice_head(n = 15)
    write.csv(go_df, file.path(out_dir, "filtered_gene_GO.csv"), row.names = F)
    
    go_lollipop <- ggplot(go_df, aes(x = Count, y = reorder(Description, Count))) +
      geom_segment(aes(xend = 0, yend = Description), color = "#4682B4", linewidth = 0.8) +
      geom_point(aes(color = p.adjust), size = 4, alpha = 0.9) +
      scale_color_gradient(low = "red", high = "blue") +
      labs(title = "Filtered Gene GO-BP", x = "Gene Count", y = "Term") + 
      theme_bw()
    ggsave(file.path(out_dir, "11_filtered_gene_GO.pdf"), go_lollipop, width = 12, height = 8)
    
    go_res <- go@result %>% filter(p.adjust < 0.05) %>% arrange(p.adjust) %>% head(30)
    if(nrow(go_res) >= 3){
      go_res$Description <- str_trunc(go_res$Description, width = 35)
      set.seed(123)
      p_go_net <- enrichmentNetwork(
        go_res, colorBy = "p.adjust", colorType = c("pval"), nodeSize = "Count", fontSize = 4,
        drawEllipses = FALSE, verbose = FALSE, mclInflation = 1.8, minClusterSize = 2,
        cartesian = TRUE
      ) + scale_color_continuous_c4a_seq('yl_gn_bu', reverse = TRUE)
      ggsave(file.path(out_dir, "11_aPEAR_GO_Network.pdf"), p_go_net, width = 10, height = 8, dpi = 300)
      
      set.seed(123)
      p_go_ellipse <- enrichmentNetwork(
        go_res, colorBy = "p.adjust", colorType = c("pval"), nodeSize = "Count", fontSize = 4,
        drawEllipses = TRUE, verbose = FALSE, mclInflation = 1.8, minClusterSize = 2,
        cartesian = TRUE
      ) + scale_color_continuous_c4a_seq('yl_gn_bu', reverse = TRUE)
      ggsave(file.path(out_dir, "11_aPEAR_GO_Network_Ellipse.pdf"), p_go_ellipse, width = 10, height = 8, dpi = 300)
    }
  }
  
  # KEGG
  entrez <- mapIds(org.Hs.eg.db, deg_significant_tn$Gene_Symbol, "ENTREZID", "SYMBOL")
  entrez <- entrez[!is.na(entrez)]
  if(length(entrez) > 0){
    kegg <- enrichKEGG(gene = entrez, organism = "hsa", pvalueCutoff = 0.05)
    if(!is.null(kegg) && nrow(kegg@result) > 0){
      kegg_df <- as.data.frame(kegg) %>% arrange(pvalue) %>% slice_head(n = 15)
      write.csv(kegg_df, file.path(out_dir, "filtered_gene_KEGG.csv"), row.names = F)
      
      kegg_lollipop <- ggplot(kegg_df, aes(x = Count, y = reorder(Description, Count))) +
        geom_segment(aes(xend = 0, yend = Description), color = "#4682B4", linewidth = 0.8) +
        geom_point(aes(color = p.adjust), size = 4, alpha = 0.9) +
        scale_color_gradient(low = "red", high = "blue") +
        labs(title = "Filtered Gene KEGG", x = "Gene Count", y = "Pathway") + 
        theme_bw()
      ggsave(file.path(out_dir, "12_filtered_gene_KEGG.pdf"), kegg_lollipop, width = 12, height = 8)
    
      kegg_res <- kegg@result %>% filter(p.adjust < 0.05) %>% arrange(p.adjust) %>% head(30)
      if(nrow(kegg_res) >= 3){
        kegg_res$Description <- str_trunc(kegg_res$Description, width = 35)
        set.seed(123)
        p_kegg_net <- enrichmentNetwork(
          kegg_res, colorBy = "p.adjust", colorType = c("pval"), nodeSize = "Count", fontSize = 4,
          drawEllipses = FALSE, verbose = FALSE, mclInflation = 1.8, minClusterSize = 2,
          cartesian = TRUE
        ) + scale_color_continuous_c4a_seq('yl_gn_bu', reverse = TRUE)
        ggsave(file.path(out_dir, "12_aPEAR_KEGG_Network.pdf"), p_kegg_net, width = 10, height = 8, dpi = 300)
        
        set.seed(123)
        p_kegg_ellipse <- enrichmentNetwork(
          kegg_res, colorBy = "p.adjust", colorType = c("pval"), nodeSize = "Count", fontSize = 4,
          drawEllipses = TRUE, verbose = FALSE, mclInflation = 1.8, minClusterSize = 2,
          cartesian = TRUE
        ) + scale_color_continuous_c4a_seq('yl_gn_bu', reverse = TRUE)
        ggsave(file.path(out_dir, "12_aPEAR_KEGG_Network_Ellipse.pdf"), p_kegg_ellipse, width = 10, height = 8, dpi = 300)
      }
    }
  }
}


# =========================================
library(GSVA)
library(corrplot)
library(msigdbr)
library(dplyr)
library(tidyr)
library(tibble)
LIHC_tumor_exp <- read.table("LIHC_tumor_exp.txt", header = T, row.names = 1, sep = "\t", check.names = F)
all_input_genes <- c(
  "APC","AXIN1","CTNNB1","SETD2","TFAP4","ZMIZ2","GPC3","CCN2","SOX4","ADGRG1",
  "AKT2","E2F1","STK11","YTHDF1","METTL3","RFX6","EGFR","CDKN2A","TP53","MDM2",
  "KLF6","RBM38","SPTBN1","SOCS3","STAT3","GNAS","PLK1","TERT","CCNE1","ARID1A",
  "ARID2","FOXC1","ATF3","CYP3A5","SPRY2","FBP1","NFE2L2","ACVR2A","PKM","TOP2A",
  "VPS72","MYC","WWTR1","PIK3CA","PTEN","FBXL6","RB1","BRCA1","CBX1","ZEB1",
  "AXL","ROS1","ALDH1L2","REL","BCL2","CASP3","FAS","SMO","ADAR","RNF187",
  "NOTCH1","DKK1","SFRP1","TLR4","CD9","CD81","EZH2","FGFR4","NFKB1","SHMT1",
  "MMP9","CXCL12","GATA4","NBR1","EGR1","HDAC2","CDC20","ABL1","CCND1","FOXM1",
  "CX3CR1","AFP","CDK1","BIRC5","E2F8","PTTG1","CENPE","MYBL2","CENPA","ANKFN1"
)


exp_sub <- LIHC_tumor_exp[all_input_genes, ]

msig_hallmark <- msigdbr(species = "Homo sapiens", collection = "H")
pathway_gene_list <- split(msig_hallmark$gene_symbol, msig_hallmark$gs_name)

# ===================
target_pathways <- c(
  "HALLMARK_TGF_BETA_SIGNALING",
  "HALLMARK_P53_PATHWAY",
  "HALLMARK_WNT_BETA_CATENIN_SIGNALING",
  "HALLMARK_PI3K_AKT_MTOR_SIGNALING",
  "HALLMARK_NOTCH_SIGNALING",
  "HALLMARK_MTORC1_SIGNALING",
  "HALLMARK_TNFA_SIGNALING_VIA_NFKB",
  "HALLMARK_EPITHELIAL_MESENCHYMAL_TRANSITION",
  "HALLMARK_CELL_CYCLE",
  "HALLMARK_G2M_CHECKPOINT",
  "HALLMARK_APOPTOSIS",
  "HALLMARK_ANGIOGENESIS",
  "HALLMARK_HYPOXIA",
  "HALLMARK_INFLAMMATORY_RESPONSE",
  "HALLMARK_INTERFERON_GAMMA_RESPONSE"
)
pathway_gene_list <- pathway_gene_list[target_pathways]

pathway_gene_list <- lapply(pathway_gene_list, function(g) intersect(g, rownames(exp_sub)))
pathway_gene_list <- pathway_gene_list[lengths(pathway_gene_list) >= 1]
print(tibble(Pathway = names(pathway_gene_list), Gene_Num = lengths(pathway_gene_list)))

ssgsea_param <- ssgseaParam(exprData = as.matrix(exp_sub), geneSets = pathway_gene_list)
ssgsea_mat <- gsva(ssgsea_param)

ssgsea_df <- as.data.frame(t(ssgsea_mat)) %>% rownames_to_column("SampleID")
clust_anno$SampleID <- rownames(clust_anno)
ssgsea_anno <- inner_join(ssgsea_df, clust_anno[, c("SampleID", "Cluster")], by = "SampleID")
ssgsea_anno$Cluster <- factor(ssgsea_anno$Cluster, levels = c("C1", "C2"))

ssgsea_long <- pivot_longer(ssgsea_anno, cols = all_of(names(pathway_gene_list)), names_to = "Pathway", values_to = "ssGSEA_Score")
diff_res <- ssgsea_long %>%
  group_by(Pathway) %>%
  group_modify(~tibble(P_raw = wilcox.test(ssGSEA_Score ~ Cluster, data = .x)$p.value)) %>%
  ungroup() %>%
  mutate(FDR = p.adjust(P_raw, method = "BH")) %>%
  arrange(FDR)

write.csv(diff_res, file.path(out_dir, "C1C2_LIHCexp_ssGSEA_FDR.csv"), row.names = F)

write.csv(
  ssgsea_anno,
  file.path(out_dir, "ssGSEA_AllSample_ScoreWithCluster.csv"),
  row.names = FALSE,
  fileEncoding = "UTF-8"
)

#
group_stat <- ssgsea_long %>%
  group_by(Pathway, Cluster) %>%
  summarise(
    Sample_Count = n(),
    Mean_Score = mean(ssGSEA_Score, na.rm = TRUE),
    Median_Score = median(ssGSEA_Score, na.rm = TRUE),
    SD_Score = sd(ssGSEA_Score, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  left_join(diff_res, by = "Pathway") %>%
  arrange(Pathway, Cluster)

write.csv(
  group_stat,
  file.path(out_dir, "ssGSEA_C1_C2_GroupSummary.csv"),
  row.names = FALSE,
  fileEncoding = "UTF-8"
)


ssgsea_C1 <- ssgsea_anno %>% filter(Cluster == "C1")
write.csv(ssgsea_C1, file.path(out_dir, "ssGSEA_Score_Only_C1.csv"), row.names = F, fileEncoding = "UTF-8")

ssgsea_C2 <- ssgsea_anno %>% filter(Cluster == "C2")
write.csv(ssgsea_C2, file.path(out_dir, "ssGSEA_Score_Only_C2.csv"), row.names = F, fileEncoding = "UTF-8")

group_wide <- group_stat %>%
  pivot_wider(
    id_cols = c(Pathway, P_raw, FDR),
    names_from = Cluster,
    values_from = c(Sample_Count, Mean_Score, Median_Score, SD_Score)
  ) %>%
  arrange(FDR)

write.csv(
  group_wide,
  file.path(out_dir, "ssGSEA_C1C2_WideCompare.csv"),
  row.names = F,
  fileEncoding = "UTF-8"
)

group_stat %>% dplyr::select(Pathway, Cluster, Mean_Score, Median_Score, FDR) %>% print(n=Inf)


get_sig <- function(fdr){
  if(is.na(fdr)) return("ns")
  if(fdr < 0.001) return("***")
  else if(fdr < 0.01) return("**")
  else if(fdr < 0.05) return("*")
  else return("ns")
}
diff_res$Signif <- sapply(diff_res$FDR, get_sig)

y_info <- ssgsea_long %>% group_by(Pathway) %>% summarise(y_top = max(ssGSEA_Score, na.rm = T)*1.08)
diff_res <- left_join(diff_res, y_info, by = "Pathway")

p_violin <- ggplot(ssgsea_long, aes(x = Cluster, y = ssGSEA_Score, fill = Cluster)) +
  geom_violin(alpha = 0.6, width = 0.7, trim = T) +
  geom_boxplot(width = 0.15, fill = "white", outlier.size = 0.2) +
  facet_wrap(~Pathway, scales = "free_y", nrow = 3) +
  geom_text(data = diff_res, aes(x = 1.5, y = y_top, label = Signif), inherit.aes = F, size = 3.2, fontface = "bold") +
  scale_fill_manual(values = c(C1 = "#3498db", C2 = "#e74c3c")) +
  labs(x = "Subtype", y = "ssGSEA Enrichment Score",
       caption = "Wilcoxon rank-sum test, FDR adjusted; * FDR<0.05, ** FDR<0.01, *** FDR<0.001") +
  theme_bw() +
  theme(legend.position = "top", panel.grid = element_blank(), plot.caption = element_text(hjust = 0.5, size = 9))

ggsave(file.path(out_dir, "07_04_LIHCexp_ssGSEA_Violin.pdf"), p_violin, width = 16, height = 10, dpi = 300)

c1_samp <- ssgsea_anno$SampleID[ssgsea_anno$Cluster == "C1"]
c2_samp <- ssgsea_anno$SampleID[ssgsea_anno$Cluster == "C2"]
corr_c1 <- cor(t(ssgsea_mat[, c1_samp, drop = F]), method = "spearman")
corr_c2 <- cor(t(ssgsea_mat[, c2_samp, drop = F]), method = "spearman")

corr_col <- colorRampPalette(c("#2166AC", "#67A9CF","#F7F7F7", "#EF8A62","#B2182B"))(200)
pdf(file.path(out_dir, "07_05_LIHCexp_Pathway_Corr_C1C2.pdf"), width = 22, height = 11)
par(mfrow = c(1, 2), oma = c(2,2,2,2))

corrplot(corr_c1, method = "color", type = "upper", col = corr_col,
         tl.col = "black", tl.cex = 0.78, tl.srt = 45, tl.offset = 0.6,
         addCoef.col = "black", number.cex = 0.72, diag = F, cl.cex = 0.8, cl.ratio = 0.1,
         title = "Pathway Correlation: C1", mar = c(2,0,2,5))
corrplot(corr_c2, method = "color", type = "upper", col = corr_col,
         tl.col = "black", tl.cex = 0.78, tl.srt = 45, tl.offset = 0.6,
         addCoef.col = "black", number.cex = 0.72, diag = F, cl.cex = 0.8, cl.ratio = 0.1,
         title = "Pathway Correlation: C2", mar = c(2,0,2,5))
dev.off()

write.csv(as.data.frame(t(ssgsea_mat)), file.path(out_dir, "LIHC_tumor_exp_ssGSEA_Score.csv"), row.names = T)


if (!require(readxl)) install.packages("readxl"); library(readxl)
if (!require(estimate)) BiocManager::install("estimate"); library(estimate)
if (!require(ggpubr)) install.packages("ggpubr"); library(ggpubr)
library(GSVA)
library(pheatmap)
library(tidyverse)

## ========== 1. load mmc3 ==========
mmc3_raw <- read_xlsx("./mmc3.xlsx", skip = 2)

immune_gene_sets <- split(mmc3_raw$Metagene, mmc3_raw$`Cell type`)

immune_gene_sets <- lapply(immune_gene_sets, function(g) toupper(na.omit(unique(g))))
immune_gene_sets <- immune_gene_sets[lengths(immune_gene_sets) > 0]


immune_gene_sets <- lapply(immune_gene_sets, function(gvec) intersect(gvec, rownames(exp)))
immune_gene_sets <- immune_gene_sets[lengths(immune_gene_sets) >= 5]


## ========== 2. ssGSEA ==========
ssgsea_params <- ssgseaParam(exprData = as.matrix(exp), geneSets = immune_gene_sets)
immune_ssgsea <- gsva(ssgsea_params)
save(immune_ssgsea, file = file.path(out_dir, "LIHC_Immune_ssGSEA.Rdata"))

## ========== 3. ESTIMATE ==========
run_estimate <- function(dat, pro_name){
  input.f  <- file.path(out_dir, paste0(pro_name, '_estimate_input.txt'))
  output.f <- file.path(out_dir, paste0(pro_name, '_estimate_gene.gct'))
  output.ds <- file.path(out_dir, paste0(pro_name, '_estimate_score.gct'))
  write.table(dat, file = input.f, sep = '\t', quote = F)
  
  filterCommonGenes(input.f = input.f, output.f = output.f, id = "GeneSymbol")
  estimateScore(input.ds = output.f, output.ds = output.ds, platform = "illumina")   
  
  scores <- read.table(output.ds, skip = 2, header = T)
  rownames(scores) <- scores[,1]
  scores <- t(scores[, 3:ncol(scores)])
  return(scores)
}
estimate_scores <- run_estimate(exp, "LIHC")
TumorPurity <- cos(0.6049872018 + 0.0001467884 * estimate_scores[, "ESTIMATEScore"])
estimate_scores <- cbind(estimate_scores, TumorPurity)
save(estimate_scores, file = file.path(out_dir, "LIHC_ESTIMATE_Scores.Rdata"))


common_samples <- intersect(colnames(exp), rownames(clust_anno))
sample_anno <- data.frame(
  raw_id = common_samples,
  sampleID = common_samples,
  Cluster = clust_anno[common_samples, "Cluster"],
  stringsAsFactors = FALSE
)
sample_anno$Cluster <- factor(sample_anno$Cluster, levels = c("C1", "C2"))
rownames(sample_anno) <- sample_anno$raw_id

immune_ssgsea <- immune_ssgsea[, common_samples]
estimate_scores <- estimate_scores[common_samples, ]


## ========== 5.  ==========

sample_order <- order(sample_anno$Cluster)
immune_sort <- immune_ssgsea[, sample_order]
anno_sort <- sample_anno[sample_order, ]
cut_pos <- sum(anno_sort$Cluster == "C1")

heat_anno <- data.frame(
  Subtype = anno_sort$Cluster,
  StromalScore = estimate_scores[rownames(anno_sort), "StromalScore"],
  ImmuneScore = estimate_scores[rownames(anno_sort), "ImmuneScore"],
  ESTIMATEScore = estimate_scores[rownames(anno_sort), "ESTIMATEScore"],
  TumorPurity = estimate_scores[rownames(anno_sort), "TumorPurity"],
  row.names = rownames(anno_sort)
)
ann_colors <- list(
  Subtype = c(C1 = "#3498db", C2 = "#e74c3c")
)


pdf(file.path(out_dir, "07_06_Immune_ESTIMATE_Combined_Heatmap.pdf"), width = 14, height = 10)
pheatmap(
  mat = immune_sort,
  scale = "row",
  color = colorRampPalette(c("navy", "white", "firebrick3"))(100),
  cluster_rows = TRUE,
  cluster_cols = FALSE,
  gaps_col = cut_pos,       # C1/C2
  annotation_col = heat_anno,
  annotation_colors = ann_colors,
  show_colnames = FALSE,
  fontsize_row = 8,
  main = "28 Immune Cell Subtypes ssGSEA + ESTIMATE (C1 vs C2)",
  border_color = NA
)
dev.off()


get_star <- function(fdr){
  if(is.na(fdr)) return("ns")
  if(fdr < 0.001) return("***")
  else if(fdr < 0.01) return("**")
  else if(fdr < 0.05) return("*")
  else return("ns")
}

immune_long <- as.data.frame(t(immune_ssgsea)) %>%
  rownames_to_column("raw_id") %>%
  inner_join(sample_anno[, c("raw_id", "Cluster")], by = "raw_id") %>%
  pivot_longer(
    cols = all_of(names(immune_gene_sets)),
    names_to = "Immune_Cell",
    values_to = "ssGSEA_Score"
  ) %>%
  drop_na(ssGSEA_Score)

wilcox_p_calc <- function(.x, .y){
  df <- .x
  group_count <- table(df$Cluster)
  if(length(group_count) < 2 || min(group_count) < 3){
    return(tibble(P_raw = NA_real_))
  }
  pval <- wilcox.test(ssGSEA_Score ~ Cluster, data = df, exact = FALSE)$p.value
  tibble(P_raw = pval)
}

immune_diff_res <- immune_long %>%
  group_by(Immune_Cell) %>%
  group_modify(wilcox_p_calc) %>%
  ungroup()

valid_p_df <- immune_diff_res %>% filter(!is.na(P_raw))
valid_p_df$FDR <- p.adjust(valid_p_df$P_raw, method = "BH")

immune_diff_res <- left_join(immune_diff_res, valid_p_df[, c("Immune_Cell", "FDR")], by = "Immune_Cell")

immune_diff_res$Signif <- sapply(immune_diff_res$FDR, get_star)

write.csv(immune_diff_res, file.path(out_dir, "C1C2_Immune_Cell_Diff_FDR.csv"), row.names = FALSE)


sig_immune_cells <- immune_diff_res %>% filter(FDR < 0.05 & !is.na(FDR)) %>% pull(Immune_Cell)
na_immune_cells <- immune_diff_res %>% filter(is.na(FDR)) %>% pull(Immune_Cell)

if(length(sig_immune_cells) >= 3){
  plot_imm_data <- immune_long %>% filter(Immune_Cell %in% sig_immune_cells)
  plot_imm_stat <- immune_diff_res %>% filter(Immune_Cell %in% sig_immune_cells)
  y_max_by_cell <- plot_imm_data %>%
    group_by(Immune_Cell) %>%
    summarise(y_max = max(ssGSEA_Score, na.rm = TRUE) * 1.08)
  plot_imm_stat <- left_join(plot_imm_stat, y_max_by_cell, by = "Immune_Cell")
  
  p_imm_violin <- ggplot(plot_imm_data, aes(x = Cluster, y = ssGSEA_Score, fill = Cluster)) +
    geom_violin(scale = "width", trim = TRUE, alpha = 0.7, width = 0.7) +
    geom_boxplot(width = 0.15, fill = "white", outlier.size = 0.3) +
    facet_wrap(~Immune_Cell, scales = "free_y", nrow = 3) +
    geom_text(
      data = plot_imm_stat,
      aes(x = 1.5, y = y_max, label = Signif),
      inherit.aes = FALSE, size = 3.5, fontface = "bold"
    ) +
    scale_fill_manual(values = c(C1 = "#3498db", C2 = "#e74c3c")) +
    labs(x = "Subtype", y = "ssGSEA Enrichment Score",
         caption = "Wilcoxon rank-sum test, FDR adjusted; * FDR<0.05, ** FDR<0.01, *** FDR<0.001") +
    theme_bw() +
    theme(
      legend.position = "top", 
      panel.grid = element_blank(),
      plot.caption = element_text(hjust = 0.5, size = 9)
    )
  
  ggsave(
    file.path(out_dir, "07_07_Sig_Immune_Cell_Violin.pdf"),
    p_imm_violin, width = 12, height = 9, dpi = 300
  )
}

## ========== 8. ESTIMATE ==========
esti_df <- cbind(sample_anno[, c("sampleID", "Cluster")], estimate_scores)
esti_long <- pivot_longer(
  esti_df,
  cols = c("StromalScore", "ImmuneScore", "ESTIMATEScore", "TumorPurity"),
  names_to = "Score_Type",
  values_to = "Value"
) %>% drop_na(Value)

# ESTIMATE
esti_wilcox_calc <- function(.x, .y){
  df <- .x
  group_count <- table(df$Cluster)
  if(length(group_count) < 2 || min(group_count) < 3){
    return(tibble(P_raw = NA_real_))
  }
  pval <- wilcox.test(Value ~ Cluster, data = df, exact = FALSE)$p.value
  tibble(P_raw = pval)
}

esti_diff_res <- esti_long %>%
  group_by(Score_Type) %>%
  group_modify(esti_wilcox_calc) %>% ungroup()

valid_esti_p <- esti_diff_res %>% filter(!is.na(P_raw))
valid_esti_p$FDR <- p.adjust(valid_esti_p$P_raw, method = "BH")
esti_diff_res <- left_join(esti_diff_res, valid_esti_p[, c("Score_Type", "FDR")], by = "Score_Type")
esti_diff_res$Signif <- sapply(esti_diff_res$FDR, get_star)

y_max_by_type <- esti_long %>%
  group_by(Score_Type) %>%
  summarise(y_max = max(Value, na.rm = TRUE) * 1.08)
esti_diff_res <- left_join(esti_diff_res, y_max_by_type, by = "Score_Type")

p_esti_violin <- ggplot(esti_long, aes(x = Cluster, y = Value, fill = Cluster)) +
  geom_violin(scale = "width", trim = TRUE, alpha = 0.7) +
  geom_boxplot(width = 0.2, fill = "white", outlier.size = 0.3) +
  facet_wrap(~Score_Type, scales = "free_y", nrow = 2) +
  geom_text(
    data = esti_diff_res,
    aes(x = 1.5, y = y_max, label = Signif),
    inherit.aes = FALSE, size = 4, fontface = "bold"
  ) +
  scale_fill_manual(values = c(C1 = "#3498db", C2 = "#e74c3c")) +
  labs(x = "Subtype", y = "Score Value",
       caption = "Wilcoxon rank-sum test, FDR adjusted; * FDR<0.05, ** FDR<0.01, *** FDR<0.001") +
  theme_bw() +
  theme(
    legend.position = "top", 
    panel.grid = element_blank(),
    plot.caption = element_text(hjust = 0.5, size = 9)
  )

ggsave(
  file.path(out_dir, "07_08_ESTIMATE_Four_Score_Violin.pdf"),
  p_esti_violin, width = 10, height = 8, dpi = 300
)
write.csv(esti_diff_res, file.path(out_dir, "C1C2_ESTIMATE_Diff_FDR.csv"), row.names = FALSE)


## ========== 9. ==========
write.csv(
  as.data.frame(t(immune_ssgsea)),
  file.path(out_dir, "C1C2_All_Immune_ssGSEA_Score.csv"),
  row.names = TRUE
)
write.csv(
  as.data.frame(estimate_scores),
  file.path(out_dir, "C1C2_ESTIMATE_Scores.csv"),
  row.names = TRUE
)

esti_full_df <- cbind(
  SampleID = rownames(estimate_scores),
  Cluster = sample_anno$Cluster,
  estimate_scores
)

write.csv(
  esti_full_df,
  file.path(out_dir, "C1C2_ESTIMATE_Scores_WithCluster.csv"),
  row.names = FALSE,
  fileEncoding = "UTF-8"
)




library(tidyverse)
library(ggplot2)

## 1. 
drug_raw <- read.csv("TCGADrugPredictions.csv", header = T, check.names = F)
drug_raw$PatientID <- substr(drug_raw$sample, 1, 12)


clust_anno$SampleID <- rownames(clust_anno)
clust_anno$SampleID <- gsub("\\.", "-", clust_anno$SampleID)
clust_anno$PatientID <- substr(clust_anno$SampleID, 1, 12)
clust_anno_uniq <- distinct(clust_anno, PatientID, .keep_all = TRUE) %>% dplyr::select(PatientID, Cluster)


match_patients <- intersect(drug_raw$PatientID, clust_anno_uniq$PatientID)

drug_match <- drug_raw[drug_raw$PatientID %in% match_patients, ] %>%
  left_join(clust_anno_uniq, by = "PatientID") %>%
  mutate(Cluster = factor(Cluster, levels = c("C1", "C2")))

drug_long <- drug_match %>%
  dplyr::select(-sample, -PatientID) %>%
  pivot_longer(
    cols = -Cluster,
    names_to = "Drug",
    values_to = "IC50"
  )

drug_all_result <- drug_long %>%
  group_by(Drug) %>%
  group_modify(function(.x, .y){
    tibble(
      P_raw = wilcox.test(IC50 ~ Cluster, data = .x, exact = FALSE)$p.value,
      Mean_C1 = mean(.x$IC50[.x$Cluster=="C1"], na.rm=T),
      Mean_C2 = mean(.x$IC50[.x$Cluster=="C2"], na.rm=T),
      Log2FC_C2vsC1 = log2(Mean_C2 / Mean_C1)
    )
  }) %>%
  ungroup() %>%
  mutate(FDR = p.adjust(P_raw, method = "BH")) %>%
  mutate(Avg_Mean = (Mean_C1 + Mean_C2)/2) %>%
  arrange(Avg_Mean) %>%
  mutate(Sensitivity = ifelse(Log2FC_C2vsC1 > 0, "C1_IC50_low", "C2_IC50_low"))

write.csv(
  drug_all_result,
  file.path(out_dir, "All_Drugs_Full_Stat_Result.csv"),
  row.names = F,
  fileEncoding = "UTF-8"
)


drug_filter <- drug_all_result %>% filter(Mean_C1 < 50 | Mean_C2 < 50)
write.csv(
  drug_filter,
  file.path(out_dir, "C1C2_Drug_IC0_Less50_FDR.csv"),
  row.names = F,
  fileEncoding = "UTF-8"
)

sig_asterisk <- function(fdr){
  if(is.na(fdr)) return("ns")
  if(fdr < 0.001) return("***")
  else if(fdr < 0.01) return("**")
  else if(fdr < 0.05) return("*")
  else return("ns")
}
drug_filter$Signif <- sapply(drug_filter$FDR, sig_asterisk)


sig_drug_all <- filter(drug_filter, FDR < 0.05)
sig_drug_list <- sig_drug_all$Drug


if(length(sig_drug_list) > 0){
  top30_drug <- head(sig_drug_list, 30)
  long_sig <- filter(drug_long, Drug %in% top30_drug)
  stat_sig <- filter(drug_filter, Drug %in% top30_drug)
  
  
  long_sig$Drug <- factor(long_sig$Drug, levels = top30_drug)
  stat_sig$Drug <- factor(stat_sig$Drug, levels = top30_drug)
  

  top_y <- long_sig %>% group_by(Drug) %>% summarise(y_max = max(IC50, na.rm=T)*1.08)
  stat_sig <- left_join(stat_sig, top_y, by = "Drug")
  
  plot_p <- ggplot(long_sig, aes(x = Cluster, y = IC50, fill = Cluster)) +
    geom_violin(alpha = 0.65, width = 0.7, trim = T) +
    geom_boxplot(width = 0.15, fill = "white", outlier.size = 0.2) +
    facet_wrap(~Drug, scales = "free_y", nrow = 5, labeller = label_wrap_gen(14)) +
    geom_text(data = stat_sig, aes(x=1.5, y=y_max, label=Signif), inherit.aes=F, size=3.4, fontface="bold") +
    scale_fill_manual(values = c(C1 = "#3498db", C2 = "#e74c3c")) +
    labs(
      x = "Subtype",
      y = "Predicted IC50",
      caption = "* FDR<0.05, ** FDR<0.01, *** FDR<0.001"
    ) +
    theme_bw() +
    theme(
      legend.position = "top",
      panel.grid = element_blank(),
      plot.caption = element_text(hjust = 0.5, size = 9),
      strip.text = element_text(size = 7.2)
    )
  
  w <- min(22, ceiling(length(top30_drug)/5) * 4.3)
  h <- ceiling(length(top30_drug)/5) * 3.2
  ggsave(file.path(out_dir, "13_Top30_IC50Less50_Ordered_Drug_Violin.pdf"), 
         plot = plot_p, width = w, height = h, dpi = 300, limitsize = FALSE)
}else{
  cat("⚠️")
}

top30_table <- head(drug_filter, 30)
write.csv(
  top30_table,
  file.path(out_dir, "Top30_MeanIC50Less50_Ordered.csv"),
  row.names = F,
  fileEncoding = "UTF-8"
)
