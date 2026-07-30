rm(list = ls())
setwd("C:/Users/LOGIN/Desktop/LIHCssGSEA")

if (!require("BiocManager", quietly = TRUE))
  install.packages("BiocManager")

packages <- c(
  "limma", "GSVA", "pheatmap", "ggplot2", "dplyr", "tidyr",
  "survival", "survminer", "clusterProfiler", "org.Hs.eg.db",
  "igraph", "corrplot", "stringr", "readr", "tibble", "readxl","psych","reshape2","linkET"
)

new.packages <- packages[!(packages %in% installed.packages()[,"Package"])]
if(length(new.packages) > 0) BiocManager::install(new.packages, update = FALSE)
invisible(lapply(packages, library, character.only = TRUE))

dir.create("out", showWarnings = FALSE, recursive = TRUE)

tpm <- read.delim("TCGA-LIHC.star_tpm.tsv", sep="\t", header=T, row.names=1, check.names=F)
rownames(tpm) <- str_remove(rownames(tpm), "\\.\\d+$") 
keep <- rowSums(tpm > 1) > 0.2*ncol(tpm)
tpm <- tpm[keep,]
expr <- log2(tpm + 1)


sample_ids_original <- colnames(expr)


clin <- read.delim("TCGA-LIHC.clinical.tsv", sep="\t", header=T, check.names=F)
clin$group <- ifelse(str_detect(clin$sample, "-11[AB]"), "Normal", "Tumor")


surv <- read.delim("TCGA-LIHC.survival.tsv", sep="\t", header=T, check.names=F)


clin <- distinct(clin, sample, .keep_all = T)
surv <- distinct(surv, sample, .keep_all = T)


common_samp <- intersect(colnames(expr), clin$sample)
common_samp <- intersect(common_samp, surv$sample)

expr  <- expr[, common_samp]
clin_final <- clin %>% filter(sample %in% common_samp) %>% arrange(match(sample, common_samp))
surv_final <- surv %>% filter(sample %in% common_samp) %>% arrange(match(sample, common_samp))


rownames(clin_final) <- clin_final$sample
clin_final <- cbind(clin_final, surv_final[, c("OS.time", "OS")])



ensembl_ids <- rownames(expr)
map_df <- select(
  org.Hs.eg.db,
  keys = ensembl_ids,
  keytype = "ENSEMBL",
  columns = c("ENSEMBL", "SYMBOL")
)
map_df <- map_df %>% filter(!is.na(SYMBOL))
map_df <- map_df %>% distinct(ENSEMBL, .keep_all = TRUE)

expr_filtered <- expr[map_df$ENSEMBL, ]
map_df <- map_df %>%
  mutate(mean_expr = rowMeans(expr_filtered)) %>%
  arrange(desc(mean_expr)) %>%
  distinct(SYMBOL, .keep_all = TRUE)

expr <- expr_filtered[map_df$ENSEMBL, ]
rownames(expr) <- map_df$SYMBOL


save(expr, file = file.path("out", "processed_expression_matrix.RData"))


#==================== 1.5  mmc3.xlsx ====================
mmc3 <- read_excel("mmc3.xlsx", sheet=1)
gene_col <- grep("gene|metagene", colnames(mmc3), ignore.case=T, value=T)[1]
cell_col <- grep("cell|type", colnames(mmc3), ignore.case=T, value=T)[1]
immu_gs <- split(mmc3[[gene_col]], mmc3[[cell_col]])
immu_gs <- lapply(immu_gs, function(x) intersect(x, rownames(expr)))
immu_gs <- immu_gs[sapply(immu_gs, length) > 0]


#==================== 2. ssGSEA ====================
set.seed(123)
ssgsea_params <- ssgseaParam(exprData = as.matrix(expr), geneSets = immu_gs)
ssgsea_scores <- gsva(ssgsea_params)
save(ssgsea_scores, file=file.path("out", "mmc3_ssgsea_scores.RData"))



anno_col <- data.frame(Group=clin_final$group, row.names=clin_final$sample)
pheatmap(
  ssgsea_scores,
  scale = "row",
  annotation_col = anno_col,
  show_colnames = FALSE,
  color = colorRampPalette(c("blue", "white", "red"))(100),
  main = "TCGA-LIHC Immune Infiltration (mmc3 ssGSEA)",
  filename = file.path("out", "mmc3_heatmap.pdf"),
  width = 14,
  height = 8
)


ssgsea_df <- as.data.frame(t(ssgsea_scores)) %>%
  rownames_to_column("sample") %>%
  left_join(clin_final %>% dplyr::select(sample, group), by = "sample") %>%
  pivot_longer(-c(sample, group), names_to = "CellType", values_to = "Score")

cell_list <- unique(ssgsea_df$CellType)
test_res <- purrr::map_dfr(cell_list, function(ct){
  dat <- dplyr::filter(ssgsea_df, CellType == ct)
  wt <- wilcox.test(Score ~ group, data = dat)
  tibble::tibble(
    CellType = ct,
    p_raw = wt$p.value
  )
})

test_res$p_fdr <- p.adjust(test_res$p_raw, method = "fdr")

get_star <- function(fdr_p){
  if(is.na(fdr_p)) return("")
  if(fdr_p < 0.0001) return("***")
  if(fdr_p < 0.01) return("**")
  if(fdr_p < 0.05) return("*")
  return("")
}
test_res$star <- sapply(test_res$p_fdr, get_star)


test_sig <- test_res %>% filter(star != "")


test_sort <- test_sig %>% arrange(p_fdr)
cell_order <- test_sort$CellType


ssg_df_order <- ssgsea_df %>%
  filter(CellType %in% cell_order) %>%
  mutate(CellType = factor(CellType, levels = cell_order))


star_pos <- ssg_df_order %>%
  group_by(CellType) %>%
  summarise(y_max = max(Score) * 1.06, .groups = "drop") %>%
  left_join(test_sort, by = "CellType")


# ====================
p_box <- ggplot(ssg_df_order, aes(x = CellType, y = Score, fill = group)) +
  geom_violin(scale = "width", width = 0.7, alpha = 0.6, position = position_dodge(0.9)) +
  geom_boxplot(width = 0.12, outlier.shape = NA, position = position_dodge(0.9)) +
  scale_fill_manual(values = c("Normal" = "#3498db", "Tumor" = "#e74c3c")) +
  geom_text(data = star_pos, aes(x = CellType, y = y_max, label = star), 
            inherit.aes = FALSE, size = 4.5, fontface = "bold") +
  theme_bw(base_size = 10) +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1, size = 8),
    plot.title = element_text(hjust = 0.5, face = "bold", size = 14),
    plot.subtitle = element_text(hjust = 0.5, size = 10, margin = margin(b = 10)),
    legend.position = "right"
  ) +
  labs(
    title = "mmc Immune Features in LIHC Tumor vs Normal",
    caption = "Note: Wilcoxon rank-sum test, FDR adjusted; * FDR<0.05, ** FDR<0.01, *** FDR<0.0001",
    x = "", 
    y = "ssGsea Score"
  )

ggsave(file.path("out", "mmc3_violin_boxplot.pdf"), p_box, width = 14, height = 8, dpi = 300)


#==================== 3.  ====================
group <- factor(clin_final$group, levels = c("Normal", "Tumor"))
design <- model.matrix(~0 + group)
colnames(design) <- levels(group)
fit <- lmFit(expr, design)
contrast_matrix <- makeContrasts(Tumor - Normal, levels = design)
fit2 <- contrasts.fit(fit, contrast_matrix)
fit2 <- eBayes(fit2)


deg <- topTable(fit2, coef = 1, adjust = "fdr", number = Inf, lfc = 1, p.value = 0.05)
deg <- rownames_to_column(deg, "gene")
write.csv(deg, file.path("out", "LIHC_DEGs.csv"), row.names = FALSE)


#==================== 4. KEGG/GO ====================

entrez_ids <- mapIds(
  org.Hs.eg.db,
  keys = deg$gene,
  keytype = "SYMBOL",
  column = "ENTREZID",
  multiVals = "first"
)
entrez_ids <- na.omit(entrez_ids)

# KEGG
kegg <- enrichKEGG(
  gene = entrez_ids,
  organism = "hsa",
  pvalueCutoff = 0.05,
  qvalueCutoff = 0.1
)
dotplot(kegg, showCategory = 15, title = "KEGG Pathway Enrichment in LIHC DEGs")
ggsave(file.path("out", "kegg_enrichment.pdf"), width = 10, height = 8)

# GO
go <- enrichGO(
  gene = deg$gene,
  OrgDb = org.Hs.eg.db,
  keyType = "SYMBOL",
  ont = "BP",
  pvalueCutoff = 0.05
)
dotplot(go, showCategory = 15, title = "GO Biological Process Enrichment in LIHC DEGs")
ggsave(file.path("out", "go_enrichment.pdf"), width = 10, height = 8)

#==================== 5. ====================

kegg_pathways <- kegg@result %>% filter(p.adjust < 0.05) %>% head(10)


kegg_gene_list <- list()

for (i in 1:nrow(kegg_pathways)) {
  path_id <- kegg_pathways$ID[i]
  path_genes <- strsplit(kegg_pathways$geneID[i], "/")[[1]]
  
  path_genes_symbol <- mapIds(
    org.Hs.eg.db,
    keys = path_genes,
    keytype = "ENTREZID",
    column = "SYMBOL",
    multiVals = "first"
  )
  path_genes_symbol <- na.omit(path_genes_symbol)
  
  kegg_gene_list[[path_id]] <- intersect(deg$gene, path_genes_symbol)
}

kegg_gene_list <- kegg_gene_list[sapply(kegg_gene_list, length) > 0]


all_genes <- unique(unlist(kegg_gene_list))
path_gene_mat <- matrix(
  0,
  nrow = length(kegg_gene_list),
  ncol = length(all_genes),
  dimnames = list(names(kegg_gene_list), all_genes)
)

for (i in seq_along(kegg_gene_list)) {
  path_gene_mat[i, kegg_gene_list[[i]]] <- 1
}


jaccard_sim <- function(a, b) {
  sum(a & b) / sum(a | b)
}

crosstalk_mat <- matrix(
  0,
  nrow = nrow(path_gene_mat),
  ncol = nrow(path_gene_mat),
  dimnames = list(rownames(path_gene_mat), rownames(path_gene_mat))
)

for (i in 1:nrow(crosstalk_mat)) {
  for (j in 1:nrow(crosstalk_mat)) {
    crosstalk_mat[i, j] <- jaccard_sim(path_gene_mat[i, ], path_gene_mat[j, ])
  }
}
diag(crosstalk_mat) <- 0

pdf(file.path("out", "pathway_crosstalk.pdf"), width = 8, height = 8)
corrplot(
  crosstalk_mat,
  method = "color",
  type = "upper",
  addCoef.col = "black",
  tl.col = "black",
  tl.srt = 45,
  main = "Pathway Crosstalk in LIHC"
)
dev.off()


gene_freq <- colSums(path_gene_mat)
hub_genes <- names(gene_freq)[gene_freq >= 3]


if(length(hub_genes)==0) hub_genes <- head(deg$gene,10)

write.csv(
  data.frame(Gene = hub_genes, PathwayCount = gene_freq[hub_genes]),
  file.path("out", "core_crosstalk_genes.csv"),
  row.names = FALSE
)

#==================== 6.  ====================
gene_exp <- t(expr[hub_genes, ])
immune_score <- t(ssgsea_scores)

cor_result <- psych::corr.test(gene_exp, immune_score, method = "spearman")
cor_matrix <- cor_result$r
p_matrix <- cor_result$p


keep_row <- apply(abs(cor_matrix), 1, function(x) any(x >= 0.3))
cor_matrix_sub <- cor_matrix[keep_row, , drop = FALSE]

keep_col <- apply(abs(cor_matrix_sub), 2, function(x) any(x >= 0.3))
cor_matrix_sub <- cor_matrix_sub[, keep_col, drop = FALSE]


row_mean <- rowMeans(cor_matrix_sub, na.rm = TRUE)
ord_row <- order(row_mean, decreasing = TRUE)
cor_matrix_sort <- cor_matrix_sub[ord_row, ]


col_mean <- colMeans(cor_matrix_sort, na.rm = TRUE)
ord_col <- order(col_mean, decreasing = TRUE)
cor_matrix_sort <- cor_matrix_sort[, ord_col]


pdf(file.path("out","gene_immune_correlation.pdf"), width=10, height=8)
pheatmap(
  cor_matrix_sort,
  color = colorRampPalette(c("blue","white","red"))(100),
  scale = "none",
  main = "Core Gene - Immune Cell Correlation",
  fontsize = 10,
  show_rownames = TRUE,
  show_colnames = TRUE
)
dev.off()



library(tidyverse)
library(ggplot2)
library(ggpubr)
library(reshape2)
library(readxl)
library(GSVA)

if(!dir.exists("out")) dir.create("out")


mmc3 <- read_excel("mmc3.xlsx", sheet = 1)
gene_col <- grep("gene|Symbol|feature", colnames(mmc3), ignore.case = TRUE)[1]
cell_col <- grep("cell|type|cluster|immune", colnames(mmc3), ignore.case = TRUE)[1]
immu_gene_sets <- split(mmc3[[gene_col]], mmc3[[cell_col]])


expr_filtered <- expr[apply(expr, 1, function(x) mean(x) > 0), ]
immu_gene_sets_filtered <- lapply(immu_gene_sets, function(genes){
  intersect(genes, rownames(expr_filtered))
})
immu_gene_sets_filtered <- immu_gene_sets_filtered[sapply(immu_gene_sets_filtered, length) > 0]

# ssGSEA
set.seed(123)
ssgsea_param <- ssgseaParam(
  exprData = as.matrix(expr_filtered),
  geneSets = immu_gene_sets_filtered,
  normalize = TRUE,
  minSize = 1,
  maxSize = Inf
)
ssgsea_scores <- gsva(ssgsea_param, verbose = FALSE)


group_list <- clin_final$group %>% factor(levels = c("Normal", "Tumor"))


immune_df <- as.data.frame(t(ssgsea_scores))
immune_df$sample <- rownames(immune_df)
immune_df$group <- group_list

plot_data <- melt(immune_df, id.vars = c("sample", "group"))
colnames(plot_data) <- c("Sample", "Group", "Celltype", "Score")

sample_order <- plot_data %>%
  distinct(Sample, Group) %>%
  arrange(Group, Sample) %>%
  mutate(x_idx = row_number())
plot_data <- left_join(plot_data, sample_order, by = c("Sample", "Group"))


color_map <- c(
  "Activated B cell"                = "#e62121",
  "Activated CD4 T cell"            = "#a82c38",
  "Activated CD8 T cell"            = "#704470",
  "Activated dendritic cell"        = "#585980",
  "CD56bright natural killer cell"  = "#347abc",
  "CD56dim natural killer cell"     = "#2c8c94",
  "Central memory CD4 T cell"       = "#399673",
  "Central memory CD8 T cell"       = "#37a047",
  "Effector memory CD4 T cell"      = "#48a849",
  "Effector memory CD8 T cell"      = "#697d60",
  "Eosinophil"                      = "#808082",
  "Gamma delta T cell"              = "#8c59a0",
  "Immature B cell"                 = "#9c58a3",
  "Immature dendritic cell"         = "#b36c72",
  "Macrophage"                      = "#e27b38",
  "Mast cell"                       = "#f27c22",
  "MDSC"                            = "#ff8015",
  "Memory B cell"                   = "#ffaa11",
  "Monocyte"                        = "#ffdd22",
  "Natural killer cell"             = "#fff133",
  "Natural killer T cell"           = "#e9d330",
  "Neutrophil"                      = "#c89e2e",
  "Plasmacytoid dendritic cell"     = "#b88329",
  "Regulatory T cell"               = "#995522",
  "T follicular helper cell"        = "#b06948",
  "Type 1 T helper cell"            = "#c97c85",
  "Type 17 T helper cell"           = "#e088a2",
  "Type 2 T helper cell"            = "#f08fc7"
)


p1 <- ggplot(plot_data, aes(x = x_idx, y = Score, fill = Celltype)) +
  geom_col(position = "stack", width = 0.9) +

  geom_vline(
    xintercept = max(sample_order$x_idx[sample_order$Group == "Normal"]) + 0.5,
    linetype = "dashed", color = "black", linewidth = 0.8
  ) +

  annotate("rect",
           xmin = min(sample_order$x_idx) - 0.5,
           xmax = max(sample_order$x_idx[sample_order$Group == "Normal"]) + 0.5,
           ymin = min(plot_data$Score) - 3.8,
           ymax = min(plot_data$Score) - 3.0,
           fill = "#00aaaa", alpha = 0.8) +

  annotate("rect",
           xmin = max(sample_order$x_idx[sample_order$Group == "Normal"]) + 0.5,
           xmax = max(sample_order$x_idx) + 0.5,
           ymin = min(plot_data$Score) - 3.8,
           ymax = min(plot_data$Score) - 3.0,
           fill = "#dd4422", alpha = 0.8) +

  annotate("text",
           x = mean(sample_order$x_idx[sample_order$Group == "Normal"]),
           y = min(plot_data$Score) - 3.4,
           label = "Normal", size = 5, fontface = "bold", color = "black") +
  annotate("text",
           x = mean(sample_order$x_idx[sample_order$Group == "Tumor"]),
           y = min(plot_data$Score) - 3.4,
           label = "Tumor", size = 5, fontface = "bold", color = "black") +
  labs(fill = "Immune Cell", x = "", y = "ssGSEA Score") +
  theme_bw() +
  theme(
    axis.text.x = element_blank(),
    axis.ticks.x = element_blank(),
    legend.position = "bottom",
    legend.ncol = 6,
    plot.title = element_text(hjust = 0.5, size = 14, face = "bold"),
    panel.spacing.x = unit(0, "cm"),
    legend.box.spacing = unit(1.2, "cm"),
    plot.margin = margin(t=10, r=4, b=130, l=4)
  ) +
  scale_x_continuous(expand = c(0, 0)) +
  scale_y_continuous(expand = c(0.25, 0)) +
  scale_fill_manual(values = color_map) +
  ggtitle("LIHC Immune Infiltration (ssGSEA)")

group_mean <- plot_data %>%
  group_by(Group, Celltype) %>%
  summarise(mean_score = mean(Score), .groups = "drop")

p1_mean <- ggplot(group_mean, aes(Group, mean_score, fill = Celltype)) +
  geom_col(position = "stack", width = 0.7) +
  scale_fill_manual(values = color_map) +
  labs(x = "Group", y = "Mean ssGSEA Score", fill = "Immune Cell") +
  theme_bw() +
  theme(legend.position = "bottom", legend.ncol = 6, plot.title = element_text(hjust = 0.5)) +
  ggtitle("Average Immune Score: Mean ssGSEA Score")

#FDR
cell_list <- unique(plot_data$Celltype)
test_res <- map_dfr(cell_list, function(ct){
  sub_dat <- filter(plot_data, Celltype == ct)
  wt <- wilcox.test(Score ~ Group, data = sub_dat)
  tibble(
    Celltype = ct,
    p_raw = wt$p.value
  )
})
test_res$p_fdr <- p.adjust(test_res$p_raw, method = "fdr")

get_fdr_star <- function(p){
  if(is.na(p)) return("")
  if(p < 0.0001) return("***")
  if(p < 0.01) return("**")
  if(p < 0.05) return("*")
  return("")
}
test_res$star <- sapply(test_res$p_fdr, get_fdr_star)

test_sig <- test_res %>% filter(star != "")

test_sort <- test_sig %>% arrange(p_fdr)
cell_order <- test_sort$Celltype

star_pos <- plot_data %>%
  filter(Celltype %in% cell_order) %>%
  group_by(Celltype) %>%
  summarise(y_max = max(Score) * 1.06, .groups = "drop") %>%
  left_join(test_res, by = "Celltype") %>%
  mutate(Celltype = factor(Celltype, levels = cell_order))


plot_data_sorted <- plot_data %>%
  filter(Celltype %in% cell_order) %>%
  mutate(Celltype = factor(Celltype, levels = cell_order))


p2 <- ggplot(plot_data_sorted, aes(x = Celltype, y = Score, fill = Group)) +
  labs(y = "ssGSEA Score", x = NULL,
       title = "Immune Cell Score Comparison (Sorted by FDR Significance, only FDR<0.05)",
       caption = "Note: Wilcoxon rank-sum test, FDR adjusted; * FDR<0.05, ** FDR<0.01, *** FDR<0.0001") +
  geom_violin(scale = "width", width = 0.7, alpha = 0.6, position = position_dodge(0.9)) +
  geom_boxplot(width = 0.12, outlier.shape = NA, position = position_dodge(0.9)) +
  geom_text(data = star_pos, aes(x = Celltype, y = y_max, label = star),
            inherit.aes = FALSE, size = 4.5, fontface = "bold") +
  scale_fill_manual(values = c("Normal" = "#3498db", "Tumor" = "#e74c3c")) +
  theme_bw() +
  theme(
    plot.title = element_text(size = 12, hjust = 0.5),
    plot.caption = element_text(hjust = 0.5, size = 10),
    axis.text.x = element_text(angle = 45, hjust = 1),
    panel.grid = element_blank(),
    legend.position = "top"
  )


ggsave("out/LIHC_immune_stack_MatchRefSize.pdf", p1, width = 12, height = 9, dpi = 600)
ggsave("out/LIHC_immune_group_mean_stack.pdf", p1_mean, width = 9, height = 7, dpi = 600)
ggsave("out/LIHC_immune_boxplot.pdf", p2, width = 13, height = 8, dpi = 300)
write.csv(immune_df, "out/LIHC_immune_results.csv", row.names = TRUE)

print(p1)
print(p1_mean)
print(p2)






# ======================== 3. LinkET ========================
library(linkET)
genes <- c("FOXM1","EGFR","BRCA1","CTNNB1","CDKN1A","MYC","CDKN2A","BCL2","NOTCH1","PTEN","E2F1","SMAD4","FOXO3","SMAD3","EZH2","CASP3","TP53","STAT3","PIK3CA","MDM2","SNAL1","CCND1","NFKB1")
genes_expr <- as.data.frame(t(expr[rownames(expr) %in% genes, ]))
genes_expr <- genes_expr[match(rownames(t(ssgsea_scores)), rownames(genes_expr)), ]


cor_res <- linkET::correlate(genes_expr, t(ssgsea_scores), method="spearman")


pdf("out/Gene_immune_cor_heatmap.pdf",width=12,height=8)
linkET::qcorrplot(cor_res) + 
  geom_square() +
  scale_fill_gradientn(colours=RColorBrewer::brewer.pal(11,"RdBu"))
dev.off()

library(psych)

immune_matrix <- as.data.frame(t(ssgsea_scores))


cor_test <- psych::corr.test(genes_expr, immune_matrix, method = "spearman")
r_mat <- cor_test$r
p_raw_mat <- cor_test$p

# FDR
p_vec <- as.vector(p_raw_mat)
p_fdr_vec <- p.adjust(p_vec, method = "fdr")
p_fdr_mat <- matrix(p_fdr_vec,
                    nrow = nrow(p_raw_mat),
                    ncol = ncol(p_raw_mat),
                    dimnames = dimnames(p_raw_mat))


df_r <- as.data.frame(r_mat) %>%
  rownames_to_column("gene") %>%
  pivot_longer(-1, names_to = "cell_type", values_to = "cor")

df_pfdr <- as.data.frame(p_fdr_mat) %>%
  rownames_to_column("gene") %>%
  pivot_longer(-1, names_to = "cell_type", values_to = "fdr_p")

df_cor_all <- left_join(df_r, df_pfdr, by = c("gene", "cell_type"))


get_star <- function(cor_val, fdr){
  if(is.na(cor_val) || abs(cor_val) <= 0.3) return("")
  if(fdr < 0.0001) return("***")
  if(fdr < 0.01)  return("**")
  if(fdr < 0.05)  return("*")
  return("")
}
df_cor_all$stars <- mapply(get_star, df_cor_all$cor, df_cor_all$fdr_p)

# ---------------------------------------------------
sig_pair <- df_cor_all %>% filter(stars != "")
keep_gene <- unique(sig_pair$gene)
keep_cell <- unique(sig_pair$cell_type)


r_sub <- r_mat[keep_gene, keep_cell, drop = FALSE]


row_mean <- rowMeans(r_sub, na.rm = TRUE)
gene_order <- names(sort(row_mean, decreasing = TRUE))


col_mean <- colMeans(r_sub, na.rm = TRUE)
cell_order <- names(sort(col_mean, decreasing = FALSE))

df_plot <- df_cor_all %>%
  filter(gene %in% keep_gene, cell_type %in% keep_cell) %>%
  mutate(
    gene = factor(gene, levels = gene_order),
    cell_type = factor(cell_type, levels = cell_order)
  )


p_cor <- ggplot(df_plot, aes(cell_type, gene)) +
  geom_tile(aes(fill = cor), color = "white", lwd = 0.2) +
  geom_text(aes(label = stars), size = 3.5) +
  scale_fill_gradient2(low = "#67B26F", mid = "white", high = "#F2AA9D", midpoint = 0, limits = c(-1, 1)) +
  labs(
    x = NULL, y = NULL, fill = "Spearman r",
    subtitle = "*: |R| > 0.3 & FDR < 0.05; **: |R| > 0.3 & FDR < 0.01; ***: |R| > 0.3 & FDR < 0.0001"
  ) +
  theme_minimal() +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1),
    panel.grid = element_blank(),
    plot.subtitle = element_text(hjust = 0.5, size = 9)
  )

ggsave("out/Gene_immune_cor_tile.pdf", p_cor, width = 12, height = 8, dpi = 300)




# ======================== ========================
library(dplyr)
library(tidyr)
library(ggplot2)
library(purrr)
library(stringr)
library(ggpubr)


gene_set <- c("FOXM1","EGFR","BRCA1","CTNNB1","CDKN1A","MYC","CDKN2A","BCL2","NOTCH1","PTEN","TP53")


for(target_gene in gene_set){
if(!target_gene %in% colnames(genes_expr)){
    message(paste0("⚠️ 基因 ", target_gene, " skip"))
    next
  }
  

  df_gene <- as.data.frame(t(ssgsea_scores))
  df_gene$ID <- rownames(df_gene)

  df_gene[[target_gene]] <- genes_expr[, target_gene, drop = FALSE][,1]
  df_gene$sample_type <- ifelse(as.numeric(str_sub(df_gene$ID,14,15))<10,"tumor","normal")
  

  df_scatter <- df_gene %>%
    mutate(gene_expr = .[[target_gene]]) %>%
    dplyr::select(-all_of(target_gene)) %>%
    pivot_longer(-c(ID, gene_expr, sample_type), names_to = "cell_type", values_to = "score")
  

  cell_list <- unique(df_scatter$cell_type)
  cor_p_res <- purrr::map_dfr(cell_list, function(ct){
    sub_dat <- filter(df_scatter, cell_type == ct)
    cor_test <- cor.test(~ gene_expr + score, data = sub_dat, method = "spearman")
    tibble(
      cell_type = ct,
      r = cor_test$estimate,
      p_raw = cor_test$p.value
    )
  })
  cor_p_res$p_fdr <- p.adjust(cor_p_res$p_raw, method = "fdr")
  

  sig_cell <- filter(cor_p_res, p_fdr < 0.05, abs(r) > 0.2)$cell_type

  if(length(sig_cell)==0){
    message(paste0("ℹ️ ", target_gene, " skip"))
    next
  }
  

  df_sig <- filter(df_scatter, cell_type %in% sig_cell)
  

  gene_out_root <- file.path("out", paste0(target_gene, "_immune_cor"))
  dir.create(gene_out_root, showWarnings = FALSE, recursive = TRUE)
  single_plot_dir <- file.path(gene_out_root, "single_plots")
  dir.create(single_plot_dir, showWarnings = FALSE)
  

  anno_df <- filter(cor_p_res, p_fdr < 0.05, abs(r) > 0.2) %>%
    rowwise() %>%
    mutate(
      fdr_label = ifelse(p_fdr < 0.001, "FDR < 0.001", paste0("FDR=", sprintf("%.3f", p_fdr))),
      label_text = paste0("r=", sprintf("%.2f", r), "\n", fdr_label)
    ) %>% ungroup()
  
  p_facet <- ggplot(df_sig,aes(gene_expr,score,color=sample_type))+
    geom_point(size=0.8,alpha=0.6)+
    geom_smooth(method="lm",se=F)+
    scale_color_manual(values=c("tumor"="#F2AA9D","normal"="#67B26F"))+
    facet_wrap(~cell_type,scales="free_y",ncol=5)+
    theme_minimal()+
    ggtitle(paste0(target_gene, " vs Immune Cell Correlation (FDR<0.05 & |r|>0.2 only)")) +
    geom_text(data = anno_df,
              aes(label = label_text, x = Inf, y = Inf),
              inherit.aes = FALSE, hjust = 1.05, vjust = 1.2, size = 2.8)
  
  ggsave(file.path(gene_out_root, paste0(target_gene,"_immune_facet.pdf")),
         p_facet, width=18, height=12, dpi=300)
  

  plot_list <- df_sig %>% split(.$cell_type) %>%
    purrr::map(~ {
      ct_name <- unique(.$cell_type)
      info <- filter(cor_p_res, cell_type == ct_name)
      
 
      if(info$p_fdr < 0.001){
        fdr_text <- "FDR < 0.001"
      }else{
        fdr_text <- paste0("FDR=", sprintf("%.3f", info$p_fdr))
      }
      label_txt <- paste0("r=", sprintf("%.2f", info$r), "\n", fdr_text)
      
      ggplot(.,aes(gene_expr,score,color=sample_type))+
        geom_point(alpha=0.6)+
        geom_smooth(method="lm")+
        annotate("text", label = label_txt, x = Inf, y = Inf, hjust = 1.05, vjust = 1.2, size = 3)+
        scale_color_manual(values=c("tumor"="#F2AA9D","normal"="#67B26F"))+
        theme_bw()+
        ggtitle(paste0(target_gene, " - ", ct_name))
    })
  
  paths <- file.path(single_plot_dir, paste0(target_gene,"_",names(plot_list),".png"))
  purrr::pwalk(list(paths,plot_list), ggsave, width=6, height=3, dpi=300)
  
  message(paste0("✅ ", target_gene, "gene_out_root"))
}





#====================  ====================

library(survival)
library(ggplot2)
library(dplyr)
library(stringr)
library(ggpubr)


if(!dir.exists("out")) dir.create("out")


immune_t <- as.data.frame(t(ssgsea_scores)) %>%
  rownames_to_column("sample")


surv_tmp <- clin_final %>%
  mutate(
    OS = ifelse(vital_status.demographic == "Dead", 1, 0),
    max_day = max(days_to_death.demographic, na.rm = TRUE),
    OS.time = ifelse(is.na(days_to_death.demographic), max_day, days_to_death.demographic)
  ) %>%
  dplyr::select(sample, OS.time, OS, group)

immune_surv <- inner_join(immune_t, surv_tmp, by = "sample")


get_sig_star <- function(p){
  if(is.na(p)) return("ns")
  if(p < 0.001) return("***")
  if(p < 0.01) return("**")
  if(p < 0.05) return("*")
  if(p < 0.1) return(".")
  return("ns")
}

cox_univ <- function(gene,df){
  fml <- as.formula(sprintf("Surv(OS.time,OS) ~ `%s`", gene))
  coxfit <- coxph(fml, data=df)
  sumfit <- summary(coxfit)
  res <- data.frame(
    Variable = gene,
    HR = sumfit$conf.int[1,1],
    HR_low = sumfit$conf.int[1,3],
    HR_high = sumfit$conf.int[1,4],
    Pvalue_raw = sumfit$coefficients[1,5]
  )
  return(res)
}

cell_names <- setdiff(colnames(immune_t),"sample")
univ_list <- lapply(cell_names, function(x) cox_univ(x,immune_surv))
univ_df <- bind_rows(univ_list)


univ_df$Pvalue_FDR <- p.adjust(univ_df$Pvalue_raw, method = "fdr")
univ_df <- univ_df %>%
  mutate(
    Star_FDR = sapply(Pvalue_FDR, get_sig_star),
    Sig_FDR = ifelse(Pvalue_FDR < 0.05, "sig", "ns")
  )
write.csv(univ_df,"out/Immune_Univariate_COX_FDR.csv",row.names=F)


sig_immune <- univ_df %>% filter(Pvalue_FDR < 0.05) %>% pull(Variable)



p_forest_univ <- ggplot(univ_df,aes(y=Variable,x=HR,xmin=HR_low,xmax=HR_high))+
  geom_vline(xintercept=1,lty=2,col="gray30")+
  geom_errorbar(orientation = "y", width=0.3)+
  geom_point(aes(fill=Sig_FDR),shape=21,size=3)+
  geom_text(aes(label=Star_FDR, x=HR_high*1.1), hjust=0, size=3.5)+
  scale_fill_manual(values=c("sig"="#D73027","ns"="#4575B4"))+
  scale_x_log10()+
  labs(x="Hazard Ratio(log scale)",y=NULL,fill="FDR P < 0.05")+
  theme_bw()+theme(legend.position="bottom")
ggsave("out/Immune_UnivCox_Forest_FDR.pdf",p_forest_univ,width=10,height=8,dpi=600)


multi_all = NULL
fit_multi = NULL
if(length(sig_immune)>=1){
  sig_wrap <- paste0("`",sig_immune,"`")
  form_multi <- as.formula(paste("Surv(OS.time,OS) ~",paste(sig_wrap,collapse="+")))
  fit_multi <- coxph(form_multi,data=immune_surv)
  sum_multi <- summary(fit_multi)
  
  multi_res <- as.data.frame(sum_multi$coefficients) %>% rownames_to_column("Variable")
  multi_conf <- as.data.frame(sum_multi$conf.int[,c(1,3,4)]) %>%
    rownames_to_column("Variable") %>%
    mutate(Variable = str_remove_all(Variable,"`"))
  colnames(multi_conf) <- c("Variable","HR","HR_low","HR_high")
  
  multi_all <- left_join(multi_conf,multi_res,by="Variable")
  multi_all$Pvalue_raw = multi_all[,5]
  multi_all <- drop_na(multi_all, Pvalue_raw)
  multi_all$Pvalue_FDR = p.adjust(multi_all$Pvalue_raw, method = "fdr")
  multi_all <- multi_all %>%
    mutate(
      Star_FDR = sapply(Pvalue_FDR, get_sig_star),
      Sig_FDR = ifelse(Pvalue_FDR < 0.05, "sig", "ns")
    )
  write.csv(multi_all,"out/Immune_Multivariate_COX_FDR.csv",row.names=F)
  

  p_forest_multi <- ggplot(multi_all,aes(y=Variable,x=HR,xmin=HR_low,xmax=HR_high))+
    geom_vline(xintercept=1,lty=2)+
    geom_errorbar(orientation = "y",width=0.3)+
    geom_point(aes(fill=Sig_FDR),size=3,shape=21)+
    geom_text(aes(label=Star_FDR, x=HR_high*1.08), hjust=0, size=3.5)+
    scale_fill_manual(values=c("sig"="#D73027","ns"="#737373"))+
    scale_x_log10()+
    labs(x="HR(log scale)",y=NULL,fill="FDR P < 0.05")+
    theme_bw()
  ggsave("out/Immune_MultiCox_Forest_FDR.pdf",p_forest_multi,width=10,height=6,dpi=600)
}


cat("\n=== surival ===\n")
if(length(sig_immune) >= 1 && !is.null(fit_multi)){
  coef_vec <- coef(fit_multi)
  
  clean_names <- str_remove_all(names(coef_vec), "`")
  names(coef_vec) <- clean_names
  
  
  full_vars <- names(coef_vec)
  risk_data <- immune_surv[, full_vars]
  

  immune_surv$ImmuneRiskScore <- as.matrix(risk_data) %*% as.numeric(coef_vec)
  

  immune_surv$RiskGroup <- ifelse(
    immune_surv$ImmuneRiskScore > median(immune_surv$ImmuneRiskScore, na.rm=T),
    "HighRisk", "LowRisk"
  )
  

  immune_surv_clean <- immune_surv[!is.na(immune_surv$OS.time) & immune_surv$OS.time > 0, ]
  cat("survival：", nrow(immune_surv_clean), "\n")
  print(table(immune_surv_clean$RiskGroup))
  
  fit_km <- survfit(Surv(OS.time, OS) ~ RiskGroup, data = immune_surv_clean)
  

  pdf(file.path("out", "ImmuneRiskScore_KM_WithRiskTable.pdf"), width = 10, height = 7.5)
  p_km <- ggsurvplot(
    fit_km,
    data = immune_surv_clean,
    pval = TRUE,
    conf.int = FALSE,
    palette = c("#F2AA9D","#67B26F"),
    legend = "bottom",
    xlab = "Time(days)",
    ylab = "Survival probability",
    title = "Survival: High vs Low Immune Risk Score",
    risk.table = TRUE,
    risk.table.y.text.col = TRUE,
    risk.table.height = 0.25,
    break.time.by = 1000,
    ggtheme = theme_bw()
  )
  print(p_km)
  dev.off()
  

  surv_p_immune <- surv_pvalue(fit = fit_km)
  write.table(surv_p_immune, file.path("out", "ImmuneRiskScore_survival_pvalue.txt"), quote = F, sep = "\t", row.names = F)
}



immune_surv$ImmuneScore <- rowMeans(immune_surv[,cell_names], na.rm=TRUE)


wt <- wilcox.test(ImmuneScore ~ group, data = immune_surv)
p_raw <- wt$p.value
# FDR
p_fdr <- p.adjust(p_raw, method = "fdr")

get_fdr_star <- function(fdr){
  if(is.na(fdr)) return("")
  if(fdr < 0.0001) return("***")
  if(fdr < 0.01) return("**")
  if(fdr < 0.05) return("*")
  return("")
}
star <- get_fdr_star(p_fdr)

y_max_total <- max(immune_surv$ImmuneScore, na.rm = TRUE)
star_y_pos <- y_max_total * 1.05

p_box <- ggplot(immune_surv, aes(x = group, y = ImmuneScore, fill = group)) +
  geom_violin(scale = "width", width = 0.7, alpha = 0.6, position = position_dodge(0.9)) +
  geom_boxplot(width = 0.12, outlier.shape = NA, position = position_dodge(0.9)) +
  scale_fill_manual(values = c("Normal" = "#3498db", "Tumor" = "#e74c3c")) +
  geom_text(aes(x = 1.5, y = star_y_pos, label = star), inherit.aes = FALSE, size = 5) +
  labs(
    x = "Group", 
    y = "Total ssGSEA Immune Score",
    title = "Overall Immune Score Distribution: Normal vs Tumor",
    caption = "Note: Wilcoxon rank-sum test, FDR adjusted; * FDR<0.05, ** FDR<0.01, *** FDR<0.0001"
  ) +
  theme_bw(base_size = 12) + 
  theme(
    legend.position = "none", 
    plot.caption = element_text(hjust = 0.5, size = 10)
  )

ggsave("out/ImmuneScore_TumorNormal_violin_box.pdf", p_box, width = 6, height = 8, dpi = 600)




library(linkET)
library(tidyverse)
library(reshape2)
library(scales)

gene_matrix <- genes_expr[,1:10]
immune_matrix <- as.data.frame(t(ssgsea_scores))

cor_cell <- correlate(immune_matrix, method = "spearman")

p_raw_vec <- as.vector(cor_cell$p)
p_fdr_vec <- p.adjust(p_raw_vec, method = "fdr")
p_fdr_mat <- matrix(
  p_fdr_vec,
  nrow = nrow(cor_cell$p),
  ncol = ncol(cor_cell$p),
  dimnames = dimnames(cor_cell$p)
)
cor_cell$p <- p_fdr_mat


fdr_mark_fun <- function(p){
  if(is.na(p)) return("")
  if(p < 0.0001) return("***")
  if(p < 0.01) return("**")
  if(p < 0.05) return("*")
  return("")
}

cor_gene_immune <- correlate(gene_matrix, immune_matrix, method = "spearman")
edge_df <- melt(cor_gene_immune$r, varnames = c("Gene","Cell"), value.name = "rho") %>%
  left_join(melt(cor_gene_immune$p, varnames = c("Gene","Cell"), value.name = "p.value"), by = c("Gene","Cell")) %>%
  filter(abs(rho) > 0.2) %>%  
  mutate(AbsRho = abs(rho), Direction = ifelse(rho>0,"Positive","Negative"))

ink <- "#17213A"
muted <- "#687386"
pos_col <- "#E88B2D"
neg_col <- "#078C80"


p <- qcorrplot(cor_cell, type = "lower", diag = TRUE, grid_col = "white", grid_size = 0.35) +
  geom_square(aes(fill = r), color = "white", size = 0.3) +
  geom_mark(
    aes(pvalue = p),
    only_mark = TRUE,
    mark_fun = fdr_mark_fun,  # 使用自定义FDR星号函数
    size = 3, color = ink, fontface = "bold"
  ) +
  geom_couple(
    data = edge_df,
    aes(from = Gene, to = Cell, colour = Direction, size = AbsRho), # from=基因，to=免疫
    curvature = nice_curvature(0.12),
    nudge_x = 0.42,
    label.size = 5.2, label.colour = ink, label.fontface = "bold", alpha = 0.86
  ) +
  scale_fill_gradient2(low="#2D6FAB",mid="#F8F9FB",high="#D54D3D",midpoint=0,limits=c(-1,1),oob=squish,name="Cell-cell\ncorrelation") +
  scale_color_manual(values=c(Positive=pos_col,Negative=neg_col),name="Gene-cell\nassociation") +
  scale_size_continuous(range=c(0.20,0.35),breaks=c(0.20,0.25,0.30,0.35),name="abs(rho)") +
  labs(
    title="Gene-immune cell association map",
    subtitle="linkET qcorrplot + geom_couple; arcs indicate significant gene-cell Spearman associations\n*: FDR < 0.05; **: FDR < 0.01; ***: FDR < 0.0001",
    x=NULL,y=NULL
  ) +
  theme_minimal(base_size=10) +
  theme(
    plot.background=element_rect(fill="white",NA),
    panel.background=element_rect(fill="#FBFCFE",NA),
    panel.grid=element_blank(),
    plot.title=element_text(face="bold",color=ink,size=15),
    plot.subtitle=element_text(color=muted,size=9.4,margin=margin(b=8)),
    axis.text.x=element_text(angle=55,hjust=1,vjust=1,color="#263242",size=9),
    axis.text.y=element_text(color="#263242",size=9),
    legend.position="right",
    legend.title=element_text(face="bold",color=ink,size=8.8),
    legend.text=element_text(color="#263242",size=8.3),
    plot.margin=margin(10,40,10,10)
  )

ggsave("out/linkET_gene_immune_cell_network.pdf",p,width=12.2,height=7.5,dpi=300)