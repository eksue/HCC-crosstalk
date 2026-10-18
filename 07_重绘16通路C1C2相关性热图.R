# =============================================================================
# TCGA-LIHC C1/C2亚型：16条Hallmark通路的组内Spearman相关性热图
#
# 分析目的：
#   使用与07_04小提琴图完全相同的16条通路，分别在C1和C2亚型内部计算
#   样本层面的Spearman相关系数，以便比较两种分子亚型的通路协同模式。
#
# 输入：
#   ssGSEA_AllSample_ScoreWithCluster.csv
#   - 每行为一个TCGA-LIHC肿瘤样本；Cluster为C1/C2；其余目标列为通路得分。
#
# 输出：
#   07_05_LIHCexp_Pathway_Corr_C1C2.pdf
#   07_05_LIHCexp_Pathway_Corr_C1C2.tiff
#   07_05_16pathway_Spearman_C1.csv
#   07_05_16pathway_Spearman_C2.csv
# =============================================================================

rm(list = ls())
options(stringsAsFactors = FALSE)

suppressPackageStartupMessages({
  library(corrplot)
  library(ragg)
  library(svglite)
})

project_dir <- "D:/codexworkplace/Project_02_肝细胞癌通路串扰相关分析"
out_dir <- file.path(project_dir, "output", "2.4_分子分型分析",
                     "source_code_full_run_23gene", "out")
qa_dir <- file.path(project_dir, "output", "2.4_分子分型分析", "qa")
dir.create(qa_dir, recursive = TRUE, showWarnings = FALSE)

score_file <- file.path(out_dir, "ssGSEA_AllSample_ScoreWithCluster.csv")
stopifnot(file.exists(score_file))

# 固定为07_04最终版本的16条通路，并保持相同展示顺序，便于两张图直接对照。
pathway_order <- c(
  "HALLMARK_TNFA_SIGNALING_VIA_NFKB",
  "HALLMARK_ANGIOGENESIS",
  "HALLMARK_APOPTOSIS",
  "HALLMARK_FATTY_ACID_METABOLISM",
  "HALLMARK_DNA_REPAIR",
  "HALLMARK_EPITHELIAL_MESENCHYMAL_TRANSITION",
  "HALLMARK_G2M_CHECKPOINT",
  "HALLMARK_MTORC1_SIGNALING",
  "HALLMARK_INFLAMMATORY_RESPONSE",
  "HALLMARK_NOTCH_SIGNALING",
  "HALLMARK_P53_PATHWAY",
  "HALLMARK_PI3K_AKT_MTOR_SIGNALING",
  "HALLMARK_INTERFERON_GAMMA_RESPONSE",
  "HALLMARK_WNT_BETA_CATENIN_SIGNALING",
  "HALLMARK_IL2_STAT5_SIGNALING",
  "HALLMARK_TGF_BETA_SIGNALING"
)

scores <- read.csv(score_file, check.names = FALSE)
missing_pathways <- setdiff(pathway_order, names(scores))
if (length(missing_pathways) > 0L) {
  stop("ssGSEA得分表缺少通路：", paste(missing_pathways, collapse = ", "))
}
if (!"Cluster" %in% names(scores) || any(!scores$Cluster %in% c("C1", "C2"))) {
  stop("Cluster列必须仅包含C1和C2。")
}

# 每个亚型内以样本为独立观测，计算16条通路两两Spearman相关性。
c1_scores <- scores[scores$Cluster == "C1", pathway_order, drop = FALSE]
c2_scores <- scores[scores$Cluster == "C2", pathway_order, drop = FALSE]
corr_c1 <- cor(c1_scores, method = "spearman", use = "pairwise.complete.obs")
corr_c2 <- cor(c2_scores, method = "spearman", use = "pairwise.complete.obs")

write.csv(data.frame(Pathway = rownames(corr_c1), corr_c1, check.names = FALSE),
          file.path(out_dir, "07_05_16pathway_Spearman_C1.csv"), row.names = FALSE)
write.csv(data.frame(Pathway = rownames(corr_c2), corr_c2, check.names = FALSE),
          file.path(out_dir, "07_05_16pathway_Spearman_C2.csv"), row.names = FALSE)

# 绘图使用规范缩写和垂直标签，避免16条长名称相互遮挡；
# 两份相关系数CSV仍完整保留Hallmark标准名称，保证结果可追溯。
display_labels <- c(
  "TNFA VIA NFKB", "ANGIOGENESIS", "APOPTOSIS", "FATTY ACID METAB.",
  "DNA REPAIR", "EMT", "G2M CHECKPOINT", "MTORC1 SIGNALING",
  "INFLAMMATORY RESP.", "NOTCH SIGNALING", "P53 PATHWAY",
  "PI3K AKT MTOR", "IFN GAMMA RESP.", "WNT BETA CATENIN",
  "IL2 STAT5 SIGNALING", "TGF BETA SIGNALING"
)
rownames(corr_c1) <- colnames(corr_c1) <- display_labels
rownames(corr_c2) <- colnames(corr_c2) <- display_labels

corr_colors <- colorRampPalette(c("#2166AC", "#67A9CF", "#F7F7F7",
                                  "#EF8A62", "#B2182B"))(200)

draw_correlation_figure <- function() {
  old_par <- par(no.readonly = TRUE)
  on.exit(par(old_par), add = TRUE)
  par(mfrow = c(1, 2), oma = c(3, 1, 3, 1), family = "sans")

  corrplot(
    corr_c1, method = "color", type = "upper", diag = FALSE,
    col = corr_colors, addCoef.col = "black", number.cex = 0.50,
    tl.col = "black", tl.cex = 0.62, tl.srt = 90, tl.offset = 0.35,
    cl.pos = "n",
    title = sprintf("C1 (n = %d)", nrow(c1_scores)), mar = c(1, 1, 3, 4)
  )

  corrplot(
    corr_c2, method = "color", type = "upper", diag = FALSE,
    col = corr_colors, addCoef.col = "black", number.cex = 0.50,
    tl.col = "black", tl.cex = 0.62, tl.srt = 90, tl.offset = 0.35,
    cl.pos = "n",
    title = sprintf("C2 (n = %d)", nrow(c2_scores)), mar = c(1, 1, 3, 4)
  )

  mtext("Spearman correlations among 16 Hallmark pathways",
        outer = TRUE, side = 3, line = 1, cex = 1.25, font = 2)
  mtext("Blue: negative correlation    White: no correlation    Red: positive correlation",
        outer = TRUE, side = 1, line = 1.2, cex = 0.82)
}

pdf_file <- file.path(out_dir, "07_05_LIHCexp_Pathway_Corr_C1C2.pdf")
tiff_file <- file.path(out_dir, "07_05_LIHCexp_Pathway_Corr_C1C2.tiff")

# 最终PDF使用标准矢量设备，保证相关系数和通路名称保持可选择文本。
grDevices::pdf(pdf_file, width = 22, height = 11, family = "Helvetica")
draw_correlation_figure()
dev.off()

# QA专用Cairo PDF和SVG不作为最终交付文件，仅用于检查文字可编辑性和设备一致性。
cairo_qa_file <- file.path(qa_dir, "07_05_16pathway_C1C2_Cairo_QA.pdf")
grDevices::cairo_pdf(cairo_qa_file, width = 22, height = 11, family = "Arial")
draw_correlation_figure()
dev.off()

svg_qa_file <- file.path(qa_dir, "07_05_16pathway_C1C2_QA.svg")
svglite(svg_qa_file, width = 22, height = 11, system_fonts = list(sans = "Arial"))
draw_correlation_figure()
dev.off()

# 600 dpi TIFF用于投稿排版中的高分辨率栅格版本。
ragg::agg_tiff(tiff_file, width = 22, height = 11, units = "in", res = 600,
               compression = "lzw", background = "white")
draw_correlation_figure()
dev.off()

cat("Completed: 16 pathways; C1 =", nrow(c1_scores), "; C2 =", nrow(c2_scores), "\n")
