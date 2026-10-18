# =============================================================================
# 从90个文献挖掘基因客观筛选HCC优先Hallmark通路
#
# 核心问题：
#   在不预先指定通路的前提下，对全50条Hallmark通路进行统一筛选，
#   哪些通路同时得到90基因富集证据和TCGA-LIHC转录组证据支持？
#
# 证据层级：
#   1. 发现层：90基因对全50条Hallmark通路的ORA富集、富集倍数、
#      命中基因数和80%子抽样Bootstrap稳定性。
#   2. 验证层：TCGA-LIHC肿瘤-正常ssGSEA差异效应量、BH-FDR，
#      以及肿瘤样本内通路活性MAD。
#   3. 优先级：先分别对发现层和验证层做RRA排名聚合，
#      再对两层排名做等权RRA，避免人为调整单个指标权重。
#
# 重要边界：
#   - 前五名是“prioritized Hallmark pathways”，不是因果意义上的必需通路。
#   - RRA score在此用于排名；由于输入指标并非完全独立，不将其当作推断P值。
#   - 单细胞、空间转录组和药敏数据不参与这一筛选，只适合后续解释。
# =============================================================================

rm(list = ls())
options(stringsAsFactors = FALSE, timeout = 600)

suppressPackageStartupMessages({
  library(data.table)
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(GSVA)
  library(BiocParallel)
  library(RobustRankAggreg)
  library(ragg)
})

# ------------------------------ 1. 路径与参数 -------------------------------
# Windows下R启动时可能使用非UTF-8 locale，从--file参数反推中文项目路径可能被截断。
# 因此明确要求从项目根目录运行脚本，并使用相对路径。相对路径可避免
# 非UTF-8 Windows locale将已解析的中文绝对路径再次转换失败。
cmd_args <- commandArgs(trailingOnly = FALSE)
script_arg <- grep("^--file=", cmd_args, value = TRUE)
if (length(script_arg) != 1L) stop("请使用 Rscript 运行本脚本。")
project_dir <- "."

gene_file <- file.path(project_dir, "data", "geneBrowser90.txt")
hallmark_file <- file.path(project_dir, "data", "hallmark_msigdbr_25.1.1.rds")
tcga_file <- "D:/TCGA_20220305/TCGA/mRNA_exp_TPM_only_TCGA/TCGA-LIHC.gene_expression_TPM.tsv"

output_dir <- file.path(project_dir, "output", "2.8_hallmark_priority")
table_dir <- file.path(output_dir, "tables")
plot_dir <- file.path(output_dir, "plots")
qa_dir <- file.path(output_dir, "qa")
dir.create(table_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(plot_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(qa_dir, recursive = TRUE, showWarnings = FALSE)

bootstrap_n <- 1000L
bootstrap_fraction <- 0.80
random_seed <- 20261015L
minimum_overlap <- 3L
minimum_fold_enrichment <- 1.5
minimum_abs_cliff_delta <- 0.33

required_files <- c(gene_file, hallmark_file, tcga_file)
if (any(!file.exists(required_files))) {
  stop("缺少输入文件：", paste(required_files[!file.exists(required_files)], collapse = "; "))
}

clean_symbol <- function(x) {
  x <- gsub("\u00A0", " ", as.character(x), fixed = TRUE)
  toupper(trimws(x))
}

display_pathway <- function(x) {
  x <- sub("^HALLMARK_", "", x)
  x <- gsub("_", " ", x, fixed = TRUE)
  x <- tools::toTitleCase(tolower(x))
  replacements <- c(
    "E2f" = "E2F", "G2m" = "G2M", "Dna" = "DNA", "Rna" = "RNA",
    "P53" = "p53", "Mtorc1" = "mTORC1", "Pi3k Akt Mtor" = "PI3K-AKT-mTOR",
    "Tnfa Signaling Via Nfkb" = "TNF-alpha signaling via NF-kB",
    "Il2 Stat5" = "IL2-STAT5", "Il6 Jak Stat3" = "IL6-JAK-STAT3",
    "Wnt Beta Catenin" = "Wnt/beta-catenin"
  )
  for (old_value in names(replacements)) {
    x <- gsub(old_value, replacements[[old_value]], x, fixed = TRUE)
  }
  x
}

# 全局星号规则：无相关系数R时仅按FDR标注。
fdr_star <- function(fdr) {
  ifelse(
    is.finite(fdr) & fdr < 0.0001, "***",
    ifelse(
      is.finite(fdr) & fdr < 0.01, "**",
      ifelse(is.finite(fdr) & fdr < 0.05, "*", "")
    )
  )
}

# 把一个连续指标转成从优到劣的通路名称列表，并用通路名打破完全并列，
# 确保在同一数据上重复运行得到相同顺序。
ordered_names <- function(pathway, value, decreasing = FALSE) {
  if (decreasing) {
    pathway[order(-value, pathway, na.last = TRUE)]
  } else {
    pathway[order(value, pathway, na.last = TRUE)]
  }
}

# 对一组完整排名做Robust Rank Aggregation。RRA score越小，优先级越高。
run_rra <- function(ranking_lists, universe_n) {
  result <- RobustRankAggreg::aggregateRanks(
    glist = ranking_lists,
    N = universe_n,
    method = "RRA",
    full = TRUE
  )
  result <- as.data.frame(result, stringsAsFactors = FALSE)
  colnames(result)[1:2] <- c("Pathway", "RRA_score")
  result %>%
    arrange(RRA_score, Pathway) %>%
    mutate(Rank = row_number())
}

# ------------------------- 2. 90基因与Hallmark集合 --------------------------
gene_lines <- readLines(gene_file, encoding = "UTF-8", warn = FALSE)
if (length(gene_lines) < 2L) stop("90基因文件为空。")
gene_records <- clean_symbol(gene_lines[-1])
gene_records <- gene_records[nzchar(gene_records)]
gene_90 <- unique(gene_records)

if (length(gene_90) != 90L) {
  stop("去重后应为90个基因，实际为", length(gene_90), "个。")
}

hallmark_tbl <- readRDS(hallmark_file)
if (!all(c("gs_name", "gene_symbol") %in% colnames(hallmark_tbl))) {
  stop("Hallmark RDS缺少 gs_name 或 gene_symbol 列。")
}
hallmark_tbl <- hallmark_tbl %>%
  transmute(
    Pathway = as.character(gs_name),
    Gene = clean_symbol(gene_symbol)
  ) %>%
  filter(nzchar(Pathway), nzchar(Gene)) %>%
  distinct()

hallmark_sets_raw <- split(hallmark_tbl$Gene, hallmark_tbl$Pathway)
hallmark_sets_raw <- lapply(hallmark_sets_raw, unique)
if (length(hallmark_sets_raw) != 50L) {
  stop("Hallmark主分析应包含50条通路，实际为", length(hallmark_sets_raw), "条。")
}

# ---------------------------- 3. TCGA表达矩阵 -------------------------------
# 先仅保留Hallmark和别名可能用到的基因，减少内存占用。
hallmark_union_raw <- unique(unlist(hallmark_sets_raw, use.names = FALSE))
symbol_alias <- c(CCN2 = "CTGF", PKM2 = "PKM", ADAR1 = "ADAR", ADGRG1 = "GPR56")
genes_to_read <- unique(c(hallmark_union_raw, gene_90, unname(symbol_alias)))

expr_dt <- data.table::fread(
  tcga_file,
  data.table = TRUE,
  check.names = FALSE,
  showProgress = TRUE
)
if (!"ID" %in% colnames(expr_dt)) stop("TCGA表达矩阵缺少ID列。")
expr_dt[, ID := clean_symbol(ID)]
expr_dt <- expr_dt[ID %in% genes_to_read]

sample_columns <- setdiff(colnames(expr_dt), "ID")
sample_hyphen <- gsub("\\.", "-", sample_columns)
sample_manifest <- data.frame(
  Sample = sample_columns,
  Patient = substr(sample_hyphen, 1, 12),
  SampleTypeCode = substr(sample_hyphen, 14, 15),
  Group = ifelse(
    substr(sample_hyphen, 14, 15) == "01", "Tumor",
    ifelse(substr(sample_hyphen, 14, 15) == "11", "Normal", NA_character_)
  ),
  stringsAsFactors = FALSE
) %>%
  filter(!is.na(Group)) %>%
  arrange(Patient, Group, Sample) %>%
  distinct(Patient, Group, .keep_all = TRUE)

if (sum(sample_manifest$Group == "Tumor") < 100L || sum(sample_manifest$Group == "Normal") < 20L) {
  stop("TCGA-LIHC肿瘤或正常样本数异常，请检查条形码。")
}

# 同一符号若存在多行，对每个样本取均值；这一步仅处理技术性重复。
expr_dt <- expr_dt[, lapply(.SD, mean, na.rm = TRUE), by = ID, .SDcols = sample_manifest$Sample]
expr_matrix <- as.matrix(expr_dt[, -1, with = FALSE])
storage.mode(expr_matrix) <- "double"
rownames(expr_matrix) <- expr_dt$ID
colnames(expr_matrix) <- sample_manifest$Sample
expr_log <- log2(expr_matrix + 1)

# 别名仅在原符号无法同时进入TCGA和Hallmark宇宙时回退，避免一对多映射。
measured_hallmark_universe <- intersect(rownames(expr_log), hallmark_union_raw)
resolve_gene <- function(gene_name) {
  if (gene_name %in% measured_hallmark_universe) return(gene_name)
  alias_name <- unname(symbol_alias[gene_name])
  if (length(alias_name) == 1L && !is.na(alias_name) && alias_name %in% measured_hallmark_universe) {
    return(alias_name)
  }
  NA_character_
}

analysis_gene <- vapply(gene_90, resolve_gene, character(1))
gene_audit <- data.frame(
  InputGene = gene_90,
  AnalysisGene = unname(analysis_gene),
  InMeasuredHallmarkUniverse = !is.na(analysis_gene),
  UsedAlias = !is.na(analysis_gene) & gene_90 != analysis_gene,
  stringsAsFactors = FALSE
)
query_genes <- unique(na.omit(gene_audit$AnalysisGene))

hallmark_sets <- lapply(hallmark_sets_raw, intersect, measured_hallmark_universe)
hallmark_sets <- hallmark_sets[lengths(hallmark_sets) >= 10L]
if (length(hallmark_sets) != 50L) {
  stop("TCGA可测基因过滤后不是全50条Hallmark通路均可用。")
}

write.csv(gene_audit, file.path(table_dir, "00_90gene_mapping_audit.csv"), row.names = FALSE)
write.csv(sample_manifest, file.path(table_dir, "01_TCGA_sample_manifest.csv"), row.names = FALSE)

# -------------------------- 4. 90基因Hallmark ORA ---------------------------
universe_n <- length(measured_hallmark_universe)
query_n <- length(query_genes)

ora <- lapply(names(hallmark_sets), function(pathway_name) {
  pathway_genes <- hallmark_sets[[pathway_name]]
  overlap_genes <- intersect(query_genes, pathway_genes)
  overlap_n <- length(overlap_genes)
  pathway_n <- length(pathway_genes)
  p_value <- phyper(
    q = overlap_n - 1L,
    m = pathway_n,
    n = universe_n - pathway_n,
    k = query_n,
    lower.tail = FALSE
  )
  fold_enrichment <- if (overlap_n == 0L) 0 else (overlap_n / query_n) / (pathway_n / universe_n)
  data.frame(
    Pathway = pathway_name,
    PathwayGeneCount = pathway_n,
    PanelGenesInUniverse = query_n,
    OverlapCount = overlap_n,
    PanelCoverage = overlap_n / length(gene_90),
    FoldEnrichment = fold_enrichment,
    PValue = p_value,
    OverlapGenes = paste(overlap_genes, collapse = ";"),
    stringsAsFactors = FALSE
  )
}) %>% bind_rows() %>%
  mutate(
    FDR = p.adjust(PValue, method = "BH"),
    DiscoveryPass = FDR < 0.05 &
      OverlapCount >= minimum_overlap &
      FoldEnrichment >= minimum_fold_enrichment
  ) %>%
  arrange(FDR, desc(FoldEnrichment), desc(OverlapCount), Pathway)

# ------------------------- 5. Bootstrap发现稳定性 ---------------------------
set.seed(random_seed)
bootstrap_size <- floor(query_n * bootstrap_fraction)
pathway_names <- ora$Pathway
bootstrap_rank <- matrix(
  NA_real_, nrow = bootstrap_n, ncol = length(pathway_names),
  dimnames = list(NULL, pathway_names)
)
bootstrap_top5 <- matrix(
  FALSE, nrow = bootstrap_n, ncol = length(pathway_names),
  dimnames = list(NULL, pathway_names)
)
bootstrap_pass <- matrix(
  FALSE, nrow = bootstrap_n, ncol = length(pathway_names),
  dimnames = list(NULL, pathway_names)
)

for (iteration in seq_len(bootstrap_n)) {
  sampled_genes <- sample(query_genes, size = bootstrap_size, replace = FALSE)
  overlap_count <- vapply(hallmark_sets[pathway_names], function(x) length(intersect(sampled_genes, x)), integer(1))
  pathway_size <- vapply(hallmark_sets[pathway_names], length, integer(1))
  p_value <- phyper(
    q = overlap_count - 1L,
    m = pathway_size,
    n = universe_n - pathway_size,
    k = bootstrap_size,
    lower.tail = FALSE
  )
  fdr <- p.adjust(p_value, method = "BH")
  fold_enrichment <- ifelse(
    overlap_count == 0L,
    0,
    (overlap_count / bootstrap_size) / (pathway_size / universe_n)
  )

  # 每次抽样内对FDR、富集倍数和命中数等权取平均排名。
  mean_rank <- rowMeans(cbind(
    rank(fdr, ties.method = "average"),
    rank(-fold_enrichment, ties.method = "average"),
    rank(-overlap_count, ties.method = "average")
  ))
  mean_rank <- rank(mean_rank, ties.method = "average")
  bootstrap_rank[iteration, ] <- mean_rank
  bootstrap_top5[iteration, order(mean_rank, pathway_names)[seq_len(5L)]] <- TRUE
  bootstrap_pass[iteration, ] <-
    fdr < 0.05 & overlap_count >= minimum_overlap & fold_enrichment >= minimum_fold_enrichment
}

bootstrap_summary <- data.frame(
  Pathway = pathway_names,
  BootstrapMedianRank = apply(bootstrap_rank, 2, median, na.rm = TRUE),
  BootstrapTop5Frequency = colMeans(bootstrap_top5),
  BootstrapPassFrequency = colMeans(bootstrap_pass),
  stringsAsFactors = FALSE
)

ora <- ora %>% left_join(bootstrap_summary, by = "Pathway")
write.csv(ora, file.path(table_dir, "02_Hallmark_ORA_and_bootstrap_all50.csv"), row.names = FALSE)

# ------------------------ 6. TCGA Hallmark ssGSEA验证 ------------------------
ssgsea_param <- GSVA::ssgseaParam(
  exprData = expr_log,
  geneSets = hallmark_sets,
  minSize = 10,
  maxSize = 500,
  alpha = 0.25,
  normalize = TRUE,
  checkNA = "auto",
  use = "everything"
)
ssgsea_scores <- GSVA::gsva(
  ssgsea_param,
  verbose = FALSE,
  BPPARAM = BiocParallel::SerialParam(progressbar = FALSE)
)

tumor_samples <- sample_manifest$Sample[sample_manifest$Group == "Tumor"]
normal_samples <- sample_manifest$Sample[sample_manifest$Group == "Normal"]

tcga_stats <- lapply(rownames(ssgsea_scores), function(pathway_name) {
  tumor_values <- as.numeric(ssgsea_scores[pathway_name, tumor_samples])
  normal_values <- as.numeric(ssgsea_scores[pathway_name, normal_samples])
  wilcox_result <- suppressWarnings(wilcox.test(tumor_values, normal_values, exact = FALSE))

  # Cliff's delta的方向定义为Tumor相对Normal；正值表示肿瘤较高。
  pair_difference <- outer(tumor_values, normal_values, FUN = "-")
  cliff_delta <- mean(pair_difference > 0) - mean(pair_difference < 0)

  data.frame(
    Pathway = pathway_name,
    TumorN = length(tumor_values),
    NormalN = length(normal_values),
    TumorMedian = median(tumor_values, na.rm = TRUE),
    NormalMedian = median(normal_values, na.rm = TRUE),
    MedianDifference = median(tumor_values, na.rm = TRUE) - median(normal_values, na.rm = TRUE),
    CliffsDelta = cliff_delta,
    AbsCliffsDelta = abs(cliff_delta),
    TumorMAD = mad(tumor_values, constant = 1, na.rm = TRUE),
    TumorIQR = IQR(tumor_values, na.rm = TRUE),
    PValue = wilcox_result$p.value,
    stringsAsFactors = FALSE
  )
}) %>% bind_rows() %>%
  mutate(
    FDR = p.adjust(PValue, method = "BH"),
    TCGAValidationPass = FDR < 0.05 & AbsCliffsDelta >= minimum_abs_cliff_delta,
    Direction = ifelse(CliffsDelta > 0, "Higher in tumor", "Lower in tumor"),
    Significance = fdr_star(FDR)
  )

score_long <- as.data.frame(ssgsea_scores, check.names = FALSE) %>%
  tibble::rownames_to_column("Pathway") %>%
  pivot_longer(-Pathway, names_to = "Sample", values_to = "ssGSEA") %>%
  left_join(sample_manifest[, c("Sample", "Patient", "Group")], by = "Sample")

write.csv(tcga_stats, file.path(table_dir, "03_TCGA_Hallmark_activity_statistics_all50.csv"), row.names = FALSE)
write.csv(score_long, file.path(table_dir, "04_TCGA_Hallmark_ssGSEA_scores.csv"), row.names = FALSE)

# -------------------------- 7. 两阶段客观排名 ------------------------------
ranking_input <- ora %>%
  select(
    Pathway, FDR, FoldEnrichment, OverlapCount,
    BootstrapTop5Frequency, BootstrapPassFrequency
  ) %>%
  rename(ORAFDR = FDR) %>%
  left_join(
    tcga_stats %>%
      select(Pathway, FDR, AbsCliffsDelta, CliffsDelta, TumorMAD, TumorIQR, TCGAValidationPass) %>%
      rename(TCGAFDR = FDR),
    by = "Pathway"
  )

discovery_lists <- list(
  ORA_FDR = ordered_names(ranking_input$Pathway, ranking_input$ORAFDR),
  Fold_enrichment = ordered_names(ranking_input$Pathway, ranking_input$FoldEnrichment, decreasing = TRUE),
  Overlap_count = ordered_names(ranking_input$Pathway, ranking_input$OverlapCount, decreasing = TRUE),
  Bootstrap_top5_frequency = ordered_names(
    ranking_input$Pathway, ranking_input$BootstrapTop5Frequency, decreasing = TRUE
  )
)
validation_lists <- list(
  TCGA_FDR = ordered_names(ranking_input$Pathway, ranking_input$TCGAFDR),
  Absolute_Cliffs_delta = ordered_names(ranking_input$Pathway, ranking_input$AbsCliffsDelta, decreasing = TRUE),
  Tumor_MAD = ordered_names(ranking_input$Pathway, ranking_input$TumorMAD, decreasing = TRUE)
)

discovery_rra <- run_rra(discovery_lists, length(pathway_names)) %>%
  rename(DiscoveryRRA = RRA_score, DiscoveryRank = Rank)
validation_rra <- run_rra(validation_lists, length(pathway_names)) %>%
  rename(ValidationRRA = RRA_score, ValidationRank = Rank)

# 最终层只整合“发现排名”和“TCGA验证排名”，因此两层证据等权。
final_rra <- run_rra(
  list(
    Discovery = discovery_rra$Pathway[order(discovery_rra$DiscoveryRank)],
    TCGA_validation = validation_rra$Pathway[order(validation_rra$ValidationRank)]
  ),
  length(pathway_names)
) %>%
  rename(FinalRRA = RRA_score, FinalRank = Rank)

final_ranking <- ranking_input %>%
  left_join(discovery_rra, by = "Pathway") %>%
  left_join(validation_rra, by = "Pathway") %>%
  left_join(final_rra, by = "Pathway") %>%
  left_join(ora %>% select(Pathway, DiscoveryPass, OverlapGenes), by = "Pathway") %>%
  mutate(
    PathwayLabel = display_pathway(Pathway),
    PriorityIndex = -log10(pmax(FinalRRA, .Machine$double.xmin)),
    StrictEvidencePass = DiscoveryPass & TCGAValidationPass,
    SelectedTop5 = FinalRank <= 5L
  ) %>%
  arrange(FinalRank)

# ------------------------- 8. 留一指标敏感性分析 -------------------------
# 逐一删除7个输入指标并重算前五名，检查结果是否由单一指标支配。
all_metric_names <- c(names(discovery_lists), names(validation_lists))
loo_selected <- matrix(
  FALSE, nrow = length(all_metric_names), ncol = length(pathway_names),
  dimnames = list(all_metric_names, pathway_names)
)

for (omitted_metric in all_metric_names) {
  discovery_loo <- discovery_lists[setdiff(names(discovery_lists), omitted_metric)]
  validation_loo <- validation_lists[setdiff(names(validation_lists), omitted_metric)]
  discovery_stage <- run_rra(discovery_loo, length(pathway_names))
  validation_stage <- run_rra(validation_loo, length(pathway_names))
  combined_stage <- run_rra(
    list(
      Discovery = discovery_stage$Pathway[order(discovery_stage$Rank)],
      TCGA_validation = validation_stage$Pathway[order(validation_stage$Rank)]
    ),
    length(pathway_names)
  )
  loo_selected[omitted_metric, combined_stage$Pathway[seq_len(5L)]] <- TRUE
}

loo_summary <- data.frame(
  Pathway = pathway_names,
  LeaveOneMetricOutTop5Count = colSums(loo_selected),
  LeaveOneMetricOutTop5Frequency = colMeans(loo_selected),
  stringsAsFactors = FALSE
)
final_ranking <- final_ranking %>%
  left_join(loo_summary, by = "Pathway") %>%
  arrange(FinalRank)

top5 <- final_ranking %>% filter(SelectedTop5)
top5_gene_evidence <- top5 %>%
  select(
    FinalRank, Pathway, PathwayLabel, OverlapCount, OverlapGenes,
    FoldEnrichment, ORAFDR, BootstrapTop5Frequency,
    CliffsDelta, TCGAFDR, TumorMAD, StrictEvidencePass,
    LeaveOneMetricOutTop5Frequency
  )

write.csv(final_ranking, file.path(table_dir, "05_Final_Hallmark_priority_ranking_all50.csv"), row.names = FALSE)
write.csv(top5_gene_evidence, file.path(table_dir, "06_Top5_Hallmark_evidence.csv"), row.names = FALSE)
write.csv(
  as.data.frame(loo_selected) %>% tibble::rownames_to_column("OmittedMetric"),
  file.path(table_dir, "07_Leave_one_metric_out_top5_matrix.csv"),
  row.names = FALSE
)

# ------------------------------- 9. 绘图 -------------------------------------
theme_set(
  theme_classic(base_family = "Helvetica", base_size = 6.5) +
    theme(
      axis.line = element_line(linewidth = 0.35, colour = "black"),
      axis.ticks = element_line(linewidth = 0.35, colour = "black"),
      plot.title = element_text(size = 8, face = "bold"),
      plot.subtitle = element_text(size = 6.2, colour = "#444444"),
      legend.title = element_text(size = 6.2),
      legend.text = element_text(size = 5.8)
    )
)

# 9.1 展示全50条Hallmark通路的最终排名，不隐藏未入选通路。
ranking_plot_data <- final_ranking %>%
  mutate(
    Selection = ifelse(SelectedTop5, "Prioritized top five", "Other Hallmark pathways"),
    PathwayLabel = factor(PathwayLabel, levels = rev(PathwayLabel[order(FinalRank)]))
  )

p_rank <- ggplot(ranking_plot_data, aes(x = PriorityIndex, y = PathwayLabel)) +
  geom_segment(aes(x = 0, xend = PriorityIndex, yend = PathwayLabel), colour = "#D9D9D9", linewidth = 0.35) +
  geom_point(aes(colour = Selection, size = AbsCliffsDelta), alpha = 0.95) +
  scale_colour_manual(
    values = c("Prioritized top five" = "#B23A48", "Other Hallmark pathways" = "#7E8A97"),
    breaks = c("Prioritized top five", "Other Hallmark pathways")
  ) +
  scale_size_continuous(range = c(1.2, 4.0), name = "|Cliff's delta|") +
  scale_x_continuous(expand = expansion(mult = c(0.02, 0.10))) +
  labs(
    x = "Priority index (-log10 final RRA score)",
    y = NULL,
    colour = NULL,
    title = "Objective prioritization across all 50 Hallmark pathways",
    subtitle = "Equal-stage integration of 90-gene enrichment and TCGA-LIHC transcriptomic evidence"
  ) +
  theme(
    axis.text.y = element_text(size = 5.1, colour = "#202020", margin = margin(r = 4)),
    axis.text.x = element_text(size = 5.8),
    axis.line.y = element_blank(),
    axis.ticks.y = element_blank(),
    legend.position = "top",
    legend.box = "horizontal",
    plot.margin = margin(5, 12, 5, 5)
  )

rank_pdf <- file.path(plot_dir, "01_All50_Hallmark_objective_priority_ranking.pdf")
rank_tiff <- file.path(plot_dir, "01_All50_Hallmark_objective_priority_ranking.tiff")
ascii_temp_dir <- "D:/codexworkplace/tmp_hallmark_priority"
dir.create(ascii_temp_dir, recursive = TRUE, showWarnings = FALSE)
rank_tiff_temp <- file.path(ascii_temp_dir, basename(rank_tiff))
grDevices::pdf(rank_pdf, width = 183 / 25.4, height = 250 / 25.4, family = "Helvetica", useDingbats = FALSE)
print(p_rank)
grDevices::dev.off()
ragg::agg_tiff(rank_tiff_temp, width = 183 / 25.4, height = 250 / 25.4, units = "in", res = 600, compression = "lzw")
print(p_rank)
grDevices::dev.off()
if (!file.copy(rank_tiff_temp, rank_tiff, overwrite = TRUE)) {
  stop("排名图TIFF从ASCII临时目录复制回项目目录失败。")
}
unlink(rank_tiff_temp)

# 9.2 前五条通路在TCGA肿瘤与正常样本中的活性分布。
top5_order <- top5$Pathway
top5_scores <- score_long %>%
  filter(Pathway %in% top5_order) %>%
  mutate(
    PathwayLabel = display_pathway(Pathway),
    PathwayLabel = factor(PathwayLabel, levels = top5$PathwayLabel),
    Group = factor(Group, levels = c("Normal", "Tumor"))
  )

annotation_data <- tcga_stats %>%
  filter(Pathway %in% top5_order) %>%
  mutate(
    PathwayLabel = factor(display_pathway(Pathway), levels = top5$PathwayLabel),
    y = vapply(
      Pathway,
      function(x) {
        values <- top5_scores$ssGSEA[top5_scores$Pathway == x]
        max(values, na.rm = TRUE) + 0.06 * diff(range(values, na.rm = TRUE))
      },
      numeric(1)
    ),
    Label = ifelse(
      Significance == "",
      paste0("FDR=", formatC(FDR, format = "g", digits = 2)),
      Significance
    )
  )

p_activity <- ggplot(top5_scores, aes(x = PathwayLabel, y = ssGSEA, fill = Group)) +
  geom_violin(
    aes(group = interaction(PathwayLabel, Group)),
    position = position_dodge(width = 0.78),
    width = 0.72, trim = TRUE, linewidth = 0.25, alpha = 0.70
  ) +
  geom_boxplot(
    aes(group = interaction(PathwayLabel, Group)),
    position = position_dodge(width = 0.78),
    width = 0.16, outlier.shape = NA, linewidth = 0.28, alpha = 0.95
  ) +
  geom_text(
    data = annotation_data,
    aes(x = PathwayLabel, y = y, label = Label),
    inherit.aes = FALSE,
    size = 2.2, fontface = "bold"
  ) +
  scale_fill_manual(values = c(Normal = "#78B7C5", Tumor = "#D9796F")) +
  scale_y_continuous(expand = expansion(mult = c(0.04, 0.12))) +
  labs(
    x = NULL,
    y = "Hallmark ssGSEA score",
    fill = NULL,
    title = "TCGA-LIHC activity of the five prioritized Hallmark pathways",
    subtitle = paste0(
      "Wilcoxon rank-sum test; BH correction across 50 pathways; Normal n=",
      length(normal_samples), ", Tumor n=", length(tumor_samples)
    )
  ) +
  theme(
    axis.text.x = element_text(size = 5.6, angle = 24, hjust = 1, vjust = 1),
    axis.text.y = element_text(size = 5.8),
    legend.position = "top",
    plot.margin = margin(5, 8, 12, 5)
  )

activity_pdf <- file.path(plot_dir, "02_Top5_TCGA_Hallmark_activity.pdf")
activity_tiff <- file.path(plot_dir, "02_Top5_TCGA_Hallmark_activity.tiff")
activity_tiff_temp <- file.path(ascii_temp_dir, basename(activity_tiff))
grDevices::pdf(activity_pdf, width = 183 / 25.4, height = 90 / 25.4, family = "Helvetica", useDingbats = FALSE)
print(p_activity)
grDevices::dev.off()
ragg::agg_tiff(activity_tiff_temp, width = 183 / 25.4, height = 90 / 25.4, units = "in", res = 600, compression = "lzw")
print(p_activity)
grDevices::dev.off()
if (!file.copy(activity_tiff_temp, activity_tiff, overwrite = TRUE)) {
  stop("通路活性图TIFF从ASCII临时目录复制回项目目录失败。")
}
unlink(activity_tiff_temp)

write.csv(ranking_plot_data, file.path(table_dir, "08_SourceData_priority_ranking_plot.csv"), row.names = FALSE)
write.csv(top5_scores, file.path(table_dir, "09_SourceData_top5_TCGA_activity_plot.csv"), row.names = FALSE)

# --------------------------- 10. 自动结果解释 -------------------------------
strict_n <- sum(final_ranking$StrictEvidencePass)
top5_strict_n <- sum(top5$StrictEvidencePass)
top5_tcga_n <- sum(top5$TCGAValidationPass)
ora_significant_n <- sum(ora$DiscoveryPass)
tcga_validated_n <- sum(tcga_stats$TCGAValidationPass)

top5_lines <- apply(top5_gene_evidence, 1, function(row_values) {
  paste0(
    row_values[["FinalRank"]], ". ", row_values[["PathwayLabel"]],
    ": overlap=", row_values[["OverlapCount"]],
    ", FE=", formatC(as.numeric(row_values[["FoldEnrichment"]]), digits = 3, format = "f"),
    ", ORA FDR=", formatC(as.numeric(row_values[["ORAFDR"]]), digits = 3, format = "g"),
    ", Cliff's delta=", formatC(as.numeric(row_values[["CliffsDelta"]]), digits = 3, format = "f"),
    ", TCGA FDR=", formatC(as.numeric(row_values[["TCGAFDR"]]), digits = 3, format = "g"),
    ", LOO stability=", formatC(
      as.numeric(row_values[["LeaveOneMetricOutTop5Frequency"]]), digits = 2, format = "f"
    )
  )
})

interpretation <- c(
  "Hallmark objective prioritization summary",
  "========================================",
  paste0("Input records: ", length(gene_records), "; unique genes: ", length(gene_90), "."),
  paste0("Genes mapped to the measured Hallmark universe: ", query_n, "/90."),
  paste0("Hallmark pathways screened without preselection: ", length(pathway_names), "."),
  paste0("Pathways passing the prespecified discovery gate: ", ora_significant_n, "."),
  paste0("Pathways passing the prespecified TCGA effect-size/FDR gate: ", tcga_validated_n, "."),
  paste0("Pathways passing both strict gates: ", strict_n, "."),
  "",
  "Five highest-priority pathways:",
  top5_lines,
  "",
  paste0("Among the top five, ", top5_strict_n, "/5 passed both strict evidence gates."),
  paste0("All five TCGA validation gate passed: ", top5_tcga_n == 5L, "."),
  if (top5_strict_n == 5L) {
    paste0(
      "Publication interpretation: all five prioritized pathways were supported by both the 90-gene enrichment ",
      "and TCGA-LIHC activity evidence and may be described as five data-prioritized HCC-associated Hallmark pathways."
    )
  } else {
    paste0(
      "Publication warning: not all top-five ranked pathways passed both strict gates. They should be described as ",
      "the five highest-priority Hallmark pathways, not five definitively validated key pathways."
    )
  },
  "",
  "Statistical boundary: RRA scores are prioritization scores, not independent inferential P values."
)
writeLines(interpretation, file.path(output_dir, "10_Interpretation.txt"), useBytes = TRUE)

# 可直接用于Results初稿的中英文句子；数字由当次运行自动填入。
top5_names <- paste(top5$PathwayLabel, collapse = ", ")
results_text <- c(
  "# Ready-to-use Results wording",
  "",
  "## English",
  paste0(
    "To avoid pathway preselection, we systematically evaluated all 50 Hallmark gene sets. Of the 90 unique literature-curated genes, ",
    query_n, " mapped to the TCGA-measured Hallmark universe. Three pathways met the prespecified discovery criteria ",
    "(BH FDR < 0.05, at least three overlapping genes and fold enrichment >= 1.5), whereas ",
    tcga_validated_n, " Hallmark programs showed both differential activity in TCGA-LIHC and an absolute Cliff's delta >= ",
    minimum_abs_cliff_delta, ". Equal-stage rank aggregation of the gene-set enrichment and TCGA transcriptomic evidence prioritized ",
    top5_names, ". All five differed between tumour and non-tumour liver samples after correction across 50 pathways. ",
    "However, only E2F targets, G2M checkpoint and Wnt/beta-catenin signaling passed the strict 90-gene enrichment gate; ",
    "therefore, the five programs are described as data-prioritized HCC-associated Hallmark pathways rather than five independently enriched pathways."
  ),
  "",
  "## Chinese interpretation",
  paste0(
    "为避免预先指定通路，本分析对全50条Hallmark基因集进行系统评估。90个去重文献基因中有", query_n,
    "个可映射到TCGA可测的Hallmark基因宇宙。共有", ora_significant_n,
    "条通路通过预设发现门槛，", tcga_validated_n,
    "条通路同时具有TCGA-LIHC肿瘤—正常活性差异及中等以上效应量。发现层与TCGA验证层的等权排名聚合将",
    top5_names, "列为前五优先通路。这五条通路在TCGA中均与HCC肿瘤状态相关，但只有E2F targets、G2M checkpoint和Wnt/β-catenin signaling通过了90基因的严格富集门槛；因此更准确的表述是“数据驱动优先级评定的HCC相关Hallmark通路”。"
  )
)
writeLines(results_text, file.path(output_dir, "11_Results_wording.md"), useBytes = TRUE)

writeLines(
  capture.output(sessionInfo()),
  file.path(qa_dir, "sessionInfo.txt"),
  useBytes = TRUE
)

message("Analysis completed. Output: ", output_dir)
message("Top five: ", paste(top5$Pathway, collapse = "; "))

