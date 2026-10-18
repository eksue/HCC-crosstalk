# ============================================================================
# TCGA-LIHC 药敏预测结果的文献 Figure 7A / 7B 风格复现
#
# 分析目的：
#   1. 图7A：评估 TCGA-LIHC 肿瘤样本中候选基因表达与 oncoPredict 预测
#      LN(IC50) 的相关性，颜色表示 Fisher 相关 z 值，气泡大小表示 FDR；
#   2. 图7B：在图7A显著药物基础上，构建“药物 → 16条Hallmark通路 →
#      已知药物靶基因 → GENE.csv候选基因”的四层证据网络。
#
# 统计边界：
#   - LN(IC50) 越高代表预测耐药，故负相关解释为相对敏感、正相关解释为相对耐药；
#   - 图7A沿用工作区统一相关性规则：|R| > 0.3 且 FDR < 0.05；
#   - 图7A/7B的药物入口为两类证据的并集：全部满足“至少20%候选基因显著”
#     的高覆盖药物，以及01_AllGene_StrictDrug_Network主连通网络中可匹配
#     TCGA预测矩阵且至少有1个显著候选基因的药物；严格网络中的零显著药物剔除；
#   - 图7B的靶基因—候选基因边同样要求 |R| > 0.3 且 FDR < 0.05；
#   - 全部证据链完整导出，正式图仅按预设证据强度规则压缩，不能将绘图子集
#     误称为全部结果；所有相关性均不代表因果关系或临床疗效。
#
# 输出：
#   图7A、图7B各一份PDF和600 dpi TIFF，以及可复核的完整统计表。
# ============================================================================

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(ragg)
  library(scales)
  library(jsonlite)
})

# ----------------------------- 0. 路径与参数 -----------------------------
# 使用工作区内已建立的ASCII联接路径，规避Windows旧版R区域设置对中文路径的误读。
project_root <- "D:/codexworkplace/hcc_project"
gdsc_dir <- "D:/codexworkplace/hcc_gdsc"
out_dir <- "D:/codexworkplace/hcc_output_26/final_4_results"
table_dir <- file.path(out_dir, "supporting_tables")
# ragg在部分Windows区域设置下不能直接写入中文目标目录，因此正式图先写入
# 工作区ASCII暂存目录，再由PowerShell复制到项目输出目录；统计表仍直接归档。
render_dir <- "D:/codexworkplace/fig7_replot"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(table_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(render_dir, recursive = TRUE, showWarnings = FALSE)

CORR_ABS_CUTOFF <- 0.3
FDR_CUTOFF <- 0.05
MIN_GENE_FRACTION <- 0.20
TOP_GENES_PER_DRUG_TARGET <- 3L
MAX_NETWORK_GENES <- 40L

selected_pathways <- c(
  "HALLMARK_ADIPOGENESIS",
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

pathway_display <- c(
  HALLMARK_ADIPOGENESIS = "adipogenesis",
  HALLMARK_ANGIOGENESIS = "angiogenesis",
  HALLMARK_APOPTOSIS = "apoptosis",
  HALLMARK_FATTY_ACID_METABOLISM = "fatty acid metabolism",
  HALLMARK_DNA_REPAIR = "DNA repair",
  HALLMARK_EPITHELIAL_MESENCHYMAL_TRANSITION = "epithelial-mesenchymal transition",
  HALLMARK_G2M_CHECKPOINT = "G2M checkpoint",
  HALLMARK_MTORC1_SIGNALING = "mTORC1 signaling",
  HALLMARK_INFLAMMATORY_RESPONSE = "inflammatory response",
  HALLMARK_NOTCH_SIGNALING = "Notch signaling",
  HALLMARK_P53_PATHWAY = "p53 pathway",
  HALLMARK_PI3K_AKT_MTOR_SIGNALING = "PI3K-AKT-mTOR signaling",
  HALLMARK_INTERFERON_GAMMA_RESPONSE = "interferon gamma response",
  HALLMARK_WNT_BETA_CATENIN_SIGNALING = "WNT-\u03B2-catenin signaling",
  HALLMARK_IL2_STAT5_SIGNALING = "IL2-STAT5 signaling",
  HALLMARK_TGF_BETA_SIGNALING = "TGF-\u03B2 signaling"
)

clean_drug_name <- function(x) {
  gsub("_", " ", sub("_[0-9]+$", "", x), fixed = TRUE)
}

normalise_drug_name <- function(x) {
  gsub("[^a-z0-9]", "", tolower(x))
}

# GDSC药物注释同时混用HGNC符号、常用蛋白别名、复合物及药物类别。
# 这里仅对具有明确基因对应关系的条目做保守展开；无法唯一落到基因层面的
# “pyrimidine antimetabolite”“broad spectrum kinase inhibitor”等仍交由
# TCGA-LIHC通路活性—药敏关联层映射，避免制造虚假的直接靶向证据。
target_alias_map <- list(
  "IDH1 (R132H)" = "IDH1",
  "MTORC1" = "MTOR",
  "MTORC2" = "MTOR",
  "PI3K (CLASS 1)" = c("PIK3CA", "PIK3CB", "PIK3CD", "PIK3CG"),
  "PROTEASOME" = c("PSMB5", "PSMB6", "PSMB7"),
  "P38" = c("MAPK11", "MAPK12", "MAPK13", "MAPK14"),
  "JNK2" = "MAPK9",
  "PERK" = "EIF2AK3",
  "IGFR1" = "IGF1R",
  "DNAPK" = "PRKDC",
  "MEK1" = "MAP2K1",
  "MEK2" = "MAP2K2",
  "BCL-XL" = "BCL2L1",
  "ABL" = c("ABL1", "ABL2"),
  "PDGFR" = c("PDGFRA", "PDGFRB"),
  "ESR" = c("ESR1", "ESR2"),
  "TNKS1" = "TNKS",
  "HDAC INHIBITOR CLASS I" = c("HDAC1", "HDAC2", "HDAC3", "HDAC8"),
  "IIA" = c("HDAC4", "HDAC5", "HDAC7", "HDAC9"),
  "IIB" = c("HDAC6", "HDAC10"),
  "IV" = "HDAC11"
)

# 返回“标准化靶基因—注释证据”长表。直接HGNC符号与别名/复合物展开被分别
# 记录，便于补充表审计；后续只有真正落入MSigDB Hallmark基因集的符号才会
# 进入靶点重叠层。
expand_target_annotations <- function(raw_targets) {
  raw_targets <- unique(toupper(trimws(raw_targets)))
  raw_targets <- raw_targets[!is.na(raw_targets) & raw_targets != ""]
  if (length(raw_targets) == 0) {
    return(data.table(Target = character(), TargetAnnotationEvidence = character()))
  }
  rbindlist(lapply(raw_targets, function(raw_target) {
    if (raw_target %in% names(target_alias_map)) {
      data.table(
        Target = unique(target_alias_map[[raw_target]]),
        TargetAnnotationEvidence = paste0("Normalized from ", raw_target)
      )
    } else {
      data.table(Target = raw_target, TargetAnnotationEvidence = "Direct annotation")
    }
  }), use.names = TRUE)
}

# 将相关系数转换为样本量可比的Fisher关联z值。这里的z值只用于颜色编码，
# 显著性判定仍使用Pearson检验经BH校正后的FDR。
fisher_z <- function(r, n) {
  r <- pmax(pmin(r, 0.999999), -0.999999)
  atanh(r) * sqrt(n - 3)
}

# 对固定样本量的相关矩阵计算双侧Pearson P值，避免逐格cor.test造成不必要耗时。
cor_pvalue <- function(r, n) {
  t_value <- r * sqrt((n - 2) / pmax(1 - r^2, .Machine$double.eps))
  2 * pt(-abs(t_value), df = n - 2)
}

# ----------------------------- 1. 读取并对齐数据 -----------------------------
candidate_genes <- fread(file.path(project_root, "data", "GENE.csv"))$Gene
candidate_genes <- unique(toupper(trimws(candidate_genes)))
candidate_genes <- candidate_genes[!is.na(candidate_genes) & candidate_genes != ""]

drug_meta <- fread(file.path(gdsc_dir, "screened_compounds_rel_8.5.csv"))
drug_meta[, DrugKey := normalise_drug_name(DRUG_NAME)]
all_target_symbols <- unique(toupper(trimws(
  unlist(strsplit(na.omit(drug_meta$TARGET), ",\\s*"))
)))

# GMT第二列为说明链接，不属于基因；仅保留指定的16条Hallmark通路。
gmt_parts <- strsplit(
  readLines(file.path(gdsc_dir, "h.all.v2026.1.Hs.symbols.gmt"), warn = FALSE),
  "\t", fixed = TRUE
)
hallmark_sets <- setNames(
  lapply(gmt_parts, function(x) unique(toupper(trimws(x[-c(1, 2)])))),
  vapply(gmt_parts, `[[`, character(1), 1)
)[selected_pathways]
if (any(vapply(hallmark_sets, is.null, logical(1)))) {
  stop("GMT中缺少指定Hallmark通路")
}

# 表达矩阵先按基因符号合并重复行，再仅保留TCGA样本类型01（原发肿瘤）。
# 同一患者如存在多个肿瘤aliquot，按患者取均值，避免重复样本造成伪重复。
expr_dt <- fread(file.path(gdsc_dir, "TCGA-LIHC.gene_expression_TPM.tsv"))
setnames(expr_dt, 1, "Gene")
expr_dt[, Gene := toupper(trimws(Gene))]
sample_columns <- setdiff(names(expr_dt), "Gene")
expr_dt <- expr_dt[, lapply(.SD, mean, na.rm = TRUE), by = Gene, .SDcols = sample_columns]
tumour_columns <- sample_columns[substr(sample_columns, 14, 15) == "01"]
patient_ids <- substr(tumour_columns, 1, 12)
expr_matrix <- as.matrix(expr_dt[, ..tumour_columns])
rownames(expr_matrix) <- expr_dt$Gene
expr_patient <- sapply(unique(patient_ids), function(patient) {
  rowMeans(expr_matrix[, patient_ids == patient, drop = FALSE], na.rm = TRUE)
})
expr_patient <- log2(expr_patient + 1)
rm(expr_dt, expr_matrix)
gc()

drug_dt <- fread(file.path(project_root, "data", "TCGADrugPredictions.csv"))
setnames(drug_dt, 1, "Sample")
drug_dt[, Patient := substr(Sample, 1, 12)]
drug_columns <- setdiff(names(drug_dt), c("Sample", "Patient"))
drug_patient <- drug_dt[, lapply(.SD, mean, na.rm = TRUE),
                        by = Patient, .SDcols = drug_columns]

common_patients <- intersect(colnames(expr_patient), drug_patient$Patient)
if (length(common_patients) < 50) stop("表达矩阵与药敏矩阵匹配样本少于50")
expr_patient <- expr_patient[, common_patients, drop = FALSE]
drug_matrix <- as.matrix(
  drug_patient[match(common_patients, Patient), ..drug_columns]
)
rownames(drug_matrix) <- common_patients

matched_genes <- intersect(candidate_genes, rownames(expr_patient))
matched_genes <- matched_genes[
  apply(expr_patient[matched_genes, , drop = FALSE], 1, sd, na.rm = TRUE) > 0
]
if (length(matched_genes) == 0) stop("GENE.csv候选基因均未匹配到表达矩阵")

# ----------------------------- 2. 图7A统计 -----------------------------
# 计算132个候选基因与198种预测药物的全矩阵Pearson相关性。
gene_drug_r <- cor(
  t(expr_patient[matched_genes, , drop = FALSE]),
  drug_matrix,
  use = "pairwise.complete.obs",
  method = "pearson"
)
gene_drug_p <- cor_pvalue(gene_drug_r, length(common_patients))
gene_drug_fdr <- matrix(
  p.adjust(gene_drug_p, method = "BH"),
  nrow = nrow(gene_drug_p), dimnames = dimnames(gene_drug_p)
)
gene_drug_z <- fisher_z(gene_drug_r, length(common_patients))
gene_drug_sig <- abs(gene_drug_r) > CORR_ABS_CUTOFF & gene_drug_fdr < FDR_CUTOFF

gene_cutoff <- ceiling(MIN_GENE_FRACTION * length(matched_genes))
drug_summary <- data.table(
  Drug = colnames(gene_drug_r),
  DisplayDrug = clean_drug_name(colnames(gene_drug_r)),
  SignificantGeneCount = colSums(gene_drug_sig, na.rm = TRUE),
  SignificantGeneFraction = colSums(gene_drug_sig, na.rm = TRUE) / length(matched_genes)
)
drug_summary[, PassTwentyPercent := SignificantGeneCount >= gene_cutoff]

# 与01_AllGene_StrictDrug_Network保持同一药物入口。该网络先对GDSC2实测
# LN(IC50)执行严格相关筛选，再仅绘制最大连通分量；因此这里必须从其支撑表
# 重建相同的最大连通分量，而不能再用TCGA结果独立挑选另一批药物。
strict_network_table <- fread(
  file.path(table_dir, "01_GENE_StrictDrug_Correlation.csv")
)
strict_network_graph <- igraph::graph_from_data_frame(
  strict_network_table[, .(Gene, Drug)], directed = FALSE
)
strict_components <- igraph::components(strict_network_graph)
strict_main_component <- which.max(strict_components$csize)
strict_main_nodes <- names(strict_components$membership)[
  strict_components$membership == strict_main_component
]
strict_network_drugs <- sort(unique(
  strict_network_table[Drug %in% strict_main_nodes, Drug]
))

# GDSC网络药名没有药物编号，而TCGA预测矩阵列名通常形如Drug_1234。
# 使用与既有流程一致的规范化名称匹配，并显式记录无法匹配的药物；缺少
# TCGA预测值的药物不能进入相关矩阵，也不能用空值或替代药物补齐。
tcga_drug_lookup <- data.table(
  Drug = colnames(gene_drug_r),
  DisplayDrug = clean_drug_name(colnames(gene_drug_r))
)
tcga_drug_lookup[, DrugKey := normalise_drug_name(DisplayDrug)]
# 同名药物可能在预测矩阵中保留多个GDSC编号，而01网络已按药名合并成
# 单一节点。为实现严格的一药一行对应，预先固定选择较大的（更新的）
# GDSC编号；这一规则在查看相关方向或显著性之前确定，避免结果驱动挑选。
tcga_drug_lookup[, GDSCDrugID := suppressWarnings(as.integer(
  sub("^.*_([0-9]+)$", "\\1", Drug)
))]
setorder(tcga_drug_lookup, DrugKey, -GDSCDrugID, Drug, na.last = TRUE)
tcga_drug_lookup <- tcga_drug_lookup[, .SD[1], by = DrugKey]
strict_drug_map <- data.table(
  NetworkDrug = strict_network_drugs,
  DrugKey = normalise_drug_name(strict_network_drugs)
)
strict_drug_map <- merge(
  strict_drug_map, tcga_drug_lookup,
  by = "DrugKey", all.x = TRUE, sort = FALSE
)
strict_drug_map[, MatchStatus := fifelse(
  is.na(Drug), "Not available in TCGA prediction matrix", "Matched"
)]
strict_matched_drugs <- unique(strict_drug_map[MatchStatus == "Matched", Drug])
high_coverage_drugs <- drug_summary[PassTwentyPercent == TRUE, Drug]
strict_nonzero_drugs <- drug_summary[
  Drug %in% strict_matched_drugs & SignificantGeneCount > 0, Drug
]
strict_zero_drugs <- setdiff(strict_matched_drugs, strict_nonzero_drugs)

# 最终集合取“原42种高覆盖药物”与“严格网络中非零显著药物”的并集。
# 这样既保留旧图较完整的关联结构，又维持与01严格网络的对应证据；仅删除
# 无法在当前统一阈值下提供任何候选基因关联的严格网络药物。
figure_drugs <- unique(c(high_coverage_drugs, strict_nonzero_drugs))
if (length(figure_drugs) == 0) {
  stop("高覆盖药物与01严格网络非零显著药物的合并集合为空")
}
drug_summary[, InStrictNetworkTCGACommonSet := Drug %in% strict_matched_drugs]
drug_summary[, InStrictNetworkNonzeroSet := Drug %in% strict_nonzero_drugs]
drug_summary[, InCombinedFigureSet := Drug %in% figure_drugs]
drug_summary[, SelectionSource := fcase(
  PassTwentyPercent & InStrictNetworkNonzeroSet, "Both criteria",
  PassTwentyPercent, "At least 20% significant candidate genes",
  InStrictNetworkNonzeroSet, "Strict network with at least one significant gene",
  default = "Not selected"
)]
figure_drug_selection <- drug_summary[Drug %in% figure_drugs]

# ------------------------ 3. 通路映射与唯一主通路 ------------------------
# 第一层/第二层映射：药物的直接HGNC靶基因或保守标准化后的别名、复合物成员
# 与指定Hallmark基因集发生交集时，建立具有靶点证据的药物—通路联系。
pathway_target_links <- rbindlist(lapply(figure_drugs, function(drug_id) {
  drug_name <- sub("_[0-9]+$", "", drug_id)
  meta_rows <- drug_meta[DrugKey == normalise_drug_name(drug_name)]
  raw_targets <- unlist(strsplit(na.omit(meta_rows$TARGET), ",\\s*"))
  target_annotations <- expand_target_annotations(raw_targets)
  rbindlist(lapply(selected_pathways, function(pathway) {
    overlap <- target_annotations[Target %in% hallmark_sets[[pathway]]]
    if (nrow(overlap) == 0) return(NULL)
    overlap[, `:=`(Drug = drug_id, Pathway = pathway)]
    overlap[, .(Drug, Pathway, Target, TargetAnnotationEvidence)]
  }))
}), fill = TRUE)

if (nrow(pathway_target_links) == 0) {
  stop("合并药物集合均无法映射到指定Hallmark通路")
}

# 同一药物对应多条通路时，先比较靶基因重叠数；如仍并列，则计算TCGA内部
# Hallmark平均标准化表达活性与预测LN(IC50)的相关强度，用其绝对值决胜。
pathway_scores <- sapply(selected_pathways, function(pathway) {
  genes_in_set <- intersect(hallmark_sets[[pathway]], rownames(expr_patient))
  pathway_expr <- expr_patient[genes_in_set, , drop = FALSE]
  gene_z <- t(scale(t(pathway_expr)))
  colMeans(gene_z, na.rm = TRUE)
})
rownames(pathway_scores) <- common_patients
pathway_drug_r <- cor(pathway_scores, drug_matrix, use = "pairwise.complete.obs")
pathway_drug_p <- cor_pvalue(pathway_drug_r, length(common_patients))
pathway_drug_fdr <- matrix(
  p.adjust(pathway_drug_p, method = "BH"),
  nrow = nrow(pathway_drug_p), dimnames = dimnames(pathway_drug_p)
)

pathway_overlap <- pathway_target_links[, .(TargetOverlap = uniqueN(Target)),
                                        by = .(Drug, Pathway)]
pathway_overlap[, PathwayDrugAbsR := abs(pathway_drug_r[Pathway, Drug]),
                by = .(Drug, Pathway)]
pathway_overlap[, PathwayIndex := match(Pathway, selected_pathways)]
setorder(pathway_overlap, Drug, -TargetOverlap, -PathwayDrugAbsR, PathwayIndex)
primary_pathway <- pathway_overlap[, .SD[1], by = Drug]
primary_pathway[, PathwayDisplay := unname(pathway_display[Pathway])]
primary_pathway[, PathwayDrugR := pathway_drug_r[Pathway, Drug],
                by = .(Drug, Pathway)]
primary_pathway[, PathwayDrugFDR := pathway_drug_fdr[Pathway, Drug],
                by = .(Drug, Pathway)]

# 图7A展示高覆盖药物与01严格网络非零显著共同药物的合并集合。
# 有靶点重叠证据的药物优先按靶点映射；其余药物在MSigDB指定的16条Hallmark
# 中选择与预测LN(IC50)绝对相关最强的一条作为关联性主通路。后者仅代表
# TCGA-LIHC内部的通路活性关联，不能表述为已知药物靶向通路。
mapped_drugs <- primary_pathway$Drug
association_drugs <- setdiff(figure_drugs, mapped_drugs)

# 图7A先确定每个药物的主通路；通路内部的药物行稍后依据显著相关的方向
# 排序，使正相关/耐药型（红色）位于上方，负相关/敏感型（绿色）位于下方。
mapped_drug_summary <- merge(
  drug_summary[Drug %in% mapped_drugs],
  primary_pathway[, .(Drug, PrimaryPathway = Pathway,
                      PrimaryPathwayDisplay = PathwayDisplay,
                      TargetOverlap, PathwayDrugR, PathwayDrugAbsR,
                      PathwayDrugFDR)],
  by = "Drug"
)
mapped_drug_summary[, MappingEvidence := "Known target overlap"]

association_primary <- rbindlist(lapply(association_drugs, function(drug_id) {
  candidate <- data.table(
    Drug = drug_id,
    PrimaryPathway = selected_pathways,
    PathwayDrugR = as.numeric(pathway_drug_r[selected_pathways, drug_id]),
    PathwayDrugFDR = as.numeric(pathway_drug_fdr[selected_pathways, drug_id])
  )
  candidate[, PathwayDrugAbsR := abs(PathwayDrugR)]
  candidate[, PathwayIndex := match(PrimaryPathway, selected_pathways)]
  setorder(candidate, -PathwayDrugAbsR, PathwayDrugFDR, PathwayIndex)
  candidate[1]
}))
association_primary[, `:=`(
  PrimaryPathwayDisplay = unname(pathway_display[PrimaryPathway]),
  TargetOverlap = 0L,
  MappingEvidence = fifelse(
    PathwayDrugAbsR > CORR_ABS_CUTOFF & PathwayDrugFDR < FDR_CUTOFF,
    "Hallmark activity association (significant)",
    "Hallmark activity association (exploratory)"
  )
)]
association_drug_summary <- merge(
  drug_summary[Drug %in% association_drugs],
  association_primary[, .(
    Drug, PrimaryPathway, PrimaryPathwayDisplay, TargetOverlap,
    PathwayDrugR, PathwayDrugAbsR, PathwayDrugFDR, MappingEvidence
  )],
  by = "Drug"
)
figure_drug_summary <- rbindlist(
  list(mapped_drug_summary, association_drug_summary), use.names = TRUE, fill = TRUE
)
figure_drug_summary[, PathwayIndex := match(PrimaryPathway, selected_pathways)]

# 同一药名在TCGA预测矩阵中可能对应多个GDSC药物编号。若只显示去编号后的
# 名称，ggplot因子会产生重复水平，也无法区分不同预测列。仅对重名药物追加
# GDSC编号；非重名药物仍保持简洁名称。这不会合并或重复计算任何预测结果。
figure_drug_summary[, DisplayDrugBase := DisplayDrug]
figure_drug_summary[, DisplayDrugMultiplicity := .N, by = DisplayDrugBase]
figure_drug_summary[, DisplayDrug := fifelse(
  DisplayDrugMultiplicity > 1L,
  sprintf("%s [%s]", DisplayDrugBase, sub("^.*_([0-9]+)$", "\\1", Drug)),
  DisplayDrugBase
)]

# 药物方向分数只使用达到统一阈值（|R|>0.3且FDR<0.05）的气泡。
# DirectionBalance先反映红/绿显著气泡的数量优势，DirectionScore再以平均
# Fisher z细分同类药物；这只改变展示顺序，不改变任何效应量和P/FDR结果。
figure_drug_z <- gene_drug_z[, figure_drugs, drop = FALSE]
figure_drug_sig <- gene_drug_sig[, figure_drugs, drop = FALSE]
figure_drug_z[!figure_drug_sig] <- NA_real_
drug_direction_summary <- data.table(
  Drug = figure_drugs,
  SensitiveGeneCount = colSums(
    figure_drug_sig & gene_drug_r[, figure_drugs, drop = FALSE] < 0,
    na.rm = TRUE
  ),
  ResistantGeneCount = colSums(
    figure_drug_sig & gene_drug_r[, figure_drugs, drop = FALSE] > 0,
    na.rm = TRUE
  ),
  DrugDirectionScore = colMeans(figure_drug_z, na.rm = TRUE)
)
drug_direction_summary[, SignificantDirectionCount :=
                         ResistantGeneCount + SensitiveGeneCount]
drug_direction_summary[, HasSignificantAssociation :=
                         SignificantDirectionCount > 0]
drug_direction_summary[, DrugDirectionBalance := fifelse(
  HasSignificantAssociation,
  (ResistantGeneCount - SensitiveGeneCount) / SignificantDirectionCount,
  NA_real_
)]
drug_direction_summary[!is.finite(DrugDirectionScore), DrugDirectionScore := NA_real_]
figure_drug_summary <- merge(
  figure_drug_summary, drug_direction_summary, by = "Drug", all.x = TRUE
)
setorder(
  figure_drug_summary, PathwayIndex,
  -HasSignificantAssociation,
  -DrugDirectionBalance, -DrugDirectionScore,
  -SignificantGeneCount, DisplayDrug, na.last = TRUE
)
drug_order <- figure_drug_summary$Drug
drug_display_order <- figure_drug_summary$DisplayDrug

# 图7A只去除在入图药物中完全没有显著关联的非信息性基因，不再增加任意的
# “至少关联几个药物”阈值。保留基因按显著气泡的平均Fisher z由低到高排列：
# 左侧优先显示负相关（绿色、相对敏感），右侧优先显示正相关（红色、相对耐药）。
display_gene_sig <- gene_drug_sig[, drug_order, drop = FALSE]
display_gene_z <- gene_drug_z[, drug_order, drop = FALSE]
display_gene_z[!display_gene_sig] <- NA_real_
figure_gene_summary <- data.table(
  Gene = rownames(display_gene_z),
  SignificantDrugCount = rowSums(display_gene_sig, na.rm = TRUE),
  SensitiveDrugCount = rowSums(display_gene_sig &
                                 gene_drug_r[, drug_order, drop = FALSE] < 0,
                               na.rm = TRUE),
  ResistantDrugCount = rowSums(display_gene_sig &
                                 gene_drug_r[, drug_order, drop = FALSE] > 0,
                               na.rm = TRUE),
  DirectionScore = rowMeans(display_gene_z, na.rm = TRUE)
)
figure_gene_summary <- figure_gene_summary[SignificantDrugCount > 0]
# 先按正负方向的数量平衡排序，再按平均z值细排；这样全负相关基因稳定聚集
# 在左端，全正相关基因聚集在右端，混合方向基因位于中间。
figure_gene_summary[, DirectionBalance :=
                      (ResistantDrugCount - SensitiveDrugCount) /
                      SignificantDrugCount]
setorder(figure_gene_summary, DirectionBalance, DirectionScore,
         -SignificantDrugCount, Gene)
figure_gene_summary[, DisplayOrder := seq_len(.N)]
gene_order <- figure_gene_summary$Gene

gene_drug_table <- as.data.table(as.table(gene_drug_r))
setnames(gene_drug_table, c("Gene", "Drug", "R"))
gene_drug_table[, Pvalue := as.vector(gene_drug_p)]
gene_drug_table[, FDR := as.vector(gene_drug_fdr)]
gene_drug_table[, AssociationZ := as.vector(gene_drug_z)]
gene_drug_table[, Significant := abs(R) > CORR_ABS_CUTOFF & FDR < FDR_CUTOFF]
gene_drug_table[, Direction := fifelse(R < 0, "Sensitive", "Resistant")]

plot_a <- gene_drug_table[Drug %in% drug_order & Gene %in% gene_order]
plot_a <- merge(
  plot_a,
  figure_drug_summary[, .(Drug, DisplayDrug, PrimaryPathway,
                          PrimaryPathwayDisplay)],
  by = "Drug"
)

pathway_counts <- figure_drug_summary[, .(
  N = .N,
  ResistantBubbleCount = sum(ResistantGeneCount, na.rm = TRUE),
  SensitiveBubbleCount = sum(SensitiveGeneCount, na.rm = TRUE)
), by = .(PrimaryPathway, PrimaryPathwayDisplay)]
pathway_counts[, SignificantBubbleCount :=
                 ResistantBubbleCount + SensitiveBubbleCount]
pathway_counts[, PathwayDirectionBalance := fifelse(
  SignificantBubbleCount > 0,
  (ResistantBubbleCount - SensitiveBubbleCount) / SignificantBubbleCount,
  NA_real_
)]
pathway_counts[, PathwayFacet := sprintf(
  "%s (%d/%d; %.1f%%)", PrimaryPathwayDisplay, N, length(figure_drugs),
  100 * N / length(figure_drugs)
)]
plot_a <- merge(plot_a, pathway_counts, by = c("PrimaryPathway", "PrimaryPathwayDisplay"))

# 通路分面仍按入图药物占比（等价于N）从高到低排列；比例相同的通路按
# 用户预设的16条通路顺序稳定排列。红绿方向只用于通路内部的药物行排序：
# 上文按DrugDirectionBalance降序排列，并通过反向因子水平使红点较多的
# 药物位于该分面上方、绿点较多的药物位于下方。
pathway_counts[, PathwayIndex := match(PrimaryPathway, selected_pathways)]
setorder(pathway_counts, -N, PathwayIndex)
facet_levels <- pathway_counts$PathwayFacet
plot_a[, Gene := factor(Gene, levels = gene_order)]
plot_a[, DisplayDrug := factor(DisplayDrug, levels = rev(drug_display_order))]
plot_a[, PathwayFacet := factor(PathwayFacet, levels = facet_levels)]
plot_a[, FDRStrength := pmin(-log10(pmax(FDR, .Machine$double.xmin)), 20)]

# 所有组合以浅灰小点提供矩阵定位；仅显著组合用彩色气泡编码效应与FDR。
p7a <- ggplot(plot_a, aes(x = Gene, y = DisplayDrug)) +
  geom_point(size = 0.38, color = "#E3E6EA") +
  geom_point(
    data = plot_a[Significant == TRUE],
    aes(size = FDRStrength, color = AssociationZ), alpha = 0.92
  ) +
  facet_grid(
    rows = vars(PathwayFacet), scales = "free_y", space = "free_y", switch = "y"
  ) +
  scale_y_discrete(position = "right") +
  scale_color_gradient2(
    low = "#20A486", mid = "#F7F7F7", high = "#D73027",
    midpoint = 0, limits = c(-10, 10), oob = squish,
    name = "Association z"
  ) +
  scale_size_continuous(
    range = c(1.1, 5.2), limits = c(-log10(FDR_CUTOFF), 20),
    breaks = c(2, 5, 10, 20), name = expression(-log[10](FDR))
  ) +
  labs(
    title = "TCGA-LIHC predicted drug response-candidate gene associations",
    subtitle = sprintf(
      paste0(
        "%d combined drugs: %d high-coverage drugs plus %d additional non-zero GDSC strict-network drugs; ",
        "%d of %d candidate genes have at least one significant association (n=%d tumours)"
      ),
      length(figure_drugs), length(high_coverage_drugs),
      length(setdiff(strict_nonzero_drugs, high_coverage_drugs)),
      length(gene_order), length(matched_genes), length(common_patients)
    ),
    x = "Candidate gene", y = NULL,
    caption = paste0(
      "Genes are ordered left-to-right by the mean Fisher z of significant associations; ",
      "negative association indicates lower predicted LN(IC50) (relative sensitivity), and positive association indicates higher predicted LN(IC50) (relative resistance). ",
      "|R| > 0.3 and FDR < 0.05."
    )
  ) +
  theme_bw(base_size = 7, base_family = "Helvetica") +
  theme(
    panel.grid = element_line(color = "#ECEFF1", linewidth = 0.25),
    panel.border = element_rect(color = "#5A5A5A", linewidth = 0.45),
    axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5,
                               size = 5.1, color = "#252525"),
    axis.text.y = element_text(size = 6.4, color = "#252525"),
    axis.title.x = element_text(size = 8, face = "bold", margin = margin(t = 6)),
    strip.placement = "outside",
    strip.background = element_rect(fill = "#F2F3F5", color = "#B7BCC3", linewidth = 0.35),
    strip.text.y.left = element_text(angle = 0, hjust = 1, size = 6.4, face = "bold"),
    plot.title = element_text(size = 12, face = "bold"),
    plot.subtitle = element_text(size = 7.6, color = "#4D4D4D", margin = margin(b = 6)),
    plot.caption = element_text(size = 6.1, color = "#4D4D4D", hjust = 0),
    legend.position = "bottom",
    legend.box = "horizontal",
    legend.title = element_text(size = 7, face = "bold"),
    legend.text = element_text(size = 6.5),
    panel.spacing.y = unit(0.8, "mm"),
    plot.margin = margin(8, 14, 8, 8)
  ) +
  guides(
    color = guide_colorbar(order = 1, title.position = "top", barwidth = unit(35, "mm")),
    size = guide_legend(order = 2, title.position = "top", nrow = 1)
  )

# ----------------------------- 4. 图7B统计 -----------------------------
# 仅在指定通路中出现、且在TCGA表达矩阵中可检测的已知药物靶基因进入相关分析。
expressed_targets <- intersect(unique(pathway_target_links$Target), rownames(expr_patient))
target_gene_r <- cor(
  t(expr_patient[expressed_targets, , drop = FALSE]),
  t(expr_patient[matched_genes, , drop = FALSE]),
  use = "pairwise.complete.obs",
  method = "pearson"
)
target_gene_p <- cor_pvalue(target_gene_r, length(common_patients))
target_gene_fdr <- matrix(
  p.adjust(target_gene_p, method = "BH"),
  nrow = nrow(target_gene_p), dimnames = dimnames(target_gene_p)
)
for (target in intersect(rownames(target_gene_r), colnames(target_gene_r))) {
  target_gene_r[target, target] <- NA_real_
  target_gene_p[target, target] <- NA_real_
  target_gene_fdr[target, target] <- NA_real_
}

target_gene_table <- as.data.table(as.table(target_gene_r))
setnames(target_gene_table, c("Target", "Gene", "TargetGeneR"))
target_gene_table[, TargetGenePvalue := as.vector(target_gene_p)]
target_gene_table[, TargetGeneFDR := as.vector(target_gene_fdr)]
target_gene_table <- target_gene_table[
  !is.na(TargetGeneR) & abs(TargetGeneR) > CORR_ABS_CUTOFF & TargetGeneFDR < FDR_CUTOFF
]
target_gene_table[, CorrelationDirection := fifelse(
  TargetGeneR < 0, "Negative correlation", "Positive correlation"
)]

drug_gene_sig <- gene_drug_table[
  Drug %in% mapped_drugs & Significant == TRUE,
  .(Drug, Gene, DrugGeneR = R, DrugGeneFDR = FDR, DrugGeneZ = AssociationZ)
]
full_chains <- merge(
  pathway_target_links[Drug %in% mapped_drugs],
  target_gene_table,
  by = "Target", allow.cartesian = TRUE
)
full_chains <- merge(
  full_chains,
  drug_gene_sig,
  by = c("Drug", "Gene"), allow.cartesian = TRUE
)
full_chains[, EvidenceScore := abs(DrugGeneR) * abs(TargetGeneR)]

if (nrow(full_chains) == 0) {
  stop("没有形成满足双重相关性条件的完整四层证据链")
}

# 正式网络对每个“药物—通路—靶基因”组合最多保留3个候选基因：若该组合
# 存在负相关，先保留证据最强的1条负相关，再以最强正相关补足；这样既控制
# 网络密度，也不会因正相关数量占优而把真实负相关方向从正文图中全部挤掉。
# 随后按连接药物数和最大证据分数选取最多40个基因；完整链不删减地另存CSV。
setorder(full_chains, Drug, Pathway, Target, -EvidenceScore, TargetGeneFDR, DrugGeneFDR)
plot_chains <- full_chains[, {
  negative_edges <- .SD[CorrelationDirection == "Negative correlation"]
  negative_edges <- head(negative_edges[order(-EvidenceScore)], 1)
  positive_edges <- .SD[CorrelationDirection == "Positive correlation"]
  positive_edges <- head(
    positive_edges[order(-EvidenceScore)],
    TOP_GENES_PER_DRUG_TARGET - nrow(negative_edges)
  )
  rbindlist(list(negative_edges, positive_edges), use.names = TRUE)
}, by = .(Drug, Pathway, Target)]
gene_rank <- plot_chains[, .(
  DrugConnections = uniqueN(Drug),
  TargetConnections = uniqueN(Target),
  MaxEvidence = max(EvidenceScore)
), by = Gene]
setorder(gene_rank, -DrugConnections, -TargetConnections, -MaxEvidence, Gene)
# 负相关基因先进入展示名单，其余名额再按总体证据排序填充。
negative_genes <- unique(plot_chains[CorrelationDirection == "Negative correlation", Gene])
network_genes <- unique(c(
  negative_genes,
  head(setdiff(gene_rank$Gene, negative_genes), MAX_NETWORK_GENES - length(negative_genes))
))
plot_chains <- plot_chains[Gene %in% network_genes]

# -------------------------- 5. 图7B手工分层布局 --------------------------
# 节点排序采用相邻层平均位置的重心法，减少无意义交叉；最终坐标固定，确保
# 四层含义清晰且后续重绘具有可重复性。
# 图7B左侧显示与图7A一致的全部42个药物。关联性分配的药物仅连接至
# 相应Hallmark通路，不继续绘制靶点和候选基因边，避免把关联误画成靶向证据。
network_drugs <- drug_order
complete_network_drugs <- unique(plot_chains$Drug)
# 图7B删除同时满足“无药物主通路归属且无完整靶点证据链”的空通路。
# 本批数据中为angiogenesis和interferon gamma response；16条通路仍全部参与
# 上游统计，这里只压缩网络图的空节点，避免无信息标签占据版面。
active_network_pathways <- union(
  unique(figure_drug_summary$PrimaryPathway),
  unique(pathway_target_links$Pathway)
)
network_pathways <- selected_pathways[selected_pathways %in% active_network_pathways]

make_y <- function(items) {
  if (length(items) == 1) return(setNames(0.5, items))
  setNames(seq(0.96, 0.04, length.out = length(items)), items)
}

drug_y <- make_y(network_drugs)
pathway_y <- make_y(network_pathways)

# 通路—靶点层展示全部已知靶点重叠证据；即使该靶点未形成满足阈值的
# 靶点—候选基因相关边，也保留为终止于靶点层的可审计证据。
network_target_links <- unique(pathway_target_links[
  Drug %in% mapped_drugs & Pathway %in% network_pathways,
  .(Pathway, Target)
])
target_order <- network_target_links[, .(
  Barycentre = mean(pathway_y[Pathway])
), by = Target][order(-Barycentre), Target]
target_y <- make_y(target_order)

gene_order_network <- plot_chains[, .(
  Barycentre = mean(target_y[Target]),
  Evidence = max(EvidenceScore)
), by = Gene][order(-Barycentre, -Evidence), Gene]
gene_y <- make_y(gene_order_network)

edge_drug_pathway <- unique(figure_drug_summary[, .(
  Drug, Pathway = PrimaryPathway, MappingEvidence
)])
edge_drug_pathway[, `:=`(
  # 在线条与文字之间保留明确留白，避免长通路名称被连线穿过。
  x = 1.04, xend = 1.70, y = drug_y[Drug], yend = pathway_y[Pathway]
)]
edge_pathway_target <- copy(network_target_links)
edge_pathway_target[, `:=`(
  x = 2.30, xend = 2.72, y = pathway_y[Pathway], yend = target_y[Target]
)]
edge_target_gene <- unique(plot_chains[, .(
  Target, Gene, TargetGeneR, CorrelationDirection
)])
edge_target_gene[, `:=`(
  x = 3.28, xend = 3.90, y = target_y[Target], yend = gene_y[Gene]
)]

drug_nodes <- data.table(
  x = 1, y = drug_y[network_drugs], Label = clean_drug_name(network_drugs)
)
pathway_nodes <- data.table(
  x = 2, y = pathway_y[network_pathways],
  Label = unname(pathway_display[network_pathways])
)
target_nodes <- data.table(x = 3, y = target_y[target_order], Label = target_order)
gene_nodes <- data.table(x = 4, y = gene_y[gene_order_network], Label = gene_order_network)

pathway_palette <- c(
  setNames(hcl.colors(length(selected_pathways), "Dark 3"), selected_pathways)
)
edge_drug_pathway[, EdgeColor := pathway_palette[Pathway]]
edge_pathway_target[, EdgeColor := pathway_palette[Pathway]]
if (anyNA(edge_drug_pathway[, .(x, xend, y, yend, EdgeColor)])) {
  stop("图7B药物—通路边存在缺失坐标或颜色")
}
if (anyNA(edge_pathway_target[, .(x, xend, y, yend, EdgeColor)])) {
  stop("图7B通路—靶点边存在缺失坐标或颜色")
}
if (anyNA(edge_target_gene[, .(x, xend, y, yend, TargetGeneR)])) {
  stop("图7B靶点—候选基因边存在缺失坐标或相关系数")
}

p7b <- ggplot() +
  geom_curve(
    data = edge_drug_pathway,
    aes(x = x, y = y, xend = xend, yend = yend, color = I(EdgeColor),
        linetype = MappingEvidence),
    curvature = 0.10, linewidth = 0.65, alpha = 0.48
  ) +
  geom_curve(
    data = edge_pathway_target,
    aes(x = x, y = y, xend = xend, yend = yend, color = I(EdgeColor)),
    curvature = 0.10, linewidth = 0.65, alpha = 0.48
  ) +
  geom_curve(
    data = edge_target_gene,
    aes(x = x, y = y, xend = xend, yend = yend,
        color = CorrelationDirection, linewidth = abs(TargetGeneR)),
    curvature = 0.12, alpha = 0.66, show.legend = TRUE
  ) +
  geom_label(
    data = drug_nodes, aes(x = x, y = y, label = Label),
    hjust = 1, nudge_x = -0.035, size = 2.15, family = "Helvetica",
    linewidth = 0, fill = alpha("white", 0.86), label.padding = unit(0.05, "lines")
  ) +
  geom_label(
    data = pathway_nodes, aes(x = x, y = y, label = Label),
    size = 2.15, family = "Helvetica", fontface = "bold",
    linewidth = 0, fill = alpha("white", 0.90), label.padding = unit(0.05, "lines")
  ) +
  geom_label(
    data = target_nodes, aes(x = x, y = y, label = Label),
    size = 2.25, family = "Helvetica", fontface = "bold",
    linewidth = 0, fill = alpha("white", 0.90), label.padding = unit(0.05, "lines")
  ) +
  geom_label(
    data = gene_nodes, aes(x = x, y = y, label = Label),
    hjust = 0, nudge_x = 0.035, size = 2.15, family = "Helvetica",
    linewidth = 0, fill = alpha("white", 0.86), label.padding = unit(0.05, "lines")
  ) +
  annotate("label", x = 1, y = 1.055, label = "Drugs", size = 3.1,
           fontface = "bold", color = "white", fill = "#C78336", linewidth = 0) +
  annotate("label", x = 2, y = 1.055, label = "Selected pathways", size = 3.1,
           fontface = "bold", color = "white", fill = "#3573A6", linewidth = 0) +
  annotate("label", x = 3, y = 1.055, label = "Known drug targets", size = 3.1,
           fontface = "bold", color = "white", fill = "#B23A3A", linewidth = 0) +
  annotate("label", x = 4, y = 1.055, label = "Candidate genes", size = 3.1,
           fontface = "bold", color = "white", fill = "#6AA84F", linewidth = 0) +
  scale_color_manual(
    name = "Target-gene correlation",
    values = c("Negative correlation" = "#20A486", "Positive correlation" = "#C51B8A")
  ) +
  scale_linetype_manual(
    name = "Drug-pathway evidence",
    values = c(
      "Known target overlap" = "solid",
      "Hallmark activity association (significant)" = "22",
      "Hallmark activity association (exploratory)" = "11"
    ),
    labels = c(
      "Known target overlap" = "Target overlap",
      "Hallmark activity association (significant)" = "Significant pathway association",
      "Hallmark activity association (exploratory)" = "Exploratory pathway association"
    )
  ) +
  scale_linewidth_continuous(range = c(0.45, 1.25), guide = "none") +
  guides(
    linetype = guide_legend(order = 1, title.position = "top", nrow = 1,
                            override.aes = list(color = "#555555", linewidth = 0.8)),
    color = guide_legend(order = 2, title.position = "top", nrow = 1,
                         override.aes = list(linewidth = 0.9, alpha = 1))
  ) +
  coord_cartesian(xlim = c(0.55, 4.45), ylim = c(0, 1.09), clip = "off") +
  labs(
    title = "TCGA-LIHC drug-pathway-target-candidate gene evidence network",
    subtitle = sprintf(
      paste0(
        "%d Figure 7A drugs are shown; %d drugs continue through complete pathway-target-gene evidence ",
        "(%d pathways, %d known targets and %d displayed candidate genes)"
      ),
      length(network_drugs), length(complete_network_drugs),
      length(network_pathways), length(target_order), length(gene_order_network)
    ),
    caption = sprintf(
      paste0(
        "Drug-pathway assignment: target overlap first; otherwise the strongest significant TCGA-LIHC association among 16 MSigDB Hallmark pathways.\n",
        "Association-only links (dashed) stop at the pathway layer and do not imply direct targeting; target-gene edges: green = negative, magenta = positive.\n",
        "Up to %d direction-aware candidate genes per drug-pathway-target chain and %d genes in total are plotted; all evidence chains are retained in the source table."
      ),
      TOP_GENES_PER_DRUG_TARGET, MAX_NETWORK_GENES
    )
  ) +
  theme_void(base_family = "Helvetica") +
  theme(
    plot.title = element_text(size = 12, face = "bold", hjust = 0),
    plot.subtitle = element_text(size = 8, color = "#4D4D4D", hjust = 0),
    plot.caption = element_text(size = 6.2, color = "#4D4D4D", hjust = 0),
    legend.position = "bottom",
    legend.box = "horizontal",
    legend.box.just = "center",
    legend.title = element_text(size = 7.2, face = "bold"),
    legend.text = element_text(size = 6.8),
    legend.key.width = unit(1.6, "lines"),
    legend.spacing.x = unit(0.35, "lines"),
    plot.margin = margin(10, 28, 10, 28)
  )

# ----------------------------- 6. 导出结果 -----------------------------
# 正式图仅输出PDF和600 dpi TIFF，符合工作区全局绘图规则。
ggsave(
  file.path(render_dir, "07A_TCGA_LIHC_Drug_GENE_BubbleMap.pdf"),
  p7a, width = 18, height = 13.5, device = grDevices::pdf,
  family = "Helvetica", useDingbats = FALSE
)
ggsave(
  file.path(render_dir, "07A_TCGA_LIHC_Drug_GENE_BubbleMap.tiff"),
  p7a, width = 18, height = 13.5, dpi = 600,
  device = ragg::agg_tiff, compression = "lzw"
)
ggsave(
  file.path(render_dir, "07B_TCGA_LIHC_Drug_Pathway_Target_GENE_Network.pdf"),
  p7b, width = 15.5, height = 14.5, device = grDevices::pdf,
  family = "Helvetica", useDingbats = FALSE
)
ggsave(
  file.path(render_dir, "07B_TCGA_LIHC_Drug_Pathway_Target_GENE_Network.tiff"),
  p7b, width = 15.5, height = 14.5, dpi = 600,
  device = ragg::agg_tiff, compression = "lzw"
)

# 支撑表保留全部统计结果、排除原因与正式图子集，便于审稿复核。
fwrite(gene_drug_table, file.path(table_dir, "06_Fig7A_All_Drug_GENE_Correlations.csv"))
fwrite(drug_summary, file.path(table_dir, "06_Fig7A_Drug_Selection_Summary.csv"))
fwrite(strict_drug_map, file.path(table_dir, "06_Fig7A_StrictNetwork_TCGA_Drug_Mapping.csv"))
fwrite(figure_drug_selection, file.path(table_dir, "06_Fig7A_Combined_Drug_Selection.csv"))
fwrite(figure_drug_summary, file.path(table_dir, "06_Fig7A_Pathway_Assignment.csv"))
fwrite(pathway_counts, file.path(table_dir, "06_Fig7A_Pathway_Display_Order.csv"))
fwrite(figure_gene_summary, file.path(table_dir, "06_Fig7A_Gene_Display_Order.csv"))
fwrite(pathway_target_links, file.path(table_dir, "06_Fig7B_Drug_Pathway_Target_Links.csv"))
fwrite(target_gene_table, file.path(table_dir, "06_Fig7B_Target_GENE_Correlations.csv"))
fwrite(full_chains, file.path(table_dir, "06_Fig7B_Full_Evidence_Chains.csv"))
fwrite(plot_chains, file.path(table_dir, "06_Fig7B_Plot_Evidence_Chains.csv"))
fwrite(edge_drug_pathway, file.path(table_dir, "06_Fig7B_CombinedDrug_Pathway_Edges.csv"))
target_alias_audit <- rbindlist(lapply(names(target_alias_map), function(raw_target) {
  data.table(RawTarget = raw_target, NormalizedTarget = target_alias_map[[raw_target]])
}))
fwrite(target_alias_audit, file.path(table_dir, "06_Fig7_Target_Alias_Normalization.csv"))

run_summary <- data.table(
  Item = c(
    "Matched tumour samples", "Input candidate genes", "Matched candidate genes",
    "Predicted drugs", "20 percent gene cutoff", "High-coverage drugs",
    "GDSC strict main-network drugs", "Strict-network drugs matched to TCGA",
    "Strict-network drugs with non-zero significant genes",
    "Strict-network zero-significance drugs removed",
    "Strict-network drugs unavailable in TCGA",
    "Figure 7A displayed drugs", "Figure 7A displayed genes",
    "Target-overlap-mapped drugs", "Hallmark-association-mapped drugs",
    "Significant Hallmark-association drugs", "Exploratory Hallmark-association drugs",
    "Figure 7B displayed drugs", "Figure 7B complete-chain drugs",
    "Figure 7B full evidence chains", "Figure 7B displayed genes"
  ),
  Value = c(
    length(common_patients), length(candidate_genes), length(matched_genes),
    ncol(drug_matrix), gene_cutoff, length(high_coverage_drugs),
    length(strict_network_drugs), length(strict_matched_drugs),
    length(strict_nonzero_drugs), length(strict_zero_drugs),
    strict_drug_map[MatchStatus != "Matched", .N], length(figure_drugs),
    length(gene_order),
    length(mapped_drugs), length(association_drugs),
    figure_drug_summary[MappingEvidence == "Hallmark activity association (significant)", uniqueN(Drug)],
    figure_drug_summary[MappingEvidence == "Hallmark activity association (exploratory)", uniqueN(Drug)],
    length(network_drugs), length(complete_network_drugs),
    nrow(full_chains), length(gene_order_network)
  )
)
fwrite(run_summary, file.path(table_dir, "06_Fig7_Run_Summary.csv"))

write_json(
  list(
    core_conclusion = paste(
      "Candidate gene expression is associated with predicted drug sensitivity and resistance",
      "in TCGA-LIHC, with a subset supported by known target and Hallmark-pathway links."
    ),
    evidence = list(
      figure_7A = "Pearson correlation between log2(TPM+1) and predicted LN(IC50)",
      figure_7B = "Known drug targets, Hallmark membership and target-gene expression correlation"
    ),
    thresholds = list(
      correlation = CORR_ABS_CUTOFF,
      FDR = FDR_CUTOFF,
      twenty_percent_gene_fraction = MIN_GENE_FRACTION,
      note = paste(
        "Figure 7A/7B use the union of all drugs meeting the 20% significant-gene rule",
        "and GDSC strict-network drugs with at least one significant candidate-gene association."
      )
    ),
    pathway_assignment = list(
      gdsc_strict_main_network_drugs = length(strict_network_drugs),
      tcga_matched_strict_network_drugs = length(strict_matched_drugs),
      strict_network_nonzero_drugs = length(strict_nonzero_drugs),
      strict_network_zero_significance_drugs_removed = strict_zero_drugs,
      high_coverage_drugs = length(high_coverage_drugs),
      unavailable_in_tcga_prediction_matrix = strict_drug_map[MatchStatus != "Matched", NetworkDrug],
      displayed_drugs = length(figure_drugs),
      target_overlap_drugs = mapped_drugs,
      association_mapped_drugs = association_drugs,
      reason = paste(
        "Figure 7A/7B drugs combine the original >=20% significant-candidate-gene set with non-zero drugs from",
        "the intersection of the GDSC strict main network and the TCGA prediction matrix. Known target overlap has priority.",
        "Remaining drugs are assigned to the strongest",
        "TCGA-LIHC association among the 16 selected MSigDB Hallmark pathways; association",
        "mapping does not imply direct drug targeting and does not continue to the target layer."
      )
    ),
    interpretation_limit = paste(
      "The drug values are model-predicted LN(IC50), not measured patient response;",
      "correlations do not establish causality or clinical efficacy."
    )
  ),
  file.path(table_dir, "06_Fig7_QA_Notes.json"),
  auto_unbox = TRUE, pretty = TRUE
)

cat("Figure 7A displayed drugs:", length(figure_drugs), "\n")
cat("Figure 7B full evidence chains:", nrow(full_chains), "\n")
cat("Figure 7B plotted genes:", length(gene_order_network), "\n")
