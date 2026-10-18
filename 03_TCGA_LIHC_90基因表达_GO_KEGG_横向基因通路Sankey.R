# =============================================================================
# TCGA-LIHC 90基因表达 + Gene-to-pathway Sankey（GO与KEGG分别输出）
#
# 版式严格沿用现有横向publication图：
#   全部样本表达热图 → 90个基因名称/节点 → 逐基因Sankey流带 → 通路节点
#   → 富集命中数与BH-FDR。
#
# 与旧版的关键区别：旧版是“一个通路模块整体汇成一条宽带”；本版的每条流带
# 都对应一个真实的“目标基因—通路”成员关系，因此中间区域是真正的Sankey。
# GO与KEGG分别导出PDF、600 dpi TIFF和R生成的质检PNG。
# =============================================================================

rm(list = ls())
options(stringsAsFactors = FALSE)

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(ggnewscale)
  library(scales)
  library(ragg)
  library(jsonlite)
})

# ------------------------------ 1. 路径与参数 -------------------------------
cmd_args <- commandArgs(trailingOnly = FALSE)
script_arg <- grep("^--file=", cmd_args, value = TRUE)
if (length(script_arg) != 1L) stop("请使用Rscript运行本脚本。")
script_file <- normalizePath(sub("^--file=", "", script_arg), winslash = "/")
project_dir <- normalizePath(file.path(dirname(script_file), "..", ".."), winslash = "/")

output_dir <- file.path(project_dir, "output", "2.3_90基因表达与通路富集")
plot_dir <- file.path(output_dir, "plots")
table_dir <- file.path(output_dir, "tables")
qa_dir <- file.path(output_dir, "qa")
dir.create(plot_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(table_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(qa_dir, recursive = TRUE, showWarnings = FALSE)

gene_file <- file.path(project_dir, "data", "geneBrowser90.txt")
heatmap_file <- file.path(table_dir, "expression_heatmap_source_data.csv")
sample_file <- file.path(table_dir, "expression_sample_manifest.csv")
mapping_file <- file.path(table_dir, "90_gene_SYMBOL_Entrez_mapping.csv")
go_file <- file.path(table_dir, "GO_enrichment_full.csv")
kegg_file <- file.path(table_dir, "KEGG_enrichment_full.csv")

required_files <- c(gene_file, heatmap_file, sample_file, mapping_file, go_file, kegg_file)
if (any(!file.exists(required_files))) {
  stop("缺少前序分析文件：", paste(required_files[!file.exists(required_files)], collapse = "; "))
}

figure_width_mm <- 430
figure_height_mm <- 250
z_limit <- 2.5
go_each_ontology_n <- 4L
kegg_top_n <- 10L

clean_gene_symbol <- function(x) trimws(gsub("\u00A0", " ", x, fixed = TRUE))
wrap_labels <- function(x, width = 23L) {
  vapply(x, function(value) paste(strwrap(value, width = width), collapse = "\n"), character(1))
}
format_fdr <- function(x) formatC(x, format = "e", digits = 1)

# 平滑Sankey流带。起点和终点都是有高度的子区间，不是简单连线。
make_ribbon <- function(x1, x2, y1_bottom, y1_top, y2_bottom, y2_top, n = 100L) {
  tt <- seq(0, 1, length.out = n)
  smooth_step <- 3 * tt^2 - 2 * tt^3
  xx <- x1 + (x2 - x1) * tt
  top <- y1_top + (y2_top - y1_top) * smooth_step
  bottom <- y1_bottom + (y2_bottom - y1_bottom) * smooth_step
  data.frame(x = c(xx, rev(xx)), y = c(top, rev(bottom)))
}

# ------------------------ 2. 读取前序表达与富集结果 --------------------------
gene_records <- clean_gene_symbol(readLines(gene_file, encoding = "UTF-8", warn = FALSE)[-1])
gene_90 <- unique(gene_records[nzchar(gene_records)])
if (length(gene_90) != 90L) stop("目标基因去重后应为90个，目前为：", length(gene_90))

heatmap_source <- read.csv(heatmap_file, check.names = FALSE)
sample_meta <- read.csv(sample_file, check.names = FALSE)
gene_id_mapping <- read.csv(mapping_file, check.names = FALSE) %>%
  mutate(EntrezID = as.character(EntrezID))
go_full <- read.csv(go_file, check.names = FALSE)
kegg_full <- read.csv(kegg_file, check.names = FALSE)

if (!all(c("Sample", "Gene", "ExpressionZ") %in% colnames(heatmap_source))) {
  stop("表达热图源数据缺少Sample、Gene或ExpressionZ列。")
}
if (n_distinct(heatmap_source$Gene) != 90L) stop("表达热图源数据未覆盖全部90基因。")

# 使用前序分析保存的样本顺序；同组内顺序来自表达层次聚类。
sample_order <- sample_meta$Sample
normal_n <- sum(sample_meta$Group == "Normal")
tumor_n <- sum(sample_meta$Group == "Tumor")
sample_x_lookup <- setNames(seq(0, 100, length.out = length(sample_order)), sample_order)

go_significant <- go_full %>% filter(is.finite(p.adjust), p.adjust < 0.05)
kegg_significant <- kegg_full %>% filter(is.finite(p.adjust), p.adjust < 0.05)
if (nrow(go_significant) == 0L) stop("GO无BH-FDR<0.05条目。")
if (nrow(kegg_significant) == 0L) stop("KEGG无BH-FDR<0.05通路。")

go_top <- go_significant %>%
  group_by(ONTOLOGY) %>%
  arrange(p.adjust, desc(Count), .by_group = TRUE) %>%
  slice_head(n = go_each_ontology_n) %>%
  ungroup() %>%
  arrange(factor(ONTOLOGY, levels = c("BP", "CC", "MF")), p.adjust, desc(Count)) %>%
  mutate(PathwayRank = row_number(), NegLog10FDR = -log10(pmax(p.adjust, .Machine$double.xmin)))

kegg_top <- kegg_significant %>%
  arrange(p.adjust, desc(Count)) %>%
  slice_head(n = kegg_top_n) %>%
  mutate(PathwayRank = row_number(), NegLog10FDR = -log10(pmax(p.adjust, .Machine$double.xmin)))

# ------------------------ 3. 解析Gene—Pathway成员关系 ------------------------
enrichment_alias <- c(PKM2 = "PKM", ADAR1 = "ADAR", ADGRG1 = "GPR56", CCN2 = "CTGF")
symbol_to_target <- setNames(gene_90, gene_90)
for (target_gene in names(enrichment_alias)) {
  symbol_to_target[unname(enrichment_alias[target_gene])] <- target_gene
}

go_membership <- bind_rows(lapply(seq_len(nrow(go_top)), function(i) {
  source_symbols <- strsplit(as.character(go_top$geneID[i]), "/", fixed = TRUE)[[1]]
  data.frame(
    Gene = unname(symbol_to_target[source_symbols]),
    SourceGene = source_symbols,
    Pathway = as.character(go_top$Description[i]),
    PathwayRank = go_top$PathwayRank[i],
    Ontology = as.character(go_top$ONTOLOGY[i]),
    p.adjust = go_top$p.adjust[i],
    stringsAsFactors = FALSE
  )
})) %>%
  filter(!is.na(Gene), Gene %in% gene_90) %>%
  distinct(Gene, Pathway, .keep_all = TRUE)

kegg_membership <- bind_rows(lapply(seq_len(nrow(kegg_top)), function(i) {
  data.frame(
    EntrezID = strsplit(as.character(kegg_top$geneID[i]), "/", fixed = TRUE)[[1]],
    Pathway = as.character(kegg_top$Description[i]),
    PathwayRank = kegg_top$PathwayRank[i],
    p.adjust = kegg_top$p.adjust[i],
    stringsAsFactors = FALSE
  )
})) %>%
  left_join(gene_id_mapping %>% select(Gene, EntrezID), by = "EntrezID") %>%
  filter(!is.na(Gene), Gene %in% gene_90) %>%
  distinct(Gene, Pathway, .keep_all = TRUE)

if (nrow(go_membership) == 0L || nrow(kegg_membership) == 0L) {
  stop("未能恢复Gene—Pathway成员关系。")
}

write.csv(go_top, file.path(table_dir, "GO_horizontal_Sankey_top_terms.csv"), row.names = FALSE)
write.csv(kegg_top, file.path(table_dir, "KEGG_horizontal_Sankey_top_pathways.csv"), row.names = FALSE)
write.csv(go_membership, file.path(table_dir, "GO_horizontal_Sankey_gene_term_membership.csv"), row.names = FALSE)
write.csv(kegg_membership, file.path(table_dir, "KEGG_horizontal_Sankey_gene_pathway_membership.csv"), row.names = FALSE)

# ----------------------- 4. 横向表达—Sankey绘图函数 --------------------------
build_horizontal_sankey <- function(membership, pathway_table, analysis_name) {
  # 基因排序优先减少Sankey交叉：先按最早关联通路，再按平均通路秩与连接数排序；
  # 没有进入Top通路的目标基因仍完整保留在热图底部，以保证90基因全展示。
  gene_stats <- membership %>%
    group_by(Gene) %>%
    summarise(
      PrimaryRank = min(PathwayRank),
      MeanRank = mean(PathwayRank),
      PathwayHits = n_distinct(Pathway),
      .groups = "drop"
    ) %>%
    arrange(PrimaryRank, MeanRank, desc(PathwayHits), match(Gene, gene_90))

  linked_order <- gene_stats$Gene
  unlinked_order <- setdiff(gene_90, linked_order)
  final_gene_order <- c(linked_order, unlinked_order)
  gene_position <- data.frame(
    Gene = final_gene_order,
    GeneRank = seq_along(final_gene_order),
    RowY = length(final_gene_order) - seq_along(final_gene_order) + 1,
    stringsAsFactors = FALSE
  ) %>%
    left_join(gene_stats, by = "Gene") %>%
    mutate(Linked = !is.na(PrimaryRank))

  heatmap_data <- heatmap_source %>%
    filter(Gene %in% gene_90, Sample %in% sample_order) %>%
    mutate(
      PlotX = unname(sample_x_lookup[Sample]),
      RowY = gene_position$RowY[match(Gene, gene_position$Gene)]
    )

  # 通路块高度与实际映射到目标基因的连接数成比例，并在90行可用高度内留小间隙。
  pathway_nodes <- membership %>%
    count(Pathway, PathwayRank, name = "MappedGeneCount") %>%
    left_join(
      pathway_table %>%
        transmute(
          Pathway = as.character(Description), PathwayRank,
          SourceCount = Count, p.adjust, NegLog10FDR,
          Ontology = if ("ONTOLOGY" %in% colnames(pathway_table)) as.character(ONTOLOGY) else NA_character_
        ),
      by = c("Pathway", "PathwayRank")
    ) %>%
    arrange(PathwayRank)

  node_gap <- 0.48
  available_height <- 89 - node_gap * (nrow(pathway_nodes) - 1)
  pathway_nodes$NodeHeight <- available_height * pathway_nodes$MappedGeneCount / sum(pathway_nodes$MappedGeneCount)
  current_top <- 90.5
  pathway_nodes$ymax <- NA_real_
  pathway_nodes$ymin <- NA_real_
  for (i in seq_len(nrow(pathway_nodes))) {
    pathway_nodes$ymax[i] <- current_top
    pathway_nodes$ymin[i] <- current_top - pathway_nodes$NodeHeight[i]
    current_top <- pathway_nodes$ymin[i] - node_gap
  }
  pathway_nodes$ymid <- (pathway_nodes$ymin + pathway_nodes$ymax) / 2
  pathway_nodes$PathwayLabel <- ifelse(
    is.na(pathway_nodes$Ontology),
    wrap_labels(pathway_nodes$Pathway, 22),
    paste0("[", pathway_nodes$Ontology, "] ", wrap_labels(pathway_nodes$Pathway, 20))
  )
  pathway_nodes$FDRLabel <- format_fdr(pathway_nodes$p.adjust)

  # 为每个基因节点与通路节点分别切分子区间；相同LinkID两端子区间形成流带。
  link_layout <- membership %>%
    left_join(gene_position %>% select(Gene, RowY, PathwayHits), by = "Gene") %>%
    left_join(
      pathway_nodes %>% select(Pathway, PathwayRank, ymin, ymax, NodeHeight, MappedGeneCount),
      by = c("Pathway", "PathwayRank")
    ) %>%
    arrange(RowY, PathwayRank) %>%
    group_by(Gene) %>%
    mutate(
      GeneLinkIndex = row_number(),
      GeneLinkN = n(),
      GeneUnit = 0.72 / GeneLinkN,
      GeneYBottom = RowY - 0.36 + (GeneLinkIndex - 1) * GeneUnit,
      GeneYTop = GeneYBottom + GeneUnit
    ) %>%
    ungroup() %>%
    arrange(PathwayRank, desc(RowY)) %>%
    group_by(Pathway, PathwayRank) %>%
    mutate(
      PathwayLinkIndex = row_number(),
      PathwayUnit = NodeHeight / MappedGeneCount,
      PathwayYTop = ymax - (PathwayLinkIndex - 1) * PathwayUnit,
      PathwayYBottom = PathwayYTop - PathwayUnit
    ) %>%
    ungroup() %>%
    mutate(LinkID = paste0(analysis_name, "_", row_number()))

  ribbon_data <- bind_rows(lapply(seq_len(nrow(link_layout)), function(i) {
    ribbon_i <- make_ribbon(
      x1 = 110.0, x2 = 127.0,
      y1_bottom = link_layout$GeneYBottom[i], y1_top = link_layout$GeneYTop[i],
      y2_bottom = link_layout$PathwayYBottom[i], y2_top = link_layout$PathwayYTop[i]
    )
    ribbon_i$LinkID <- link_layout$LinkID[i]
    ribbon_i$Pathway <- link_layout$Pathway[i]
    ribbon_i
  }))

  pathway_palette <- c(
    "#D98B82", "#7098B8", "#E4B56E", "#8BAD9F", "#B39BC7", "#C9A076",
    "#7DA9BD", "#C18179", "#9B90B4", "#86A6BF", "#D5A6A1", "#6E9F98"
  )
  pathway_colors <- setNames(
    pathway_palette[seq_len(nrow(pathway_nodes))],
    pathway_nodes$Pathway
  )

  # 右侧富集条：长度=映射到90目标基因的数量；颜色=-log10(BH-FDR)。
  pathway_nodes$BarStart <- 144.0
  pathway_nodes$BarEnd <- 144.0 + 17.0 * pathway_nodes$MappedGeneCount / max(pathway_nodes$MappedGeneCount)
  alternating_background <- pathway_nodes %>% filter(PathwayRank %% 2 == 0)

  normal_end_x <- if (length(sample_order) > 1L) {
    100 * (normal_n - 1) / (length(sample_order) - 1)
  } else 0

  p <- ggplot() +
    geom_rect(
      data = alternating_background,
      aes(xmin = 126.5, xmax = 178.5, ymin = ymin, ymax = ymax),
      inherit.aes = FALSE, fill = "#F7F8F8", color = NA
    ) +
    geom_raster(
      data = heatmap_data,
      aes(x = PlotX, y = RowY, fill = ExpressionZ),
      interpolate = FALSE
    ) +
    scale_fill_gradient2(
      low = "#2B6CB0", mid = "#FFFFFF", high = "#C53030",
      midpoint = 0, limits = c(-z_limit, z_limit),
      name = "Expression\nZ-score",
      guide = guide_colorbar(
        title.position = "top",
        barwidth = grid::unit(3, "mm"), barheight = grid::unit(19, "mm")
      )
    ) +
    geom_vline(xintercept = normal_end_x, color = "white", linewidth = 0.75) +
    geom_text(
      data = gene_position,
      aes(x = 102.0, y = RowY, label = Gene),
      hjust = 0, size = 1.80, color = "#252525"
    ) +
    geom_rect(
      data = gene_position,
      aes(xmin = 108.0, xmax = 110.0, ymin = RowY - 0.36, ymax = RowY + 0.36),
      inherit.aes = FALSE,
      fill = ifelse(gene_position$Linked, "#767676", "#D9D9D9"), color = NA
    ) +
    ggnewscale::new_scale_fill() +
    geom_polygon(
      data = ribbon_data,
      aes(x = x, y = y, group = LinkID, fill = Pathway),
      alpha = 0.43, color = NA
    ) +
    geom_rect(
      data = pathway_nodes,
      aes(xmin = 127.0, xmax = 129.0, ymin = ymin, ymax = ymax, fill = Pathway),
      inherit.aes = FALSE, color = NA
    ) +
    scale_fill_manual(values = pathway_colors, guide = "none") +
    geom_text(
      data = pathway_nodes,
      aes(x = 130.2, y = ymid, label = PathwayLabel),
      hjust = 0, size = 2.00, lineheight = 0.90, color = "#202020"
    ) +
    ggnewscale::new_scale_fill() +
    geom_rect(
      data = pathway_nodes,
      aes(xmin = BarStart, xmax = BarEnd, ymin = ymid - 0.23, ymax = ymid + 0.23,
          fill = NegLog10FDR),
      inherit.aes = FALSE, color = NA
    ) +
    scale_fill_gradientn(
      colours = c("#9ECAE1", "#C7A5AE", "#C44E52", "#B2182B"),
      name = "-log10\n(FDR)",
      guide = guide_colorbar(
        title.position = "top",
        barwidth = grid::unit(3, "mm"), barheight = grid::unit(19, "mm")
      )
    ) +
    geom_text(
      data = pathway_nodes,
      aes(x = 164.6, y = ymid, label = MappedGeneCount),
      size = 2.05, fontface = "bold", color = "#202020"
    ) +
    geom_text(
      data = pathway_nodes,
      aes(x = 174.2, y = ymid, label = FDRLabel),
      size = 1.82, color = "#555555"
    ) +
    annotate("rect", xmin = 0, xmax = normal_end_x, ymin = 92.0, ymax = 93.0,
             fill = "#4FB3C8", color = NA) +
    annotate("rect", xmin = normal_end_x, xmax = 100, ymin = 92.0, ymax = 93.0,
             fill = "#E6533A", color = NA) +
    annotate("text", x = normal_end_x / 2, y = 93.65,
             label = paste0("Normal  n=", normal_n), size = 2.35, fontface = "bold") +
    annotate("text", x = (normal_end_x + 100) / 2, y = 93.65,
             label = paste0("Tumor  n=", tumor_n), size = 2.35, fontface = "bold") +
    annotate("text", x = 50, y = 95.0, label = "Expression profile",
             size = 2.70, fontface = "bold", color = "#222222") +
    annotate("text", x = 104.3, y = 91.6, label = "Gene",
             size = 2.15, fontface = "bold") +
    annotate("text", x = 118.4, y = 91.6, label = "Gene–pathway\nSankey",
             size = 1.95, lineheight = 0.90, fontface = "bold") +
    annotate("text", x = 135.4, y = 91.6,
             label = ifelse(analysis_name == "GO", "GO term", "KEGG pathway"),
             size = 2.05, fontface = "bold") +
    annotate("text", x = 152.5, y = 91.6, label = "Enrichment",
             size = 2.15, fontface = "bold") +
    annotate("text", x = 164.6, y = 91.6, label = "Genes",
             size = 2.15, fontface = "bold") +
    annotate("text", x = 174.2, y = 91.6, label = "BH-FDR",
             size = 2.15, fontface = "bold") +
    coord_cartesian(xlim = c(-1.5, 179.5), ylim = c(0.2, 96.0), clip = "off") +
    labs(
      title = paste0("TCGA-LIHC expression and ", analysis_name,
                     " functional landscape of the 90-gene panel"),
      subtitle = paste0(
        "All 90 genes are shown once; each ribbon represents one mapped gene–",
        analysis_name, " relationship (BH-FDR < 0.05)"
      ),
      x = NULL, y = NULL
    ) +
    theme_void(base_family = "Helvetica", base_size = 8) +
    theme(
      plot.title = element_text(size = 13, face = "bold", hjust = 0.5,
                                color = "#181818", margin = margin(b = 3)),
      plot.subtitle = element_text(size = 7.2, hjust = 0.5,
                                   color = "#606060", margin = margin(b = 7)),
      legend.position = "right",
      legend.justification = "center",
      legend.box = "vertical",
      legend.box.spacing = grid::unit(4, "mm"),
      legend.title = element_text(size = 6.8, face = "bold"),
      legend.text = element_text(size = 5.8),
      plot.background = element_rect(fill = "white", color = NA),
      panel.background = element_rect(fill = "white", color = NA),
      plot.margin = margin(10, 24, 10, 10)
    )

  list(
    plot = p,
    gene_position = gene_position,
    pathway_nodes = pathway_nodes,
    links = link_layout,
    ribbons = ribbon_data
  )
}

go_plot_data <- build_horizontal_sankey(go_membership, go_top, "GO")
kegg_plot_data <- build_horizontal_sankey(kegg_membership, kegg_top, "KEGG")

# ---------------------------- 5. 单图对齐门控 -------------------------------
# 横向版是一个连续ggplot坐标系，没有多个独立plot area。仍保存单面板manifest并
# 调用统一审计器，预期结论为NOT APPLICABLE（单面板），不是跳过检查。
alignment_auditor <- "C:/Users/LOGIN/.codex/skills/nature-figure/scripts/audit_panel_alignment.py"
run_single_panel_alignment <- function(prefix) {
  width_pt <- figure_width_mm / 25.4 * 72
  height_pt <- figure_height_mm / 25.4 * 72
  manifest <- list(
    schema_version = 1L,
    backend = "r-ggplot2",
    figure = list(width_pt = width_pt, height_pt = height_pt),
    panels = list(list(
      id = "integrated_panel",
      bbox_pt = c(0, 0, width_pt, height_pt),
      grid_id = "ggplot-coordinate-system-1",
      row_start = 0L, row_stop = 1L, col_start = 0L, col_stop = 1L
    )),
    exemptions = list()
  )
  layout_file <- file.path(qa_dir, paste0(prefix, ".alignment-layout.json"))
  report_file <- file.path(qa_dir, paste0(prefix, ".alignment.json"))
  overlay_file <- file.path(qa_dir, paste0(prefix, ".alignment-overlay.svg"))
  jsonlite::write_json(manifest, layout_file, auto_unbox = TRUE, pretty = TRUE, digits = NA)
  args <- c(
    shQuote(alignment_auditor), shQuote(layout_file),
    "--json-out", shQuote(report_file),
    "--overlay-svg", shQuote(overlay_file), "--strict"
  )
  output <- suppressWarnings(system2(Sys.which("python"), args, stdout = TRUE, stderr = TRUE))
  if (length(output)) message(paste(output, collapse = "\n"))
  status <- attr(output, "status")
  if (is.null(status)) status <- 0L
  if (status != 0L) stop("单面板对齐审计失败：", report_file)
}

# ------------------------------- 6. 导出 ------------------------------------
export_result <- function(plot_object, prefix) {
  run_single_panel_alignment(prefix)
  pdf_file <- file.path(plot_dir, paste0(prefix, ".pdf"))
  tiff_file <- file.path(plot_dir, paste0(prefix, ".tiff"))
  preview_file <- file.path(qa_dir, paste0(prefix, ".preview.png"))

  # 用临时SVG探针确认矢量设备能够保留可编辑文字；工作区交付仍仅保留PDF/TIFF。
  editable_text_probe <- tempfile(fileext = ".svg")
  svglite::svglite(
    editable_text_probe,
    width = figure_width_mm / 25.4,
    height = figure_height_mm / 25.4
  )
  print(plot_object)
  grDevices::dev.off()
  unlink(editable_text_probe)

  # 同时验证Cairo PDF矢量设备可用；正式PDF采用下方标准PDF设备，以便审计器
  # 正确恢复每个文字框的物理边界。
  cairo_probe <- tempfile(fileext = ".pdf")
  grDevices::cairo_pdf(
    cairo_probe,
    width = figure_width_mm / 25.4,
    height = figure_height_mm / 25.4,
    family = "Helvetica"
  )
  print(plot_object)
  grDevices::dev.off()
  unlink(cairo_probe)

  # 使用标准PDF设备保留真实字号与逐文本边界，避免Cairo的缩放文本矩阵令PDF
  # 几何审计器误判1 pt字号和跨整列文本框；useDingbats=FALSE保持通用兼容性。
  grDevices::pdf(
    pdf_file,
    width = figure_width_mm / 25.4,
    height = figure_height_mm / 25.4,
    family = "Helvetica",
    useDingbats = FALSE
  )
  print(plot_object)
  grDevices::dev.off()

  ragg::agg_tiff(
    tiff_file,
    width = figure_width_mm / 25.4,
    height = figure_height_mm / 25.4,
    units = "in", res = 600, compression = "lzw"
  )
  print(plot_object)
  grDevices::dev.off()

  ragg::agg_png(preview_file, width = 3600, height = 2092, res = 300)
  print(plot_object)
  grDevices::dev.off()

  c(pdf = pdf_file, tiff = tiff_file, preview = preview_file)
}

go_prefix <- "03A_TCGA_LIHC_90gene_GO_publication_gene_pathway_sankey"
kegg_prefix <- "03B_TCGA_LIHC_90gene_KEGG_publication_gene_pathway_sankey"
go_files <- export_result(go_plot_data$plot, go_prefix)
kegg_files <- export_result(kegg_plot_data$plot, kegg_prefix)

# 保存最终图中基因顺序、通路节点及逐连接源数据，便于审稿复核。
write.csv(go_plot_data$gene_position, file.path(table_dir, "GO_horizontal_Sankey_gene_order.csv"), row.names = FALSE)
write.csv(go_plot_data$pathway_nodes, file.path(table_dir, "GO_horizontal_Sankey_pathway_nodes.csv"), row.names = FALSE)
write.csv(go_plot_data$links, file.path(table_dir, "GO_horizontal_Sankey_links.csv"), row.names = FALSE)
write.csv(kegg_plot_data$gene_position, file.path(table_dir, "KEGG_horizontal_Sankey_gene_order.csv"), row.names = FALSE)
write.csv(kegg_plot_data$pathway_nodes, file.path(table_dir, "KEGG_horizontal_Sankey_pathway_nodes.csv"), row.names = FALSE)
write.csv(kegg_plot_data$links, file.path(table_dir, "KEGG_horizontal_Sankey_links.csv"), row.names = FALSE)

# ------------------------------- 7. QA摘要 ----------------------------------
qa_summary <- c(
  paste0("目标基因：90；每个基因在热图中仅出现一次。"),
  paste0("TCGA-LIHC样本：Normal ", normal_n, "；Tumor ", tumor_n, "；合计 ", normal_n + tumor_n, "。"),
  paste0("GO显著条目：", nrow(go_significant), "；绘制Top条目：", nrow(go_top),
         "；Sankey连接：", nrow(go_membership), "；参与基因：", n_distinct(go_membership$Gene), "。"),
  paste0("KEGG显著通路：", nrow(kegg_significant), "；绘制Top通路：", nrow(kegg_top),
         "；Sankey连接：", nrow(kegg_membership), "；参与基因：", n_distinct(kegg_membership$Gene), "。"),
  "热图方向与参考publication图一致：列为样本、行为基因；样本名称隐藏，90个基因名称显示。",
  "每条Sankey流带代表一个真实Gene—Pathway成员关系；未进入Top条目的基因保留为灰色未连接节点。",
  "GO按BP/CC/MF各取FDR最显著的4条；KEGG取整体FDR最显著的10条。",
  "表达热图使用log2(TPM+1)后的gene-wise Z-score，显示范围截断至[-2.5,2.5]。",
  "PDF为矢量输出；TIFF为600 dpi；PNG仅作R生成的视觉质检预览。",
  "解释边界：过度富集描述基因集合关联，不能单独证明样本内通路活性或因果关系。"
)
writeLines(qa_summary, file.path(qa_dir, "analysis_summary_horizontal_gene_pathway_Sankey.txt"), useBytes = TRUE)
capture.output(sessionInfo(), file = file.path(qa_dir, "sessionInfo_horizontal_gene_pathway_Sankey.txt"))

cat(paste(qa_summary, collapse = "\n"), "\n")
cat("GO PDF：", go_files["pdf"], "\n")
cat("KEGG PDF：", kegg_files["pdf"], "\n")
