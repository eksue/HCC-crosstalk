# ============================================================================
# 分析目的
# 1. 在全50条 Hallmark 客观优先级排序图中，仅将用户最终指定的9条通路标为红色；
#    这9条通路已包含客观排名前五。
# 2. 将原“Top 5 TCGA Hallmark activity”图改为最终指定9条通路的TCGA-LIHC肿瘤/正常
#    活性分布图，保留原始ssGSEA分数、组别、FDR和效应方向，不重算排名。
#
# 输入
# - 05_Final_Hallmark_priority_ranking_all50.csv：全50条通路最终RRA排名及效应量。
# - 04_TCGA_Hallmark_ssGSEA_scores.csv：样本层面Hallmark ssGSEA分数。
# - 03_TCGA_Hallmark_activity_statistics_all50.csv：肿瘤/正常比较的FDR与Cliff's delta。
#
# 统计边界
# - 红色只表示“用户预先指定或客观排名前五”，不等于所有红色通路都显著。
# - 显著性星号按全局统一规则：* FDR<0.05，** FDR<0.01，*** FDR<0.0001。
# - final RRA score只用于排序，不作为独立推断P值解读。
#
# 输出
# - plots/01_All50_Hallmark_objective_priority_ranking.pdf/.tiff（更新后覆盖）
# - plots/02_Selected9_TCGA_Hallmark_activity.pdf/.tiff
# - tables/10_Pathway_highlight_audit.csv
# - tables/11_SourceData_selected9_TCGA_activity_plot.csv
# ============================================================================

rm(list = ls())
options(stringsAsFactors = FALSE)

suppressPackageStartupMessages({
  library(dplyr)
  library(ggplot2)
  library(ggtext)
  library(jsonlite)
  library(ragg)
})

# 脚本由项目根目录启动。使用getwd()获取Windows已解析的Unicode路径，
# 避免在非UTF-8系统locale中直接解析中文路径字面量失败。
project_dir <- normalizePath(getwd(), winslash = "/", mustWork = TRUE)
analysis_dir <- file.path(project_dir, "output", "2.8_hallmark_priority")
table_dir <- file.path(analysis_dir, "tables")
plot_dir <- file.path(analysis_dir, "plots")
qa_dir <- file.path(analysis_dir, "qa")
dir.create(qa_dir, recursive = TRUE, showWarnings = FALSE)

ranking_file <- file.path(table_dir, "05_Final_Hallmark_priority_ranking_all50.csv")
score_file <- file.path(table_dir, "04_TCGA_Hallmark_ssGSEA_scores.csv")
stats_file <- file.path(table_dir, "03_TCGA_Hallmark_activity_statistics_all50.csv")
stopifnot(file.exists(ranking_file), file.exists(score_file), file.exists(stats_file))

# 全50排名图中最终仅标红用户明确指定的9条通路。
# 该集合已覆盖客观Top 5，同时不包含EMT、p53、IFN-gamma、NOTCH和Hypoxia。
red_highlight <- c(
  "HALLMARK_E2F_TARGETS",
  "HALLMARK_G2M_CHECKPOINT",
  "HALLMARK_WNT_BETA_CATENIN_SIGNALING",
  "HALLMARK_MITOTIC_SPINDLE",
  "HALLMARK_INFLAMMATORY_RESPONSE",
  "HALLMARK_TNFA_SIGNALING_VIA_NFKB",
  "HALLMARK_PI3K_AKT_MTOR_SIGNALING",
  "HALLMARK_APOPTOSIS",
  "HALLMARK_TGF_BETA_SIGNALING"
)

# 第二张活性图与排名图的红色集合完全一致。
activity_pathways <- red_highlight
activity_ncol <- 3L
activity_width_mm <- 183
activity_height_mm <- 150

# 使用用户确认的标题语义，避免简单title case破坏PI3K、AKT、WNT等规范缩写。
display_labels <- c(
  HALLMARK_E2F_TARGETS = "E2F Targets",
  HALLMARK_MITOTIC_SPINDLE = "Mitotic Spindle",
  HALLMARK_APOPTOSIS = "Apoptosis",
  HALLMARK_EPITHELIAL_MESENCHYMAL_TRANSITION = "Epithelial mesenchymal\ntransition",
  HALLMARK_G2M_CHECKPOINT = "G2M checkpoint",
  HALLMARK_HYPOXIA = "Hypoxia",
  HALLMARK_INFLAMMATORY_RESPONSE = "Inflammatory response",
  HALLMARK_TNFA_SIGNALING_VIA_NFKB = "TNF-alpha signaling\nvia NF-kB",
  HALLMARK_INTERFERON_GAMMA_RESPONSE = "Interferon-gamma\nresponse",
  HALLMARK_TGF_BETA_SIGNALING = "TGF-beta signaling",
  HALLMARK_NOTCH_SIGNALING = "NOTCH signaling",
  HALLMARK_P53_PATHWAY = "p53 pathway",
  HALLMARK_PI3K_AKT_MTOR_SIGNALING = "PI3K-AKT-mTOR\nsignaling",
  HALLMARK_WNT_BETA_CATENIN_SIGNALING = "WNT-beta-catenin\nsignaling"
)

ranking <- read.csv(ranking_file, check.names = FALSE)
scores <- read.csv(score_file, check.names = FALSE)
stats <- read.csv(stats_file, check.names = FALSE)

# 必要的数据完整性检查：任一指定通路缺失都会导致图与用户清单不一致。
missing_ranking <- setdiff(activity_pathways, ranking$Pathway)
missing_scores <- setdiff(activity_pathways, unique(scores$Pathway))
missing_stats <- setdiff(activity_pathways, stats$Pathway)
if (length(missing_ranking) + length(missing_scores) + length(missing_stats) > 0L) {
  stop(
    "指定通路在输入中缺失；ranking=", paste(missing_ranking, collapse = ";"),
    " scores=", paste(missing_scores, collapse = ";"),
    " stats=", paste(missing_stats, collapse = ";")
  )
}

# --------------------------- 1. 更新全50排名图 ---------------------------
# 客观Top 5来自既有FinalRank，不因人工标红而重排。
ranking_plot_data <- ranking %>%
  mutate(
    ObjectiveTop5 = FinalRank <= 5L,
    Highlighted = Pathway %in% red_highlight,
    # 对指定12通路使用与活性图一致的规范名称；排名图为单行列表，去掉HTML换行。
    PathwayLabelDisplay = ifelse(
      Pathway %in% names(display_labels),
      gsub("\n", " ", unname(display_labels[Pathway]), fixed = TRUE),
      PathwayLabel
    ),
    HighlightClass = ifelse(
      Highlighted,
      "Prespecified highlighted pathways",
      "Other Hallmark pathways"
    ),
    # ggtext允许只将标记通路的y轴名称加粗标红。
    PathwayLabelPlot = ifelse(
      Highlighted,
      paste0("<span style='color:#B23A48'><b>", PathwayLabelDisplay, "</b></span>"),
      paste0("<span style='color:#4D4D4D'>", PathwayLabelDisplay, "</span>")
    )
  ) %>%
  arrange(FinalRank) %>%
  mutate(PathwayLabelPlot = factor(PathwayLabelPlot, levels = rev(PathwayLabelPlot)))

highlight_audit <- ranking_plot_data %>%
  transmute(
    Pathway, PathwayLabel, FinalRank, FinalRRA, PriorityIndex,
    ObjectiveTop5, Highlighted
  ) %>%
  arrange(FinalRank)
write.csv(
  highlight_audit,
  file.path(table_dir, "10_Pathway_highlight_audit.csv"),
  row.names = FALSE
)

highlight_colours <- c(
  "Prespecified highlighted pathways" = "#B23A48",
  "Other Hallmark pathways" = "#C5CBD1"
)

p_rank <- ggplot(ranking_plot_data, aes(x = PriorityIndex, y = PathwayLabelPlot)) +
  geom_segment(
    aes(x = 0, xend = PriorityIndex, yend = PathwayLabelPlot, colour = HighlightClass),
    linewidth = 0.42, show.legend = FALSE
  ) +
  geom_point(aes(colour = HighlightClass, size = AbsCliffsDelta), alpha = 0.98) +
  scale_colour_manual(
    values = highlight_colours,
    breaks = c("Prespecified highlighted pathways", "Other Hallmark pathways")
  ) +
  scale_size_continuous(range = c(1.2, 4.0), name = "|Cliff's delta|") +
  scale_x_continuous(expand = expansion(mult = c(0.02, 0.10))) +
  labs(
    x = "Priority index (-log10 final RRA score)",
    y = NULL,
    colour = NULL,
    title = "Objective prioritization across all 50 Hallmark pathways",
    subtitle = "Red denotes the nine prespecified pathways; all remaining Hallmark pathways are shown in grey"
  ) +
  theme_classic(base_size = 6.5, base_family = "Helvetica") +
  theme(
    axis.text.y = ggtext::element_markdown(size = 5.1, margin = margin(r = 4)),
    axis.text.x = element_text(size = 5.8, colour = "#202020"),
    axis.line.y = element_blank(),
    axis.ticks.y = element_blank(),
    axis.title.x = element_text(size = 6.5),
    legend.position = "top",
    legend.box = "horizontal",
    legend.text = element_text(size = 5.6),
    legend.title = element_text(size = 5.8),
    plot.title = element_text(size = 7.5, face = "bold"),
    plot.subtitle = element_text(size = 5.8, colour = "#4D4D4D"),
    plot.margin = margin(5, 12, 5, 5)
  )

# --------------------------- 2. 12通路活性图 ---------------------------
activity_data <- scores %>%
  filter(Pathway %in% activity_pathways) %>%
  mutate(
    Pathway = factor(Pathway, levels = activity_pathways),
    Group = factor(Group, levels = c("Normal", "Tumor")),
    PathwayLabel = factor(
      unname(display_labels[as.character(Pathway)]),
      levels = unname(display_labels[activity_pathways])
    )
  )

# 星号完全根据已有全50通路BH校正FDR生成，不为了视觉一致而改动。
activity_annotation <- stats %>%
  filter(Pathway %in% activity_pathways) %>%
  mutate(
    Pathway = factor(Pathway, levels = activity_pathways),
    PathwayLabel = factor(
      unname(display_labels[as.character(Pathway)]),
      levels = unname(display_labels[activity_pathways])
    ),
    SignificanceLabel = case_when(
      FDR < 0.0001 ~ "***",
      FDR < 0.01 ~ "**",
      FDR < 0.05 ~ "*",
      TRUE ~ "ns"
    ),
    y = vapply(
      as.character(Pathway),
      function(pathway_name) {
        values <- activity_data$ssGSEA[as.character(activity_data$Pathway) == pathway_name]
        value_span <- diff(range(values, na.rm = TRUE))
        max(values, na.rm = TRUE) + max(value_span * 0.10, 0.015)
      },
      numeric(1)
    )
  )

write.csv(
  activity_data %>% mutate(Pathway = as.character(Pathway), PathwayLabel = as.character(PathwayLabel)),
  file.path(table_dir, "11_SourceData_selected9_TCGA_activity_plot.csv"),
  row.names = FALSE
)

normal_n <- length(unique(activity_data$Sample[activity_data$Group == "Normal"]))
tumor_n <- length(unique(activity_data$Sample[activity_data$Group == "Tumor"]))

p_activity <- ggplot(activity_data, aes(x = Group, y = ssGSEA, fill = Group)) +
  geom_violin(width = 0.78, trim = TRUE, alpha = 0.72, linewidth = 0.28) +
  geom_boxplot(width = 0.16, fill = "white", outlier.shape = NA, linewidth = 0.28) +
  geom_text(
    data = activity_annotation,
    aes(x = 1.5, y = y, label = SignificanceLabel),
    inherit.aes = FALSE,
    size = 2.0,
    fontface = "bold"
  ) +
  facet_wrap(~PathwayLabel, scales = "free_y", ncol = activity_ncol) +
  scale_fill_manual(values = c(Normal = "#78B7C5", Tumor = "#D9796F")) +
  scale_y_continuous(expand = expansion(mult = c(0.05, 0.18))) +
  labs(
    x = NULL,
    y = "Hallmark ssGSEA score",
    fill = NULL,
    title = "TCGA-LIHC activity of nine prespecified Hallmark pathways",
    subtitle = paste0(
      "Normal n=", normal_n, ", Tumor n=", tumor_n,
      "; Wilcoxon rank-sum test with BH correction across all 50 Hallmark pathways"
    ),
    caption = "* FDR<0.05; ** FDR<0.01; *** FDR<0.0001; ns, not significant"
  ) +
  theme_classic(base_size = 6.5, base_family = "Helvetica") +
  theme(
    strip.background = element_rect(fill = "#E6E6E6", colour = NA),
    # 这12个面板标题均为用户指定通路，统一红色加粗。
    strip.text = element_text(size = 5.8, face = "bold", colour = "#B23A48", margin = margin(4, 1, 4, 1)),
    axis.text.x = element_text(size = 5.0, colour = "#202020"),
    axis.text.y = element_text(size = 5.0, colour = "#202020"),
    axis.title.y = element_text(size = 6.2, face = "bold"),
    axis.line = element_line(linewidth = 0.3),
    axis.ticks = element_line(linewidth = 0.3),
    panel.spacing.x = unit(2.2, "mm"),
    panel.spacing.y = unit(2.8, "mm"),
    legend.position = "top",
    legend.text = element_text(size = 5.6),
    plot.title = element_text(size = 7.5, face = "bold"),
    plot.subtitle = element_text(size = 5.8, colour = "#4D4D4D"),
    plot.caption = element_text(size = 5.3, hjust = 0),
    plot.margin = margin(4, 5, 4, 5)
  )

# 对facet网格做渲染后面板几何测量。这不重画数据，只把R最终gtable中
# 所有panel的物理坐标写入后端中立的alignment manifest，供自动审计等宽、等高和间距。
write_facet_alignment_manifest <- function(plot, manifest_path, width_in, height_in, expected_n) {
  grob <- ggplotGrob(plot)
  panel_rows <- grob$layout[
    grepl("^panel-[0-9]+-[0-9]+$", grob$layout$name),
    , drop = FALSE
  ]
  panel_rows <- panel_rows[order(panel_rows$t, panel_rows$l), , drop = FALSE]
  if (nrow(panel_rows) != expected_n) {
    stop("面板对齐审计检测到的facet panel数与预期不一致。")
  }

  probe_file <- file.path(ascii_temp_dir, "facet_alignment_probe.pdf")
  grDevices::pdf(probe_file, width = width_in, height = height_in, useDingbats = FALSE)
  grid::grid.newpage()
  grid::grid.draw(grob)
  grid::grid.force()

  # gtable的null单位在静态convertWidth中可能返回0；因此在已渲染的panel viewport中
  # 用deviceLoc获取真实设备坐标。deviceLoc(valueOnly=TRUE)返回英寸，乘72转为point。
  panel_bbox_pt <- lapply(seq_len(nrow(panel_rows)), function(i) {
    row <- panel_rows[i, ]
    viewport_name <- paste0(
      row$name, ".", row$t, "-", row$l, "-", row$b, "-", row$r
    )
    grid::seekViewport(viewport_name)
    lower <- grid::deviceLoc(grid::unit(0, "npc"), grid::unit(0, "npc"), valueOnly = TRUE)
    upper <- grid::deviceLoc(grid::unit(1, "npc"), grid::unit(1, "npc"), valueOnly = TRUE)
    grid::upViewport(0)
    unname(c(lower$x, lower$y, upper$x, upper$y) * 72)
  })
  grDevices::dev.off()
  unlink(probe_file)

  if (any(!is.finite(unlist(panel_bbox_pt)))) {
    stop("面板viewport的物理坐标无法转换为point。")
  }
  panel_ids <- sprintf("p%02d", seq_len(nrow(panel_rows)))
  row_levels <- sort(unique(panel_rows$t))
  col_levels <- sort(unique(panel_rows$l))

  panels <- lapply(seq_len(nrow(panel_rows)), function(i) {
    row <- panel_rows[i, ]
    list(
      id = panel_ids[i],
      bbox_pt = panel_bbox_pt[[i]],
      grid_id = "facet-grid-1",
      row_start = as.integer(match(row$t, row_levels) - 1L),
      row_stop = as.integer(match(row$t, row_levels)),
      col_start = as.integer(match(row$l, col_levels) - 1L),
      col_stop = as.integer(match(row$l, col_levels))
    )
  })

  row_groups <- unname(lapply(split(panel_ids, panel_rows$t), as.character))
  row_groups <- Filter(function(x) length(x) >= 2L, row_groups)
  column_groups <- unname(lapply(split(panel_ids, panel_rows$l), as.character))
  column_groups <- Filter(function(x) length(x) >= 2L, column_groups)

  manifest <- list(
    schema_version = 1L,
    backend = "r-ggplot2-facet",
    figure = list(width_pt = width_in * 72, height_pt = height_in * 72),
    panels = panels,
    exemptions = list(),
    row_groups = row_groups,
    column_groups = column_groups
  )
  manifest_temp <- file.path(ascii_temp_dir, basename(manifest_path))
  jsonlite::write_json(manifest, manifest_temp, auto_unbox = TRUE, pretty = TRUE, digits = NA)
  if (!file.copy(manifest_temp, manifest_path, overwrite = TRUE)) {
    stop("面板对齐manifest复制失败。")
  }
  unlink(manifest_temp)
  invisible(manifest)
}

# --------------------------- 3. 导出 ---------------------------
# 中文项目路径下部分Windows图形设备对TIFF不稳定，先写入ASCII临时目录再复制。
ascii_temp_dir <- "D:/codexworkplace/tmp_hallmark_priority"
dir.create(ascii_temp_dir, recursive = TRUE, showWarnings = FALSE)

rank_pdf <- file.path(plot_dir, "01_All50_Hallmark_objective_priority_ranking.pdf")
rank_tiff <- file.path(plot_dir, "01_All50_Hallmark_objective_priority_ranking.tiff")
rank_pdf_temp <- file.path(ascii_temp_dir, basename(rank_pdf))
rank_tiff_temp <- file.path(ascii_temp_dir, basename(rank_tiff))

grDevices::pdf(rank_pdf_temp, width = 183 / 25.4, height = 250 / 25.4,
               family = "Helvetica", useDingbats = FALSE)
print(p_rank)
grDevices::dev.off()
ragg::agg_tiff(rank_tiff_temp, width = 183 / 25.4, height = 250 / 25.4,
               units = "in", res = 600, compression = "lzw", background = "white")
print(p_rank)
grDevices::dev.off()
if (!file.copy(rank_pdf_temp, rank_pdf, overwrite = TRUE)) stop("排名图PDF复制失败。")
if (!file.copy(rank_tiff_temp, rank_tiff, overwrite = TRUE)) stop("排名图TIFF复制失败。")
unlink(rank_pdf_temp)
unlink(rank_tiff_temp)

activity_pdf <- file.path(plot_dir, "02_Selected9_TCGA_Hallmark_activity.pdf")
activity_tiff <- file.path(plot_dir, "02_Selected9_TCGA_Hallmark_activity.tiff")
activity_pdf_temp <- file.path(ascii_temp_dir, basename(activity_pdf))
activity_tiff_temp <- file.path(ascii_temp_dir, basename(activity_tiff))

# 标题使用alpha/beta/gamma英文拼写，因此可使用标准PDF设备。
# 这样既保留可编辑文字，也避免Cairo文字变换被PDF几何审计误判为重叠。
grDevices::pdf(activity_pdf_temp, width = activity_width_mm / 25.4, height = activity_height_mm / 25.4,
               family = "Helvetica", useDingbats = FALSE)
print(p_activity)
grDevices::dev.off()
ragg::agg_tiff(activity_tiff_temp, width = activity_width_mm / 25.4, height = activity_height_mm / 25.4,
               units = "in", res = 600, compression = "lzw", background = "white")
print(p_activity)
grDevices::dev.off()
if (!file.copy(activity_pdf_temp, activity_pdf, overwrite = TRUE)) stop("12通路图PDF复制失败。")
if (!file.copy(activity_tiff_temp, activity_tiff, overwrite = TRUE)) stop("12通路图TIFF复制失败。")
unlink(activity_pdf_temp)
unlink(activity_tiff_temp)

# R后端生成的PNG仅用于本次视觉QA，不是投稿交付文件。
preview_file <- file.path(ascii_temp_dir, "02_Selected9_TCGA_Hallmark_activity_QA.png")
ragg::agg_png(preview_file, width = activity_width_mm / 25.4, height = activity_height_mm / 25.4,
              units = "in", res = 180, background = "white")
print(p_activity)
grDevices::dev.off()

rank_preview_file <- file.path(ascii_temp_dir, "01_All50_Hallmark_priority_highlight_QA.png")
ragg::agg_png(rank_preview_file, width = 183 / 25.4, height = 250 / 25.4,
              units = "in", res = 150, background = "white")
print(p_rank)
grDevices::dev.off()

# 在与最终PDF/TIFF完全相同的物理尺寸下测量12个facet panel。
alignment_manifest <- file.path(qa_dir, "02_Selected9_TCGA_Hallmark_activity.alignment-layout.json")
alignment_report <- file.path(qa_dir, "02_Selected9_TCGA_Hallmark_activity.alignment.json")
alignment_overlay <- file.path(qa_dir, "02_Selected9_TCGA_Hallmark_activity.alignment.svg")
write_facet_alignment_manifest(
  p_activity,
  manifest_path = alignment_manifest,
  width_in = activity_width_mm / 25.4,
  height_in = activity_height_mm / 25.4,
  expected_n = length(activity_pathways)
)

# 调用后端中立的audit_panel_alignment.py进行阻断式审计。
# 为避免Windows工具链对中文命令行路径的兼容性差异，审计过程在ASCII临时目录完成，
# 然后将JSON报告和仅供QA的对齐示意图复制回项目qa目录。
python_bin <- Sys.which("python")
audit_script <- file.path(
  Sys.getenv("USERPROFILE"), ".codex", "skills", "nature-figure", "scripts",
  "audit_panel_alignment.py"
)
if (!nzchar(python_bin) || !file.exists(audit_script)) {
  stop("缺少Python或面板对齐审计脚本，无法完成最终QA。")
}
alignment_manifest_temp <- file.path(ascii_temp_dir, basename(alignment_manifest))
alignment_report_temp <- file.path(ascii_temp_dir, basename(alignment_report))
alignment_overlay_temp <- file.path(ascii_temp_dir, basename(alignment_overlay))
file.copy(alignment_manifest, alignment_manifest_temp, overwrite = TRUE)
alignment_output <- suppressWarnings(system2(
  python_bin,
  args = c(
    shQuote(audit_script), shQuote(alignment_manifest_temp),
    "--json-out", shQuote(alignment_report_temp),
    "--overlay-svg", shQuote(alignment_overlay_temp),
    "--strict"
  ),
  stdout = TRUE,
  stderr = TRUE
))
alignment_status <- attr(alignment_output, "status")
if (is.null(alignment_status)) alignment_status <- 0L
if (length(alignment_output)) message(paste(alignment_output, collapse = "\n"))
if (alignment_status != 0L) stop("面板对齐审计未通过。")
file.copy(alignment_report_temp, alignment_report, overwrite = TRUE)
file.copy(alignment_overlay_temp, alignment_overlay, overwrite = TRUE)
unlink(c(alignment_manifest_temp, alignment_report_temp, alignment_overlay_temp))

cat(
  "Completed: highlighted unique pathways =", sum(ranking_plot_data$Highlighted),
  "; requested activity pathways =", length(activity_pathways),
  "; Normal n =", normal_n, "; Tumor n =", tumor_n, "\n"
)

