# 参照 Zhu et al., Am J Pathol 2026, Fig. 8C/9 的证据结构，分析自己的 7 张 HCC Visium 切片。
# 另为全部高置信空间映射细胞类型逐一输出图9-1、图9-2……：
# 每张都是 Hallmark 下三角矩阵加一个细胞类型端点的患者级关联弧线图。
# 只运行本文件；不重跑单细胞、CellChat 或空间预处理。须先完成主脚本的
# Spatial_Manuscript_Integration 模块，取得逐切片 *_Spatial_Manuscript_Scored.rds。
# 重要：本文献是乳腺癌淋巴结转移，本文只借用图形与分析结构，不沿用其 LN 生物学结论。

spatial_fig89_cfg <- list(
  input_root = Sys.getenv("HCC_SPATIAL_ROOT", "E:/LJR肝细胞癌GEO单细胞数据/GSE238264"),
  # 若服务器原有 RDS 未保存在默认目录，可设置 HCC_FIG89_OBJECT_DIR 指向 RDS 文件夹。
  input_object_dir = Sys.getenv("HCC_FIG89_OBJECT_DIR", ""),
  output_root_name = "空间结果输出0918",
  manuscript_output_name = "Spatial_Manuscript_Integration",
  output_name = "Spatial_Figure8C_Figure9_Adaptation",
  min_genes = 10L,
  min_gene_coverage = 0.20,
  min_spots_correlation = 30L,
  selected_hallmarks = c(
    "HALLMARK_EPITHELIAL_MESENCHYMAL_TRANSITION",
    "HALLMARK_HYPOXIA",
    "HALLMARK_INFLAMMATORY_RESPONSE",
    "HALLMARK_GLYCOLYSIS",
    "HALLMARK_OXIDATIVE_PHOSPHORYLATION",
    "HALLMARK_FATTY_ACID_METABOLISM",
    "HALLMARK_TGF_BETA_SIGNALING",
    "HALLMARK_ANGIOGENESIS",
    "HALLMARK_PI3K_AKT_MTOR_SIGNALING"
  ),
  tumor_marker_type = "Tumor Epithelial_cells",
  # Fig9A 的细胞端点使用空间映射后的优势细胞类型，而非表达 marker 分数。
  tumor_spot_label = "Tumor Epithelial Cells",
  dpi = 600L
)

# 按原分析的 GEO 编号和患者分组恢复七张切片的固定顺序，不依赖主脚本函数。
spatial_fig89_match_samples <- function(objects) {
  samples <- data.frame(
    gsm = paste0("GSM76612", 55:61),
    patient = c("HCC1-R", "HCC2-R", "HCC3-R", "HCC4-R",
                "HCC5-NR", "HCC6-NR", "HCC7-NR"),
    response = c(rep("Responders", 4L), rep("Non-responders", 3L)),
    object_name = rep(NA_character_, 7L),
    stringsAsFactors = FALSE
  )
  names_found <- names(objects)
  normalize <- function(x) toupper(gsub("[^A-Za-z0-9]", "", x))
  for (i in seq_len(nrow(samples))) {
    object_names <- normalize(names_found)
    hit <- which(grepl(normalize(samples$gsm[i]), object_names, fixed = TRUE) |
                   grepl(normalize(samples$patient[i]), object_names, fixed = TRUE))
    if (length(hit) != 1L)
      stop(samples$patient[i], " 需要且只能匹配一个 RDS；当前匹配数：", length(hit),
           "。请核对 RDS 文件名中是否保留 GSM 或 HCC 样本编号。")
    samples$object_name[i] <- names_found[hit]
  }
  if (anyDuplicated(samples$object_name)) stop("多个患者错误匹配到同一张切片")
  samples
}

# 图形样式和导出函数随本文件提供；服务器无需访问本机的主脚本。
# 按工作区约定只导出 PDF 和 600 dpi TIFF，输入文件不被修改。
spatial_fig89_theme <- function(base_size = 7) {
  ggplot2::theme_classic(base_size = base_size, base_family = "Arial") +
    ggplot2::theme(
      strip.background = ggplot2::element_blank(),
      strip.text = ggplot2::element_text(face = "bold"),
      plot.title = ggplot2::element_text(size = base_size + 1, face = "bold"),
      panel.grid = ggplot2::element_blank()
    )
}

spatial_fig89_save_plot <- function(plot, stem, width_mm, height_mm, dpi = 600L) {
  width_in <- width_mm / 25.4
  height_in <- height_mm / 25.4
  grDevices::cairo_pdf(paste0(stem, ".pdf"), width = width_in,
                       height = height_in, family = "Arial")
  print(plot)
  grDevices::dev.off()
  ragg::agg_tiff(paste0(stem, ".tiff"), width = width_in,
                 height = height_in, units = "in", res = dpi, compression = "lzw")
  print(plot)
  grDevices::dev.off()
}

# 按文献 Fig. 9A 的视觉结构绘图：Hallmark 之间只画左下三角，
# 右侧弧线表示 Tumor Epithelial Cells 优势预测 spot 与各 Hallmark 的相关。
# 输入是已有的患者汇总表（每位患者先算切片内 Spearman rho，再取中位数），
# 不是把所有 spot 合并后的相关性；星号来自患者级方向检验与 BH 校正。
spatial_fig89_significance_stars <- function(fdr, r = NULL) {
  eligible <- is.finite(fdr)
  if (!is.null(r)) {
    if (length(r) != length(fdr)) stop("R 与 FDR 的长度不一致")
    eligible <- eligible & is.finite(r) & abs(r) > 0.3
  }
  stars <- rep("", length(fdr))
  stars[eligible & fdr < 0.05] <- "*"
  stars[eligible & fdr < 0.01] <- "**"
  stars[eligible & fdr < 0.0001] <- "***"
  stars
}

# 每位患者仅贡献一个切片内 rho。双侧精确符号检验检验方向一致性，
# 再对 Fig9A 的全部成对检验做 BH 校正；不将 spot 数充当生物学重复数。
spatial_fig89_add_patient_fdr <- function(summary, cors) {
  needed <- c("Variable_1", "Variable_2", "Spearman_Rho")
  if (!all(needed %in% names(cors)))
    stop("逐患者相关表缺少字段：", paste(setdiff(needed, names(cors)), collapse = ", "))
  result <- lapply(seq_len(nrow(summary)), function(i) {
    hit <- (cors$Variable_1 == summary$Variable_1[i] &
              cors$Variable_2 == summary$Variable_2[i]) |
      (cors$Variable_1 == summary$Variable_2[i] &
         cors$Variable_2 == summary$Variable_1[i])
    rho <- cors$Spearman_Rho[hit & is.finite(cors$Spearman_Rho)]
    rho <- rho[rho != 0]
    n <- length(rho)
    c(n, if (n >= 5L) stats::binom.test(sum(rho > 0), n, p = 0.5)$p.value
      else NA_real_)
  })
  result <- do.call(rbind, result)
  summary$N_Nonzero_Patients <- as.integer(result[, 1L])
  summary$P_Patient_Sign_Test <- result[, 2L]
  summary$FDR_Patient_BH <- stats::p.adjust(summary$P_Patient_Sign_Test, method = "BH")
  summary$Significance <- spatial_fig89_significance_stars(
    summary$FDR_Patient_BH, summary$Median_Rho
  )
  summary
}

# 输入为逐 spot 的 Cell_Type_Confident 与 GSVA 分数。Uncertain 不作为阴性，
# 以免把低置信 spot 错判为非肿瘤；1/0 仅代表优势预测标签，不是细胞丰度。
spatial_fig89_tumor_indicator <- function(labels, cfg = spatial_fig89_cfg) {
  labels <- as.character(labels)
  ifelse(is.na(labels) | labels == "Uncertain", NA_real_,
         as.numeric(labels == cfg$tumor_spot_label))
}

# 每位患者各自在切片内计算 Spearman rho；二元标签与连续 GSVA 的相关性
# 是“肿瘤上皮优势 spot 关联”，不是解卷积细胞比例与通路的相关性。
spatial_fig89_correlate_patient <- function(per_spot, hallmarks, cfg = spatial_fig89_cfg) {
  vars <- c("Tumor_Epithelial_Cells", intersect(hallmarks, names(per_spot)))
  pairs <- utils::combn(vars, 2L, simplify = FALSE)
  do.call(rbind, lapply(pairs, function(pair) {
    x <- per_spot[[pair[1L]]]
    y <- per_spot[[pair[2L]]]
    keep <- is.finite(x) & is.finite(y)
    rho <- if (sum(keep) >= cfg$min_spots_correlation &&
               stats::sd(x[keep]) > 0 && stats::sd(y[keep]) > 0)
      stats::cor(x[keep], y[keep], method = "spearman") else NA_real_
    data.frame(Patient = per_spot$Patient[1L], Variable_1 = pair[1L],
               Variable_2 = pair[2L], N_Spots = sum(keep), Spearman_Rho = rho)
  }))
}

# 先逐患者求切片内 rho，再取跨患者中位数；P/FDR 来自患者级方向检验。
spatial_fig89_summarize_cors <- function(cors) {
  aggregate_pair <- function(df) data.frame(
    N_Patients = sum(is.finite(df$Spearman_Rho)),
    Median_Rho = if (any(is.finite(df$Spearman_Rho)))
      stats::median(df$Spearman_Rho, na.rm = TRUE) else NA_real_,
    Min_Rho = if (any(is.finite(df$Spearman_Rho)))
      min(df$Spearman_Rho, na.rm = TRUE) else NA_real_,
    Max_Rho = if (any(is.finite(df$Spearman_Rho)))
      max(df$Spearman_Rho, na.rm = TRUE) else NA_real_
  )
  group <- split(cors, interaction(cors$Variable_1, cors$Variable_2, drop = TRUE))
  summary <- do.call(rbind, lapply(group, function(df)
    cbind(df[1L, c("Variable_1", "Variable_2")], aggregate_pair(df))))
  rownames(summary) <- NULL
  spatial_fig89_add_patient_fdr(summary, cors)
}

# 逐细胞图9系列：保留空间映射的全部高置信细胞类型，
# 不预先按丰度或相关强度筛选，以便每个真实注释类型都有独立结果。
# 每个细胞类型在各切片内独立构造 1/0 优势标签；Uncertain 不充当阴性对照。
# 输出包含所有“细胞类型 × Hallmark × 患者”的 rho 和有效 spot 数，稀有类型
# 可能因没有足够阳性/阴性 spot 得到 NA，不能把 NA 画成零相关。
spatial_fig89_all_cell_cors <- function(spots, hallmarks, cfg = spatial_fig89_cfg) {
  if (!"Cell_Type_Confident" %in% names(spots))
    stop("逐细胞图9系列缺少空间预测细胞类型列 Cell_Type_Confident")
  cell_types <- sort(setdiff(unique(as.character(spots$Cell_Type_Confident)),
                             c("Uncertain", "", NA_character_)))
  available <- intersect(hallmarks, names(spots))
  if (!length(cell_types) || !length(available))
    stop("逐细胞图9系列缺少可分析的细胞类型或 Hallmark")
  pieces <- lapply(split(spots, spots$Patient), function(df) {
    labels <- as.character(df$Cell_Type_Confident)
    do.call(rbind, lapply(cell_types, function(cell_type) {
      indicator <- ifelse(is.na(labels) | labels == "Uncertain", NA_real_,
                          as.numeric(labels == cell_type))
      do.call(rbind, lapply(available, function(hallmark) {
        score <- df[[hallmark]]
        keep <- is.finite(indicator) & is.finite(score)
        n_case <- sum(indicator[keep] == 1)
        n_control <- sum(indicator[keep] == 0)
        # 少于 3 个阳性或阴性 spot 的二元相关极不稳定；保留 NA 供审计。
        rho <- if (sum(keep) >= cfg$min_spots_correlation &&
                   n_case >= 3L && n_control >= 3L &&
                   stats::sd(score[keep]) > 0)
          stats::cor(indicator[keep], score[keep], method = "spearman") else NA_real_
        data.frame(Patient = df$Patient[1L], Variable_1 = cell_type,
                   Variable_2 = hallmark, N_Spots = sum(keep),
                   N_CellType_Spots = n_case, N_Other_Spots = n_control,
                   Spearman_Rho = rho, stringsAsFactors = FALSE)
      }))
    }))
  })
  cors <- do.call(rbind, pieces)
  rownames(cors) <- NULL
  cors
}

spatial_fig89_plot_linket <- function(summary, stem, cfg = spatial_fig89_cfg,
                                      cell_type = cfg$tumor_spot_label,
                                      cell_variable = "Tumor_Epithelial_Cells",
                                      figure_number = "Fig9A",
                                      min_arc_patients = 1L) {
  if (!requireNamespace("linkET", quietly = TRUE))
    stop("Fig9A 绘图需要服务器安装 linkET R 包")
  needed <- c("Variable_1", "Variable_2", "N_Patients", "Median_Rho",
              "FDR_Patient_BH")
  if (!all(needed %in% names(summary)))
    stop("Fig9A 汇总表缺少字段：", paste(setdiff(needed, names(summary)), collapse = ", "))
  
  # 通路短名与原文图的顺序保持接近；新增的 PI3K 如果不在旧汇总表中，
  # 只在整套分析重新评分后出现，单独重绘旧数据时不会假造其相关系数。
  label_map <- c(
    HALLMARK_EPITHELIAL_MESENCHYMAL_TRANSITION = "EMT",
    HALLMARK_OXIDATIVE_PHOSPHORYLATION = "OXPHOS",
    HALLMARK_FATTY_ACID_METABOLISM = "FAM",
    HALLMARK_ANGIOGENESIS = "Angio",
    HALLMARK_GLYCOLYSIS = "Glyco",
    HALLMARK_HYPOXIA = "Hypoxia",
    HALLMARK_INFLAMMATORY_RESPONSE = "Inflam",
    HALLMARK_PI3K_AKT_MTOR_SIGNALING = "PI3K",
    HALLMARK_TGF_BETA_SIGNALING = "TGF"
  )
  present <- unique(c(as.character(summary$Variable_1),
                      as.character(summary$Variable_2)))
  hallmarks <- intersect(names(label_map), present)
  if (length(hallmarks) < 2L) stop("Fig9A 至少需要两个已评分 Hallmark")
  labels <- unname(label_map[hallmarks])
  rmat <- matrix(NA_real_, nrow = length(hallmarks), ncol = length(hallmarks),
                 dimnames = list(labels, labels))
  fdrmat <- rmat
  diag(rmat) <- 1
  # 画图函数同时服务于单一肿瘤上皮图和逐细胞批量图；端点必须来自真实
  # 的逐患者细胞类型相关表，不能只替换图中文字。
  epithelial <- cell_variable
  endpoint_label <- if (identical(cell_type, "Tumor Epithelial Cells"))
    "Tumor Epithelial\nCells" else cell_type
  arcs <- list()
  for (i in seq_along(hallmarks)) {
    for (j in seq_len(i - 1L)) {
      pair <- summary[
        (summary$Variable_1 == hallmarks[i] & summary$Variable_2 == hallmarks[j]) |
          (summary$Variable_1 == hallmarks[j] & summary$Variable_2 == hallmarks[i]),
        , drop = FALSE
      ]
      if (nrow(pair) == 1L) {
        rmat[i, j] <- rmat[j, i] <- pair$Median_Rho[1L]
        fdrmat[i, j] <- fdrmat[j, i] <- pair$FDR_Patient_BH[1L]
      }
    }
    edge <- summary[
      (summary$Variable_1 == epithelial & summary$Variable_2 == hallmarks[i]) |
        (summary$Variable_1 == hallmarks[i] & summary$Variable_2 == epithelial),
      , drop = FALSE
    ]
    if (nrow(edge) == 1L && is.finite(edge$Median_Rho[1L]) &&
        edge$N_Patients[1L] >= min_arc_patients) {
      arcs[[length(arcs) + 1L]] <- data.frame(
        From = endpoint_label, To = labels[i],
        Median_Rho = edge$Median_Rho[1L], N_Patients = edge$N_Patients[1L]
      )
    }
  }
  if (length(arcs)) {
    arcs <- do.call(rbind, arcs)
    arcs$AbsRho <- abs(arcs$Median_Rho)
    arcs$Direction <- ifelse(arcs$Median_Rho >= 0, "Positive", "Negative")
  }
  
  # LinkET 提供下三角坐标与右侧耦合弧线；矩阵数值直接填入已有的
  # 患者级中位 rho，绝不调用 correlate() 把七位患者或所有 spot 重新混算。
  p <- linkET::qcorrplot(
    structure(list(r = rmat, p = fdrmat), class = "correlate"),
    type = "lower", diag = FALSE, grid_col = "#AEB6BF", grid_size = 0.28
  ) +
    # 用内嵌方块的大小表示 |rho|。采用 ggplot2 几何以兼容较新的 ggplot2，
    # 版式仍由 LinkET 的 qcorrplot 与 geom_couple 完成。
    ggplot2::geom_tile(
      ggplot2::aes(fill = r, width = pmax(0.08, abs(r) * 0.90),
                   height = pmax(0.08, abs(r) * 0.90)),
      colour = "#737E8A", linewidth = 0.15, na.rm = TRUE
    ) +
    ggplot2::geom_text(
      ggplot2::aes(label = spatial_fig89_significance_stars(p, r)),
      size = 3.1, colour = "#202020", na.rm = TRUE
    )
  if (length(arcs)) p <- p + linkET::geom_couple(
    data = arcs,
    ggplot2::aes(from = From, to = To, size = AbsRho,
                 linetype = Direction),
    colour = "#23395D", curvature = linkET::nice_curvature(0.12),
    label.size = 3.3, label.colour = "#23395D", label.fontface = "bold",
    nudge_x = 0.45
  )
  fdr_scope <- if (identical(figure_number, "Fig9A"))
    "BH FDR across Fig9A pairs" else
      "BH FDR in separate Hallmark and all-cell-type families"
  p <- p +
    ggplot2::scale_fill_gradient2(
      low = "#E9A03B", mid = "#F7F7F7", high = "#8E82B7",
      midpoint = 0, limits = c(-1, 1), na.value = "white",
      name = "Median Spearman ρ"
    ) +
    ggplot2::scale_size_continuous(
      limits = c(0, 1), range = c(0.25, 1.2), name = "|Cell-type ρ|"
    ) +
    ggplot2::scale_linetype_manual(
      values = c(Positive = "solid", Negative = "dashed"),
      name = "Direction"
    ) +
    ggplot2::labs(
      title = paste0(figure_number, " | Spatial Hallmark associations with ", cell_type),
      subtitle = if (length(arcs))
        "Median of within-section Spearman correlations across patients" else
          "No estimable cell-type–Hallmark arcs; Hallmark matrix shown for context",
      caption = paste0(
        cell_type, " = high-confidence dominant-label spots, not cell fractions.\n",
        "Arcs require ≥", min_arc_patients, " patient(s); one rho per patient; ",
        "exact sign test; ", fdr_scope, ".\n",
        "Stars: |rho| > 0.3 and FDR < 0.05 (*), 0.01 (**), 0.0001 (***)."
      ),
      x = NULL, y = NULL
    ) +
    spatial_fig89_theme(8) +
    ggplot2::theme(
      axis.text.x = ggplot2::element_text(angle = 48, hjust = 1, size = 7),
      axis.text.y = ggplot2::element_text(size = 7),
      plot.subtitle = ggplot2::element_text(size = 7.5),
      plot.caption = ggplot2::element_text(size = 6.5, hjust = 0),
      plot.margin = ggplot2::margin(6, 20, 6, 6)
    )
  spatial_fig89_save_plot(p, stem, width_mm = 200, height_mm = 155, dpi = cfg$dpi)
  invisible(p)
}

# 每个高置信细胞类型单独生成一张“Hallmark 下三角＋单一细胞端点弧线”图，
# 顺序固定为 Tumor Epithelial Cells 优先、其余细胞类型按名称排序。
# 图名依次为图9-1、图9-2……；映射 CSV 记录编号与细胞类型，避免图号失配。
# 全细胞类型 × Hallmark 的逐患者和汇总统计仍完整导出；不能用仅有少数
# 患者可计算的 rho 画成可靠队列弧线，故单图的弧线至少需要 5 位患者。
spatial_fig89_write_all_cells <- function(spots, hallmark_summary, table_dir,
                                          plot_dir, cfg = spatial_fig89_cfg) {
  cors <- spatial_fig89_all_cell_cors(spots, cfg$selected_hallmarks, cfg)
  summary <- spatial_fig89_summarize_cors(cors)
  utils::write.csv(cors,
                   file.path(table_dir, "图9_全部细胞_逐患者相关.csv"),
                   row.names = FALSE)
  utils::write.csv(summary,
                   file.path(table_dir, "图9_全部细胞_患者中位相关.csv"),
                   row.names = FALSE)
  hallmark_rows <- grepl("^HALLMARK_", hallmark_summary$Variable_1) &
    grepl("^HALLMARK_", hallmark_summary$Variable_2)
  hallmark_summary <- hallmark_summary[hallmark_rows, , drop = FALSE]
  cell_types <- sort(unique(as.character(summary$Variable_1)))
  if (cfg$tumor_spot_label %in% cell_types)
    cell_types <- c(cfg$tumor_spot_label,
                    setdiff(cell_types, cfg$tumor_spot_label))
  mapping <- do.call(rbind, lapply(seq_along(cell_types), function(i) {
    cell_type <- cell_types[i]
    figure_number <- paste0("图9-", i)
    slug <- gsub("[^A-Za-z0-9]+", "_", cell_type)
    stem <- file.path(plot_dir, paste0(figure_number, "_", slug))
    cell_summary <- summary[summary$Variable_1 == cell_type, , drop = FALSE]
    one_figure <- rbind(hallmark_summary, cell_summary)
    spatial_fig89_plot_linket(
      one_figure, stem, cfg,
      cell_type = cell_type, cell_variable = cell_type,
      figure_number = figure_number, min_arc_patients = 5L
    )
    data.frame(Figure = figure_number, Cell_Type = cell_type,
               Estimable_Arcs = sum(is.finite(cell_summary$Median_Rho) &
                                      cell_summary$N_Patients >= 5L),
               PDF = paste0(basename(stem), ".pdf"),
               TIFF = paste0(basename(stem), ".tiff"),
               stringsAsFactors = FALSE)
  }))
  utils::write.csv(mapping, file.path(table_dir, "图9_逐细胞图号对应表.csv"),
                   row.names = FALSE)
  invisible(summary)
}

# 服务器已经完成 GSVA 时，读取旧 spot-GSVA 表与原空间 RDS 的细胞类型标签，
# 只重算 Fig9A 的相关表和图，不重新运行耗时的 GSVA 或其他空间分析。
run_spatial_fig9a_only <- function(cfg = spatial_fig89_cfg) {
  out <- file.path(cfg$input_root, cfg$output_root_name, cfg$output_name)
  table_dir <- file.path(out, "tables")
  spot_file <- file.path(table_dir, "Fig8C_Fig9_All_Spots.csv")
  if (!file.exists(spot_file)) stop("找不到已有的逐 spot GSVA 表：", spot_file)
  spots <- utils::read.csv(spot_file, check.names = FALSE, stringsAsFactors = FALSE)
  if (!all(c("Patient", "Barcode") %in% names(spots)))
    stop("逐 spot 表缺少 Patient 或 Barcode，无法匹配空间细胞类型")
  source_dir <- if (nzchar(cfg$input_object_dir)) cfg$input_object_dir else
    file.path(cfg$input_root, cfg$output_root_name,
              cfg$manuscript_output_name, "objects")
  files <- list.files(source_dir, pattern = "_Spatial_Manuscript_Scored[.]rds$",
                      full.names = TRUE)
  if (!length(files)) stop("找不到保留细胞类型标签的空间 RDS：", source_dir)
  object_names <- sub("_Spatial_Manuscript_Scored[.]rds$", "", basename(files))
  objects <- stats::setNames(lapply(files, readRDS), object_names)
  samples <- spatial_fig89_match_samples(objects)
  spots$Tumor_Epithelial_Cells <- NA_real_
  spots$Cell_Type_Confident <- NA_character_
  for (i in seq_len(nrow(samples))) {
    idx <- which(spots$Patient == samples$patient[i])
    if (!length(idx)) stop("逐 spot 表缺少患者：", samples$patient[i])
    meta <- objects[[samples$object_name[i]]][[]]
    if (!"Cell_Type_Confident" %in% names(meta))
      stop(samples$patient[i], " 的空间 RDS 缺少 Cell_Type_Confident")
    matched <- match(spots$Barcode[idx], rownames(meta))
    if (anyNA(matched)) stop(samples$patient[i], " 的 Barcode 无法与空间 RDS 完整匹配")
    spots$Cell_Type_Confident[idx] <- as.character(meta$Cell_Type_Confident[matched])
    spots$Tumor_Epithelial_Cells[idx] <- spatial_fig89_tumor_indicator(
      meta$Cell_Type_Confident[matched], cfg
    )
  }
  if (!any(spots$Tumor_Epithelial_Cells == 1, na.rm = TRUE))
    stop("七张切片均无 Tumor Epithelial Cells 优势标签；请核对细胞类型命名")
  # 新文件保留旧 marker-score 结果，避免静默覆盖不同生物学定义的数据。
  utils::write.csv(spots, file.path(table_dir, "Fig9A_Tumor_Epithelial_Cells_Spots.csv"),
                   row.names = FALSE)
  cors <- do.call(rbind, lapply(split(spots, spots$Patient), function(df)
    spatial_fig89_correlate_patient(df, cfg$selected_hallmarks, cfg)))
  rownames(cors) <- NULL
  summary <- spatial_fig89_summarize_cors(cors)
  utils::write.csv(cors, file.path(table_dir,
                                   "Fig9A_Tumor_Epithelial_Cells_Within_Section_Correlations.csv"),
                   row.names = FALSE)
  utils::write.csv(summary, file.path(table_dir,
                                      "Fig9A_Tumor_Epithelial_Cells_Patient_Median_Rho.csv"),
                   row.names = FALSE)
  spatial_fig89_plot_linket(
    summary, file.path(out, "plots", "Fig9A_Patient_Median_Correlation"), cfg
  )
  spatial_fig89_write_all_cells(spots, summary, table_dir,
                                file.path(out, "plots"), cfg)
}

run_spatial_fig89 <- function(cfg = spatial_fig89_cfg) {
  packages <- c("Seurat", "SeuratObject", "Matrix", "GSVA", "BiocParallel",
                "msigdbr", "ggplot2", "patchwork", "ragg")
  missing <- packages[!vapply(packages, requireNamespace, logical(1), quietly = TRUE)]
  if (length(missing)) stop("请先在服务器安装 R 包：", paste(missing, collapse = ", "))
  if (!"gsvaParam" %in% getNamespaceExports("GSVA"))
    stop("当前 GSVA 版本不提供 gsvaParam；请升级到支持参数对象接口的 Bioconductor 版本")
  
  # 默认沿用原流程保存逐切片 RDS 的目录；可用环境变量覆盖该目录。
  source_dir <- if (nzchar(cfg$input_object_dir)) cfg$input_object_dir else
    file.path(cfg$input_root, cfg$output_root_name,
              cfg$manuscript_output_name, "objects")
  files <- list.files(source_dir, pattern = "_Spatial_Manuscript_Scored[.]rds$",
                      full.names = TRUE)
  if (!length(files)) stop("未找到逐切片评分对象：", source_dir,
                           "。请先运行主脚本的空间论文整合部分。")
  object_names <- sub("_Spatial_Manuscript_Scored[.]rds$", "", basename(files))
  if (anyDuplicated(object_names)) stop("空间对象名称重复")
  objects <- stats::setNames(lapply(files, readRDS), object_names)
  samples <- spatial_fig89_match_samples(objects)
  
  out <- file.path(cfg$input_root, cfg$output_root_name, cfg$output_name)
  table_dir <- file.path(out, "tables")
  plot_dir <- file.path(out, "plots")
  object_dir <- file.path(out, "objects")
  for (p in c(table_dir, plot_dir, object_dir))
    dir.create(p, recursive = TRUE, showWarnings = FALSE)
  utils::write.csv(samples, file.path(table_dir, "Sample_Mapping.csv"), row.names = FALSE)
  
  # Fig. 8C：使用真实 MSigDB H 集合和 GSVA，不把旧版平均表达分数称为 GSVA。
  hallmark <- msigdbr::msigdbr(species = "Homo sapiens", collection = "H")
  absent <- setdiff(cfg$selected_hallmarks, unique(hallmark$gs_name))
  if (length(absent)) stop("MSigDB 缺少以下集合：", paste(absent, collapse = ", "))
  sets <- lapply(cfg$selected_hallmarks, function(nm)
    unique(as.character(hallmark$gene_symbol[hallmark$gs_name == nm])))
  names(sets) <- cfg$selected_hallmarks
  utils::write.csv(data.frame(
    Hallmark = names(sets), Source = "MSigDB H / Homo sapiens",
    Requested_Genes = lengths(sets)
  ), file.path(table_dir, "Hallmark_Source.csv"), row.names = FALSE)
  
  scored <- list()
  coverage_rows <- list()
  spot_rows <- list()
  cor_rows <- list()
  for (i in seq_len(nrow(samples))) {
    patient <- samples$patient[i]
    obj <- objects[[samples$object_name[i]]]
    if (!inherits(obj, "Seurat") || !"Spatial" %in% Seurat::Assays(obj))
      stop(patient, " 不是包含 Spatial assay 的 Seurat 对象")
    meta <- obj[[]]
    tumor_col <- paste0("CellChatMarkerScore_",
                        make.names(cfg$tumor_marker_type))
    required <- c(tumor_col, "Marker_Tumor_Region", "seurat_clusters",
                  "Cell_Type_Confident")
    if (!all(required %in% names(meta)))
      stop(patient, " 缺少列：", paste(setdiff(required, names(meta)), collapse = ", "),
           "。请先完成现有 marker ROI 映射；不可用虚构上皮分数补足。")
    Seurat::DefaultAssay(obj) <- "Spatial"
    if (inherits(obj[["Spatial"]], "Assay5"))
      obj <- SeuratObject::JoinLayers(obj, assay = "Spatial")
    expr <- Seurat::GetAssayData(obj, assay = "Spatial", layer = "data")
    if (!identical(colnames(expr), rownames(meta)))
      stop(patient, " 的表达矩阵与 spot metadata 顺序不一致")
    mapped <- lapply(sets, intersect, y = rownames(expr))
    cov <- data.frame(Patient = patient, Hallmark = names(sets),
                      Requested_Genes = lengths(sets), Matched_Genes = lengths(mapped),
                      Coverage = lengths(mapped) / pmax(1L, lengths(sets)),
                      stringsAsFactors = FALSE)
    cov$Status <- ifelse(cov$Matched_Genes >= cfg$min_genes &
                           cov$Coverage >= cfg$min_gene_coverage,
                         "OK", "Insufficient_Coverage")
    cov$Matched_Symbols <- vapply(mapped, paste, character(1), collapse = ";")
    valid_sets <- mapped[cov$Status == "OK"]
    if (!length(valid_sets)) stop(patient, "：无合格 Hallmark 基因集")
    
    # Spatial data 是 log-normalized 连续表达；稀疏 GSVA 的 Gaussian 核
    # 与原始整数 counts 的 Poisson 核不同。每张切片单独评分，不混合患者。
    param <- GSVA::gsvaParam(expr, valid_sets, minSize = cfg$min_genes,
                             kcdf = "Gaussian", sparse = TRUE)
    es <- GSVA::gsva(param, verbose = FALSE,
                     BPPARAM = BiocParallel::SerialParam())
    if (!identical(colnames(es), colnames(obj)))
      stop(patient, "：GSVA 输出 spot 顺序发生改变")
    missing_after_gsva <- setdiff(names(valid_sets), rownames(es))
    if (length(missing_after_gsva))
      cov$Status[cov$Hallmark %in% missing_after_gsva] <- "GSVA_Filtered"
    coverage_rows[[patient]] <- cov
    for (nm in rownames(es)) obj[[paste0("Fig8C_GSVA_", nm)]] <- as.numeric(es[nm, ])
    scored[[patient]] <- obj
    saveRDS(obj, file.path(object_dir, paste0(patient, "_Fig89_GSVA_Scored.rds")))
    
    # 每个 spot 的原始数据完整导出；Cluster 箱线图仅作切片内描述，spot 不充当病例重复。
    per_spot <- data.frame(
      Patient = patient, Response = samples$response[i],
      Barcode = colnames(obj), Cluster = as.character(meta$seurat_clusters),
      Tumor_Epithelial_Marker_Score = as.numeric(meta[[tumor_col]]),
      # 仅将高置信、优势预测为肿瘤上皮细胞的 spot 记为 1；
      # 其他高置信类型记为 0，Uncertain 设缺失，绝非解卷积比例。
      Tumor_Epithelial_Cells = spatial_fig89_tumor_indicator(
        meta$Cell_Type_Confident, cfg
      ),
      Cell_Type_Confident = as.character(meta$Cell_Type_Confident),
      Marker_Tumor_Region = as.character(meta$Marker_Tumor_Region),
      stringsAsFactors = FALSE
    )
    # 固定列模式；某张切片覆盖不足时保留 NA，而不是在合并时丢弃切片。
    for (nm in cfg$selected_hallmarks)
      per_spot[[nm]] <- if (nm %in% rownames(es)) as.numeric(es[nm, ]) else
        rep(NA_real_, ncol(obj))
    spot_rows[[patient]] <- per_spot
    
    # Fig. 9A：每张切片内的 spot 相关性；只有 7 个患者，各切片 rho 的中位数
    # 才汇总到热图。此处不把数千个空间相关 spot 当成独立患者来计算 P 值。
    cor_rows[[patient]] <- spatial_fig89_correlate_patient(per_spot, rownames(es), cfg)
  }
  
  coverage <- do.call(rbind, coverage_rows)
  spots <- do.call(rbind, spot_rows)
  cors <- do.call(rbind, cor_rows)
  if (!any(spots$Tumor_Epithelial_Cells == 1, na.rm = TRUE))
    stop("七张切片均无 Tumor Epithelial Cells 优势标签；请核对细胞类型命名")
  rownames(coverage) <- rownames(spots) <- rownames(cors) <- NULL
  utils::write.csv(coverage, file.path(table_dir, "Fig8C_GSVA_Gene_Coverage.csv"),
                   row.names = FALSE)
  utils::write.csv(spots, file.path(table_dir, "Fig8C_Fig9_All_Spots.csv"),
                   row.names = FALSE)
  utils::write.csv(cors, file.path(table_dir, "Fig9A_Within_Section_Correlations.csv"),
                   row.names = FALSE)
  # R/NR 的生物学重复单位是患者：另存每位患者的中位数供正式组间分析，
  # 这里不对 4 vs 3 的小样本自动输出夸大的 spot 级显著性。
  patient_medians <- do.call(rbind, lapply(split(spots, spots$Patient), function(df) {
    values <- vapply(c("Tumor_Epithelial_Marker_Score", cfg$selected_hallmarks),
                     function(nm) if (any(is.finite(df[[nm]])))
                       stats::median(df[[nm]], na.rm = TRUE) else NA_real_,
                     numeric(1))
    tumor_fraction <- if (any(is.finite(df$Tumor_Epithelial_Cells)))
      mean(df$Tumor_Epithelial_Cells, na.rm = TRUE) else NA_real_
    data.frame(Patient = df$Patient[1L], Response = df$Response[1L],
               N_Spots = nrow(df),
               Tumor_Epithelial_Cells_Dominant_Spot_Proportion = tumor_fraction,
               as.list(values), check.names = FALSE)
  }))
  rownames(patient_medians) <- NULL
  utils::write.csv(patient_medians,
                   file.path(table_dir, "Patient_Level_Median_GSVA_and_Epithelial.csv"),
                   row.names = FALSE)
  
  summary <- spatial_fig89_summarize_cors(cors)
  utils::write.csv(summary, file.path(table_dir, "Fig9A_Patient_Median_Rho.csv"),
                   row.names = FALSE)
  utils::write.csv(cors, file.path(table_dir,
                                   "Fig9A_Tumor_Epithelial_Cells_Within_Section_Correlations.csv"),
                   row.names = FALSE)
  utils::write.csv(summary, file.path(table_dir,
                                      "Fig9A_Tumor_Epithelial_Cells_Patient_Median_Rho.csv"),
                   row.names = FALSE)
  
  # Fig9A 使用患者级方向检验 FDR；相关系数仍为七患者切片内 rho 的中位数。
  spatial_fig89_plot_linket(
    summary, file.path(plot_dir, "Fig9A_Patient_Median_Correlation"), cfg
  )
  spatial_fig89_write_all_cells(spots, summary, table_dir, plot_dir, cfg)
  
  # Fig. 8C/9B/9C：分别输出全部 7 张切片。Fig. 9B 仅称 marker 推断
  # 的候选肿瘤界面；不能冒充原文经病理医生核对的浸润前沿。
  montage <- stats::setNames(vector("list", length(cfg$selected_hallmarks)),
                             cfg$selected_hallmarks)
  for (i in seq_len(nrow(samples))) {
    patient <- samples$patient[i]
    obj <- scored[[patient]]
    available <- intersect(cfg$selected_hallmarks,
                           sub("^Fig8C_GSVA_", "", grep("^Fig8C_GSVA_",
                                                        colnames(obj[[]]), value = TRUE)))
    for (nm in available) {
      feature <- paste0("Fig8C_GSVA_", nm)
      p <- Seurat::SpatialFeaturePlot(obj, features = feature, combine = TRUE) +
        ggplot2::ggtitle(paste(patient, sub("^HALLMARK_", "", nm), "GSVA"))
      # GSVA 按切片单独计算；每张图保留本切片图例，避免共享颜色误导为绝对可比。
      montage[[nm]][[patient]] <- p
      spatial_fig89_save_plot(
        p, file.path(plot_dir, paste0("Fig8C_", patient, "_", nm)),
        width_mm = 100, height_mm = 92, dpi = cfg$dpi
      )
    }
    tumor_col <- paste0("CellChatMarkerScore_",
                        make.names(cfg$tumor_marker_type))
    p_epi <- Seurat::SpatialFeaturePlot(obj, features = tumor_col,
                                        combine = TRUE) +
      ggplot2::ggtitle(paste(patient, "Tumor epithelial marker enrichment"))
    spatial_fig89_save_plot(
      p_epi, file.path(plot_dir, paste0("Fig9C_", patient, "_Epithelial_Enrichment")),
      width_mm = 100, height_mm = 92, dpi = cfg$dpi
    )
    region_colors <- c(Core_Tumor = "#B2182B", Boundary_Mixed = "#EF8A62",
                       NonTumor_CellChatDefined = "#2166AC", Uncertain = "#BDBDBD")
    p_region <- Seurat::SpatialDimPlot(
      obj, group.by = "Marker_Tumor_Region", cols = region_colors,
      pt.size.factor = 1.6, image.alpha = 1, combine = TRUE
    ) + ggplot2::ggtitle(paste(patient, "Marker-defined candidate interface"))
    spatial_fig89_save_plot(
      p_region, file.path(plot_dir, paste0("Fig9B_", patient, "_Candidate_Interface")),
      width_mm = 110, height_mm = 95, dpi = cfg$dpi
    )
  }
  for (nm in names(montage)) {
    panels <- montage[[nm]]
    if (!length(panels)) next
    combined <- patchwork::wrap_plots(panels, ncol = 4L)
    spatial_fig89_save_plot(
      combined, file.path(plot_dir, paste0("Fig8C_All_Sections_", nm)),
      width_mm = 280, height_mm = 180, dpi = cfg$dpi
    )
  }
  
  # Fig. 8D 类比：按切片内 cluster 显示 score 分布；不加 spot 级显著性星号。
  long <- do.call(rbind, lapply(cfg$selected_hallmarks, function(nm) {
    if (!nm %in% names(spots)) return(NULL)
    data.frame(Patient = spots$Patient, Cluster = spots$Cluster,
               Hallmark = nm, GSVA = spots[[nm]])
  }))
  long <- long[is.finite(long$GSVA) & !is.na(long$Cluster), , drop = FALSE]
  utils::write.csv(long, file.path(table_dir, "Fig8D_Cluster_GSVA_All_Spots.csv"),
                   row.names = FALSE)
  p_box <- ggplot2::ggplot(long, ggplot2::aes(x = Cluster, y = GSVA)) +
    ggplot2::geom_boxplot(outlier.size = 0.2, linewidth = 0.25,
                          fill = "#9ECAE1") +
    ggplot2::facet_grid(Hallmark ~ Patient, scales = "free_x") +
    ggplot2::labs(title = "Fig. 8D analogue: descriptive cluster-wise GSVA",
                  x = "Spatial cluster", y = "GSVA score") +
    spatial_fig89_theme(6) +
    ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 90, hjust = 1))
  spatial_fig89_save_plot(
    p_box, file.path(plot_dir, "Fig8D_Cluster_GSVA_Boxplots"),
    width_mm = 280, height_mm = 230, dpi = cfg$dpi
  )
  
  saveRDS(list(config = cfg, samples = samples, packages =
                 vapply(packages, function(pkg)
                   as.character(utils::packageVersion(pkg)), character(1))),
          file.path(out, "Analysis_Config_and_Package_Versions.rds"))
  invisible(list(output = out, samples = samples, coverage = coverage,
                 patient_correlations = summary))
}

if (sys.nframe() == 0L) run_spatial_fig89()
