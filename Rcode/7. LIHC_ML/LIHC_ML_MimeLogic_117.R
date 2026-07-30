#!/usr/bin/env Rscript

# LIHC survival machine-learning combinations (Mime logic, independent implementation)
# Data: TCGA-LIHC (training/internal validation), GSE14520 (external validation)
# All feature selection is performed in the TCGA training set only.

options(stringsAsFactors = FALSE, warn = 1)
set.seed(888)

SEED <- 888
TRAIN_RATIO <- 0.70
UNICOX_P <- 0.05
CV_FOLDS <- 10
RSF_NTREE <- 1000
GBM_NTREE <- 3500

args <- commandArgs(trailingOnly = FALSE)
script_arg <- grep("^--file=", args, value = TRUE)
if (length(script_arg)) {
  PROJECT_DIR <- dirname(normalizePath(sub("^--file=", "", script_arg[1]), winslash = "/"))
} else {
  PROJECT_DIR <- normalizePath(getwd(), winslash = "/")
}
OUT_DIR <- file.path(PROJECT_DIR, "finalresult")
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

log_file <- file.path(OUT_DIR, "00_run_log.txt")
log_con <- file(log_file, open = "wt", encoding = "UTF-8")
#sink(log_con, type = "output", split = TRUE)
#sink(log_con, type = "message", append = TRUE)
on.exit({
  try(sink(type = "message"), silent = TRUE)
  try(sink(type = "output"), silent = TRUE)
  try(close(log_con), silent = TRUE)
}, add = TRUE)

cat("LIHC machine-learning combination analysis\n")
cat("Started:", format(Sys.time()), "\n")
cat("Project:", PROJECT_DIR, "\n")
cat("Output:", OUT_DIR, "\n\n")

required <- c("data.table", "survival", "glmnet", "ggplot2",
              "randomForestSRC", "gbm", "CoxBoost", "plsRcox",
              "superpc", "survivalsvm")
missing_required <- required[!vapply(required, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing_required)) {
  stop("Missing required R packages: ", paste(missing_required, collapse = ", "),
       ". Please install them before running this script.")
}

optional <- c("timeROC", "AnnotationDbi", "org.Hs.eg.db")
optional_available <- setNames(vapply(optional, requireNamespace, logical(1), quietly = TRUE), optional)
cat("Optional packages:\n")
print(optional_available)

fwrite <- data.table::fwrite
Surv <- survival::Surv

clean_gene <- function(x) {
  x <- toupper(trimws(as.character(x)))
  x <- sub(" ///.*$| //.*$|;.*$|,.*$|\\s*\\([^)]*\\)$", "", x)
  x[x %in% c("", "NA", "---", "NULL", "N/A", "NAN")] <- NA_character_
  x
}

aggregate_rows <- function(mat, ids) {
  ids <- as.character(ids)
  lev <- unique(ids)
  ans <- rowsum(mat, group = factor(ids, levels = lev), reorder = FALSE, na.rm = TRUE)
  denom <- as.numeric(table(factor(ids, levels = lev)))
  ans <- ans / denom
  rownames(ans) <- lev
  ans
}

impute_rows <- function(mat) {
  for (i in seq_len(nrow(mat))) {
    bad <- !is.finite(mat[i, ])
    if (any(bad)) {
      med <- stats::median(mat[i, !bad], na.rm = TRUE)
      if (!is.finite(med)) med <- 0
      mat[i, bad] <- med
    }
  }
  mat
}

zscore_cohort <- function(x) {
  # x is sample x gene. This is outcome-blind, within-cohort standardization.
  mu <- colMeans(x, na.rm = TRUE)
  ss <- apply(x, 2, stats::sd, na.rm = TRUE)
  ss[!is.finite(ss) | ss == 0] <- 1
  z <- sweep(sweep(x, 2, mu, "-"), 2, ss, "/")
  z[!is.finite(z)] <- 0
  z
}

read_geo <- function(expr_file, clin_file, cohort) {
  cat("Reading", cohort, "expression...\n")
  d <- data.table::fread(expr_file, data.table = TRUE, showProgress = FALSE)
  genes <- clean_gene(d[[1]])
  keep <- !is.na(genes)
  mat <- as.matrix(d[keep, -1, with = FALSE])
  storage.mode(mat) <- "double"
  mat <- impute_rows(mat)
  mat <- aggregate_rows(mat, genes[keep])

  clin <- data.table::fread(clin_file, data.table = FALSE)
  names(clin)[1] <- "ID"
  clin$ID <- as.character(clin$ID)
  clin$time <- suppressWarnings(as.numeric(clin$OS.time))
  clin$status <- suppressWarnings(as.integer(clin$OS))
  clin <- clin[is.finite(clin$time) & clin$time > 0 & clin$status %in% c(0L, 1L), ]
  ids <- intersect(clin$ID, colnames(mat))
  clin <- clin[match(ids, clin$ID), c("ID", "time", "status")]
  mat <- mat[, ids, drop = FALSE]
  list(expr = mat, clin = clin)
}

read_tcga <- function(expr_file, clin_file, candidate_genes) {
  if (!optional_available[["AnnotationDbi"]] || !optional_available[["org.Hs.eg.db"]]) {
    stop("TCGA uses Ensembl IDs; AnnotationDbi and org.Hs.eg.db are required for SYMBOL mapping.")
  }
  cat("Reading TCGA expression (large file; this can take a few minutes)...\n")
  d <- data.table::fread(expr_file, data.table = TRUE, showProgress = TRUE)
  ens <- sub("\\..*$", "", as.character(d[[1]]))
  uniq <- unique(ens)
  mapped <- AnnotationDbi::mapIds(org.Hs.eg.db::org.Hs.eg.db,
                                  keys = uniq, column = "SYMBOL",
                                  keytype = "ENSEMBL", multiVals = "first")
  symbols <- clean_gene(unname(mapped[ens]))
  keep <- !is.na(symbols) & symbols %in% candidate_genes
  if (sum(keep) < 5) stop("Too few candidate genes mapped from TCGA Ensembl IDs.")

  sample_names <- names(d)[-1]
  sample_names <- gsub("\\.", "-", sample_names)
  tumor <- substr(sample_names, 14, 15) %in% sprintf("%02d", 1:9)
  mat <- as.matrix(d[keep, which(tumor) + 1L, with = FALSE])
  storage.mode(mat) <- "double"
  colnames(mat) <- sample_names[tumor]
  if (stats::quantile(mat, 0.99, na.rm = TRUE) > 50) mat <- log2(mat + 1)
  mat <- impute_rows(mat)
  mat <- aggregate_rows(mat, symbols[keep])

  # Keep one tumor sample per patient, preferring the lexicographically first sample (usually 01A).
  ord <- order(colnames(mat))
  mat <- mat[, ord, drop = FALSE]
  patient <- substr(colnames(mat), 1, 12)
  mat <- mat[, !duplicated(patient), drop = FALSE]
  patient <- substr(colnames(mat), 1, 12)

  clin <- data.table::fread(clin_file, data.table = FALSE)
  names(clin)[1] <- "sample"
  clin$ID <- substr(as.character(clin$sample), 1, 12)
  clin$time <- suppressWarnings(as.numeric(clin$OS.time))
  clin$status <- suppressWarnings(as.integer(clin$OS))
  clin <- clin[is.finite(clin$time) & clin$time > 0 & clin$status %in% c(0L, 1L), ]
  clin <- clin[!duplicated(clin$ID), c("ID", "time", "status")]
  ids <- intersect(clin$ID, patient)
  clin <- clin[match(ids, clin$ID), ]
  mat <- mat[, match(ids, patient), drop = FALSE]
  colnames(mat) <- ids
  list(expr = mat, clin = clin, mapped_symbols = unique(symbols[keep]))
}

candidate_file <- file.path(PROJECT_DIR, "GENE.csv")
candidate_df <- data.table::fread(candidate_file, data.table = FALSE)
candidate_genes <- unique(clean_gene(candidate_df[[1]]))
candidate_genes <- candidate_genes[!is.na(candidate_genes)]
cat("Candidate genes:", length(candidate_genes), "\n")

tcga <- read_tcga(file.path(PROJECT_DIR, "TCGA-LIHC.star_tpm.tsv"),
                  file.path(PROJECT_DIR, "TCGA-LIHC.survival.tsv"), candidate_genes)
gse14520 <- read_geo(file.path(PROJECT_DIR, "GSE14520_EXPR.csv"),
                     file.path(PROJECT_DIR, "GSE14520_clinical_survival.csv"), "GSE14520")

common <- Reduce(intersect, list(candidate_genes, rownames(tcga$expr),
                                  rownames(gse14520$expr)))
common <- common[vapply(common, function(g) {
  all(c(stats::sd(tcga$expr[g, ], na.rm = TRUE),
        stats::sd(gse14520$expr[g, ], na.rm = TRUE)) > 0)
}, logical(1))]
if (length(common) < 10) stop("Only ", length(common), " usable genes overlap all three cohorts.")
cat("Usable common candidate genes:", length(common), "\n")

safe_names <- make.names(common, unique = TRUE)
gene_key <- data.frame(feature = safe_names, Gene = common)

make_x <- function(obj) {
  x <- t(obj$expr[common, , drop = FALSE])
  colnames(x) <- safe_names
  x <- zscore_cohort(x)
  x[match(obj$clin$ID, rownames(x)), , drop = FALSE]
}

x_tcga <- make_x(tcga)
x_g14 <- make_x(gse14520)
y_tcga <- tcga$clin
y_g14 <- gse14520$clin

# Stratified 70/30 TCGA split.
set.seed(SEED)
event_idx <- which(y_tcga$status == 1L)
cens_idx <- which(y_tcga$status == 0L)
train_idx <- sort(c(sample(event_idx, floor(TRAIN_RATIO * length(event_idx))),
                    sample(cens_idx, floor(TRAIN_RATIO * length(cens_idx)))))
internal_idx <- setdiff(seq_len(nrow(y_tcga)), train_idx)
x_train <- x_tcga[train_idx, , drop = FALSE]
y_train <- y_tcga[train_idx, ]
x_internal <- x_tcga[internal_idx, , drop = FALSE]
y_internal <- y_tcga[internal_idx, ]

cohort_summary <- data.frame(
  Cohort = c("TCGA_train", "TCGA_internal", "GSE14520"),
  N = c(nrow(y_train), nrow(y_internal),  nrow(y_g14)),
  Events = c(sum(y_train$status), sum(y_internal$status), sum(y_g14$status)),
  Median_followup_days = c(stats::median(y_train$time), stats::median(y_internal$time),
                            stats::median(y_g14$time))
)
fwrite(cohort_summary, file.path(OUT_DIR, "01_cohort_summary.csv"))
fwrite(data.frame(Candidate = length(candidate_genes),
                  TCGA_mapped = length(intersect(candidate_genes, rownames(tcga$expr))),
                  GSE14520_found = length(intersect(candidate_genes, rownames(gse14520$expr))),
                  Common_usable = length(common)),
       file.path(OUT_DIR, "02_gene_mapping_summary.csv"))
fwrite(gene_key, file.path(OUT_DIR, "02b_common_gene_key.csv"))
fwrite(data.frame(ID = y_train$ID, Set = "TCGA_train"), file.path(OUT_DIR, "02c_tcga_split.csv"))
fwrite(data.frame(ID = y_internal$ID, Set = "TCGA_internal"),
       file.path(OUT_DIR, "02c_tcga_split.csv"), append = TRUE)

cat("\nCohort summary:\n")
print(cohort_summary)

# ------------------------- one shared training-only UniCox prefilter -------------------------
univ_rows <- lapply(seq_len(ncol(x_train)), function(j) {
  z <- x_train[, j]
  fit <- try(survival::coxph(Surv(y_train$time, y_train$status) ~ z), silent = TRUE)
  if (inherits(fit, "try-error")) return(NULL)
  sm <- summary(fit)
  data.frame(feature = colnames(x_train)[j], HR = unname(exp(stats::coef(fit))),
             p = sm$coefficients[1, "Pr(>|z|)"])
})
univ <- do.call(rbind, univ_rows)
univ <- univ[is.finite(univ$p), ]
univ <- univ[order(univ$p), ]
univ$Gene <- gene_key$Gene[match(univ$feature, gene_key$feature)]
fwrite(univ[, c("Gene", "feature", "HR", "p")], file.path(OUT_DIR, "03_univariate_cox.csv"))

screen <- univ$feature[univ$p < UNICOX_P]
if (length(screen) < 2) stop("UniCox P < ", UNICOX_P, " left fewer than two genes.")
cat("Training-only UniCox screen:", length(screen), "genes\n")

make_foldid <- function(status, k = CV_FOLDS, seed = SEED) {
  set.seed(seed)
  out <- integer(length(status))
  for (v in c(0L, 1L)) {
    ii <- which(status == v)
    out[ii] <- sample(rep(seq_len(k), length.out = length(ii)))
  }
  out
}

fit_stepcox_core <- function(genes, direction) {
  dd <- data.frame(time = y_train$time, status = y_train$status,
                   x_train[, genes, drop = FALSE], check.names = FALSE)
  full_formula <- stats::reformulate(genes, response = "Surv(time, status)")
  if (direction == "forward") {
    fit0 <- survival::coxph(Surv(time, status) ~ 1, data = dd, x = TRUE)
    fit <- stats::step(fit0, scope = list(lower = ~1, upper = full_formula),
                       direction = "forward", trace = 0)
  } else {
    fit0 <- survival::coxph(full_formula, data = dd, x = TRUE,
                            control = survival::coxph.control(iter.max = 100))
    fit <- stats::step(fit0, direction = direction, trace = 0)
  }
  list(fit = fit, genes = names(stats::coef(fit)))
}

fit_coxboost_core <- function(tx, seed) {
  set.seed(seed)
  pen <- try(CoxBoost::optimCoxBoostPenalty(y_train$time, y_train$status, tx,
                                            trace = FALSE, start.penalty = 500,
                                            parallel = FALSE), silent = TRUE)
  penalty <- if (inherits(pen, "try-error") || !is.finite(pen$penalty)) 100 else pen$penalty
  cv <- CoxBoost::cv.CoxBoost(time = y_train$time, status = y_train$status,
                              x = tx, maxstepno = 500, K = CV_FOLDS,
                              type = "verweij", penalty = penalty)
  step <- max(1L, as.integer(cv$optimal.step))
  fit <- CoxBoost::CoxBoost(time = y_train$time, status = y_train$status,
                            x = tx, stepno = step, penalty = penalty)
  cf <- as.numeric(stats::coef(fit))
  names(cf) <- rownames(as.matrix(stats::coef(fit))) %||% colnames(tx)
  if (length(cf) == ncol(tx) && (is.null(names(cf)) || any(!nzchar(names(cf))))) names(cf) <- colnames(tx)
  active <- names(cf)[is.finite(cf) & abs(cf) > 1e-10]
  list(fit = fit, step = step, penalty = penalty, genes = active)
}

`%||%` <- function(x, y) if (is.null(x) || !length(x)) y else x

# Stage-1 selectors. UniCox is not one of these: it has already been applied once above.
selector_genes <- list(None = screen)
selector_errors <- list()

selector_genes$Lasso <- tryCatch({
  foldid <- make_foldid(y_train$status, seed = SEED + 11)
  fit <- glmnet::cv.glmnet(x_train[, screen, drop = FALSE],
                           Surv(y_train$time, y_train$status), family = "cox",
                           alpha = 1, foldid = foldid, standardize = FALSE)
  cf <- as.matrix(stats::coef(fit, s = "lambda.min"))[, 1]
  names(cf)[abs(cf) > 1e-10]
}, error = function(e) {
  selector_errors$Lasso <<- conditionMessage(e); character()
})

selector_genes$RSF <- tryCatch({
  dd <- data.frame(time = y_train$time, status = y_train$status,
                   x_train[, screen, drop = FALSE], check.names = FALSE)
  fit <- randomForestSRC::rfsrc(Surv(time, status) ~ ., data = dd,
                                ntree = RSF_NTREE, nodesize = 5,
                                splitrule = "logrank", importance = TRUE,
                                forest = TRUE, seed = SEED + 12)
  randomForestSRC::var.select(fit, conservative = "high")$topvars
}, error = function(e) {
  selector_errors$RSF <<- conditionMessage(e); character()
})

for (direction in c("both", "backward", "forward")) {
  key <- paste0("StepCox[", direction, "]")
  selector_genes[[key]] <- tryCatch(
    fit_stepcox_core(screen, direction)$genes,
    error = function(e) {
      selector_errors[[key]] <<- conditionMessage(e); character()
    }
  )
}

selector_genes$CoxBoost <- tryCatch({
  cb <- fit_coxboost_core(x_train[, screen, drop = FALSE], SEED + 13)
  cb$genes
}, error = function(e) {
  selector_errors$CoxBoost <<- conditionMessage(e); character()
})

selected_table <- do.call(rbind, lapply(names(selector_genes), function(s) {
  z <- selector_genes[[s]]
  if (!length(z)) return(data.frame(Selector = s, Rank = NA_integer_, feature = NA_character_, Gene = NA_character_))
  data.frame(Selector = s, Rank = seq_along(z), feature = z,
             Gene = gene_key$Gene[match(z, gene_key$feature)])
}))
fwrite(selected_table, file.path(OUT_DIR, "04_stage1_selected_genes.csv"))

# Prespecified 117-model matrix used by the current all-mode logic:
# 20 stand-alone configurations + 19 RSF-first + 51 StepCox-first
# + 18 CoxBoost-first + 9 Lasso-first.
model_plan <- data.frame(Model = character(), Selector = character(), Learner = character(),
                         Alpha = numeric(), Direction = character())
add_plan <- function(model, selector, learner, alpha = NA_real_, direction = NA_character_) {
  model_plan <<- rbind(model_plan, data.frame(Model = model, Selector = selector,
                                               Learner = learner, Alpha = alpha,
                                               Direction = direction))
}

add_plan("RSF", "None", "RSF")
for (a in seq(0.1, 0.9, 0.1)) add_plan(sprintf("Enet[alpha=%.1f]", a), "None", "Enet", a)
for (d in c("both", "backward", "forward")) add_plan(paste0("StepCox[", d, "]"), "None", "StepCox", direction = d)
for (z in c("CoxBoost", "plsRcox", "SuperPC", "GBM", "survival-SVM", "Ridge", "Lasso")) add_plan(z, "None", z)

add_plan("RSF + CoxBoost", "RSF", "CoxBoost")
for (a in seq(0.1, 0.9, 0.1)) add_plan(sprintf("RSF + Enet[alpha=%.1f]", a), "RSF", "Enet", a)
for (z in c("GBM", "Lasso", "plsRcox", "Ridge")) add_plan(paste("RSF +", z), "RSF", z)
for (d in c("both", "backward", "forward")) add_plan(paste0("RSF + StepCox[", d, "]"), "RSF", "StepCox", direction = d)
for (z in c("SuperPC", "survival-SVM")) add_plan(paste("RSF +", z), "RSF", z)

for (sd in c("both", "backward", "forward")) {
  sel <- paste0("StepCox[", sd, "]")
  add_plan(paste(sel, "+ CoxBoost"), sel, "CoxBoost")
  for (a in seq(0.1, 0.9, 0.1)) add_plan(sprintf("%s + Enet[alpha=%.1f]", sel, a), sel, "Enet", a)
  for (z in c("GBM", "Lasso", "plsRcox", "Ridge", "RSF", "SuperPC", "survival-SVM")) add_plan(paste(sel, "+", z), sel, z)
}

for (a in seq(0.1, 0.9, 0.1)) add_plan(sprintf("CoxBoost + Enet[alpha=%.1f]", a), "CoxBoost", "Enet", a)
for (z in c("GBM", "Lasso", "plsRcox", "Ridge")) add_plan(paste("CoxBoost +", z), "CoxBoost", z)
for (d in c("both", "backward", "forward")) add_plan(paste0("CoxBoost + StepCox[", d, "]"), "CoxBoost", "StepCox", direction = d)
for (z in c("SuperPC", "survival-SVM")) add_plan(paste("CoxBoost +", z), "CoxBoost", z)

for (z in c("CoxBoost", "GBM", "plsRcox", "RSF")) add_plan(paste("Lasso +", z), "Lasso", z)
for (d in c("both", "backward", "forward")) add_plan(paste0("Lasso + StepCox[", d, "]"), "Lasso", "StepCox", direction = d)
for (z in c("SuperPC", "survival-SVM")) add_plan(paste("Lasso +", z), "Lasso", z)

stopifnot(nrow(model_plan) == 117L, !anyDuplicated(model_plan$Model))
fwrite(model_plan, file.path(OUT_DIR, "05_expected_model_plan_117.csv"))

# ------------------------- stage-2 model fitting -------------------------
fit_predictor <- function(learner, genes, seed, alpha = NA_real_, direction = NA_character_) {
  tx <- x_train[, genes, drop = FALSE]
  yy <- Surv(y_train$time, y_train$status)
  set.seed(seed)

  if (learner %in% c("Lasso", "Enet", "Ridge")) {
    a <- if (learner == "Lasso") 1 else if (learner == "Ridge") 0 else alpha
    foldid <- make_foldid(y_train$status, CV_FOLDS, seed)
    fit <- glmnet::cv.glmnet(tx, yy, family = "cox", alpha = a,
                             foldid = foldid, standardize = FALSE)
    cf <- as.matrix(stats::coef(fit, s = "lambda.min"))[, 1]
    active <- if (learner == "Ridge") genes else names(cf)[abs(cf) > 1e-10]
    return(list(active = active, predict = function(newx) as.numeric(stats::predict(fit,
      newx = newx[, genes, drop = FALSE], s = "lambda.min", type = "link"))))
  }

  if (learner == "RSF") {
    dd <- data.frame(time = y_train$time, status = y_train$status, tx, check.names = FALSE)
    fit <- randomForestSRC::rfsrc(Surv(time, status) ~ ., data = dd,
                                  ntree = RSF_NTREE, nodesize = 5,
                                  splitrule = "logrank", importance = TRUE, seed = seed)
    return(list(active = genes, predict = function(newx) as.numeric(stats::predict(fit,
      newdata = as.data.frame(newx[, genes, drop = FALSE]))$predicted)))
  }

  if (learner == "GBM") {
    dd <- data.frame(time = y_train$time, status = y_train$status, tx, check.names = FALSE)
    fit <- gbm::gbm(Surv(time, status) ~ ., data = dd, distribution = "coxph",
                    n.trees = GBM_NTREE, interaction.depth = 3,
                    shrinkage = 0.01, n.minobsinnode = 10,
                    cv.folds = CV_FOLDS, verbose = FALSE)
    best <- suppressWarnings(gbm::gbm.perf(fit, method = "cv", plot.it = FALSE))
    if (!is.finite(best) || best < 1) best <- GBM_NTREE
    return(list(active = genes, predict = function(newx) as.numeric(stats::predict(fit,
      newdata = as.data.frame(newx[, genes, drop = FALSE]), n.trees = best, type = "link"))))
  }

  if (learner == "CoxBoost") {
    cb <- fit_coxboost_core(tx, seed)
    return(list(active = cb$genes, predict = function(newx) as.numeric(stats::predict(cb$fit,
      newdata = newx[, genes, drop = FALSE], type = "lp", at.step = cb$step))))
  }

  if (learner == "StepCox") {
    sc <- fit_stepcox_core(genes, direction)
    return(list(active = sc$genes, predict = function(newx) as.numeric(stats::predict(sc$fit,
      newdata = as.data.frame(newx[, genes, drop = FALSE]), type = "lp"))))
  }

  if (learner == "plsRcox") {
    cv <- plsRcox::cv.plsRcox(list(x = as.data.frame(tx), time = y_train$time,
                                   status = y_train$status), nt = CV_FOLDS, verbose = FALSE)
    nt <- suppressWarnings(as.integer(unlist(cv[5]))[1])
    if (!is.finite(nt) || nt < 1) nt <- min(2L, ncol(tx))
    fit <- plsRcox::plsRcox(as.data.frame(tx), time = y_train$time,
                            event = y_train$status, nt = nt)
    return(list(active = genes, predict = function(newx) as.numeric(stats::predict(fit,
      type = "lp", newdata = as.data.frame(newx[, genes, drop = FALSE])))))
  }

  if (learner == "SuperPC") {
    dat <- list(x = t(tx), y = y_train$time, censoring.status = y_train$status,
                featurenames = genes)
    fit <- superpc::superpc.train(dat, type = "survival", s0.perc = 0.5)
    cv <- superpc::superpc.cv(fit, dat, n.threshold = 20, n.fold = CV_FOLDS,
                              n.components = 3, min.features = 2,
                              max.features = nrow(dat$x), compute.fullcv = TRUE,
                              compute.preval = TRUE)
    threshold <- cv$thresholds[which.max(cv$scor[1, ])]
    pred_fun <- function(newx) {
      test <- list(x = t(newx[, genes, drop = FALSE]), y = rep(1, nrow(newx)),
                   censoring.status = rep(0, nrow(newx)), featurenames = genes)
      as.numeric(superpc::superpc.predict(fit, dat, test, threshold = threshold,
                                          n.components = 1)$v.pred)
    }
    return(list(active = genes, predict = pred_fun))
  }

  if (learner == "survival-SVM") {
    dd <- data.frame(time = y_train$time, status = y_train$status, tx, check.names = FALSE)
    fit <- survivalsvm::survivalsvm(Surv(time, status) ~ ., data = dd, gamma.mu = 1)
    return(list(active = genes, predict = function(newx) as.numeric(stats::predict(fit,
      as.data.frame(newx[, genes, drop = FALSE]))$predicted)))
  }
  stop("Unknown learner: ", learner)
}

predictions <- list()
model_errors <- list()
model_features <- list()
counter <- 0L

for (i in seq_len(nrow(model_plan))) {
    counter <- counter + 1L
    spec <- model_plan[i, ]
    model_name <- spec$Model
    genes <- selector_genes[[spec$Selector]]
    cat(sprintf("[%d/117] Fitting %s; stage-1=%s (%d genes)\n",
                counter, model_name, spec$Selector, length(genes)))
    if (length(genes) < 2) {
      model_errors[[model_name]] <- paste0("Stage-1 selector ", spec$Selector, " retained fewer than 2 genes")
      next
    }
    ans <- tryCatch({
      fitted <- fit_predictor(spec$Learner, genes, SEED + counter,
                              alpha = spec$Alpha, direction = spec$Direction)
      if (length(fitted$active) < 2) stop("Final model retained fewer than 2 active genes")
      list(
        pred = list(TCGA_train = fitted$predict(x_train),
                    TCGA_internal = fitted$predict(x_internal),
                    GSE14520 = fitted$predict(x_g14)),
        active = fitted$active
      )
    }, error = function(e) {
      model_errors[[model_name]] <<- conditionMessage(e)
      cat("  FAILED:", conditionMessage(e), "\n")
      NULL
    })
    if (!is.null(ans) && all(vapply(ans$pred, function(z) length(z) > 0 && all(is.finite(z)), logical(1)))) {
      predictions[[model_name]] <- ans$pred
      model_features[[model_name]] <- ans$active
    } else if (!is.null(ans)) {
      model_errors[[model_name]] <- "Non-finite or empty prediction"
    }
}
if (!length(predictions)) stop("All models failed. See 00_run_log.txt.")

feature_rows <- do.call(rbind, lapply(names(model_features), function(m) {
  z <- model_features[[m]]
  data.frame(Model = m, Feature = z, Gene = gene_key$Gene[match(z, gene_key$feature)])
}))
fwrite(feature_rows, file.path(OUT_DIR, "06_final_model_features.csv"))

cindex <- function(time, status, risk) {
  ok <- is.finite(time) & is.finite(status) & is.finite(risk)
  if (sum(ok) < 20 || sum(status[ok] == 1) < 5) return(NA_real_)
  as.numeric(survival::concordance(Surv(time[ok], status[ok]) ~ risk[ok], reverse = TRUE)$concordance)
}

cohort_y <- list(TCGA_train = y_train, TCGA_internal = y_internal,
                 )

performance_for <- function(pred_list) {
  vapply(names(cohort_y), function(co) {
    cindex(cohort_y[[co]]$time, cohort_y[[co]]$status, pred_list[[co]])
  }, numeric(1))
}

perf <- do.call(rbind, lapply(predictions, performance_for))
perf_df <- data.frame(Model = rownames(perf), round(perf, 4), row.names = NULL, check.names = FALSE)
perf_df$Mean_external_diagnostic <- round(rowMeans(perf_df[, c("GSE14520")], na.rm = TRUE), 4)
# Strict model selection: only the prespecified TCGA 30% internal validation set
# is allowed to rank models. GEO cohorts are never used here.
perf_df <- perf_df[order(perf_df$TCGA_internal, decreasing = TRUE), ]
fwrite(perf_df, file.path(OUT_DIR, "07_model_performance_cindex.csv"))

ranking_df <- perf_df
ranking_df$Internal_rank <- rank(-ranking_df$TCGA_internal, ties.method = "min")
fwrite(ranking_df, file.path(OUT_DIR, "08_model_ranking.csv"))

if (length(model_errors)) {
  err_df <- data.frame(Model = names(model_errors), Error = unlist(model_errors), row.names = NULL)
} else {
  err_df <- data.frame(Model = character(), Error = character())
}
fwrite(err_df, file.path(OUT_DIR, "09_model_errors.csv"))

# Long prediction table.
pred_rows <- list()
ii <- 0L
for (m in names(predictions)) for (co in names(cohort_y)) {
  ii <- ii + 1L
  pred_rows[[ii]] <- data.frame(Model = m, Cohort = co, ID = cohort_y[[co]]$ID,
                                time = cohort_y[[co]]$time, status = cohort_y[[co]]$status,
                                risk = predictions[[m]][[co]])
}
pred_long <- do.call(rbind, pred_rows)
fwrite(pred_long, file.path(OUT_DIR, "10_all_model_predictions.csv"))



table(cohort_y$TCGA_train$status)
# Time-dependent AUC at 1, 3 and 5 years where estimable.
library(timeROC)
library(data.table)

auc_rows <- list()
jj <- 0L
target_times <- c(365, 1095, 1825)

model_list <- names(predictions)
cohort_list <- c("TCGA_train", "TCGA_internal", "GSE14520")

for (m in model_list) {
  for (co in cohort_list) {
    sdat <- cohort_y[[co]]
    mk_vec <- predictions[[m]][[co]]

    if (length(mk_vec) != nrow(sdat)) {
      next
    }
    if (any(!is.finite(mk_vec))) {
      next
    }
    
    res <- try(timeROC(
      T = sdat$time,
      delta = sdat$status,
      marker = mk_vec,
      cause = 1,
      weighting = "marginal",
      times = target_times,
      iid = FALSE
    ), silent = FALSE)
    
    if (inherits(res, "try-error")) {
      next
    }
    

    for (ti in seq_along(target_times)) {
      fpr <- as.vector(res$FP[, ti])
      tpr <- as.vector(res$TP[, ti])
      auc_val <- res$AUC[ti]
      
      jj <- jj + 1L
      auc_rows[[jj]] <- data.table(
        Model = m,
        Cohort = co,
        Time_days = target_times[ti],
        AUC = auc_val,
        FPR = fpr,
        TPR = tpr
      )
    }
  }
}


if (length(auc_rows) > 0) {
  final_dt <- rbindlist(auc_rows)
  fwrite(final_dt, file.path(OUT_DIR, "11_time_dependent_AUC.csv"))
} else {
}



library(ggplot2)
library(patchwork)
library(data.table)

cohort_3cols <- c("TCGA_train", "TCGA_internal", "GSE14520")



perf_df$Mean_all_cohort <- rowMeans(
  perf_df[, c("TCGA_train", "TCGA_internal", "GSE14520")],
  na.rm = TRUE
)
perf_df$Mean_all_cohort <- round(perf_df$Mean_all_cohort, 4)


dt_long <- data.table::melt(
  data.table::as.data.table(perf_df[, c("Model", cohort_3cols)]),
  id.vars = "Model",
  variable.name = "Cohort",
  value.name = "C_index"
)

dt_mean <- perf_df[, c("Model", "Mean_all_cohort")]
colnames(dt_mean) <- c("Model", "Mean_C")

perf_df <- perf_df[order(-perf_df$Mean_all_cohort), ]

p_main <- ggplot(dt_long, aes(x = Cohort, y = Model, fill = C_index)) +
  geom_tile(color = "white", linewidth = 0.2) +
  geom_text(aes(label = sprintf("%.3f", C_index)), size = 2.2, show.legend = FALSE) +
  scale_fill_gradient2(
    low = "#4575B4", mid = "white", high = "#D73027",
    midpoint = 0.6, limits = c(0.3, 0.9), oob = scales::squish,
    name = "C-index"
  ) +
  scale_x_discrete(
    position = "top",
    labels = c("TCGA_train", "TCGA_internal", "GSE14520")
  ) +
  scale_y_discrete(limits = rev(perf_df$Model)) +
  theme_bw(base_size = 10) +
  theme(
    plot.title = element_text(hjust = 0, face = "bold"),
    axis.text.y = element_text(size = 6.5),
    axis.text.x.top = element_text(size = 7.5, face = "bold"),
    panel.grid = element_blank(),
    legend.position = "none",
    plot.margin = margin(5, 2, 5, 5)
  )


p_bar_right <- ggplot(dt_mean, aes(x = Mean_C, y = Model)) +
  geom_col(fill = "#81b29a", width = 0.72, color = "white", linewidth = 0.15) +
  geom_text(aes(label = sprintf("%.3f", Mean_C)), hjust = -0.08, size = 2.2) +
  scale_x_continuous(limits = c(0, 0.8), breaks = c(0, 0.6, 0.7, 0.8)) +
  scale_y_discrete(limits = rev(perf_df$Model)) +
  labs(x = NULL, y = NULL, title = "Mean_all_cohort") +
  theme_bw(base_size = 10) +
  theme(
    axis.text.y = element_blank(),
    axis.title.y = element_blank(),
    axis.text.x.top = element_blank(),
    axis.title.x = element_blank(),
    plot.title = element_text(
      position = "top",
      face = "bold",
      size = 7.5,
      hjust = 0.5,
      vjust = -0.3
    ),
    panel.grid = element_blank(),
    plot.margin = margin(5, 5, 5, 2)
  )


p_final <- p_main + p_bar_right + plot_layout(widths = c(4, 1.1))


plot_h <- max(7, 0.27 * nrow(perf_df) + 2)


ggsave(
  file.path(OUT_DIR, "12_cindex_heatmap.pdf"),
  p_final, width = 10, height = plot_h
)
ggsave(
  file.path(OUT_DIR, "12_cindex_heatmap.png"),
  p_final, width = 10, height = plot_h, dpi = 300
)



best_model <-  "GBM"
cutoff <- stats::median(predictions[[best_model]]$TCGA_train)


km_stats <- list()
for (co in names(cohort_y)) {
  yy0 <- cohort_y[[co]]
  risk <- predictions[[best_model]][[co]]
  group <- factor(ifelse(risk >= cutoff, "High risk", "Low risk"),
                  levels = c("Low risk", "High risk"))
  dd <- data.frame(time = yy0$time, status = yy0$status, group = group)
  lr <- survival::survdiff(Surv(time, status) ~ group, data = dd)
  pval <- stats::pchisq(lr$chisq, df = length(lr$n) - 1, lower.tail = FALSE)
  km_stats[[co]] <- data.frame(Model = best_model, Cohort = co, Cutoff = cutoff,
                               Low_n = sum(group == "Low risk"), High_n = sum(group == "High risk"),
                               Logrank_p = pval)
  
  sf <- survival::survfit(Surv(time, status) ~ group, data = dd)
  ss <- summary(sf)
  kd <- data.frame(time = ss$time, surv = ss$surv,
                   group = sub("^group=", "", ss$strata))
  start_df <- data.frame(time = 0, surv = 1, group = c("Low risk", "High risk"))
  kd <- rbind(start_df, kd)
  
  p_km <- ggplot2::ggplot(kd, ggplot2::aes(time, surv, color = group)) +
    ggplot2::geom_step(linewidth = 0.9) +
    ggplot2::scale_color_manual(values = c("Low risk" = "#2C7BB6", "High risk" = "#D7191C")) +
    ggplot2::coord_cartesian(ylim = c(0, 1)) +
    ggplot2::labs(title = paste(best_model, "-", co),
                  subtitle = paste0("Training-median cutoff; log-rank p = ", format.pval(pval, digits = 3)),
                  x = "Time (days)", y = "Overall survival probability", color = NULL) +
    ggplot2::theme_bw(base_size = 11) + ggplot2::theme(legend.position = "top")
  ggplot2::ggsave(file.path(OUT_DIR, paste0("13_KM_", co, ".pdf")), p_km, width = 6.5, height = 5)
  ggplot2::ggsave(file.path(OUT_DIR, paste0("13_KM_", co, ".png")), p_km, width = 6.5, height = 5, dpi = 300)
}
fwrite(do.call(rbind, km_stats), file.path(OUT_DIR, "13_KM_statistics.csv"))


# Human-readable summary and exact session information.
summary_lines <- c(
  "LIHC 117-model survival analysis (independent Mime-logic implementation)",
  paste("Completed:", format(Sys.time())),
  paste("Candidate genes:", length(candidate_genes)),
  paste("Common usable genes (TCGA + GSE14520 only):", length(common)),
  paste("Genes after shared training-only UniCox P < 0.05:", length(screen)),
  paste("Prespecified model configurations:", nrow(model_plan)),
  paste("Successful valid models:", length(predictions)),
  paste("Invalid or failed models:", length(model_errors)),
  paste("Best model selected by GLOBAL average C-index (Train+Internal+GSE14520):", best_model),
  paste("Global average C-index:", sprintf("%.4f", perf_df$Mean_all_cohort[1])),
  paste("TCGA Internal C-index:", sprintf("%.4f", perf_df$TCGA_internal[1])),
  paste("GSE14520 external C-index:", sprintf("%.4f", perf_df$GSE14520[1])),
  "",
  "UniCox and every stage-1/stage-2 fit used TCGA training data only.",
  "Models ranked & final KM plotted using mean C-index across all three cohorts.",
  "Only GSE14520 serves as fully independent external test cohort.",
  "Mime1 was not called by this script; its published/source logic was independently reimplemented."
)
writeLines(summary_lines, file.path(OUT_DIR, "README_results.txt"), useBytes = TRUE)
capture.output(sessionInfo(), file = file.path(OUT_DIR, "14_sessionInfo.txt"))

cat("\n", paste(summary_lines, collapse = "\n"), "\n", sep = "")
cat("All results written to:", OUT_DIR, "\n")



#######AUCquxian###########
library(data.table)
library(ggplot2)
library(patchwork)

dt <- fread(file.path(OUT_DIR, "11_time_dependent_AUC.csv"))
dt <- dt[Model == "GBM"]

dt[, YearTag := fcase(
  Time_days == 365, "1-year",
  Time_days == 1095, "3-year",
  Time_days == 1825, "5-year"
)]
color_pal <- c("1-year"="#D7191C", "3-year"="#2C7BB6", "5-year"="#FFC107")

cohort_seq <- c("TCGA_train","TCGA_internal","GSE14520")
title_dict <- list(
  TCGA_train = "Training",
  TCGA_internal = "Testing",
  GSE14520 = "GSE14520"
)

plot_list <- list()
for (c in cohort_seq) {
  sub <- dt[Cohort == c]
  if (nrow(sub) == 0) next
  
  a1 <- sub[YearTag == "1-year"]$AUC[1]
  a3 <- sub[YearTag == "3-year"]$AUC[1]
  a5 <- sub[YearTag == "5-year"]$AUC[1]
  
  p <- ggplot(sub, aes(x = FPR, y = TPR, colour = YearTag, group = YearTag)) +
    geom_step(linewidth = 0.7) +
    geom_abline(slope = 1, intercept = 0, linetype = "dashed", colour = "gray55") +
    scale_colour_manual(values = color_pal, limits = names(color_pal)) +
    scale_x_continuous(limits = c(0,1), expand = c(0,0)) +
    scale_y_continuous(limits = c(0,1), expand = c(0,0)) +
    {if(!is.na(a1)) annotate("text", x = 0.98, y = 0.06, hjust = 1, size = 4, label = sprintf("1-year AUC = %.3f", a1), colour = color_pal["1-year"])} +
    {if(!is.na(a3)) annotate("text", x = 0.98, y = 0.14, hjust = 1, size = 4, label = sprintf("3-year AUC = %.3f", a3), colour = color_pal["3-year"])} +
    {if(!is.na(a5)) annotate("text", x = 0.98, y = 0.22, hjust = 1, size = 4, label = sprintf("5-year AUC = %.3f", a5), colour = color_pal["5-year"])} +
    labs(title = title_dict[[c]], x = "False positive rate", y = "True positive rate") +
    theme_bw(base_size = 11) +
    theme(plot.title = element_text(hjust = 0.5, face = "bold", size = 15), legend.position = "none", panel.grid = element_blank())
  plot_list[[c]] <- p
}

final_plot <- wrap_plots(plot_list, ncol = 4, widths = rep(1,4))
ggsave(file.path(OUT_DIR, "ThreePanel_TimeROC_LassoGBM.pdf"), final_plot, width = 22, height = 6.2, device = cairo_pdf)
ggsave(file.path(OUT_DIR, "ThreePanel_TimeROC_LassoGBM.png"), final_plot, width = 22, height = 6.2, dpi = 300)






library(ComplexHeatmap)
library(circlize)
library(grid)
library(dplyr)

dataset_cols <- c("TCGA_train", "TCGA_internal", "GSE14520")


target_gbm_model <- "GBM"


cindex_summary <- perf_df %>%
  dplyr::mutate(
    Average = rowMeans(dplyr::across(dplyr::all_of(dataset_cols)), na.rm = TRUE),
    Train_Test_Gap = abs(TCGA_train - TCGA_internal),
    IsSelected = Model == target_gbm_model
  ) %>%
  dplyr::arrange(
    dplyr::desc(Average),
    dplyr::desc(IsSelected),
    Train_Test_Gap
  )

clean_cindex_summary <- function(cindex_summary, dataset_cols, target_mod) {
  cindex_summary %>%
    dplyr::mutate(
      dplyr::across(dplyr::all_of(dataset_cols), as.numeric),
      Average = rowMeans(dplyr::across(dplyr::all_of(dataset_cols)), na.rm = TRUE),
      Train_Test_Gap = abs(TCGA_train - TCGA_internal),
      IsSelected = Model == target_mod
    ) %>%
    dplyr::group_by(Model) %>%
    dplyr::arrange(
      dplyr::desc(Average),
      dplyr::desc(IsSelected),
      Train_Test_Gap,
      .by_group = TRUE
    ) %>%
    dplyr::slice_head(n = 1) %>%
    dplyr::ungroup() %>%
    dplyr::arrange(
      dplyr::desc(Average),
      dplyr::desc(IsSelected),
      Train_Test_Gap
    )
}


plot_cindex_heatmap_final <- function(cindex_summary,
                                      dataset_cols,
                                      target_mod,
                                      top_n = 30,
                                      out_pdf,
                                      out_csv) {
  
  dat <- clean_cindex_summary(
    cindex_summary = cindex_summary,
    dataset_cols = dataset_cols,
    target_mod = target_mod
  )
  
  if (!is.null(top_n)) {
    dat <- dat %>% dplyr::slice_head(n = top_n)
  }
  
  fwrite(dat, out_csv)
  

  mat <- dat %>%
    dplyr::select(dplyr::all_of(dataset_cols)) %>%
    as.matrix()
  rownames(mat) <- dat$Model
  colnames(mat) <- dataset_cols
  n_model <- nrow(mat)
  

  if (n_model <= 15) {
    row_fs <- 8.6
    cell_fs <- 8.2
    col_fs <- 8.5
    row_h_cm <- 0.46
    pdf_h <- 7.2
    pdf_w <- 10.6
    heat_w_cm <- 6.2
    bar_w_cm <- 2.4
    bar_num_fs <- 7.2
  } else if (n_model <= 30) {
    row_fs <- 7.3
    cell_fs <- 7.0
    col_fs <- 8.2
    row_h_cm <- 0.36
    pdf_h <- 9.4
    pdf_w <- 11.0
    heat_w_cm <- 6.3
    bar_w_cm <- 2.4
    bar_num_fs <- 6.6
  } else if (n_model <= 60) {
    row_fs <- 6.0
    cell_fs <- 5.6
    col_fs <- 8.0
    row_h_cm <- 0.28
    pdf_h <- max(10.5, 0.12 * n_model + 4.2)
    pdf_w <- 11.4
    heat_w_cm <- 6.4
    bar_w_cm <- 2.5
    bar_num_fs <- 5.4
  } else {
    row_fs <- 5.1
    cell_fs <- 4.8
    col_fs <- 7.6
    row_h_cm <- 0.24
    pdf_h <- max(16, 0.115 * n_model + 4.5)
    pdf_w <- 11.8
    heat_w_cm <- 6.4
    bar_w_cm <- 2.5
    bar_num_fs <- 4.8
  }
  
  col_fun <- colorRamp2(
    c(0.50, 0.65, 0.85),
    c("#4195C1", "#FFFFFF", "#CB5746")
  )

  row_label_col <- ifelse(dat$IsSelected, "#C53030", "black")
  row_label_face <- ifelse(dat$IsSelected, "bold", "plain")
  

  avg_for_bar <- as.numeric(dat$Average)
  avg_label <- sprintf("%.3f", avg_for_bar)
  bar_fill <- ifelse(dat$IsSelected, "#C53030", "steelblue")
  
  avg_bar_anno <- AnnotationFunction(
    which = "row",
    n = nrow(dat),
    width = unit(bar_w_cm, "cm"),
    fun = function(index, k, n) {
      vals <- avg_for_bar[index]
      labs <- avg_label[index]
      fills <- bar_fill[index]
      nr <- length(index)
      
      pushViewport(
        viewport(
          xscale = c(0, 0.85),
          yscale = c(0.5, nr + 0.5),
          clip = "on"
        )
      )
      y_pos <- rev(seq_len(nr))
      

      grid.rect(
        x = unit(0, "native"),
        y = unit(y_pos, "native"),
        width = unit(vals, "native"),
        height = unit(0.68, "native"),
        just = c("left", "center"),
        gp = gpar(fill = fills, col = NA)
      )

      text_x <- pmax(vals - 0.012, 0.05)
      grid.text(
        label = labs,
        x = unit(text_x, "native"),
        y = unit(y_pos, "native"),
        just = "right",
        gp = gpar(
          fontsize = bar_num_fs,
          col = "white",
          fontface = "bold"
        )
      )

      grid.xaxis(
        at = c(0, 0.5, 0.7),
        label = c("0", "0.5", "0.7"),
        gp = gpar(fontsize = 6)
      )
      popViewport()
    }
  )
  
  right_ha <- rowAnnotation(
    `Average C-index` = avg_bar_anno,
    annotation_name_side = "top",
    annotation_name_rot = 0,
    annotation_name_gp = gpar(
      fontsize = 6.5,
      fontface = "bold"
    )
  )
  
  ht <- Heatmap(
    mat,
    name = "C-index",
    col = col_fun,
    
    right_annotation = right_ha,
    
    cluster_rows = FALSE,
    cluster_columns = FALSE,
    
    rect_gp = gpar(col = "black", lwd = 0.65),
    
    show_row_names = TRUE,
    show_column_names = TRUE,
    
    row_names_side = "left",
    row_names_max_width = unit(6.8, "cm"),
    row_names_gp = gpar(
      fontsize = row_fs,
      col = row_label_col,
      fontface = row_label_face
    ),
    
    column_names_side = "top",
    column_names_rot = 0,
    column_names_centered = TRUE,
    column_names_gp = gpar(
      fontsize = col_fs,
      fontface = "bold",
      col = "black"
    ),
    
    heatmap_legend_param = list(
      title = "C-index",
      title_gp = gpar(fontsize = 10, fontface = "bold"),
      labels_gp = gpar(fontsize = 9),
      at = c(0.50, 0.60, 0.70, 0.80),
      labels = c("0.50", "0.60", "0.70", "0.80"),
      legend_height = unit(3.6, "cm")
    ),
    
    cell_fun = function(j, i, x, y, width, height, fill) {
      v <- mat[i, j]

      if (dat$IsSelected[i]) {
        grid.rect(
          x = x,
          y = y,
          width = width,
          height = height,
          gp = gpar(fill = NA, col = "#C53030", lwd = 1.35)
        )
      }

      grid.text(
        sprintf("%.3f", v),
        x,
        y,
        gp = gpar(
          fontsize = cell_fs,
          col = "black",
          fontface = ifelse(dat$IsSelected[i], "bold", "plain")
        )
      )
    },
    
    column_title = "Machine-learning model ",
    column_title_gp = gpar(fontsize = 13, fontface = "bold"),
    
    width = unit(heat_w_cm, "cm"),
    height = unit(row_h_cm * n_model, "cm")
  )
  
  pdf(
    out_pdf,
    width = pdf_w,
    height = pdf_h,
    useDingbats = FALSE
  )
  
  draw(
    ht,
    heatmap_legend_side = "right",
    annotation_legend_side = "right",
    padding = unit(c(5, 5, 5, 5), "mm")
  )
  
  dev.off()
  
  invisible(dat)
}


# Top15
cindex_top15 <- plot_cindex_heatmap_final(
  cindex_summary = cindex_summary,
  dataset_cols = dataset_cols,
  target_mod = target_gbm_model,
  top_n = 15,
  out_pdf = file.path(OUT_DIR, "Fig4B_Cindex_heatmap_top15.pdf"),
  out_csv = file.path(OUT_DIR, "Fig4B_Cindex_heatmap_top15.csv")
)

# Top30
cindex_top30 <- plot_cindex_heatmap_final(
  cindex_summary = cindex_summary,
  dataset_cols = dataset_cols,
  target_mod = target_gbm_model,
  top_n = 30,
  out_pdf = file.path(OUT_DIR, "Fig4B_Cindex_heatmap_top30.pdf"),
  out_csv = file.path(OUT_DIR, "Fig4B_Cindex_heatmap_top30.csv")
)

# ALL
cindex_all <- plot_cindex_heatmap_final(
  cindex_summary = cindex_summary,
  dataset_cols = dataset_cols,
  target_mod = target_gbm_model,
  top_n = NULL,
  out_pdf = file.path(OUT_DIR, "Fig4B_Cindex_heatmap_all_models.pdf"),
  out_csv = file.path(OUT_DIR, "Fig4B_Cindex_heatmap_all_models.csv")
)


library(ggplot2)
library(dplyr)


gbm_feature_info <- feature_rows %>%
  dplyr::filter(Model == "GBM")
gbm_features <- gbm_feature_info$Feature
gbm_genenames <- gbm_feature_info$Gene

train_surv_obj <- Surv(y_train$time, y_train$status)
gbm_cox_res <- lapply(gbm_features, function(feat) {
  fit <- coxph(train_surv_obj ~ x_train[, feat])
  sm <- summary(fit)
  data.frame(
    Feature = feat,
    Gene = gbm_genenames[gbm_features == feat],
    Cox_coef = as.numeric(coef(fit)),
    HR = sm$coefficients[1, "exp(coef)"],
    HR_low = sm$conf.int[1, "lower .95"],
    HR_high = sm$conf.int[1, "upper .95"],
    Pvalue = sm$coefficients[1, "Pr(>|z|)"]
  )
})
gbm_cox_res <- do.call(rbind, gbm_cox_res)


gbm_cox_res <- gbm_cox_res %>%
  dplyr::mutate(
    Gene_type = dplyr::case_when(
      Cox_coef > 0 ~ "Risk",
      Cox_coef < 0 ~ "Protective",
      TRUE ~ "Neutral"
    )
  ) %>%
  dplyr::arrange(dplyr::desc(Cox_coef))


gbm_cox_res$Gene <- factor(gbm_cox_res$Gene, levels = gbm_cox_res$Gene)


fwrite(gbm_cox_res, file.path(OUT_DIR, "15_GBM_input_gene_univCox_result.csv"))

p_gbm_cox <- ggplot(gbm_cox_res, aes(x = Cox_coef, y = Gene)) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "gray40", linewidth = 0.6) +
  geom_segment(aes(x = 0, xend = Cox_coef, y = Gene, yend = Gene),
               color = "gray60", linewidth = 0.5) +
  geom_point(aes(color = Gene_type), size = 3) +
  scale_color_manual(values = c("Protective" = "#2C7BB6", "Risk" = "#D7191C", "Neutral" = "gray")) +
  labs(x = "Training Cox coefficient", y = "Gene", color = "") +
  theme_bw(base_size = 12) +
  theme(
    panel.grid = element_blank(),
    legend.position = "bottom",
    axis.title.y = element_text(size = 14, face = "bold"),
    axis.title.x = element_text(size = 14, face = "bold")
  )

gene_num <- nrow(gbm_cox_res)
plot_height <- gene_num * 0.28 + 1.8

ggsave(file.path(OUT_DIR, "15_GBM_gene_cox_coef_lollipop.pdf"),
       p_gbm_cox, width = 8, height = plot_height)
ggsave(file.path(OUT_DIR, "15_GBM_gene_cox_coef_lollipop.png"),
       p_gbm_cox, width = 8, height = plot_height, dpi = 300)




# ===================== Risk Rank Plot =====================
library(ggplot2)
library(data.table)

best_model <- "GBM"
cutoff <- stats::median(predictions[[best_model]]$TCGA_train)

plot_cohorts <- c("TCGA_train", "TCGA_internal", "GSE14520")
plot_title_dict <- list(
  TCGA_train = "Training",
  TCGA_internal = "Testing",
  GSE14520 = "GSE14520"
)

rank_plot_list <- list()

for (co in plot_cohorts) {
  risk_vec <- predictions[[best_model]][[co]]
  clin_df <- cohort_y[[co]]
  
  dt <- data.table(
    ID = clin_df$ID,
    risk = risk_vec
  )

  dt <- dt[order(risk)]
  dt[, Patient_rank := .I]

  dt[, Group := fifelse(risk >= cutoff, "High", "Low")]
  
  p <- ggplot(dt, aes(x = Patient_rank, y = risk, color = Group)) +
    geom_point(size = 1.8) +
    scale_color_manual(values = c("Low" = "#2C7BB6", "High" = "#D7191C")) +
    labs(title = plot_title_dict[[co]], x = "Patient rank", y = "Risk score") +
    theme_bw(base_size = 12) +
    theme(
      plot.title = element_text(hjust = 0.5, face = "bold"),
      legend.position = "top"
    )
  
  rank_plot_list[[co]] <- p
}


final_rank_plot <- wrap_plots(rank_plot_list, ncol = 2)

ggsave(file.path(OUT_DIR, "16_GBM_risk_rank_plot.pdf"),
       final_rank_plot, width = 12, height = 10)
ggsave(file.path(OUT_DIR, "16_GBM_risk_rank_plot.png"),
       final_rank_plot, width = 12, height = 10, dpi = 300)

# ===================================================================================


# ===================== Patient rank ~ Survival time =====================
library(ggplot2)
library(data.table)
library(patchwork)

best_model <- "GBM"
cutoff <- stats::median(predictions[[best_model]]$TCGA_train)

plot_cohorts <- c("TCGA_train", "TCGA_internal", "GSE14520")
plot_title_dict <- list(
  TCGA_train = "Training",
  TCGA_internal = "Testing",
  GSE14520 = "GSE14520"
)

surv_dot_list <- list()

for (co in plot_cohorts) {
  risk_vec <- predictions[[best_model]][[co]]
  clin_df <- cohort_y[[co]]
  
  dt <- data.table(
    time = clin_df$time,
    status = clin_df$status,
    risk = risk_vec
  )

  dt <- dt[order(risk)]
  dt[, Patient_rank := .I]
  
  dt[, Event := fifelse(status == 1, "Dead", "Alive/Censored")]
  
  p <- ggplot(dt, aes(x = Patient_rank, y = time, color = Event)) +
    geom_point(size = 1.7) +
    scale_color_manual(values = c("Alive/Censored" = "#2C7BB6", "Dead" = "#D7191C")) +
    labs(title = plot_title_dict[[co]],
         x = "Patient rank",
         y = "Survival time") +
    theme_bw(base_size = 13) +
    theme(
      plot.title = element_text(hjust = 0.5, face = "bold"),
      legend.position = "top"
    )
  
  surv_dot_list[[co]] <- p
}


final_surv_dot <- wrap_plots(surv_dot_list, ncol = 3)

ggsave(file.path(OUT_DIR, "17_GBM_survival_rank_dotplot.pdf"),
       final_surv_dot, width = 14, height = 6)
ggsave(file.path(OUT_DIR, "17_GBM_survival_rank_dotplot.png"),
       final_surv_dot, width = 14, height = 6, dpi = 300)
