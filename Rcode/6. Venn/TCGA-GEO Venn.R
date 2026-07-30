
setwd("C:/Users/LOGIN/Desktop/shujulaiyuan/GEO/GEOVenn")

library(ggvenn)
library(dplyr)
library(readr)
library(ggplot2)
library(VennDiagram)

# ====================== TCGA-GEO ======================
if (!dir.exists("TCGA-GEO")) {
  dir.create("TCGA-GEO", recursive = TRUE)
}
out_dir <- "TCGA-GEO"  


read_degs <- function(file_path) {
  deg_data <- read_csv(file_path, show_col_types = FALSE)
  if ("Symbol" %in% colnames(deg_data)) {
    gene_col <- "Symbol"
  } else if ("Gene_Symbol" %in% colnames(deg_data)) {
    gene_col <- "Gene_Symbol"
  } else {
    stop(paste("!"))
  }
  gene_list <- deg_data %>% 
    pull(!!sym(gene_col)) %>% 
    unique()
  gene_list <- gene_list[!is.na(gene_list) & gene_list != ""]
  return(gene_list)
}


geo_files <- list(
  "GSE14520"  = "GSE14520_DEG_significant_AveExpr5.csv",
  "GSE36376"  = "GSE36376_DEG_significant_AveExpr5.csv",
  "GSE64041"  = "GSE64041_DEG_significant_AveExpr5.csv"
)


tcga_genes <- read_degs("TCGA-LIHC_FPKM_significant_DEG_AveExpr2.csv")
cat("TCGA-LIHC有效基因数量：", length(tcga_genes), "\n")


geo_colors <- list(
  "GSE14520" = "#FF6B6B",
  "GSE36376" = "#4ECDC4",
  "GSE64041" = "#98FB98"
)
tcga_color <- "#45B7D1"

for (geo_name in names(geo_files)) {
  geo_genes <- read_degs(geo_files[[geo_name]])
  cat(geo_name, "gene：", length(geo_genes), "\n")
  
  venn_list <- setNames(
    list(geo_genes, tcga_genes),
    c(geo_name, "TCGA-LIHC")
  )
  
  filename <- file.path(out_dir, paste0(geo_name, "_vs_TCGA_Venn.png"))
  
  venn.diagram(
    x = venn_list,
    filename = filename,
    fill = c(geo_colors[[geo_name]], tcga_color),
    alpha = 0.6,
    col = "black",
    cex = 1.2,
    cat.cex = 1.1,
    scaled = FALSE,
    height = 700,
    width = 700,
    resolution = 300,
    cat.pos = c(-20, 200),
    cat.dist = 0.1
  )
  

  common_genes <- intersect(geo_genes, tcga_genes)
  common_file <- file.path(out_dir, paste0(geo_name, "_vs_TCGA_common_genes.csv"))
  write_csv(tibble(Gene_Symbol = common_genes), common_file)
  
  cat(geo_name, "common gene：", length(common_genes), "\n")
}
