setwd("C:/Users/LOGIN/Desktop/shujulaiyuan/GEO/GEOVenn")

library(readr)
library(dplyr)
library(VennDiagram)

if (!dir.exists("TCGA-GEO")) {
  dir.create("TCGA-GEO", recursive = TRUE)
}
out_dir <- "TCGA-GEO"


read_degs <- function(file_name) {

  if (grepl("\\.txt$", file_name, ignore.case = TRUE)) {
  
    genes <- readLines(file_name)
    genes <- trimws(genes)  
  } else if (grepl("\\.csv$", file_name, ignore.case = TRUE)) {
    #
    df <- read_csv(file_name, show_col_types = FALSE)
    if ("Symbol" %in% colnames(df)) {
      genes <- df$Symbol
    } else if ("Gene_Symbol" %in% colnames(df)) {
      genes <- df$Gene_Symbol
    } else {
      stop(paste("!"))
    }
  } else {
    stop(paste("!"))
  }
  

  genes <- unique(genes)
  genes <- genes[!is.na(genes) & genes != ""]
  return(genes)
}

# ====================== load file======================
gse14520 <- read_degs("GSE14520_DEG_significant_AveExpr5.csv")
gse36376 <- read_degs("GSE36376_DEG_significant_AveExpr5.csv")
gse64041 <- read_degs("GSE64041_DEG_significant_AveExpr5.csv")
wcgna    <- read_degs("WGCNA基因.txt")  

# ====================== ======================
degs_list <- list(
  "GSE14520"   = gse14520,
  "GSE36376"   = gse36376,
  "GSE64041"   = gse64041,
  "WGCNA"      = wcgna
)

# ====================== Venn ======================
venn_plot <- venn.diagram(
  x = degs_list,
  filename = file.path(out_dir, "wcgna4sets_Venn.png"),
  fill = c("#FFB6C1", "#87CEFA", "#FFD700", "#DDA0DD"),
  alpha = 0.6,
  col = "black",
  cex = 1.3,
  cat.cex = 1.1,
  cat.col = "black"
)

# ======================common gene ======================
common_genes <- Reduce(intersect, degs_list)


# ====================== save ======================
write_csv(
  data.frame(Gene_Symbol = common_genes),
  file.path(out_dir, "wcgna4sets_common_genes.csv")
)