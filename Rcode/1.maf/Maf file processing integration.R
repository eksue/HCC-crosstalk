# 加载所需包
library(maftools)
library(data.table)
library(dplyr)
library(ggplot2)
library(stringr)  

setwd("D:/TCGA_20220305/TCGA/TCGA_mutation")

# ====================== 2. load MAF ======================
maf_files <- list.files(
  pattern = "*.maf", 
  recursive = TRUE, 
  full.names = TRUE
)



all_maf_list <- lapply(maf_files, function(file) {
maf_data <- fread(file, stringsAsFactors = FALSE)
  

  cancer_type <- str_extract(file, "TCGA_(\\w+)_maf")
  cancer_type <- str_remove(cancer_type, "TCGA_|_maf")
  

  maf_data$cancer_type <- cancer_type
  
  return(maf_data)
})


combined_maf <- rbindlist(all_maf_list, fill = TRUE)


# ====================== 4. maftools read MAF ======================
maf <- read.maf(maf = combined_maf, verbose = TRUE)


# ===========================================
pdf("TCGA_multi_cancer_mutation_waterfall.pdf", width = 18, height = 12)
oncoplot(
  maf = maf,
  top = 20,                     
  showTumorSampleBarcodes = FALSE, 
  annotation = "cancer_type",   
  drawRowBar = TRUE,           
  drawColBar = TRUE             
)
dev.off()

# ====================== 6. save maf ======================
fwrite(combined_maf, "TCGA_combined_maf.csv", sep = ",", row.names = FALSE)
fwrite(combined_maf, "TCGA_ALL_CANCERS.maf", sep = "\t")