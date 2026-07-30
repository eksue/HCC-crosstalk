#===============================================================================
library(maftools)
library(data.table)
library(dplyr)
library(survival)
library(survminer)
library(ggplot2)

setwd("C:/Users/LOGIN/Desktop/shujulaiyuan/TCGA/TCGA_LIHC_maf/23gene")
# 安装并加载包

#=====================================================================
#1.data
#=====================================================================
maf <- read.maf(maf = "C:/Users/LOGIN/Desktop/shujulaiyuan/TCGA/TCGA_LIHC_maf/maf/TCGA-LIHC_merged_final.maf", verbose = TRUE)
clin <- fread("C:/Users/LOGIN/Desktop/shujulaiyuan/TCGA/TCGA_LIHC_maf/maf/TCGA-LIHC.clinical.tsv", data.table = TRUE)

clin_clean <- clin[, .(
  Tumor_Sample_Barcode = substr(sample, 1, 12),
  OS.time = fcase(
    vital_status.demographic == "Dead", as.numeric(days_to_death.demographic),
    vital_status.demographic == "Alive", as.numeric(days_to_last_follow_up.diagnoses)
  ),
  OS = fifelse(vital_status.demographic == "Dead", 1, 0)
)][!is.na(OS.time) & !is.na(OS)]

maf <- read.maf(
  maf = maf@data,
  clinicalData = clin_clean,
  isTCGA = TRUE,
  verbose = TRUE
)

#=====================================================================
#2.load file
#=====================================================================
gene_list <- fread("23gene.txt", header = F)
custom_genes <- as.character(gene_list$V1)
custom_genes <- unique(custom_genes)  


print(custom_genes)

#=====================================================================
# 2. oncoplot
#=====================================================================
pdf("Custom_23_Genes_Oncoplot.pdf",
    width = 20,
    height = 14,
    paper = "special",
    useDingbats = FALSE)

oncoplot(
  maf = maf,
  genes = custom_genes,          
  showTumorSampleBarcodes = F,
  fontSize = 1.1,
  gene_mar = 10,                 
  borderCol = "white",
  sortByMutation = TRUE          
)
dev.off()

#=====================================================================
# 3. mutation
#=====================================================================
gene_stats <- getGeneSummary(maf) %>%
  filter(Hugo_Symbol %in% custom_genes)

fwrite(gene_stats, "Custom_23_Genes_Mutation_Summary.csv", row.names = F)

#=====================================================================
# 4. lollipop
#=====================================================================
for(g in custom_genes){
  try({
    pdf(paste0("Lollipop_", g, ".pdf"), width = 12, height = 6)
    lollipopPlot(maf = maf, gene = g, showMutationRate = TRUE)
    dev.off()
  })
}

#=====================================================================
# 5. interaction
#=====================================================================
pdf("Custom_Genes_Somatic_Interaction.pdf", width = 12, height = 10)
somaticInteractions(maf = maf, genes = custom_genes)
dev.off()

#=====================================================================
# 6. survival
#=====================================================================
mut_samples <- unique(maf@data$Tumor_Sample_Barcode[maf@data$Hugo_Symbol %in% custom_genes])

surv_data <- maf@clinical.data %>%
  mutate(Group = ifelse(Tumor_Sample_Barcode %in% mut_samples, "Mutant", "WT"))

pdf("Custom_Genes_Survival.pdf", width = 7, height = 6)
ggsurvplot(
  fit = survfit(Surv(OS.time, OS) ~ Group, data = surv_data),
  data = surv_data,
  pval = TRUE,
  conf.int = TRUE,

  palette = c("#377EB8", "#E41A1C"),
  risk.table = TRUE,
  xlab = "Days",
  ylab = "Overall Survival",
  ggtheme = theme_minimal()
)
dev.off()

#=====================================================================
pdf("Maf_Summary.pdf", width = 12, height = 8)
plotmafSummary(maf, rmOutlier = TRUE, dashboard = TRUE)
dev.off()

pdf("TiTv.pdf", width = 10, height = 6)
titv(maf, plot = TRUE)
dev.off()