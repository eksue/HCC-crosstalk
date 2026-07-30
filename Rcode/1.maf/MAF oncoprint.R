#===============================================================================
library(maftools)
library(data.table)
library(dplyr)
library(survival)
library(survminer)
library(ggplot2)
setwd("C:/Users/LOGIN/Desktop/shujulaiyuan/TCGA/TCGA_LIHC_maf/maf")
#=====================================================================
# 1.load data
#=====================================================================
maf <- read.maf(maf = "TCGA-LIHC_merged_final.maf", verbose = TRUE)

clin <- fread("TCGA-LIHC.clinical.tsv", data.table = TRUE)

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
# 运行通路注释，统计各通路突变频率
pws = pathways(maf = maf, plotType = 'treemap')
# 绘制通路富集柱状图（论文图1：通路突变频率）
pdf("Oncogenic_Pathways_Barplot.pdf", width = 12, height = 6)
plotPathways(
  maf = maf,
  pathlist = pws
)
dev.off()

#=====================================================================
# 1. Wnt
pdf("Wnt_Pathway.pdf", 14,8)
plotPathways(maf = maf, pathnames = "Wnt")
dev.off()

?PlotOncogenicPathways
# 2. PI3K
pdf("PI3K_Pathway_Mutation_Plot.pdf", width = 14, height = 8)
plotPathways(
  maf = maf,
  pathnames = "PI3K",
  fontSize = 0.7,
  showTumorSampleBarcodes = FALSE
)
dev.off()

# 3. RAF/MEK/ERK
pdf("RAF_MEK_ERK_Pathway_Mutation_Plot.pdf", width = 14, height = 8)
plotPathways(
  maf = maf,
  pathnames = "RAF-MEK-ERK",
  fontSize = 0.7,
  showTumorSampleBarcodes = FALSE
)
dev.off()


wnt_genes <- pathway_res[Pathway == "Wnt", Gene]
pi3k_genes <- pathway_res[Pathway == "PI3K", Gene]
raf_genes <- pathway_res[Pathway == "RAF-MEK-ERK", Gene]


run_pathway_survival <- function(maf, pathway_name, pathway_genes) {

  mut_samples <- unique(maf@data$Tumor_Sample_Barcode[maf@data$Hugo_Symbol %in% pathway_genes])
  

  surv_data <- maf@clinical.data %>%
    mutate(
      Group = ifelse(Tumor_Sample_Barcode %in% mut_samples, paste0(pathway_name, "_Mutant"), paste0(pathway_name, "_WT"))
    )
  print(table(surv_data$Group))
  cat("=======================\n")
  
  # survival
  ggsurvplot(
    fit = survfit(Surv(OS.time, OS) ~ Group, data = surv_data),
    data = surv_data,
    pval = TRUE,
    conf.int = TRUE,
    legend = "bottom",
    palette = c("#4DBBD5FF", "#E64B35FF"),
    legend.labs = c(paste0(pathway_name, "_WT"), paste0(pathway_name, "_Mutant")),
    risk.table = TRUE,
    risk.table.height = 0.25,
    xlab = "Time (days)",
    ylab = "Overall Survival Probability",
    title = paste0(pathway_name, " Pathway Mutation vs Survival in LIHC")
  )
}


pdf("Wnt_Pathway_Survival_Curve.pdf", width = 6, height = 5)
run_pathway_survival(maf, "Wnt", wnt_genes)
dev.off()

pdf("PI3K_Pathway_Survival_Curve.pdf", width = 6, height = 5)
run_pathway_survival(maf, "PI3K", pi3k_genes)
dev.off()

pdf("RAF_MEK_ERK_Pathway_Survival_Curve.pdf", width = 6, height = 5)
run_pathway_survival(maf, "RAF-MEK-ERK", raf_genes)
dev.off()


#=====================================================================
pdf("APOB_Survival_Curve.pdf", width = 6, height = 5)
mafSurvival(
  maf = maf,
  genes = "APOB",
  time = "OS.time",
  Status = "OS",
  isTCGA = TRUE
)
dev.off()


prog_geneset = survGroup(maf = maf, 
                         top = 20,  # 应用突变频率前20的基因集作为母集
                         geneSetSize = 2, # 每2个基因作为signature计算的依据
                         time = "OS.time", 
                         Status = "OS", 
                         verbose = FALSE)
prog_geneset
pdf("TP53_ARID1A_Survival_Curve.pdf", width = 6, height = 5)
mafSurvGroup(maf = maf, 
             geneSet = c("TP53", "ARID1A"), 
             time = "OS.time", 
             Status = "OS")
dev.off()


pdf("01_mafSummary.pdf", width = 12, height = 8)
plotmafSummary(maf, rmOutlier = TRUE, addStat = "median", dashboard = TRUE)
dev.off()


pdf("02_oncoplot_top30.pdf", width = 14, height = 10)
oncoplot(maf, top = 30, showTumorSampleBarcodes = FALSE)
dev.off()


pdf("03_titv.pdf", width = 10, height = 6)
titv(maf, plot = TRUE)
dev.off()


pdf("04_TP53_lollipop.pdf", width = 12, height = 6)
lollipopPlot(maf, gene = "TP53", showMutationRate = TRUE)
dev.off()


pdf("05_gene_interaction.pdf", width = 10, height = 10)
somaticInteractions(maf, top = 30)
dev.off()


pdf("06_TMB.pdf", width = 12, height = 6)
tmb(maf, logScale = FALSE)
dev.off()


fwrite(getGeneSummary(maf), "gene_summary.csv", sep = ",", row.names = FALSE)
fwrite(getSampleSummary(maf), "sample_summary.csv", sep = ",", row.names = FALSE)