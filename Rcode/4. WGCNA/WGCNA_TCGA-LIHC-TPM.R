setwd("D:/R_Project/WGCNA/TCGA/")


library(WGCNA)
library(limma)
library(org.Hs.eg.db)
options(stringsAsFactors = FALSE)
enableWGCNAThreads(nThreads = 8)

expr <- read.table("TCGA-LIHC.star_tpm.tsv", 
                   header=T, sep="\t", check.names=F, row.names=1)

ensembl_ids <- sub("\\..*$", "", rownames(expr))
gene_symbols <- mapIds(
  org.Hs.eg.db,
  keys = ensembl_ids,
  column = "SYMBOL",
  keytype = "ENSEMBL",
  multiVals = "first"
)
keep <- !is.na(gene_symbols)
expr <- expr[keep, ]
gene_symbols <- gene_symbols[keep]
duplicated_genes <- duplicated(gene_symbols)
expr <- expr[!duplicated_genes, ]
gene_symbols <- gene_symbols[!duplicated_genes]
rownames(expr) <- gene_symbols


surv <- read.table("TCGA-LIHC.survival.tsv", 
                   header=T, sep="\t", check.names=F, row.names=1,
                   quote="", fill=TRUE)

clinical <- read.table("TCGA-LIHC.clinical.tsv", 
                       header=T, sep="\t", check.names=F, row.names=1,
                       quote="", fill=TRUE)

colnames(expr) <- substr(colnames(expr), 1, 16)
rownames(surv) <- substr(rownames(surv), 1, 16)
common_samples <- intersect(rownames(surv), colnames(expr))
expr <- expr[, common_samples]
surv <- surv[common_samples, ]

expr <- expr[rowMeans(expr, na.rm=T) > 0.5, ]
datExpr0 <- t(expr)

gsg <- goodSamplesGenes(datExpr0, verbose=0)
datExpr0 <- datExpr0[gsg$goodSamples, gsg$goodGenes]

sampleTree <- hclust(dist(datExpr0), method="average")
pdf("1_sample_cluster.pdf", 12,9)
plot(sampleTree, main="Sample clustering", labels=FALSE)
abline(h=100, col="red")
dev.off()

clust <- cutreeStatic(sampleTree, cutHeight=100, minSize=10)
keepSamples <- clust==1
datExpr0 <- datExpr0[keepSamples, ]


powers <- 1:20
sft <- pickSoftThreshold(datExpr0, powerVector=powers, verbose=3)
pdf("2_softThreshold.pdf",9,5)
par(mfrow=c(1,2))
plot(sft$fitIndices[,1], -sign(sft$fitIndices[,3])*sft$fitIndices[,2])
abline(h=0.8, col="red")
plot(sft$fitIndices[,1], sft$fitIndices[,5])
dev.off()

softPower <- sft$powerEstimate
if(is.na(softPower)) softPower=12

adj <- adjacency(datExpr0, power=softPower)
TOM <- TOMsimilarity(adj, verbose=0)
dissTOM <- 1-TOM


geneTree <- hclust(as.dist(dissTOM), method="average")

dynamicMods <- cutreeDynamic(
  dendro = geneTree, 
  distM = dissTOM,
  deepSplit = 2, 
  pamRespectsDendro = FALSE,
  minClusterSize = 200
)
dynamicColors <- labels2colors(dynamicMods)

pdf(file="3_gene_clustering_clean.pdf", width=12, height=9)
plot(geneTree, 
     xlab="", ylab="", sub="",
     main = "Gene clustering on TOM-based dissimilarity",
     labels = FALSE, hang = 0.04, axes = TRUE)
dev.off()

pdf(file="4_Dynamic_Tree_clean.pdf", width=8, height=6)
plotDendroAndColors(
  geneTree, 
  dynamicColors, 
  "Dynamic Tree Cut",
  dendroLabels = FALSE, 
  hang = 0.03,
  addGuide = TRUE, 
  guideHang = 0.05,
  main = "Gene dendrogram and module colors"
)
dev.off()


dynamicColors <- dynamicColors[1:ncol(datExpr0)]

MEList <- moduleEigengenes(datExpr0, colors = dynamicColors)
MEs <- MEList$eigengenes
MEDiss <- 1 - cor(MEs)
METree <- hclust(as.dist(MEDiss), method = "average")

pdf(file="5_Clustering_module.pdf", width=7, height=7)
plot(METree, main = "Clustering of module eigengenes", xlab = "", sub = "")
MEDissThres <- 0.3
abline(h = MEDissThres, col = "red")
dev.off()

merge <- mergeCloseModules(datExpr0, dynamicColors, cutHeight = MEDissThres, verbose = 3)
mergedColors <- merge$colors
mergedMEs <- merge$newMEs 
moduleColors <- mergedColors
MEs <- mergedMEs 

pdf(file="6_merged_dynamic.pdf", width=8, height=6)
plotDendroAndColors(geneTree, mergedColors, "Dynamic Tree Cut",
                    dendroLabels = FALSE, hang = 0.03,
                    addGuide = TRUE, guideHang = 0.05,
                    main = "Gene dendrogram and module colors")
dev.off()

sample_id <- rownames(datExpr0)
tissue <- substr(sample_id,14,15)

datTraits <- data.frame(
  Normal = as.numeric(tissue=="11"),
  Tumor  = as.numeric(tissue=="01")
)
rownames(datTraits) <- sample_id

moduleTraitCor <- cor(MEs, datTraits, use="p")
moduleTraitP <- corPvalueStudent(moduleTraitCor, nrow(datExpr0))

pdf(file = "7_Module_Trait_Tumor.pdf", width = 8, height = 8)
par(mar = c(6, 10, 3, 2))  

textMatrix <- matrix(
  paste(
    signif(moduleTraitCor, 2), "\n(",
    signif(moduleTraitP, 1), ")",
    sep = ""
  ),
  nrow = nrow(moduleTraitCor),
  ncol = ncol(moduleTraitCor)
)

moduleColorsForPlot <- substring(rownames(moduleTraitCor), 3)

labeledHeatmap(
  Matrix = moduleTraitCor,
  xLabels = colnames(datTraits),
  yLabels = rownames(moduleTraitCor),
  ySymbols = moduleColorsForPlot,
  colorLabels = FALSE,
  colors = blueWhiteRed(50),
  textMatrix = textMatrix,
  setStdMargins = FALSE,
  cex.text = 0.8,
  cex.lab.x = 1.2,
  zlim = c(-1, 1),
  main = "Module-Normal/Tumor Relationships"
)
dev.off()

probes <- colnames(datExpr0)
geneInfo <- data.frame(gene=probes, module=moduleColors)
write.table(geneInfo, "module_all.txt", sep="\t", row.names=F, quote=F)
for (mod in 1:nrow(table(moduleColors))) {
  moduleName = names(table(moduleColors))[mod]
  modGenes = probes[moduleColors == moduleName]
  write.table(modGenes, file = paste0("module_", moduleName,".txt"),
              sep="\t", row.names=F, col.names=F, quote=F)
}

module = "salmon"     
Selectedclinical = "Tumor"
nSamples = nrow(datExpr0)  

Selectedclinical_df = as.matrix(datTraits[[Selectedclinical]])

modNames = substring(colnames(MEs), 3)
datExpr1 = as.matrix(datExpr0)
MEs = as.matrix(MEs)

geneModuleMembership = cor(datExpr1, MEs, use = "p")
MMPvalue = corPvalueStudent(geneModuleMembership, nSamples)
geneTraitSignificance = cor(datExpr1, Selectedclinical_df, use = "p")
GSPvalue = corPvalueStudent(geneTraitSignificance, nSamples)

column = match(module, modNames)
moduleGenes = moduleColors == module


x = abs(geneModuleMembership[moduleGenes, column])
y = abs(geneTraitSignificance[moduleGenes, 1])

cor_result = cor.test(x, y)
r = round(cor_result$estimate, 2)
p = cor_result$p.value

if(p < 1e-200){
  p_text = "p < 1e-200"
} else {
  p_text = paste("p =", signif(p, 2))
}
label_text = paste0("correlation = ", r, ", ", p_text)

lm_fit <- lm(y ~ x)

outPdf = paste0(Selectedclinical, "_", module, ".pdf")
pdf(file=outPdf, width=7, height=7)

plot(
  x, y,
  pch = 19, col = module,
  xlab = paste("Module Membership in", module, "module"),
  ylab = paste("Gene significance for", Selectedclinical),
  main = "Module membership vs gene significance",
  cex.main = 1.2, cex.lab = 1.2, cex.axis = 1.2
)


abline(lm_fit, col="red", lty=2, lwd=2)

text(
  x = min(x) + 0.05*diff(range(x)),
  y = max(y) - 0.05*diff(range(y)),
  labels = label_text,
  cex = 1.3, adj = c(0,1)
)

dev.off()
