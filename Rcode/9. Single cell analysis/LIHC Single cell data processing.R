rm(list = ls())
gc()

# install.packages(c("Seurat","dplyr","ggplot2","patchwork","harmony"))
# BiocManager::install(c("SingleR","celldex"))
library(Seurat)
library(dplyr)
library(ggplot2)
library(patchwork)
library(SingleR)
library(celldex)
library(harmony)
set.seed(123)


root_dir <- "E:/SingleCellanalysis"
setwd(root_dir)

#GSE125449
read_10x <- function(barcodes, genes, matrix, sample_name){
  counts <- ReadMtx(mtx = matrix,
                    cells = barcodes,
                    features = genes)
  obj <- CreateSeuratObject(counts = counts,
                            project = sample_name,
                            min.cells = 3, min.features = 200)
  return(obj)
}

# Set1
set1 <- read_10x(
  barcodes = "GSE125449/GSE125449_Set1_barcodes.tsv",
  genes = "GSE125449/GSE125449_Set1_genes.tsv",
  matrix = "GSE125449/GSE125449_Set1_matrix.mtx",
  sample_name = "GSE125449_Set1"
)

# Set2
set2 <- read_10x(
  barcodes = "GSE125449/GSE125449_Set2_barcodes.tsv",
  genes = "GSE125449/GSE125449_Set2_genes.tsv",
  matrix = "GSE125449/GSE125449_Set2_matrix.mtx",
  sample_name = "GSE125449_Set2"
)

obj1 <- merge(set1, y = set2, add.cell.ids = c("Set1", "Set2"), project = "GSE125449")
obj1$dataset <- "GSE125449"

# ==============================================
# GSE149614
# ==============================================
count_path <- "GSE149614/GSE149614_HCC.scRNAseq.S71915.count.txt"
meta_path  <- "GSE149614/GSE149614_HCC.metadata.updated.txt"

count <- read.table(count_path, header=T, row.names=1, sep="\t", check.names=F)
meta  <- read.table(meta_path,  header=T, row.names=1, sep="\t")

obj2 <- CreateSeuratObject(counts = count,
                           meta.data = meta,
                           project = "GSE149614",
                           min.cells=3, min.features=200)
obj2$dataset <- "GSE149614"

# ==============================================
# 5. GSE151530
# ==============================================
obj3 <- read_10x(
  barcodes = "GSE151530/GSE151530_barcodes.tsv",
  genes = "GSE151530/GSE151530_genes.tsv",
  matrix = "GSE151530/GSE151530_matrix.mtx",
  sample_name = "GSE151530"
)
obj3$dataset <- "GSE151530"

# ==============================================
# 6.
# ==============================================
process_qc <- function(obj){
 
  obj[["percent.mt"]] <- PercentageFeatureSet(obj, pattern = "^MT-")
  
  obj <- subset(obj, subset = nFeature_RNA > 200 & nFeature_RNA < 5000 & percent.mt < 10)
  
  obj <- NormalizeData(obj) %>% FindVariableFeatures(nfeatures=2000)
  return(obj)
}

obj1 <- process_qc(obj1)
obj2 <- process_qc(obj2)
obj3 <- process_qc(obj3)

# ==============================================
# 7. Harmony
# ==============================================

combined <- merge(obj1, y = c(obj2, obj3), project = "HCC_3_GEO")


combined <- NormalizeData(combined)
combined <- FindVariableFeatures(combined, nfeatures = 2000)
combined <- ScaleData(combined, features = VariableFeatures(combined))

PCA
combined <- RunPCA(combined, npcs = 50, verbose = FALSE)

# Harmony
combined <- RunHarmony(
  object = combined,
  group.by.vars = "dataset",
  reduction.use = "pca",
  dims.use = 1:30,
)

# ==============================================
# 8. Harmony）
# ==============================================
combined <- FindNeighbors(
  combined,
  reduction = "harmony",
  dims = 1:30
)
combined <- FindClusters(combined, resolution = 0.5)
combined <- RunUMAP(
  combined,
  reduction = "harmony",
  dims = 1:30,
  verbose = FALSE
)

# ==========================================
saveRDS(combined, "HCC_3_datasets_final.rds")







combined <- readRDS("HCC_3_datasets_final.rds")
# ==============================================
# SingleR+Marker
# ==============================================
library(Seurat)
library(tidyverse)
library(SingleR)
library(celldex)

DefaultAssay(combined) <- "RNA"
combined <- JoinLayers(combined)

hpca.se <- HumanPrimaryCellAtlasData()

expr.mat <- LayerData(combined, assay = "RNA")

pred <- SingleR(test = expr.mat, ref = hpca.se, labels = hpca.se$label.main)
combined$SingleR_annot <- pred$labels

markers_manual <- c(
  "EPCAM", "KRT19", "PROM1","CD24",             
  "PECAM1", "VWF","PTH1R","PTPRB","STAB2",      
  "COL1A1","FGF7",                             
  "CD3D", "CD3E", "CD8A","PTPRC","CD4","CD2",  
  "NKG7", "GNLY", "FGFBP2",                      
  "CD79A", "MS4A1", "IGHM",                   
  "CD68", "CD163", "LYZ", "CD14","MARCO",      
  "FOXP3","IL10","NOS2","PTPRC","NCAM1","TOP2A",
  "APOC3","APOC1","FBP1","PROM1","ALDH1A1","ASGR1","CYP2C19","CYP3A4",   
  "GFAP" ,"ACTA2","COL1A1","DCN" ,  
  "KRT7","CFTR" 
)

VlnPlot(combined, features = markers_manual, stack = TRUE, flip = TRUE, group.by = "seurat_clusters") + NoLegend()
ggsave("Marker_Violin_Annot.pdf", width = 16, height = 10)


combined@meta.data[["seurat_clusters"]]

# 0~42 
combined$cell_type_final <- factor(
  combined$seurat_clusters,
  levels = 0:42,
  labels = c(
    "CD8+T Cells",                 #0  CD3/CD8/NKG7/GNLY+
    "T Cells",                    #1  CD3/CD4+
    "CD8+T Cells",                #2  CD8+
    "Endothelial Cells",          #3  PECAM1/VWF
    "Macrophages (TAM)",          #4  CD68/CD163+TAM
    "Macrophages (TAM)",          #5 CD68/CD163+TAM
    "HSCs",                       #6  COL1A1/DCN/FGF7+
    "B Cells",                    #7  CD79A  
    "Hepatocytes",                #8  APOC3/FABP1+
    "T Cells",                    #9 CD3D/CD4+ 
    "Hepatocytes",                #10 
    "Epithelial Cells",           #11 
    "Tumor Epithelial Cells",     #12  EPCAM/KRT19/PROM1+
    "Macrophages (TAM)",         #13 TAM
    "Epithelial Cells",          #14  
    "Macrophages (TAM)",          #15  CD68/CD163+TAM
    "B Cells",                    #16 B
    "Hepatocytes",                #17 APOC3/APOC1
    "Tumor Epithelial Cells",     #18 EPCAM/KRT19+
    "Epithelial Cells",           #19 CD24
    "CD8+T Cells",               #20 CD3/CD8+
    "Macrophages (TAM)",          #21 LYZ
    "NK Cells",                   #22 NKG7/GNLY/FGFBP2+NK
    "Hepatocytes",                #23 APOC3/APOC1/CYP3A4
    "Macrophages (TAM)",          #24 CD68/CD163+TAM
    "Tumor Epithelial Cells",     #25 EPCAM/KRT19+
    "Macrophages (TAM)",          #26 CD163
    "NK Cells",                   #27 NKG7/GNLY+NK
    "NK Cells",                   #28 NKG7/GNLY+NK
    "Hepatocytes",                #29 CYP3A4
    "NK Cells",                   #30 CD68/CD163+TAM
    "Macrophages (TAM)",          #31 CD163
    "CD8+T Cells",               #32 CD3/CD8+
    "Macrophages (TAM)",          #33 CD68/CD163+TAM
    "HSCs",                       #34 DCN+
    "Macrophages (TAM)",          #35 CD68/CD163+TAM
    "Macrophages (TAM)",          #36 CD4/CD68
    "B Cells",                    #37 CD79A
    "B Cells",                    #38 CD79A
    "B Cells",                    #39 CD79A胞
    "CD4+T Cells",               #40 CD4/CD3D/CD3E
    "Hepatocytes",                #41 APOC
    "HSCs"                        #42 HSCs
  )
)

# 4.
biocols <- scales::hue_pal()(length(unique(combined$cell_type_final)))
p_cluster <- DimPlot(combined, label = TRUE, group.by = "seurat_clusters", raster = FALSE) + ggtitle("Clusters")
p_final <- DimPlot(combined, label = TRUE, repel = TRUE, group.by = "cell_type_final", cols = biocols, raster = FALSE) + ggtitle("Final Annotation (SingleR+Marker+Manual)")
ggsave("Final_Annotation.pdf", plot = p_cluster + p_final, width = 18, height = 8, dpi = 300)
saveRDS(combined, "HCC_final_annotated.rds")

markers <- FindAllMarkers(combined, only.pos = TRUE, min.pct = 0.25, logfc.threshold = 0.25)

colnames(markers)
head(markers)
saveRDS(markers, "HCC_final_marker.rds")

top5_markers <- markers %>% 
  group_by(cluster) %>% 
  top_n(n = 5, wt = avg_log2FC)


p_heatmap <- DoHeatmap(combined, features = top5_markers$gene, label = TRUE, raster = FALSE) + NoLegend()
ggsave("Cluster_Marker_Heatmap.pdf", plot = p_heatmap, width = 18, height = 12, dpi = 300)
ggsave("Cluster_Marker_Heatmap.png", plot = p_heatmap, width = 18, height = 12, dpi = 300)






options(stringsAsFactors = FALSE)
library(Seurat)
library(pheatmap)
library(RColorBrewer)
library(dplyr)

# ====================== 1 ======================
combined <- readRDS("HCC_final_annotated.rds")
Idents(combined) <- "cell_type_final"
cell_types <- unique(combined$cell_type_final)
marker_list <- list()

for (ct in cell_types) {
  message("Finding markers for: ", ct)
  deg <- FindMarkers(
    object = combined,
    ident.1 = ct,
    ident.2 = NULL,
    only.pos = TRUE,
    min.pct = 0.25,
    logfc.threshold = 0.25
  )

  marker_list[[ct]] <- rownames(deg)
}


all_marker_genes <- unlist(marker_list)
expr_mat <- AverageExpression(
  combined,
  features = all_marker_genes,
  group.by = "cell_type_final",
  assays = "RNA"
)$RNA


expr_z <- t(scale(t(expr_mat)))
saveRDS(expr_mat,"HCC_DEGs.rds")


col_anno_df <- data.frame(CellType = colnames(expr_z))
rownames(col_anno_df) <- colnames(expr_z)
cell_type_vec <- colnames(expr_z)
ann_colors <- list(
  CellType = setNames(
    RColorBrewer::brewer.pal(n = length(cell_type_vec), name = "Set3"),
    cell_type_vec
  )
)


exist_genes <- rownames(expr_z)
marker_filtered <- lapply(marker_list, function(gvec) intersect(gvec, exist_genes))

cell_order <- colnames(expr_z)
final_gene_order <- c()
block_lengths <- c()

for (ct in cell_order) {
  gset <- marker_filtered[[ct]]
  if (length(gset) == 0) next
  col_idx <- which(colnames(expr_z) == ct)
  z_vals <- expr_z[gset, col_idx, drop = FALSE]
  g_sorted <- gset[order(z_vals, decreasing = TRUE)]

  g_top20 <- head(g_sorted, n = 5)
  final_gene_order <- c(final_gene_order, g_top20)
  block_lengths <- c(block_lengths, length(g_top20))
}

expr_z <- expr_z[final_gene_order, , drop = FALSE]


anno_vec <- rep(cell_order, times = block_lengths)
row_anno_df <- data.frame(CellType = anno_vec, row.names = final_gene_order)


pdf("CellType_Top5Marker_Zscore_Heatmap.pdf", width = 10, height = 8)
pheatmap(
  mat = expr_z,
  border_color = NA,
  cluster_rows = FALSE,
  cluster_cols = FALSE,
  annotation_col = col_anno_df,
  annotation_row = row_anno_df,
  annotation_colors = ann_colors,
  show_rownames = TRUE,
  show_colnames = TRUE,
  color = colorRampPalette(c("#4575b4", "white", "#b10026"))(100),
  treeheight_col = 0,
  treeheight_row = 0,
  scale = "none",
  fontsize_row = 6.5,
  fontsize_col = 9,

  annotation_names_row = FALSE,

  legend_breaks = c(-1, 0, 1, 2, 3),
  legend_labels = c("-1", "0", "1", "2", "3"),
  main = "Top Marker Gene Z-score Heatmap"
)
dev.off()








combined <- readRDS("HCC_final_annotated.rds")

# RNA assay
DefaultAssay(combined) <- "RNA"


markers <- c("EPCAM", "KRT8", "KRT19", "PECAM1", "VWF", "PTH1R",
             "PTPRB","STAB2",
             "COL3A1", "DCN", "CD3D", "CD3E", "CD2", 
             "KLRD1", "LYZ", "CD68", "CD79A", 
             "IGHM", "MS4A1","CYP3A4")


markers <- markers[markers %in% rownames(combined)]
print(markers) 

p_umap_gene <- FeaturePlot(
  combined,
  features = markers[1:3], 
  reduction = "umap",
  ncol = 3,
  cols = c("lightgrey", "#fc4e2a"), 
  raster = FALSE 
)


ggsave("UMAP_Gene_Expression_Top3.pdf", plot = p_umap_gene, width = 18, height = 6, dpi = 300)
ggsave("UMAP_Gene_Expression_Top3.png", plot = p_umap_gene, width = 18, height = 6, dpi = 300)


p_umap_all <- FeaturePlot(
  combined,
  features = markers,
  reduction = "umap",
  ncol = 4,
  cols = c("lightgrey", "#377eb8"), 
  raster = FALSE
)

print(p_umap_all)
ggsave("UMAP_Gene_Expression_All.pdf", plot = p_umap_all, width = 20, height = 18, dpi = 300)
ggsave("UMAP_Gene_Expression_All.png", plot = p_umap_all, width = 18, height =18, dpi = 300)



DefaultAssay(combined) <- "RNA"

# 1. Marker
markers <- c("EPCAM", "KRT8", "KRT19",       
             "PECAM1", "VWF",                
             "COL1A1", "LUM",                
             "CD3D", "CD3E", "CD2",         
             "GNLY", "KLRD1",                
             "LYZ", "CD68", "MARCO",        
             "CD79A", "IGHM", "MS4A1",   
             "ASGR1","CYP2C19","CYP3A4"       
)

combined$celltype_ordered <- factor(
  combined$celltype,
  levels = c("Hepatocyte", "Endothelial", "Fibroblast", "T/NK", "Myeloid", "B")
)

# 3. Seurat
VlnPlot(combined, 
        features = markers, 
        stack = TRUE, 
        flip = FALSE, 
        group.by = "celltype_ordered") + 
  NoLegend()


ggsave("VlnPlot_AutoColor.pdf", width = 20, height = 12, dpi = 300)

# ==============================
# 🔥 DotPlot 
# ==============================
DefaultAssay(combined) <- "RNA"

markers <- c("EPCAM", "KRT8", "KRT19",       # 
             "PECAM1", "VWF",                #
             "CD3D", "CD3E", "CD2",          # 
             "GNLY", "KLRD1",                # 
             "LYZ", "CD68", "MARCO",         # 
             "CD79A", "IGHM", "MS4A1",    # 
             "ASGR1","CYP2C19","CYP3A4"        
)

# 2. DotPlot
p_dot <- DotPlot(combined, 
                 features = markers, 
                 group.by = "cell_type_final") +
  scale_colour_gradient(low = "lightgray", high = "red") + 
  RotatedAxis()  


print(p_dot)
ggsave("DotPlot_Marker_Gene_By_Manual_Annotation.pdf", plot = p_dot, width = 16, height = 8, dpi = 300)



# ==============================
# 🔥 AddModuleScore 
# ==============================
DefaultAssay(combined) <- "RNA"


genes <- list(c("EPCAM", "KRT8","TP53","ALB"))

combined <- AddModuleScore(
  combined,
  features = genes,    
  ctrl = 100,          
  name = "EN_gene"     
)

colnames(combined@meta.data)
tail(colnames(combined@meta.data))  



VlnPlot(
  combined,
  features = "EN_gene1",    
  group.by = "cell_type_final",   
  pt.size = 0,          
  cols = scales::hue_pal()(length(unique(combined$cell_type_final)))
) + NoLegend()


ggsave("VlnPlot_ModuleScore.pdf", width = 12, height = 6, dpi = 300)



# ==============================
FeaturePlot(
  combined,
  features = "EN_gene1",
  reduction = "umap",
  cols = c("lightgrey", "#fc4e2a")  
)

ggsave("UMAP_ModuleScore.pdf", width = 10, height = 8, dpi = 300)




# ==============================
# 1. 
# ==============================

print(unique(combined$cell_type_final))
library(ggplot2)
library(dplyr)


# ==============================
meta_data <- combined@meta.data[, c("cell_type_final", "dataset", "orig.ident")]

celltype_prop <- meta_data %>%  
  group_by(orig.ident, dataset, cell_type_final) %>%  
  summarise(n = n(), .groups = "drop") %>%  
  group_by(orig.ident) %>%
  mutate(percentage = n / sum(n) * 100)


# ==============================

cell_types <- unique(combined$cell_type_final)
color_palette <- setNames(
  scales::hue_pal()(length(cell_types)),
  cell_types
)


# ==============================
ggplot(celltype_prop, 
       aes(x = orig.ident, y = percentage, fill = cell_type_final)) +
  geom_bar(stat = "identity", position = "stack", color = "black", size = 0.2) +
  facet_wrap(~dataset, scales = "free_x", nrow = 1) +
  scale_fill_manual(values = color_palette) +
  scale_y_continuous(expand = c(0, 0)) +
  labs(x = "Sample", y = "Cell Proportion (%)", fill = "Cell Type") +
  theme_bw() +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1, size = 8),
    panel.grid = element_blank()
  )

ggsave("Cell_Proportion_By_Sample_FINAL.pdf", width = 16, height = 6, dpi = 300)


# ==============================
dataset_avg_prop <- celltype_prop %>%
  group_by(dataset, cell_type_final) %>%
  summarise(avg_percent = mean(percentage), .groups = "drop")

ggplot(dataset_avg_prop, 
       aes(x = dataset, y = avg_percent, fill = cell_type_final)) +
  geom_bar(stat = "identity", position = "stack", color = "black") +
  scale_fill_manual(values = color_palette) +
  labs(x = "Dataset", y = "Average Cell Proportion (%)", fill = "Cell Type") +
  theme_bw()

ggsave("Cell_Proportion_By_Dataset_FINAL.pdf", width = 12, height = 6, dpi = 300)

library(dplyr)


# ==============================
combined$group <- case_when(
  
  # 1. 
  grepl("N$|N_|Normal|Adj|NT|Paracancer|Non-tumor|NL", 
        combined$orig.ident, ignore.case = TRUE) ~ "Normal",
  
  # 2. 
  grepl("T$|T_|Tumor|HCC|Cancer|Tumour|PT|Tum", 
        combined$orig.ident, ignore.case = TRUE) ~ "Tumor",
  
  # 兜底
  TRUE ~ "Unknown"
)



combined$group[combined$group == "Unknown"] <- "Tumor"

combined$group <- factor(combined$group, levels = c("Normal", "Tumor"))

table(combined$dataset, combined$group)

library(ggplot2)
library(dplyr)


group_prop <- combined@meta.data %>%
  group_by(group, cell_type_final) %>%
  summarise(n = n(), .groups = "drop") %>%
  mutate(percent = n / sum(n) * 100)


cell_types <- unique(combined$cell_type_final)
color_palette <- setNames(scales::hue_pal()(length(cell_types)), cell_types)


ggplot(group_prop, aes(x = group, y = percent, fill = cell_type_final)) +
  geom_bar(stat = "identity", position = "stack", color = "black") +
  scale_y_continuous(labels = scales::percent, expand = c(0, 0)) +
  scale_fill_manual(values = color_palette) +
  labs(x = "Group", y = "Cell Proportion", fill = "Cell Type") +
  theme_bw()

ggsave("Cell_Proportion_Tumor_vs_Normal.pdf", width = 10, height = 6, dpi = 300)

library(ggplot2)
library(dplyr)


# ==============================
meta_data <- combined@meta.data[, c("cell_type_final", "dataset", "orig.ident")]

celltype_prop <- meta_data %>%  
  group_by(orig.ident, dataset, cell_type_final) %>%  
  summarise(n = n(), .groups = "drop") %>%  
  group_by(orig.ident) %>%
  mutate(percentage = n / sum(n) * 100)


cell_types <- unique(combined$cell_type_final)
color_palette <- setNames(
  scales::hue_pal()(length(cell_types)),
  cell_types
)


# ==============================
pdf("Cell_Type_PieCharts_By_Sample.pdf", width = 18, height = 16)

# 布局：根据样本数量调整，比如4行4列
par(mfrow = c(4, 4), mar = c(1, 1, 2, 1))

unique_samples <- unique(celltype_prop$orig.ident)

for (sample_id in unique_samples) {
  
  df_sample <- celltype_prop %>% filter(orig.ident == sample_id)

  ratio <- df_sample$percentage
  names(ratio) <- df_sample$cell_type_final

  pielabel <- paste0(names(ratio), " ", round(ratio, 1), "%")
  

  colors <- color_palette[names(ratio)]
  colors[is.na(colors)] <- "gray50"  

  pie(
    ratio,
    labels = pielabel,
    radius = 0.7,
    main = sample_id,
    col = colors,
    border = "white"
  )
}

par(mfrow = c(1, 1))
dev.off()  



table(combined$cell_type_final)

library(Seurat)
library(tidyverse)
library(patchwork)
library(harmony)
library(RColorBrewer)


sub_sce <- subset(combined, subset = cell_type_final == "Tumor Epithelial Cells")


keep_samples <- names(which(table(sub_sce$orig.ident) >= 20))
sub_sce <- sub_sce[, sub_sce$orig.ident %in% keep_samples]


sub_sce[["RNA"]] <- split(sub_sce[["RNA"]], f = sub_sce$orig.ident)
sub_sce <- NormalizeData(sub_sce)
sub_sce <- FindVariableFeatures(sub_sce, nfeatures = 3000)
sub_sce <- ScaleData(sub_sce, vars.to.regress = c("nCount_RNA", "percent.mt"))

sub_sce <- RunPCA(sub_sce)
sub_sce <- IntegrateLayers(
  object = sub_sce, method = HarmonyIntegration,
  orig.reduction = "pca", new.reduction = "harmony", verbose=F
)

sub_sce <- FindNeighbors(sub_sce, reduction = "harmony", dims = 1:10)
sub_sce <- FindClusters(sub_sce, resolution = 0.2)  
sub_sce <- RunUMAP(sub_sce, dims = 1:10, reduction = "harmony")
sub_sce <- JoinLayers(sub_sce)


# ======================
n_clusters <- length(unique(sub_sce$seurat_clusters))
my_colors <- colorRampPalette(brewer.pal(12, "Paired"))(n_clusters)


p1 <- DimPlot(sub_sce,
              reduction = "umap",
              group.by = "seurat_clusters",
              cols = my_colors,
              label = TRUE,
              repel = TRUE,
              label.size = 4.5) +
  ggtitle("Cell Subclusters") +
  NoLegend()

p2 <- DimPlot(sub_sce,
              reduction = "umap",
              group.by = "dataset",  
              label = F) +
  ggtitle("Dataset")


pdf("Cell_Subcluster_UMAP_Epithelial Cells.pdf", width=16, height=6)
print(p1 + p2)
dev.off()


saveRDS(sub_sce, "HCC_Subset_Final_Tumor Epithelial Cells.rds")





sub_sce <- readRDS("HCC_Subset_Final_Tumor Epithelial Cells.rds")
library(Seurat)
library(dplyr)
library(ggplot2)
library(ggrepel)
library(patchwork)


# ======================
sce.markers <- FindAllMarkers(
  sub_sce,
  only.pos = FALSE,
  min.pct = 0.25,
  logfc.threshold = 0.5,
  group.by = "RNA_snn_res.0.2"
)


sce.markers <- sce.markers %>% filter(p_val_adj < 0.05)


# ======================
top5 <- sce.markers %>% 
  group_by(cluster) %>% 
  top_n(5, avg_log2FC)

# ======================
p_heatmap <- DoHeatmap(
  sub_sce, 
  label = FALSE, 
  features = as.character(unique(top5$gene)),
  group.by = "RNA_snn_res.0.2",
  assay = "RNA",
  group.colors = c("#7CAE00","#00BFC4","#F8766D","#AB82FF")
) +
  scale_fill_gradientn(colors = c("#ceb0ff","white","#ff4628")) +
  theme(axis.text.y = element_text(size = 8))


# ======================
cluster_col <- c("#7CAE00","#00BFC4","#F8766D","#AB82FF","#E79C10","#D65DB1","#FF6B6B","#6C5CE7")
ct_df <- data.frame(ctys = unique(sce.markers$cluster))

topgene <- sce.markers %>%
  group_by(cluster) %>%
  slice_max(avg_log2FC, n = 5) %>%
  bind_rows(sce.markers %>% group_by(cluster) %>% slice_min(avg_log2FC, n = 5)) %>%
  ungroup()

p_dot <- ggplot() +
  geom_col(data = sce.markers %>% group_by(cluster) %>% summarise(low=min(avg_log2FC)-0.5, up=max(avg_log2FC)+0.5),
           aes(x=cluster, y=low), fill="#dcdcdc", alpha=0.6) +
  geom_col(data = sce.markers %>% group_by(cluster) %>% summarise(low=min(avg_log2FC)-0.5, up=max(avg_log2FC)+0.5),
           aes(x=cluster, y=up), fill="#dcdcdc", alpha=0.6) +
  geom_jitter(aes(x=cluster, y=avg_log2FC, color=ifelse(avg_log2FC>0,"Up","Down")),
              sce.markers, width=0.4, size=1.5) +
  scale_color_manual(values=c("Up"="#e03a3e","Down"="#2f559e")) +
  geom_tile(data = ct_df, aes(x=ctys, y=0, fill=ctys), height=0.6, show.legend=F) +
  scale_fill_manual(values = cluster_col) +
  geom_text(data=ct_df,
            aes(x=ctys, y=0, label=ctys), size=4, fontface="bold", color="white") +
  geom_text_repel(aes(x=cluster, y=avg_log2FC, label=gene), data=topgene, size=3, max.overlaps=Inf) +
  labs(x="Cluster", y="avg_log2FC", title="4 Subclusters Marker Genes") +
  theme_classic() +
  theme(axis.text.x=element_blank(), axis.ticks.x=element_blank(), legend.title=element_blank())


# ======================
pdf("Subcluster_DEG_Heatmap.pdf", width=16, height=10)
print(p_dot / p_heatmap)
dev.off()

# ======================
ggsave("Subcluster_TOP5_Heatmap.pdf", p_heatmap, width=12, height=10, dpi=300)



library(Seurat)
library(tidyverse)
library(patchwork)
library(ggrepel)
library(dplyr)
library(clusterProfiler)
library(org.Hs.eg.db)
library(enrichplot)
library(ggplot2)


# ======================
sce.markers <- FindAllMarkers(
  sub_sce,
  only.pos = FALSE,
  min.pct = 0.25,
  logfc.threshold = 0.5,
  group.by = "RNA_snn_res.0.2"
)

deg <- sce.markers %>% filter(p_val_adj < 0.05, abs(avg_log2FC) > 0.5)


# ======================
write.csv(deg, "All_Cluster_DEG_total.csv", row.names = FALSE)
# ======================

topgene <- deg %>%
  group_by(cluster) %>%
  slice_max(avg_log2FC, n=5) %>%
  bind_rows(deg %>% group_by(cluster) %>% slice_min(avg_log2FC, n=5))

ct_df <- data.frame(ctys=unique(deg$cluster))

fill_col <- scales::hue_pal()(nrow(ct_df))

p_dot <- ggplot() +
  geom_col(data=deg %>% group_by(cluster) %>% summarise(low=min(avg_log2FC)-0.5, up=max(avg_log2FC)+0.5),
           aes(x=cluster, y=low), fill="#dcdcdc", alpha=0.6) +
  geom_col(data=deg %>% group_by(cluster) %>% summarise(low=min(avg_log2FC)-0.5, up=max(avg_log2FC)+0.5),
           aes(x=cluster, y=up), fill="#dcdcdc", alpha=0.6) +
  geom_jitter(aes(x=cluster, y=avg_log2FC, color=ifelse(avg_log2FC>0,"Up","Down")),
              deg, width=0.4, size=1.5) +
  scale_color_manual(values=c("Up"="#e03a3e","Down"="#2f559e")) +

  geom_tile(data=ct_df,aes(x=ctys, y=0, fill=ctys),height=0.6,show.legend=F) +
  scale_fill_manual(values = fill_col) +
  geom_text(data=ct_df,aes(x=ctys, y=0,label=ctys),size=4,fontface="bold",color="white") +
  geom_text_repel(aes(x=cluster,y=avg_log2FC,label=gene),data=topgene,size=3,max.overlaps=Inf) +
  labs(x="Cluster",y="avg_log2FC") + theme_classic() +
  theme(axis.text.x=element_blank(),axis.ticks.x=element_blank(),legend.title=element_blank())


# ======================
top5 <- deg %>% group_by(cluster) %>% top_n(5, avg_log2FC)
p_heatmap <- DoHeatmap(
  sub_sce, label=F, features=unique(top5$gene), group.by="RNA_snn_res.0.2",
  group.colors=c("#7CAE00","#00BFC4","#F8766D","#AB82FF")
) + scale_fill_gradientn(colors=c("#ceb0ff","white","#ff4628"))


# ======================
geneList <- split(deg$gene, deg$cluster)
all.genes <- unique(deg$gene)

id.map <- bitr(all.genes, fromType="SYMBOL", toType="ENTREZID", OrgDb=org.Hs.eg.db)
geneList.entrez <- lapply(geneList, function(gs){
  id.map$ENTREZID[match(gs, id.map$SYMBOL)] |> na.omit()
})


ego.compare <- compareCluster(
  geneCluster = geneList.entrez,
  fun = "enrichGO",
  OrgDb = org.Hs.eg.db,
  ont = "BP",
  pAdjustMethod = "BH",
  pvalueCutoff = 0.05,
  qvalueCutoff = 0.2,
  readable = TRUE
)


p_go <- dotplot(
  ego.compare, showCategory=7, x="Cluster", color="p.adjust"
) +
  scale_color_gradient(low="#f8766d", high="#00bfc4") +
  coord_flip() + theme_bw(base_size=12) +
  theme(axis.text.y=element_text(size=10), axis.text.x=element_text(hjust=0.5))


# ======================
pdf("Subcluster_Figures_GO.pdf", width=18, height=14)
print( (p_dot + p_heatmap) / p_go )
dev.off()


# ======================
ggsave("GO_Enrichment_4Clusters.pdf", p_go, width=10, height=8, dpi=300)

saveRDS(combined, "HCC_final_annotated_group.rds")






################################
library(Seurat)
library(GSVA)
library(msigdbr)
library(dplyr)
library(tidyr)
library(pheatmap)
library(ggplot2)
library(patchwork)

output_folder <- "GSVA_Result_Output"
if (!dir.exists(output_folder)) {
  dir.create(output_folder)
}

sub_sce <- readRDS("HCC_Subset_Final_Tumor Epithelial Cells.rds")

cluster_levels <- c("0","1","2","3","4","5","6","7")
sub_sce$seurat_clusters <- factor(sub_sce$seurat_clusters, levels = cluster_levels)

meta_anno <- sub_sce@meta.data[, "seurat_clusters", drop = FALSE]


msig_c2 <- msigdbr(species = "Homo sapiens", collection = "C2")
kegg_gs_list_raw <- msig_c2 %>%
  filter(grepl("^KEGG_", gs_name)) %>%
  split(x = .$gene_symbol, f = .$gs_name)


expr_matrix <- as.matrix(GetAssayData(sub_sce, assay = "RNA", layer = "data"))
expr_matrix <- na.omit(expr_matrix)
zero_ratio <- rowMeans(expr_matrix == 0)
expr_matrix <- expr_matrix[zero_ratio < 0.9, ]
gene_var <- apply(expr_matrix, 1, var, na.rm = TRUE)
expr_filter <- expr_matrix[gene_var > 1e-8, ]

expr_gene <- as.character(rownames(expr_filter))
kegg_gs_list <- lapply(kegg_gs_list_raw, function(gs) {
  gs_flat <- as.character(unlist(gs))
  intersect(gs_flat, expr_gene)
})
kegg_gs_list <- Filter(function(x) length(x)>=5 & length(x)<=100, kegg_gs_list)
cat("KEGG：",length(kegg_gs_list),"\n")

# ssGSEA
gsva_param <- ssgseaParam(
  exprData = expr_filter,
  geneSets = kegg_gs_list
)
gsva_result <- gsva(gsva_param)
saveRDS(gsva_result, "HCC_ssGSEA_KEGG_Correct.rds")



cell_cluster_df <- tibble(
  CellID = colnames(gsva_result),
  Cluster = sub_sce$seurat_clusters
)


liver_cancer_keywords <- c(
  "KEGG_WNT_SIGNALING",
  "KEGG_PI3K_AKT",
  "KEGG_MTOR",
  "KEGG_P53_SIGNALING",
  "KEGG_CELL_CYCLE",
  "KEGG_APOPTOSIS",
  "KEGG_TGF_BETA",
  "KEGG_NOTCH_SIGNALING",
  "KEGG_MAPK_SIGNALING",
  "KEGG_HIPPO_SIGNALING",
  "KEGG_FOCAL_ADHESION",
  "KEGG_GLYCOLYSIS",
  "KEGG_FATTY_ACID_METABOLISM",
  "KEGG_CHOLESTEROL_METABOLISM",
  "KEGG_NF_KAPPA_B_SIGNALING",
  "KEGG_JAK_STAT",
  "KEGG_RAS_SIGNALING",
  "KEGG_EMT",
  "KEGG_UBIQUITIN_MEDIATED_PROTEOLYSIS",
  "KEGG_MRNA_SPLICING",
  "KEGG_DNA_REPLICATION",
  "KEGG_BASE_EXCISION_REPAIR",
  "KEGG_CYTOKINE_CYTOKINE_RECEPTOR_INTERACTION"
)

all_path_all <- rownames(gsva_result)
keep_liver_flag <- sapply(all_path_all, function(p){
  any(sapply(liver_cancer_keywords, function(k) grepl(k, p, ignore.case = FALSE)))
})
liver_path_list <- all_path_all[keep_liver_flag]
gsva_liver_sub <- gsva_result[liver_path_list, ]



all_cluster_mean <- lapply(sort(unique(cell_cluster_df$Cluster)), function(clu) {
  cells <- filter(cell_cluster_df, Cluster == clu)$CellID
  rowMeans(gsva_liver_sub[, cells, drop = FALSE])
})
mean_mat <- do.call(cbind, all_cluster_mean)
colnames(mean_mat) <- sort(unique(cell_cluster_df$Cluster))
rownames(mean_mat) <- rownames(gsva_liver_sub)

# ==========================================
path_mean_total <- rowMeans(mean_mat)
order_idx <- order(path_mean_total)
mean_mat_sorted <- mean_mat[order_idx, ]
gsva_liver_sub_sorted <- gsva_liver_sub[order_idx, ]


z_mat <- t(scale(t(mean_mat_sorted)))
z_mat[z_mat > 2] <- 2
z_mat[z_mat < -2] <- -2


pdf(file.path(output_folder, "Pathway_Mean_Heatmap_SortedByTotalMean.pdf"), width = 7, height = 0.4 * nrow(z_mat))

p1 <- pheatmap(
  z_mat,
  color = colorRampPalette(c('blue','white','red'))(100),
  border_color = "black",
  scale = "none",
  cluster_rows = FALSE,
  cluster_cols = FALSE,
  legend = TRUE,
  legend_breaks = c(-2, 0, 2),
  legend_labels = c("-2","0","2"),
  show_rownames = TRUE,
  show_colnames = TRUE,
  fontsize = 8,
  breaks = seq(-2, 2, length.out = 100),
  cellwidth = 18,
  cellheight = 18,
  main = "Pathway mean activity (Z-score, range -2 ~ 2)"
)


dev.off()

meta_anno_sorted <- meta_anno %>%
  tibble::rownames_to_column("CellID") %>%
  arrange(factor(seurat_clusters, levels = c("0","1","2","3","4","5","6","7")))
rownames(meta_anno_sorted) <- meta_anno_sorted$CellID
meta_anno_sorted$CellID <- NULL

gsva_mat_ordered <- gsva_liver_sub_sorted[, rownames(meta_anno_sorted)]


pdf("SingleCell_Pathway_Heatmap_SortedRow.pdf", width = 16, height = 0.4 * nrow(gsva_mat_ordered))


pheatmap(
  mat = gsva_mat_ordered,
  annotation_col = meta_anno_sorted,
  color = colorRampPalette(c('blue','white','red'))(100),
  border_color = "black",
  scale = "none",
  cluster_rows = FALSE,
  cluster_cols = FALSE,
  legend = TRUE,
  legend_breaks = c(-2, 0, 2),
  legend_labels = c("-2","0","2"),
  show_rownames = TRUE,
  show_colnames = FALSE,
  fontsize_row = 7,
  breaks = seq(-2, 2, length.out = 100),
  main = "Single-cell pathway ssGSEA score (Z-score -2 ~ 2, row sorted by total mean)"
)


dev.off()

score_df <- as.data.frame(t(gsva_result))
sub_sce <- AddMetaData(sub_sce, metadata = score_df)
saveRDS(sub_sce, "HCC_TumorEpi_GSEA_KEGG_Final.rds")




###ref gene
library(Seurat)
library(tidyverse)
library(pheatmap)
library(slingshot)
library(GSVA)
library(msigdbr)
library(survival)
library(survminer)
library(ggforestplot)
library(ggsci)
library(patchwork)
library(ComplexHeatmap)

# ===================== OUT =====================
outref_dir <- "REFGENE"
dir.create(outref_dir, recursive = TRUE, showWarnings = FALSE)

# ===================== 3. genelist =====================
gene_all <- read.table("geneBrowser90.txt", header = F, stringsAsFactors = F)$V1

# ===================== 4. Seurat =====================
sub_sce <- readRDS("HCC_Subset_Final_Tumor Epithelial Cells.rds")

cluster_levels <- c("0","1","2","3","4","5","6","7")
sub_sce$seurat_clusters <- factor(sub_sce$seurat_clusters, levels = cluster_levels)
Idents(sub_sce) <- sub_sce$seurat_clusters


print(table(Idents(sub_sce)))

obj_gene_list <- rownames(GetAssayData(sub_sce, layer = "counts"))
gene_valid <- intersect(gene_all, obj_gene_list)


expr_raw <- GetAssayData(sub_sce, layer = "data")[gene_valid, ]
expr_mat <- as.matrix(expr_raw)


zscore_row <- function(x) {
  (x - mean(x, na.rm = TRUE)) / sd(x, na.rm = TRUE)
}
expr_z <- t(apply(expr_mat, 1, zscore_row))

cell_meta <- sub_sce@meta.data %>%
  rownames_to_column("CellID") %>%
  select(CellID, cluster = seurat_clusters) %>%
  mutate(cluster = factor(cluster, levels = c("0","1","2","3","4","5","6","7")))

cell_order <- cell_meta %>% arrange(cluster) %>% pull(CellID)
expr_mat_ordered <- expr_z[, cell_order, drop = FALSE]

cluster_vec <- c("0","1","2","3","4","5","6","7")
mean_by_cluster <- sapply(cluster_vec, function(one_clu){
  cell_sub <- cell_meta %>% filter(cluster == one_clu) %>% pull(CellID)
  rowMeans(expr_mat_ordered[, cell_sub, drop = FALSE])
})
colnames(mean_by_cluster) <- paste0("C", cluster_vec)
rownames(mean_by_cluster) <- rownames(expr_mat_ordered)

max_cluster_index <- apply(mean_by_cluster, 1, which.max)
peak_score <- apply(mean_by_cluster, 1, max)
gene_sort_idx <- order(max_cluster_index, -peak_score)


expr_all_sorted <- expr_mat_ordered[gene_sort_idx, ]
expr_top50 <- expr_all_sorted[1:50, ]

col_anno <- data.frame(
  cluster = cell_meta$cluster[match(colnames(expr_top50), cell_meta$CellID)]
)
rownames(col_anno) <- colnames(expr_top50)


library(ComplexHeatmap)
ht_opt$message <- FALSE


anno_color_list <- list(
  cluster = c(
    "0" = "#00BFFF",
    "1" = "#FF9980",
    "2" = "#CC99FF",
    "3" = "#7CCD00",
    "4" = "#FF69B4",
    "5" = "#00CCCC",
    "6" = "#FFB90F",
    "7" = "#00EE76"
  )
)

cairo_pdf(file.path(outref_dir, "01_TumorEpi_Top50_Driver_Gene_Heatmap.pdf"), width = 14, height = 8)
p_heat <- pheatmap(
  mat = expr_top50,
  annotation_col = col_anno,
  annotation_colors = anno_color_list,
  show_rownames = TRUE,
  show_colnames = FALSE,
  breaks = seq(-2, 2, length.out = 100),
  color = colorRampPalette(c("#4DBBD5","white","#E64B35"))(100),
  cluster_rows = FALSE,
  cluster_cols = FALSE,
  treeheight_row = 0,
  treeheight_col = 10,
  fontsize_row = 7
)
ComplexHeatmap::draw(p_heat)
dev.off()

mark_res <- FindAllMarkers(
  sub_sce,
  features = gene_valid,
  only.pos = TRUE,
  min.pct = 0.2,
  logfc.threshold = 0.25
)

all_candidate_genes <- unique(mark_res$gene)


expr_mat <- GetAssayData(sub_sce, layer = "data")[all_candidate_genes, ]


cell_df <- tibble(
  Cell = colnames(expr_mat),
  Cluster = sub_sce$seurat_clusters[match(colnames(expr_mat), colnames(sub_sce))]
)


cluster_list <- c("0","1","2","3","4","5","6","7")
mean_by_clu <- sapply(cluster_list, function(cid){
  cells_in <- filter(cell_df, Cluster == cid)$Cell
  rowMeans(expr_mat[, cells_in, drop = FALSE])
})
rownames(mean_by_clu) <- rownames(expr_mat)


peak_mean <- apply(mean_by_clu, 1, max)
gene_order_df <- tibble(
  gene = names(peak_mean),
  peak_score = peak_mean
) %>% arrange(desc(peak_score))

top50_gene <- head(gene_order_df$gene, 50)


p_dot <- DotPlot(sub_sce, features = top50_gene) +
  coord_flip() +
  theme_bw()

ggsave(file.path(outref_dir, "02_Top50_DotPlot_ByClusterMean.pdf"),
       p_dot, width = 9, height = 11)


core_gene <- c("TP53", "CTNNB1", "FOXM1", "ZEB1", "TERT", "MYC","GPC3","FBP1","TOP2A","EZH2")
core_gene_filt <- intersect(core_gene, obj_gene_list)
p_vln <- VlnPlot(sub_sce, features = core_gene_filt, ncol = 3) +
  theme_bw() + NoLegend()
ggsave(file.path(outref_dir, "03_Core_Driver_Violin.pdf"), p_vln, width = 12, height = 7)



sub_sce <- RunPCA(sub_sce, verbose = FALSE)


sub_sce <- RunHarmony(
  object = sub_sce,
  group.by.vars = "orig.ident",
  dims.use = 1:30,
  verbose = FALSE
)

sub_sce <- RunUMAP(
  object = sub_sce,
  reduction = "harmony",
  dims = 1:30,
  verbose = FALSE
)


p_cluster_umap <- DimPlot(
  sub_sce,
  group.by = "seurat_clusters",
  label = TRUE,
  repel = TRUE
) +
  ggtitle("Full gene matrix Harmony-corrected UMAP")

ggsave(
  file.path(outref_dir, "04_FullGene_Harmony_UMAP_Cluster.pdf"),
  p_cluster_umap,
  width = 8,
  height = 6
)

gene_all <- gene_valid

g1 <- gene_all[1:30]
g2 <- gene_all[31:60]
g3 <- gene_all[61:90]

p1 <- FeaturePlot(
  sub_sce,
  features = g1,
  reduction = "umap",
  ncol = 4,
  pt.size = 0.05
)
ggsave(
  file.path(outref_dir, "05_FeaturePlot_Batch1_1-30.pdf"),
  p1,
  width = 16,
  height = 4 * ceiling(30/4),
  limitsize = FALSE
)

p2 <- FeaturePlot(
  sub_sce,
  features = g2,
  reduction = "umap",
  ncol = 4,
  pt.size = 0.05
)
ggsave(
  file.path(outref_dir, "05_FeaturePlot_Batch2_31-60.pdf"),
  p2,
  width = 16,
  height = 4 * ceiling(30/4),
  limitsize = FALSE
)

p3 <- FeaturePlot(
  sub_sce,
  features = g3,
  reduction = "umap",
  ncol = 4,
  pt.size = 0.05
)
ggsave(
  file.path(outref_dir, "05_FeaturePlot_Batch3_61-90.pdf"),
  p3,
  width = 16,
  height = 4 * ceiling(30/4),
  limitsize = FALSE
)





combined <- readRDS("HCC_final_annotated_group.rds")
sub_sce <- readRDS("HCC_Subset_Final_Tumor Epithelial Cells.rds")

library(rjags)
library(Seurat)
library(tidyverse)
library(infercnv)

gene_order <- read.delim(
  "gene ordering file.txt",
  header = FALSE, sep = "\t", stringsAsFactors = FALSE
)
colnames(gene_order) <- c("gene", "chr", "start", "end")
gene_order <- gene_order %>% distinct(gene, .keep_all = TRUE)
gene_order_df <- gene_order[, c("gene", "chr", "start", "end")]

write.table(
  gene_order_df,
  file = "inferCNV_gene_order.txt",
  sep = "\t", quote = F, row.names = F, col.names = F
)

combined <- readRDS("HCC_final_annotated_group.rds")
sub_sce <- readRDS("HCC_Subset_Final_Tumor Epithelial Cells.rds")

data <- GetAssayData(sub_sce, layer = 'data', assay = 'RNA')
colnames(data) <- gsub("-", "_", colnames(data))
write.table(data, file = 'data.txt', sep = '\t', quote = F, row.names = T)

annotations <- data.frame(
  v1 = colnames(data),
  v2 = sub_sce$group  
)
annotations$v1 <- gsub("-", "_", annotations$v1)
write.table(annotations, file = 'annotations.txt', sep = '\t',
            quote = F, col.names = F, row.names = F)


infercnv_obj <- CreateInfercnvObject(
  raw_counts_matrix = "data.txt",              
  annotations_file = "annotations.txt",        
  ref_group_names = c("Normal")            
)


infercnv_obj <- run(
  infercnv_obj,
  cutoff = 0.05,                
  out_dir = "inferCNV_output",  
  cluster_by_groups = TRUE,
  denoise = TRUE,
  noise_filter = 0.02,          
  HMM = TRUE,
  HMM_type = "i3",              
  #HMM_type = "i6",              
  num_threads = 15,
  analysis_mode = "subclusters", 
)

saveRDS(infercnv_obj, "HCC_infercnv_obj.rds")
# ======================


infercnv_obj <- readRDS("HCC_infercnv_obj.rds")
while(dev.cur() > 1){
  dev.off()
}

library(infercnv)
library(pheatmap)
library(dplyr)

v_min   <- 0.6
v_max   <- 1.4
out_folder <- "inferCNV_output"
dir.create(out_folder, recursive = TRUE, showWarnings = FALSE)

cnv_matrix <- infercnv_obj@expr.data
gene_info  <- infercnv_obj@gene_order


gene_cv <- apply(cnv_matrix, 1, sd)  
keep_gene <- names(sort(gene_cv, decreasing = TRUE))[1:300] 
cnv_matrix <- cnv_matrix[keep_gene, ]
gene_info  <- gene_info[rownames(gene_info) %in% keep_gene, ]

all_cell_names <- colnames(cnv_matrix)
ref_idx  <- infercnv_obj@reference_grouped_cell_indices[[1]]
obs_idx  <- infercnv_obj@observation_grouped_cell_indices[[1]]
ref_cells  <- all_cell_names[ref_idx]
obs_cells  <- all_cell_names[obs_idx]
all_cells  <- c(ref_cells, obs_cells)

cell_group_df <- data.frame(
  group = ifelse(all_cells %in% ref_cells, "Normal", "Tumor")
)
rownames(cell_group_df) <- all_cells

gene_info <- gene_info %>% arrange(chr, start)
cnv_matrix <- cnv_matrix[rownames(gene_info), all_cells]

chr_count <- table(gene_info$chr)
chr_gap_pos <- cumsum(as.integer(chr_count))

break_total <- seq(from = v_min, to = v_max, length.out = 100)
color_palette <- colorRampPalette(c("#0033CC", "white", "#CC2222"))(100)


pdf_path <- file.path(out_folder, "inferCNV_subset_300gene_CNV_Heatmap.pdf")
cairo_pdf(file = pdf_path, width = 50, height = 250)
pheatmap(
  mat = t(cnv_matrix),
  scale = "none",
  show_rownames = TRUE,
  show_colnames = TRUE,
  cluster_rows = TRUE,
  cluster_cols = TRUE,
  gaps_col = chr_gap_pos,
  breaks = break_total,
  color = color_palette,
  main = paste0("inferCNV Copy Number Profile | Color range: ",v_min," ~ ",v_max),
  treeheight_row = 0,
  treeheight_col = 0
)
dev.off()


# ======================


infercnv_obj <- readRDS("HCC_infercnv_obj.rds")
library(ggplot2)
library(ggplot2)
library(RColorBrewer)
library(FSA)
library(dplyr)


expr <- infercnv_obj@expr.data
expr2 = expr - 1
expr2 = expr2 ^ 2
CNV_score = as.data.frame(colMeans(expr2))
colnames(CNV_score) = "CNV_score"
CNV_score$CB = rownames(CNV_score)


cell_all <- gsub("-","_",colnames(sub_sce))
meta_tmp <- data.frame(
  CB = cell_all,
  cluster = sub_sce$seurat_clusters
)

CNV_score <- merge(CNV_score, meta_tmp, by = "CB")

CNV_score$cluster <- factor(CNV_score$cluster)


q995 <- quantile(CNV_score$CNV_score, probs = 0.995)
CNV_score$CNV_clamp <- pmin(CNV_score$CNV_score, q995)


kw_res <- kruskal.test(CNV_clamp ~ cluster, data = CNV_score)
cat("===== Kruskal-Wallis  P：", kw_res$p.value, "\n")

dunn_res <- dunnTest(CNV_clamp ~ cluster, data = CNV_score, method = "bh")
comp_df <- dunn_res$res

write.csv(comp_df, "CNV_DunnTest_FDR_padj_table.csv", row.names = F)
message("✅ CNV_DunnTest_FDR_padj_table.csv")


target_comp <- list(c("2","0"),c("2","1"),c("2","3"),c("2","4"),c("2","5"),c("2","6"))

clus_num <- length(unique(CNV_score$cluster))
color_v <- RColorBrewer::brewer.pal(clus_num,"Dark2")

p <- ggplot(CNV_score, aes(x = cluster, y = CNV_clamp, fill = cluster)) +
  geom_violin(trim = FALSE, scale = "width", color = "black", linewidth = 0.6) +
  geom_boxplot(width = 0.15, fill = "white", outlier.shape = NA, color = "black", linewidth = 0.6) +
  scale_fill_manual(values = color_v) +
  ylab("CNV abnormality score (99.5% quantile capped)") +
  xlab("Seurat Cluster") +
  theme_bw(base_size = 14) +
  theme(
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    panel.border = element_rect(color = "black", fill = NA, linewidth = 1),
    axis.line = element_line(linewidth = 0.6),
    axis.text.x = element_text(size = 12, face = "bold", color = "black"),
    axis.text.y = element_text(size = 12, color = "black"),
    axis.title.x = element_text(size = 14, face = "bold"),
    axis.title.y = element_text(size = 14, face = "bold"),
    legend.position = "none",
    plot.margin = margin(10,10,10,10)
  )


pdf("CNV_score_violin_by_SeuratCluster.pdf",width=8.5,height=6.2)
print(p)
dev.off()


sub_sce$CB_fixed <- gsub("-", "_", colnames(sub_sce))
sub_sce$CNV_score <- CNV_score$CNV_score[match(sub_sce$CB_fixed, CNV_score$CB)]


pdf("CNV_UMAP_Cluster.pdf",width=7,height=5)
FeaturePlot(sub_sce,features="CNV_score", min.cutoff = 0, max.cutoff = q995)+
  ggtitle("CNV abnormality score")+
  theme(
    plot.title=element_text(hjust=0.5, size=14, face="bold"),
    axis.title = element_text(size=12),
    axis.text = element_text(size=10)
  )
dev.off()



# ==============================================================================
#                      【 Monocle3 】
# ==============================================================================

library(Seurat)
library(monocle3)
library(SeuratWrappers)
library(ggplot2)


sub_sce <- readRDS("HCC_Subset_Final_Tumor Epithelial Cells.rds")
DimPlot(sub_sce, group.by = "RNA_snn_res.0.2", label = TRUE, repel = TRUE)


cds <- as.cell_data_set(sub_sce)


cell_names <- rownames(colData(cds))
cds@clusters$UMAP$clusters <- as.factor(sub_sce$RNA_snn_res.0.2[cell_names])

cds@clusters$UMAP$partitions <- factor(rep(1, length(cell_names)), levels = 1)
names(cds@clusters$UMAP$partitions) <- cell_names


cds <- estimate_size_factors(cds)


rownames(cds@principal_graph_aux[["UMAP"]]$dp_mst) <- NULL
colnames(cds@int_colData@listData$reducedDims@listData$UMAP) <- NULL
cds@rowRanges@elementMetadata$gene_short_name <- rownames(cds)

cds <- learn_graph(cds, use_partition = FALSE)
cds <- order_cells(cds)


p1 <- plot_cells(
  cds,
  color_cells_by = "pseudotime",
  label_cell_groups = F,
  label_leaves = F,
  label_branch_points = F,
  graph_label_size = 1.5
)
print(p1)
ggsave("Monocle3_Pseudotime.pdf", p1, width = 7, height = 5)

p2 <- plot_cells(
  cds,
  color_cells_by = "RNA_snn_res.0.2",
  label_cell_groups = T,
  label_leaves = F,
  label_branch_points = F
)
print(p2)
ggsave("Monocle3_Cluster.pdf", p2, width = 8, height = 5)


sub_sce$pseudotime <- pseudotime(cds)


p3 <- FeaturePlot(sub_sce, features = "pseudotime", cols = c("blue","red"))
ggsave("UMAP_Pseudotime.pdf", p3, width = 7, height = 5)


p4 <- VlnPlot(sub_sce, features = "pseudotime", group.by = "RNA_snn_res.0.2", pt.size = 0)
ggsave("Pseudotime_Violin.pdf", p4, width = 8, height = 5)


#======================================================================
modulated_genes_subset <- graph_test(
  cds,
  neighbor_graph = "principal_graph",
  cores = 10
)

genes_subset <- row.names(subset(
  modulated_genes_subset, 
  q_value == 0 & morans_I > 0.3
))
length(genes_subset)

# ======================

write.csv(genes_subset, "All_Pseudotime_gene.csv", row.names = FALSE)

#======================================================================

mycols <- c("#1f78b4","#33a02c","#e31a1c","#ff7f00","#6a3d9a","#a6cee3","#b2df8a","#fb9a99")
genes_to_plot <- genes_subset[1:10]
plist <- list()


pd <- pData(cds)
pd$pseudotime <- pseudotime(cds)

for (i in seq_along(genes_to_plot)) {
  g <- genes_to_plot[i]

  expr_vec <- exprs(cds)[g, ]

  expr_df <- data.frame(
    pseudotime = pd$pseudotime,
    value = expr_vec,
    RNA_snn_res.0.2 = pd$RNA_snn_res.0.2
  )
  
  p <- ggplot(expr_df, aes(x = pseudotime, y = value, color = as.factor(RNA_snn_res.0.2))) +
    geom_point(size = 0.7, alpha = 0.7) +
    geom_smooth(method = "loess", se = TRUE, linewidth = 1) +
    scale_color_manual(values = mycols) +
    labs(x = "Pseudotime", y = "Expression", title = g) +
    theme_bw(base_size = 13) +
    theme(
      plot.title = element_text(hjust = 0.5, face = "bold"),
      legend.position = "right",
      panel.grid = element_blank()
    )
  plist[[i]] <- p
}


final_plot <- wrap_plots(plist, ncol = 2)
print(final_plot)


ggsave("Pseudotime_top10_genes.pdf", 
       plot = final_plot, 
       width = 12, 
       height = 14,
       device = cairo_pdf)



#======================================================================

library(monocle3)
library(ComplexHeatmap)
library(circlize)
library(RColorBrewer)
library(grid)
library(dplyr)
library(clusterProfiler)

#======================================================================
expr_matrix <- exprs(cds)
expr_matrix <- as.matrix(expr_matrix)


cells_ordered <- colnames(expr_matrix)[order(pseudotime(cds))]
pt.matrix <- expr_matrix[genes_subset, cells_ordered]


pt.matrix <- t(apply(pt.matrix, 1, function(x) {
  smooth.spline(x, df=3)$y
}))
pt.matrix <- t(apply(pt.matrix, 1, function(x) {
  (x - mean(x)) / sd(x)
}))


gene_cluster_df <- data.frame(
  Gene = rownames(pt.matrix),
  Group = clusters(cds)[rownames(pt.matrix)]
)
opt_k <- length(unique(gene_cluster_df$Group))

#======================================================================
enrichGO <- NULL
topn <- 5

gene2go <- read.table(
  "/E:/SingleCellanalysis/GO_Biological_Process_2026.txt",
  sep = "\t",
  header = TRUE,
  check.names = FALSE,
  comment.char = "",
  quote = "",
  fill = TRUE  
)

#BP
gene2go <- subset(gene2go, CLASS == "biological_process")
TERM2GENE.GO <- gene2go[, c(2,1)] %>% distinct()
TERM2NAME.GO <- gene2go[, c(2,3)] %>% distinct()

# GO
message("===== GO BP Enrichment =====")
enrichGO <- enrichCluster(
  object = cds,
  OrgDb = NULL,
  type = "ownSet",
  pvalueCutoff = 1,
  idTrans = FALSE,
  TERM2GENE = TERM2GENE.GO,
  TERM2NAME = TERM2NAME.GO,
  topn = 200,
  seed = 1314
)

enrichGO <- enrichGO %>% group_by(Cluster) %>% slice_head(n = topn) %>% ungroup()


gocol_full <- c("#C6307C", "#D0AFC4", "#4991C1", "#FE7F0E", "#89558D", 
                "#AFC2D9", "#435B95", "#79B99D", "#D1D097", "#C4B6D0", 
                "#B4C8E1", "#835B53")
gocol_use <- gocol_full[1:opt_k]
names(gocol_use) <- unique(gene_cluster_df$Group)


pdf("01_Left_Gene_Trend_Line.pdf", width = 2, height = 40)
par(mar = c(0,0,0,0))
x_vals <- rowMeans(pt.matrix)
y_vals <- seq(nrow(pt.matrix), 1, by = -1)
plot(
  x = x_vals,
  y = y_vals,
  type = "l",
  lwd = 1.2,
  col = "black",
  axes = FALSE,
  xlab = "", ylab = ""
)
dev.off()


ht_main <- Heatmap(
  pt.matrix,
  name = "Z-score",
  col = colorRamp2(
    seq(-2, 2, length=11),
    rev(brewer.pal(11, "Spectral"))
  ),
  show_row_names = FALSE,
  show_column_names = FALSE,
  cluster_rows = TRUE,
  cluster_columns = FALSE,
  border = TRUE,
  use_raster = TRUE,
  column_title = "Pseudotime Gene Expression Heatmap"
)
pdf("02_Core_Pseudotime_Heatmap.pdf", width = 10, height = 40)
draw(ht_main)
dev.off()


enrichGO_df <- as.data.frame(enrichGO)
go_list <- split(enrichGO_df$Description, enrichGO_df$Cluster)


anno_text <- sapply(gene_cluster_df$Group, function(g){
  gtxt <- ifelse(is.null(go_list[[g]]), "No GO term", paste(go_list[[g]], collapse = "\n"))
  paste0("GO:\n", gtxt)
})

pdf("03_Right_GroupColor_GO_Annotation.pdf", width = 8, height = 40)
par(mar = c(0,0,0,0))
plot.new()
total_gene <- nrow(pt.matrix)
for(i in 1:total_gene){
  ypos <- 1 - (i - 0.5) / total_gene
  rect(
    xleft = 0, ybottom = ypos - 0.5/total_gene,
    xright = 0.05, ytop = ypos + 0.5/total_gene,
    col = gocol_use[gene_cluster_df$Group[i]], border = NA
  )
  text(x = 0.07, y = ypos, labels = anno_text[i], cex = 0.5, adj = 0)
}
dev.off()


#======================================================================
library(ComplexHeatmap)
library(circlize)
library(RColorBrewer)
library(grid) 


expr_matrix <- exprs(cds)
expr_matrix <- as.matrix(expr_matrix)


cells_ordered <- colnames(expr_matrix)[order(pseudotime(cds))]
pt.matrix <- expr_matrix[genes_subset, cells_ordered]


pt.matrix <- t(apply(pt.matrix, 1, function(x) {
  smooth.spline(x, df=3)$y
}))
pt.matrix <- t(apply(pt.matrix, 1, function(x) {
  (x - mean(x)) / sd(x)
}))


ht <- Heatmap(
  pt.matrix,
  name = "Z-score",
  col = colorRamp2(
    seq(-2, 2, length=11),
    rev(brewer.pal(11, "Spectral"))
  ),
  show_row_names = TRUE,
  show_column_names = FALSE,
  row_names_gp = gpar(fontsize=7),
  cluster_rows = TRUE,
  cluster_columns = FALSE,
  row_title_rot = 0,
  border = TRUE,
  use_raster = TRUE,
  column_title = "Pseudotime Heatmap "
)


pdf("Pseudotime_Heatmap.pdf", width = 10, height =40)
draw(ht)
dev.off()





#hdWGCNA

library(WGCNA)
library(hdWGCNA)
library(tidyverse)
library(cowplot)
library(patchwork)
library(Seurat)
library(harmony)
set.seed(12345)

# ==========================================
if(!dir.exists("hdWGCNA")){
  dir.create("hdWGCNA")
}
dir.create("hdWGCNA/plots", showWarnings = FALSE)
dir.create("hdWGCNA/tables", showWarnings = FALSE)
dir.create("hdWGCNA/enrichment_plots", showWarnings = FALSE)
dir.create("hdWGCNA/network_files", showWarnings = FALSE)


combined <- readRDS("HCC_final_annotated_group.rds")


scRNA <- combined

table(scRNA$cell_type_final)

if (!"pca" %in% Reductions(scRNA)) {
  scRNA <- ScaleData(scRNA, features = VariableFeatures(scRNA), verbose = FALSE)
  scRNA <- RunPCA(scRNA, features = VariableFeatures(scRNA), verbose = FALSE)
}


scRNA <- RunHarmony(
  object = scRNA,
  group.by.vars = "orig.ident",
)


scRNA <- RunUMAP(
  scRNA,
  reduction = "harmony",
  dims = 1:30,
  reduction.name = "umap_harmony",
  verbose = FALSE
)


Idents(scRNA) <- "cell_type_final"
p_umap <- DimPlot(scRNA,reduction = 'umap_harmony',
                  label = TRUE,pt.size = 0.5) + NoLegend()

pdf("hdWGCNA/plots/00_cell_type_final_UMAP.pdf", width = 9, height = 6)
print(p_umap)
dev.off()


scRNA <- SeuratObject::UpdateSeuratObject(scRNA)

#hdWGCNA
seurat_obj <- SetupForWGCNA(
  scRNA,
  gene_select = "fraction",
  fraction = 0.05, 
  wgcna_name = "Tumor Epithelial Cells"
)

#==================== 2.  Metacell ====================
seurat_obj <- MetacellsByGroups(
  seurat_obj = seurat_obj,
  group.by = c("cell_type_final", "orig.ident"), 
  reduction = 'harmony', 
  k = 25, 
  max_shared = 10, 
  ident.group = 'cell_type_final',
  min_cells = 100 
)


seurat_obj <- NormalizeMetacells(seurat_obj)

#==================== 3. ====================
target_celltype = "Tumor Epithelial Cells"

seurat_obj <- SetDatExpr(
  seurat_obj,
  group_name = target_celltype, 
  group.by='cell_type_final',
  assay = 'RNA',
  slot = 'data'
)

#==================== 4.====================
seurat_obj <- TestSoftPowers(
  seurat_obj,
  powers = c(seq(1, 10, by = 1), seq(12, 30, by = 2)),
  networkType = 'unsigned'
)

plot_list <- PlotSoftPowers(seurat_obj)
p_soft <- wrap_plots(plot_list, ncol=2)
pdf("hdWGCNA/plots/01_SoftPower_Selection.pdf", width = 12, height = 5)
print(p_soft)
dev.off()

power_table <- GetPowerTable(seurat_obj)
write.csv(power_table, file = "hdWGCNA/tables/SoftPower_Table.csv", row.names = F)
head(power_table)

seurat_obj <- ConstructNetwork(
  seurat_obj,
  soft_power = 12, 
  tom_outdir = "hdWGCNA/network_files/TOM",
  tom_name = 'Tumor_Epi', 
  overwrite_tom = TRUE
)


pdf("hdWGCNA/plots/02_Module_Dendrogram.pdf", width = 14, height = 6)
PlotDendrogram(seurat_obj, main='')
dev.off()


seurat_obj <- ModuleEigengenes(
  seurat_obj,
  group.by.vars="orig.ident"
)

hMEs <- GetMEs(seurat_obj)
write.csv(as.data.frame(hMEs), "hdWGCNA/tables/hME_Module_Eigengenes.csv", row.names = T)


seurat_obj <- ModuleConnectivity(
  seurat_obj,
  group.by = 'cell_type_final', 
  group_name = target_celltype
)


seurat_obj <- ResetModuleNames(
  seurat_obj,
  new_name = "TumorEpi_MOD"
)

p_kme <- PlotKMEs(seurat_obj, ncol=4)
pdf("hdWGCNA/plots/03_Module_kME_Gene_Rank.pdf", width = 16, height = 12)
print(p_kme)
dev.off()


modules <- GetModules(seurat_obj) %>% 
  subset(module != 'grey')
write.csv(modules, "hdWGCNA/tables/Gene_Module_Assignment.csv", row.names = F)
head(modules[,1:6])

hub_df <- GetHubGenes(seurat_obj, n_hubs = 20)
write.csv(hub_df, "hdWGCNA/tables/Top20_HubGenes_PerModule.csv", row.names = F)
head(hub_df)

hub_df <- GetHubGenes(seurat_obj, n_hubs = 50)
write.csv(hub_df, "hdWGCNA/tables/Top50_HubGenes_PerModule.csv", row.names = F)
head(hub_df)


saveRDS(seurat_obj, file = 'hdWGCNA/hdWGCNA_TumorEpithelial_object.rds')


seurat_obj <- readRDS("hdWGCNA/hdWGCNA_TumorEpithelial_object.rds")
#==================== 6.  UCell ====================
library(UCell)
seurat_obj <- ModuleExprScore(
  seurat_obj,
  n_genes = 25,
  method='UCell'
)

# UAMP
plot_list <- ModuleFeaturePlot(
  seurat_obj,
  features='hMEs',
  order=TRUE
)
p_hme_umap <- wrap_plots(plot_list, ncol=4)
pdf("hdWGCNA/plots/04_Module_hME_UMAP.pdf", width = 16, height = 10)
print(p_hme_umap)
dev.off()


plot_list <- ModuleFeaturePlot(
  seurat_obj,
  features='scores',
  order='shuffle',
  ucell = TRUE
)
p_hubscore_umap <- wrap_plots(plot_list, ncol=4)
pdf("hdWGCNA/plots/05_HubScore_UMAP.pdf", width = 16, height = 10)
print(p_hubscore_umap)
dev.off()


seurat_obj$cluster <- do.call(rbind, strsplit(as.character(seurat_obj$orig.ident), ' '))[,1]
pdf("hdWGCNA/plots/06_Module_RadarPlot_Sample.pdf", width = 10, height = 8)
ModuleRadarPlot(
  seurat_obj,
  group.by = 'cluster',
  barcodes = seurat_obj@meta.data %>% 
    subset(cell_type_final == target_celltype) %>% 
    rownames(),
  axis.label.size=4,
  grid.label.size=4
)
dev.off()


pdf("hdWGCNA/plots/07_Module_Correlation_Heatmap.pdf", width = 9, height = 8)
ModuleCorrelogram(seurat_obj)
dev.off()


MEs <- GetMEs(seurat_obj, harmonized=TRUE)
modules <- GetModules(seurat_obj)
mods <- levels(modules$module); mods <- mods[mods != 'grey']
seurat_obj@meta.data <- cbind(seurat_obj@meta.data, MEs)

p_dot <- DotPlot(seurat_obj, features=mods, group.by = 'cell_type_final')
p_dot <- p_dot +
  RotatedAxis() +
  scale_color_gradient2(high='red', mid='grey95', low='blue')
pdf("hdWGCNA/plots/08_Module_DotPlot.pdf", width = 10, height = 5)
print(p_dot)
dev.off()


ModuleNetworkPlot(
  seurat_obj, 
  outdir='hdWGCNA/network_files/TumorEpi_ModuleNetworks',
  n_inner = 20,
  n_outer = 30,
  n_conns = Inf,
  plot_size=c(10,10),
  vertex.label.cex=1
)






options(future.globals.maxSize = 25 * 1024^3)
future::plan("sequential")

set.seed(123456)
pdf("hdWGCNA/plots/09_AllModule_HubGene_Network.pdf", width = 14, height = 14)
HubGeneNetworkPlot(
  seurat_obj,
  n_hubs = 10,        
  n_other = 20,       
  edge_prop = 0.5,   
  mods = 'all',

)
dev.off()
library(igraph)
# ========== 2.  ==========
set.seed(123456)
net_graph <- HubGeneNetworkPlot(
  seurat_obj,
  n_hubs = 10,
  n_other = 20,
  edge_prop = 0.5,
  mods = 'all',
  return_graph = TRUE 
)

# ========== 3. ==========
library(igraph)

node_table <- igraph::as_data_frame(net_graph, what = "vertices")
edge_table <- igraph::as_data_frame(net_graph, what = "edges")



write.csv(node_table, "hdWGCNA/plots/HubNetwork_Nodes.csv", row.names = F, fileEncoding = "UTF-8")
write.csv(edge_filter, "hdWGCNA/plots/HubNetwork_Edges.csv", row.names = F, fileEncoding = "UTF-8")

library(dplyr)


node_df <- read.csv("hdWGCNA/plots/HubNetwork_Nodes.csv", fileEncoding = "UTF-8")
edge_df <- read.csv("hdWGCNA/plots/HubNetwork_Edges.csv", fileEncoding = "UTF-8")


hub_genes <- node_df %>% filter(geneset == "hub") %>% pull(name)

edge_filter <- edge_df %>%
  filter(
    (from %in% hub_genes) | (to %in% hub_genes),
    value > 0.5
  )

write.csv(
  edge_filter,
  "hdWGCNA/plots/HubNetwork_Edges_HubInvolved_Val0.5.csv",
  row.names = FALSE,
  fileEncoding = "UTF-8"
)





seurat_obj <- RunModuleUMAP(
  seurat_obj,
  n_hubs = 20,
  n_neighbors=30,
  min_dist=0.1
)
umap_df <- GetModuleUMAP(seurat_obj)

write.csv(
  umap_df,
  file = "hdWGCNA/network_files/Module_Gene_UMAP_AllGenes.csv",
  row.names = FALSE
)

top_hub_genes <- umap_df %>%
  group_by(module) %>%
  slice_max(order_by = kME, n = 20) %>%
  ungroup()


write.csv(
  top_hub_genes,
  file = "hdWGCNA/network_files/Module_Top20_HubGenes_UMAP.csv",
  row.names = FALSE
)

p_module_umap <- ggplot(umap_df, aes(x=UMAP1, y=UMAP2)) +
  geom_point(
    color=umap_df$color,
    size=umap_df$kME*2,
    alpha = 0.7
  ) +

  geom_text(
    data = top_hub_genes,
    aes(label = gene),
    size = 3.2,
    check_overlap = TRUE,  
    fontface = "bold"
  ) +
  umap_theme()

pdf("hdWGCNA/plots/11_Module_Gene_UMAP.pdf", width = 12, height = 10)
print(p_module_umap)
dev.off()

pdf("hdWGCNA/plots/12_Module_Connectivity_Network.pdf", width = 12, height = 10)
ModuleUMAPPlot(
  seurat_obj,
  edge.alpha=0.25,
  sample_edges=TRUE,
  edge_prop=0.1,
  label_hubs=2 ,
  keep_grey_edges=FALSE
)
dev.off()

library(hdWGCNA)
library(enrichR)
library(GeneOverlap)


seurat_obj <-  readRDS("hdWGCNA/hdWGCNA_TumorEpithelial_object.rds")
dbs <- c('GO_Biological_Process_2026',
         'GO_Cellular_Component_2023',
         'GO_Molecular_Function_2023')

seurat_obj <- RunEnrichr(
  seurat_obj,
  dbs=dbs,
  max_genes = 100
)
enrich_df <- GetEnrichrTable(seurat_obj)
write.csv(enrich_df, "hdWGCNA/tables/Module_Enrichr_Result.csv", row.names = F)
head(enrich_df)

EnrichrBarPlot(
  seurat_obj,
  outdir = "hdWGCNA/enrichment_plots",
  n_terms = 10,
  plot_size = c(5,7),
  logscale=TRUE
)

p_enrich_dot <- EnrichrDotPlot(
  seurat_obj,
  mods = "all",
  database = "GO_Biological_Process_2026",
  n_terms=2,
  term_size=8,
  p_adj = FALSE
)  + scale_color_stepsn(colors=rev(viridis::magma(256)))
pdf("hdWGCNA/plots/13_Module_GO_BP_DotPlot.pdf", width = 14, height = 9)
print(p_enrich_dot)
dev.off()



#GSEA
library(hdWGCNA)
library(fgsea)
library(stringr)
library(dplyr)
library(patchwork)
library(purrr)
library(tidyr)
library(ggplot2)


while(dev.cur() > 1){
  dev.off()
}


dir.create("hdWGCNA/tables", recursive = TRUE, showWarnings = FALSE)
dir.create("hdWGCNA/plots", recursive = TRUE, showWarnings = FALSE)


get_gsea_curve <- function(stats, pathway_name, pathway_genes){
  set.seed(123)
  idx <- match(pathway_genes, names(stats))
  idx <- idx[!is.na(idx)]
  idx <- sort(idx)
  n_total <- length(stats)
  x <- c(0, idx, n_total)
  enrichment_score <- numeric(length(x))
  hits_total <- length(idx)
  misses_total <- n_total - hits_total
  score <- 0
  for(i in seq_along(x)){
    pos <- x[i]
    hit_cnt <- sum(idx <= pos)
    miss_cnt <- pos - hit_cnt
    score <- hit_cnt / hits_total - miss_cnt / misses_total
    enrichment_score[i] <- score
  }
  tibble(
    rank = x,
    enrichment_score = enrichment_score,
    pathway = pathway_name
  )
}


get_gsea_gene_pos <- function(pathway_name, pathway_genes, stats){
  pos <- match(pathway_genes, names(stats))
  pos <- pos[!is.na(pos)]
  tibble(
    rank = pos,
    pathway = pathway_name
  )
}

mod_list <- c("TumorEpi_MOD1", "TumorEpi_MOD2", "TumorEpi_MOD3", "TumorEpi_MOD4","TumorEpi_MOD5")
topN <- 6   
go_pathways <- gmtPathways("GO_Biological_Process_2026.txt")
names(go_pathways) <- str_replace(names(go_pathways), " \\s*\\([^\\)]+\\)", "")


for(cur_mod in mod_list){

  
  modules <- GetModules(seurat_obj) %>% filter(module != "grey")
  mod_sub <- modules %>% filter(module == cur_mod)
  
 
  gene_kme <- mod_sub %>% dplyr::select(gene_name, all_of(paste0("kME_", cur_mod)))
  ranks <- gene_kme[[2]]
  names(ranks) <- gene_kme$gene_name
  ranks <- sort(ranks, decreasing = TRUE)
  
  # GSEA
  gsea_res <- fgsea(
    pathways = go_pathways,
    stats = ranks,
    minSize = 3,
    maxSize = 500
  )
  

  sig_down <- gsea_res %>% filter(padj < 0.05, NES < 0) %>% slice_min(NES, n = topN)
  sig_up   <- gsea_res %>% filter(padj < 0.05, NES > 0) %>% slice_max(NES, n = topN)
  

  p_down_curve <- NULL; p_down_pos <- NULL
  p_up_curve   <- NULL; p_up_pos   <- NULL
  
  # ---------------- 
  if(nrow(sig_down) > 0){
    curve_down <- map_dfr(sig_down$pathway, ~get_gsea_curve(ranks, .x, go_pathways[[.x]]))
    pos_down   <- map_dfr(sig_down$pathway, ~get_gsea_gene_pos(.x, go_pathways[[.x]], ranks))
    
    p_down_curve <- ggplot(curve_down, aes(x = rank, y = enrichment_score, color = pathway)) +
      geom_line(linewidth = 1.1) +
      geom_hline(yintercept = 0, linetype = "solid", linewidth = 0.3) +
      labs(title = "Enriched in low kME group", x = "Rank", y = "Running Enrichment Score", color = "GO Pathway") +
      theme_bw() +
      theme(legend.position = "top", legend.text = element_text(size = 7), plot.title = element_text(hjust = 0.5))
    
    p_down_pos <- ggplot(pos_down, aes(x = rank, color = pathway)) +
      geom_vline(aes(xintercept = rank), alpha = 0.65, linewidth = 0.3) +
      ylim(-0.5, 0.5) +
      theme_bw() +
      theme(legend.position = "none",
            axis.title.x = element_blank(), axis.text.x = element_blank(), axis.ticks.x = element_blank(),
            axis.title.y = element_blank(), axis.text.y = element_blank(), axis.ticks.y = element_blank(),
            panel.grid = element_blank())
  }
  
  # --------------------------------
  if(nrow(sig_up) > 0){
    curve_up <- map_dfr(sig_up$pathway, ~get_gsea_curve(ranks, .x, go_pathways[[.x]]))
    pos_up   <- map_dfr(sig_up$pathway, ~get_gsea_gene_pos(.x, go_pathways[[.x]], ranks))
    
    p_up_curve <- ggplot(curve_up, aes(x = rank, y = enrichment_score, color = pathway)) +
      geom_line(linewidth = 1.1) +
      geom_hline(yintercept = 0, linetype = "solid", linewidth = 0.3) +
      labs(title = "Enriched in high kME group", x = "Rank", y = "Running Enrichment Score", color = "GO Pathway") +
      theme_bw() +
      theme(legend.position = "top", legend.text = element_text(size = 7), plot.title = element_text(hjust = 0.5))
    
    p_up_pos <- ggplot(pos_up, aes(x = rank, color = pathway)) +
      geom_vline(aes(xintercept = rank), alpha = 0.65, linewidth = 0.3) +
      ylim(-0.5, 0.5) +
      theme_bw() +
      theme(legend.position = "none",
            axis.title.x = element_blank(), axis.text.x = element_blank(), axis.ticks.x = element_blank(),
            axis.title.y = element_blank(), axis.text.y = element_blank(), axis.ticks.y = element_blank(),
            panel.grid = element_blank())
  }
  
  # --------------------------------
  if(!is.null(p_down_curve) & !is.null(p_up_curve)){
    top_row  <- p_down_curve + p_up_curve
    bot_row  <- p_down_pos + p_up_pos
    p_total  <- (top_row / bot_row) + plot_layout(heights = c(4, 1))
  }else if(!is.null(p_down_curve)){
    p_total  <- p_down_curve / p_down_pos + plot_layout(heights = c(4, 1))
  }else if(!is.null(p_up_curve)){
    p_total  <- p_up_curve / p_up_pos + plot_layout(heights = c(4, 1))
  }else{
    gsea_export <- gsea_res %>% rowwise() %>% mutate(leadingEdge = paste(leadingEdge, collapse = ";")) %>% ungroup
    write.csv(gsea_export, paste0("hdWGCNA/tables/", cur_mod, "_GSEA_AllResult.csv"), row.names = F)
    next
  }
  
  ggsave(
    filename = paste0("hdWGCNA/plots/15_", cur_mod, "_GSEA_UpDown_Both.pdf"),
    plot = p_total,
    width = 25,
    height = 10,
    dpi = 300,
    device = cairo_pdf
  )
)
  
  gsea_export <- gsea_res %>% 
    rowwise() %>% 
    mutate(leadingEdge = paste(leadingEdge, collapse = ";")) %>% 
    ungroup
  write.csv(gsea_export, paste0("hdWGCNA/tables/", cur_mod, "_GSEA_AllResult.csv"), row.names = F)
}






#==================== 9. TF ====================
library(igraph)
library(JASPAR2024)
library(motifmatchr)
library(TFBSTools)
library(EnsDb.Hsapiens.v86)
library(BSgenome.Hsapiens.UCSC.hg38)
library(GenomicRanges)
library(xgboost)
library(RSQLite)
library(hdWGCNA)
library(ggplot2)
library(patchwork)
library(dplyr)
library(tidyr)


options(future.globals.maxSize = 25 * 1024^3)
future::plan("sequential")

target_celltype <- "Tumor Epithelial Cells"
seurat_obj <- readRDS("hdWGCNA/hdWGCNA_TumorEpithelial_object.rds")


jaspar <- JASPAR2024()
sq24 <- dbConnect(SQLite(), db(jaspar))
pfm_core <- TFBSTools::getMatrixSet(
  sq24,
  list(
    species = "Homo sapiens",  
    collection = "CORE"
  )
)
pfm_core <- pfm_core[!duplicated(names(pfm_core))]
dbDisconnect(sq24)


seurat_obj <- MotifScan(
  seurat_obj,
  species_genome = 'hg38',
  pfm = pfm_core,
  EnsDb = EnsDb.Hsapiens.v86
)

motif_df <- GetMotifs(seurat_obj)
write.csv(motif_df, "hdWGCNA/tables/TF_Motif_Scan_Result.csv", row.names = F)
tf_genes <- unique(motif_df$gene_name)
modules_all <- GetModules(seurat_obj)
nongrey_genes <- subset(modules_all, module != 'grey') %>% .$gene_name
genes_use <- unique(c(tf_genes, nongrey_genes))

seurat_obj <- SetWGCNAGenes(seurat_obj, genes_use)


seurat_obj <- SetDatExpr(
  seurat_obj,
  group.by = 'cell_type_final',
  group_name = target_celltype,
  assay = "RNA"
)


model_params <- list(
  objective = 'reg:squarederror',
  max_depth = 2,   # 1→2，
  eta = 0.1,
  nthread=16,
  alpha=0.1        # 0.5→0.1，
)


seurat_obj <- ConstructTFNetwork(seurat_obj, model_params)
results <- GetTFNetwork(seurat_obj)
write.csv(results, "hdWGCNA/tables/TF_Network_Regulon.csv", row.names = F)
head(results)


seurat_obj <- AssignTFRegulons(
  seurat_obj,
  strategy = "A",
  reg_thresh = 0.001,  
  n_tfs = 50           
  )

# ==========================================

seurat_obj <- AssignTFRegulons(
  seurat_obj,
  strategy = "A",
  reg_thresh = 0.001,  
  n_tfs = 50           
)

# ===================== =====================

tf_net_full <- GetTFNetwork(seurat_obj)


tf_target_raw <- tf_net_full[tf_net_full$tf %in% c("TP53", "MYC"), ]


tf_target_raw$TF_Group <- dplyr::case_when(
  tf_target_raw$tf == "TP53" & tf_target_raw$Cor > 0 ~ "TP53_pos",
  tf_target_raw$tf == "TP53" & tf_target_raw$Cor < 0 ~ "TP53_neg",
  tf_target_raw$tf == "MYC"  & tf_target_raw$Cor > 0 ~ "MYC_pos",
  tf_target_raw$tf == "MYC"  & tf_target_raw$Cor < 0 ~ "MYC_neg",
  TRUE ~ "Other_TF"
)


all_tf_target_df <- subset(tf_target_raw, TF_Group != "Other_TF")
colnames(all_tf_target_df)[colnames(all_tf_target_df) == "gene"] <- "target_gene"

all_tf_target_df <- all_tf_target_df[, c("tf", "target_gene", "Cor", "TF_Group")]
colnames(all_tf_target_df)[3] <- "cor" # 统一小写cor，和后续绘图变量名匹配


write.csv(all_tf_target_df, "hdWGCNA/tables/TP53_MYC_Regulon_TargetGenes.csv", row.names = F)


modules_all <- GetModules(seurat_obj)
all_tf_target_df <- dplyr::left_join(
  all_tf_target_df,
  modules_all[, c("gene_name", "module")],
  by = c("target_gene" = "gene_name")
)

tf_module_count <- all_tf_target_df %>%
  dplyr::filter(module != "grey") %>%
  dplyr::count(TF_Group, module)
write.csv(tf_module_count, "hdWGCNA/tables/TF_Target_Module_Intersect.csv", row.names = F)


gocol_full <- c("#C6307C", "#D0AFC4", "#4991C1", "#FE7F0E", "#89558D",
                "#AFC2D9", "#435B95", "#79B99D", "#D1D097", "#C4B6D0",
                "#B4C8E1", "#835B53")
p_tf_module_bar <- ggplot(tf_module_count, aes(x = TF_Group, y = n, fill = module)) +
  geom_col(position = "stack") +
  scale_fill_manual(values = gocol_full) +
  labs(x = "TF & Regulon Type", y = "Target Gene Count", fill = "WGCNA Module") +
  theme_bw() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

pdf("hdWGCNA/plots/16_0_TF_Target_WGCNA_Module_StackBar.pdf", width = 12, height = 6)
print(p_tf_module_bar)
dev.off()


seurat_obj <- RegulonScores(
  seurat_obj,
  target_type = 'positive',
  ncores = 8,
  maxRank = 5000
)
seurat_obj <- RegulonScores(
  seurat_obj,
  target_type = 'negative',
  cor_thresh = -0.01,
  ncores = 8,
  maxRank = 5000
)


pos_regulon_scores <- GetRegulonScores(seurat_obj, target_type='positive')
neg_regulon_scores <- GetRegulonScores(seurat_obj, target_type='negative')



pos_regulon_scores <- GetRegulonScores(seurat_obj, target_type='positive')
neg_regulon_scores <- GetRegulonScores(seurat_obj, target_type='negative')

score_df <- data.frame(
  TP53_pos = pos_regulon_scores[,"TP53"],
  MYC_pos = pos_regulon_scores[,"MYC"],
  TP53_neg = neg_regulon_scores[,"TP53"],
  MYC_neg = neg_regulon_scores[,"MYC"]
) %>% pivot_longer(cols=everything(), names_to="TF_Type", values_to="Regulatory_Score")

p_score_hist <- ggplot(score_df, aes(x=Regulatory_Score, fill=TF_Type)) +
  geom_histogram(alpha=0.7, bins=50) +
  geom_vline(xintercept=0, linetype="dashed", color="black") +
  labs(x="AUCell Regulatory Score", y="Cell Count",
       caption = "Low baseline score caused by single-cell dropout effect") +
  theme_bw()
pdf("hdWGCNA/plots/16_1_RegulatoryScore_Distribution_Hist.pdf", width=10, height=5)
print(p_score_hist)
dev.off()


p1 <- RegulonBarPlot(seurat_obj, selected_tf='TP53', cutoff=0.01)
p2 <- RegulonBarPlot(seurat_obj, selected_tf='MYC', cutoff=0.01)
p_tf_bar <- p1 | p2

p_combined_bar_hist <- (p_score_hist / p_tf_bar) + plot_layout(heights = c(1,4))
pdf("hdWGCNA/plots/16_TF_Regulon_BarPlot_Fixed1.pdf", width = 20, height = 18)
print(p_combined_bar_hist)
dev.off()


pos_regulon_scores <- GetRegulonScores(seurat_obj, target_type='positive')
neg_regulon_scores <- GetRegulonScores(seurat_obj, target_type='negative')

# ===================== 6. =====================
# MYC
cur_tf <- 'MYC'
seurat_obj$pos_regulon_score <- pos_regulon_scores[,cur_tf]
seurat_obj$neg_regulon_score <- neg_regulon_scores[,cur_tf]
p1 <- FeaturePlot(seurat_obj, feature=cur_tf) + umap_theme()
p2 <- FeaturePlot(seurat_obj, feature='pos_regulon_score', cols=c('lightgrey', 'red')) + umap_theme()
p3 <- FeaturePlot(seurat_obj, feature='neg_regulon_score', cols=c('lightgrey', 'seagreen')) + umap_theme()
p_tf_feat_myc <- p1 | p2 | p3
pdf("hdWGCNA/plots/17_MYC_Regulon_FeaturePlot_Fixed.pdf", width = 15, height = 5)
print(p_tf_feat_myc)
dev.off()

# TP53 
cur_tf2 <- 'TP53'
seurat_obj$pos_regulon_score_tp53 <- pos_regulon_scores[,cur_tf2]
seurat_obj$neg_regulon_score_tp53 <- neg_regulon_scores[,cur_tf2]
pA <- FeaturePlot(seurat_obj, feature=cur_tf2) + umap_theme()
pB <- FeaturePlot(seurat_obj, feature='pos_regulon_score_tp53', cols=c('lightgrey', 'red')) + umap_theme()
pC <- FeaturePlot(seurat_obj, feature='neg_regulon_score_tp53', cols=c('lightgrey', 'seagreen')) + umap_theme()
p_tf_feat_tp53 <- pA | pB | pC
pdf("hdWGCNA/plots/17_TP53_Regulon_FeaturePlot_Fixed.pdf", width = 15, height = 5)
print(p_tf_feat_tp53)
dev.off()

# ===================== 7. TF=====================
# MYC
pdf("hdWGCNA/plots/18_MYC_TF_Network_Depth1_Fixed.pdf", width = 10, height = 10)
p <- TFNetworkPlot(seurat_obj, selected_tfs = cur_tf)
print(p)
dev.off()

# TP53
cur_tf2 <- "TP53"
pdf("hdWGCNA/plots/18_TP53_TF_Network_Depth1_Fixed.pdf", width = 10, height = 10)
p <- TFNetworkPlot(seurat_obj, selected_tfs = cur_tf2)
print(p)
dev.off()

# MYC
p1 <- TFNetworkPlot(seurat_obj, selected_tfs=cur_tf, depth=1, no_labels=TRUE)
p2 <- TFNetworkPlot(seurat_obj, selected_tfs=cur_tf, depth=2, no_labels=TRUE)
p3 <- TFNetworkPlot(seurat_obj, selected_tfs=cur_tf, depth=3, no_labels=TRUE)
p_tf_depth_myc <- p1 | p2 | p3
pdf("hdWGCNA/plots/19_MYC_Network_Depth_1-3_Fixed.pdf", width = 30, height = 10)
print(p_tf_depth_myc)
dev.off()

# TP53
pA1 <- TFNetworkPlot(seurat_obj, selected_tfs=cur_tf2, depth=1, no_labels=TRUE)
pA2 <- TFNetworkPlot(seurat_obj, selected_tfs=cur_tf2, depth=2, no_labels=TRUE)
pA3 <- TFNetworkPlot(seurat_obj, selected_tfs=cur_tf2, depth=3, no_labels=TRUE)
p_tf_depth_tp53 <- pA1 | pA2 | pA3
pdf("hdWGCNA/plots/19_TP53_Network_Depth_1-3_Fixed.pdf", width = 30, height = 10)
print(p_tf_depth_tp53)
dev.off()


library(ggplot2)
library(patchwork)
library(dplyr)
library(tidyr)

# ===================== =====================
gocol_full <- c("#C6307C", "#D0AFC4", "#4991C1", "#FE7F0E", "#89558D",
                "#AFC2D9", "#435B95", "#79B99D", "#D1D097", "#C4B6D0",
                "#B4C8E1", "#835B53")

#======================================================================
tf_module_count <- all_tf_target_df %>%
  dplyr::filter(module != "grey") %>%
  dplyr::count(TF_Group, module)

p_stack_bar <- ggplot(tf_module_count, aes(x = TF_Group, y = n, fill = module)) +
  geom_col(position = "stack") +
  scale_fill_manual(values = gocol_full) +
  labs(
    x = "TF & Regulation Type",
    y = "Number of target genes",
    fill = "WGCNA Module"
  ) +
  theme_bw() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

pdf("hdWGCNA/plots/TF_Target_Module_StackBar.pdf", width = 11, height = 5)
print(p_stack_bar)
dev.off()

#======================================================================


me_df <- seurat_obj@misc[["Tumor Epithelial Cells"]]$MEs
me_df$cell <- rownames(me_df)   

# 2. 构建regulon分数表格
score_cell_df <- data.frame(
  cell = rownames(pos_regulon_scores),
  TP53_pos = pos_regulon_scores[, "TP53"],
  MYC_pos  = pos_regulon_scores[, "MYC"],
  TP53_neg = neg_regulon_scores[, "TP53"],
  MYC_neg  = neg_regulon_scores[, "MYC"]
)

comb_df <- dplyr::left_join(score_cell_df, me_df, by = "cell")



library(ggpubr)
p_corr <- ggscatter(comb_df,
                    x = "TumorEpi_MOD5",
                    y = "MYC_neg",
                    conf.int = TRUE,
                    cor.coef = TRUE,
                    cor.method = "pearson",
                    xlab = "MOD1 Module eigengene score",
                    ylab = "MYC negative regulon score")+  
  geom_smooth(method = "lm", se = TRUE, color = "red", fill = "red", alpha = 0.2)

pdf("hdWGCNA/plots/MOD5_MYC_neg_corr.pdf", width = 6, height = 5)
print(p_corr)
dev.off()


saveRDS(seurat_obj, file = 'hdWGCNA/hdWGCNA_TumorEpithelial_Final_TF_Fixed.rds')










combined <- readRDS("HCC_final_annotated.rds")
table(combined$cell_type_final)

library(Seurat)
library(tidyverse)
library(patchwork)
library(harmony)
library(RColorBrewer)
library(SingleR)
library(celldex)
library(ComplexHeatmap)
library(circlize)
library(tibble)

ref <- MonacoImmuneData()


sub_TNK <- subset(combined, subset = cell_type_final %in% c(
  "CD4+T Cells",
  "NK Cells",
  "CD8+T Cells",
  "T Cells"
))

keep_samples_TNK <- names(which(table(sub_TNK$orig.ident) >= 50))
sub_TNK <- sub_TNK[, sub_TNK$orig.ident %in% keep_samples_TNK]


sub_TNK[["RNA"]] <- split(sub_TNK[["RNA"]], f = sub_TNK$orig.ident)
sub_TNK <- NormalizeData(sub_TNK)
sub_TNK <- FindVariableFeatures(sub_TNK, nfeatures = 3000)
sub_TNK <- ScaleData(sub_TNK, vars.to.regress = c("nCount_RNA", "percent.mt"))

sub_TNK <- RunPCA(sub_TNK)
sub_TNK <- IntegrateLayers(object = sub_TNK, method = HarmonyIntegration, orig.reduction = "pca", new.reduction = "harmony", verbose=F)

sub_TNK <- FindNeighbors(sub_TNK, reduction = "harmony", dims = 1:15)
sub_TNK <- FindClusters(sub_TNK, resolution = 0.3)
sub_TNK <- RunUMAP(sub_TNK, dims = 1:15, reduction = "harmony")
sub_TNK <- JoinLayers(sub_TNK)

n_clusters_TNK <- length(unique(sub_TNK$seurat_clusters))
my_colors_TNK <- colorRampPalette(brewer.pal(12, "Paired"))(n_clusters_TNK)

p1 <- DimPlot(sub_TNK, reduction = "umap", group.by = "seurat_clusters", cols = my_colors_TNK, label = TRUE, repel = TRUE, label.size = 4.5) + ggtitle("T / NK Cell Subclusters") + NoLegend()
p2 <- DimPlot(sub_TNK, reduction = "umap", group.by = "dataset", label = F) + ggtitle("Dataset")
pdf("Cell_Subcluster_UMAP_T_NK.pdf", width=16, height=6)
print(p1 + p2)
dev.off()

# SingleR
assay_data_TNK <- GetAssayData(sub_TNK, layer = "data", assay = "RNA")
pred_TNK <- SingleR(test = assay_data_TNK, ref = ref, labels = ref$label.fine, clusters = sub_TNK$seurat_clusters)
sub_TNK$cell_type_immune <- pred_TNK$labels[match(sub_TNK$seurat_clusters, rownames(pred_TNK))]
table(sub_TNK$cell_type_immune)

DimPlot(sub_TNK, group.by = "cell_type_immune", label = TRUE, repel = TRUE, cols = my_colors_TNK) + ggtitle("T / NK Subtypes (SingleR Immune Annotation)")
ggsave("T_NK_SingleR_Annotation.pdf", width = 11, height = 7)


markers_TNK <- c("CD3D", "CD3E","CD3G","CD4","IL7R","CD8A","CD8B","ZBTB16","KLRB1","NCAM1","KLRD1","NKG7","GNLY","TRDC","TRGC1","TRGC2")
DotPlot(sub_TNK, features = markers_TNK, group.by = "seurat_clusters") + scale_colour_gradient(low = "lightgray", high = "red") + RotatedAxis()
ggsave("T_NK_Marker_DotPlot.pdf", width = 14, height = 7)

gene_modules <- list(
  Major = c("CD3G","CD3D","CD3E","CD4","CD8A","CD8B", "NCAM1", "KLRD1"),
  Naive = c("SELL", "LEF1","CCR7","TCF7"),
  Resident = c("CXCR6","ZNF683"),
  Effectors = c("GZMB","GZMK","CX3CR1","KLRG1"),
  T_helper = c("CXCL13", "IFNG","IL23R", "CXCR5","TOX"),
  Inhibitory = c("HAVCR2" , "PDCD1"),
  Treg = c("IL2RA", "FOXP3"),
  γδ_T  = c("TRDC", "TRGC1", "TRGC2"),
  NKT = c("ZBTB16","KLRB1")
)
Idents(sub_TNK) <- "cell_type_immune"
all_genes <- unique(unlist(gene_modules))
avg_exp <- AverageExpression(sub_TNK, features = all_genes, assays = "RNA", group.by = "cell_type_immune")$RNA
avg_exp <- as.matrix(avg_exp)
avg_exp <- t(scale(t(avg_exp)))

gene_to_group <- enframe(gene_modules, name = "Group", value = "Gene") %>% unnest(Gene)
gene_to_group <- gene_to_group[!duplicated(gene_to_group$Gene), ]
ordered_genes <- unlist(gene_modules)[unlist(gene_modules) %in% rownames(avg_exp)]
avg_exp <- avg_exp[ordered_genes, ]
row_anno <- factor(gene_to_group$Group[match(rownames(avg_exp), gene_to_group$Gene)], levels = names(gene_modules))

group_colors <- setNames(c("#1f77b4", "#ff7f0e", "#2ca02c", "#d62728", "#9467bd", "#8c564b", "#e377c2", "#7f7f7f", "#bcbd22"), names(gene_modules))
real_cell_types <- colnames(avg_exp)

pdf("T_Cell_Functional_Module_Heatmap.pdf", width=12, height=10)
Heatmap(
  avg_exp, name = "Z-score", cluster_rows = F, cluster_columns = F, row_split = row_anno, column_order = real_cell_types,
  col = colorRamp2(c(-2,0,2), c("#5E3C99","white","#E66101")),
  row_names_gp = gpar(fontsize=8), column_names_gp = gpar(fontsize=9),
  left_annotation = rowAnnotation(Module = row_anno, col = list(Module=group_colors))
)
dev.off()
saveRDS(sub_TNK, "HCC_Subset_Final_T_NK_Cells_Annotated.rds")

# ======================
#B cells
sub_B <- subset(combined, cell_type_final %in% c("B Cells","Plasma Cells"))
keep_samples_B <- names(which(table(sub_B$orig.ident) >= 50))
sub_B <- sub_B[, sub_B$orig.ident %in% keep_samples_B]

sub_B[["RNA"]] <- split(sub_B[["RNA"]], f = sub_B$orig.ident)
sub_B <- NormalizeData(sub_B) 
sub_B <- FindVariableFeatures(sub_B, nfeatures = 2000)
sub_B <- ScaleData(sub_B, vars.to.regress = c("nCount_RNA", "percent.mt"))

sub_B <- RunPCA(sub_B)
sub_B <- IntegrateLayers(object = sub_B, method = HarmonyIntegration, orig.reduction = "pca", new.reduction = "harmony", verbose = F)
sub_B <- FindNeighbors(sub_B, reduction = "harmony", dims = 1:10) 
sub_B <- FindClusters(sub_B, resolution = 0.3)
sub_B <- RunUMAP(sub_B, dims = 1:10, reduction = "harmony")
sub_B <- RunTSNE(sub_B, dims = 1:10, reduction = "harmony")
sub_B <- JoinLayers(sub_B)

ngroups_B <- length(unique(sub_B$seurat_clusters))
tableaucolors_B <- colorRampPalette(brewer.pal(13, "Paired"))(ngroups_B) 
DimPlot(sub_B, reduction = "umap", label = T, group.by = "seurat_clusters", cols = tableaucolors_B)
ggsave("B_cells_UMAP.pdf", width=8, height=6)


markers_B <- c("MS4A1","IGHM","IGHD","BCL6","AICDA","CD27","BANK1","IGHG1","BLK","SDC1","XBP1")
VlnPlot(sub_B, features = markers_B, stack = T, flip = T, group.by = "seurat_clusters") + NoLegend()
ggsave("B_cells_Marker_Vln.pdf", width=12, height=6)

# SingleR
assay_data_B <- GetAssayData(sub_B, layer = "data", assay = "RNA")
pred_B <- SingleR(test = assay_data_B, ref = ref, labels = ref$label.fine, clusters = sub_B$seurat_clusters)
sub_B$celltype_singleR <- pred_B$labels[match(sub_B$seurat_clusters, rownames(pred_B))]

DimPlot(sub_B, reduction = "umap", group.by = "celltype_singleR", label = T)
ggsave("B_cells_SingleR_Annotated_UMAP.pdf", width=9, height=6)
saveRDS(sub_B, file = "B_Plasma_sce.rds")

# ======================
# TAM
# ======================
sub_Myeloid <- subset(combined, cell_type_final %in% c(
  "Macrophages (TAM)","TAM M2","Monocytes","Neutrophils","Kupffer Cells"
))
keep_samples_M <- names(which(table(sub_Myeloid$orig.ident) >= 50))
sub_Myeloid <- sub_Myeloid[, sub_Myeloid$orig.ident %in% keep_samples_M]

sub_Myeloid[["RNA"]] <- split(sub_Myeloid[["RNA"]], f = sub_Myeloid$orig.ident)
sub_Myeloid <- NormalizeData(sub_Myeloid) 
sub_Myeloid <- FindVariableFeatures(sub_Myeloid, nfeatures = 2000)
sub_Myeloid <- ScaleData(sub_Myeloid, vars.to.regress = c("nCount_RNA", "percent.mt"))

sub_Myeloid <- RunPCA(sub_Myeloid)
sub_Myeloid <- IntegrateLayers(object = sub_Myeloid, method = HarmonyIntegration, orig.reduction = "pca", new.reduction = "harmony", verbose=F)
sub_Myeloid <- FindNeighbors(sub_Myeloid, reduction = "harmony", dims = 1:20) 
sub_Myeloid <- FindClusters(sub_Myeloid, resolution = 0.7)
sub_Myeloid <- RunUMAP(sub_Myeloid, dims = 1:15, reduction = "harmony")
sub_Myeloid <- RunTSNE(sub_Myeloid, dims = 1:15, reduction = "harmony")
sub_Myeloid <- JoinLayers(sub_Myeloid)

ngroups_M <- length(unique(sub_Myeloid$seurat_clusters))
tableaucolors_M <- colorRampPalette(brewer.pal(13, "Paired"))(ngroups_M) 
DimPlot(sub_Myeloid, reduction = "umap", label = T, group.by = "seurat_clusters", cols = tableaucolors_M)
ggsave("Myeloid_UMAP.pdf", width=9, height=6)


markers_M <- c("FCN1","S100A8","S100A9","IL1B","CCL4","CCL3","HLA-DPA1","HLA-DPB1","SELENOP","SPP1","MARCO","C1QC","CD1C","FCER1A","CD1A","BATF3","CLEC9A","TPSAB1","TPSB2")
DotPlot(sub_Myeloid, features = markers_M, group.by = "seurat_clusters") + RotatedAxis()
ggsave("Myeloid_Marker_DotPlot.pdf", width=16, height=8)

# SingleR
assay_data_M <- GetAssayData(sub_Myeloid, layer = "data", assay = "RNA")
pred_M <- SingleR(test = assay_data_M, ref = ref, labels = ref$label.fine, clusters = sub_Myeloid$seurat_clusters)
sub_Myeloid$celltype_singleR <- pred_M$labels[match(sub_Myeloid$seurat_clusters, rownames(pred_M))]

DimPlot(sub_Myeloid, reduction = "umap", group.by = "celltype_singleR", label = T)
ggsave("Myeloid_SingleR_Annotated_UMAP.pdf", width=10, height=6)
saveRDS(sub_Myeloid, file = "Myeloid_Immune_sce.rds")




###Cellchat#########
library(Seurat)
library(CellChat)
library(tidyverse)
library(patchwork)
library(ComplexHeatmap)
library(NMF)
library(ggalluvial)
library(reticulate)

# ======================
# 1. loadfile
# ======================
combined <- readRDS("HCC_final_annotated.rds")
sub_TNK <- readRDS("HCC_Subset_Final_T_NK_Cells_Annotated.rds")
sub_B <- readRDS("B_Plasma_sce.rds")
sub_Myeloid <- readRDS("Myeloid_Immune_sce.rds")

meta_total <- combined@meta.data


anno_TNK <- sub_TNK$SingleR_annot
anno_B <- sub_B$celltype_singleR
anno_Myeloid <- sub_Myeloid$celltype_singleR


bc_TNK <- rownames(sub_TNK@meta.data)
bc_B <- rownames(sub_B@meta.data)
bc_Myeloid <- rownames(sub_Myeloid@meta.data)


meta_total$fine_celltype <- as.character(meta_total$cell_type_final)


meta_total[bc_TNK, "fine_celltype"] <- anno_TNK
meta_total[bc_B, "fine_celltype"] <- anno_B
meta_total[bc_Myeloid, "fine_celltype"] <- anno_Myeloid



meta_total$major_celltype <- case_when(
  # 1. Hepatocyte
  str_detect(meta_total$fine_celltype, "Hepatocytes|Malignant Hepatocytes|Metabolic Hepatocytes") ~ "Hepatocytes",
  
  # 11. Epithelial_cell
  str_detect(meta_total$fine_celltype, "Tumor Epithelial Cells|Tumor") ~ "Tumor Epithelial_cells",
  
  # 2. Epithelial_cell
  str_detect(meta_total$fine_celltype, "Cholangiocytes|Cycling/Undifferentiated|Epithelial Cells") ~ "Epithelial_cells",
  
  # 3. Endothelial_cell
  str_detect(meta_total$fine_celltype, "Endothelial|Endothelial Cells|Endothelial_cells") ~ "Endothelial_Cells",
  
  # 4. T_cell
  str_detect(meta_total$fine_celltype, "T Cells|T_cells|CD4|CD8|gd T|Memory CD8|Non-Vd2 gd T|CD4+T Cells|CD8+T Cells") ~ "T_cells",
  
  # 5. NK_cell 
  str_detect(meta_total$fine_celltype, "NK_cell") ~ "NK_cells",
  
  # 6. B_cell
  str_detect(meta_total$fine_celltype, "B Cells|Plasma|Plasmablast|Pre-B|Pro-B|Non-switched memory B|Exhausted B cells|B_cell|Switched memory B cells") ~ "B_Cells",
  
  # 7. Dendritic_cell
  str_detect(meta_total$fine_celltype, "dendritic cells|DC|Plasmacytoid dendritic|Myeloid dendritic|Myeloid dendritic cells") ~ "Dendritic_Cells",
  
  # 8. Macrophage
  str_detect(meta_total$fine_celltype, "Macrophage|Macrophage(TAM)|TAM M2|Macrophages (TAM)") ~ "Macrophages",
  
  # 9. Monocyte
  str_detect(meta_total$fine_celltype, "Monocyte|Classical monocytes|Intermediate monocytes") ~ "Monocytes",
  
  # 10. Tissue_stem_cell
  str_detect(meta_total$fine_celltype, "Tissue_stem_cells") ~ "Tissue_stem_cells",
  
  
  # 12. iPs_cell
  str_detect(meta_total$fine_celltype, "iPS_cells") ~ "iPs_cell",
  # 13. HSCs
  str_detect(meta_total$fine_celltype, "HSCs") ~ "HSCs",
  
  TRUE ~ meta_total$fine_celltype
)


combined@meta.data <- meta_total


combined$fine_celltype <- combined$major_celltype
combined$major_celltype <- NULL


all_cell_labels <- unique(combined$fine_celltype)
combined$fine_celltype <- factor(combined$fine_celltype, levels = all_cell_labels)
combined$fine_celltype <- droplevels(combined$fine_celltype)
Idents(combined) <- "fine_celltype"


# Seurat5
data.input <- GetAssayData(combined, assay = "RNA", layer = "data")

barcode_order <- colnames(data.input)
meta_cc <- combined@meta.data[barcode_order, c("orig.ident", "fine_celltype")]


valid_cell_mask <- !is.na(meta_cc$fine_celltype)
data_filter <- data.input[, valid_cell_mask]
meta_filter <- meta_cc[valid_cell_mask, ]


group_vec <- as.character(meta_filter$fine_celltype)
unique_true_labels <- unique(group_vec)
group_fac <- factor(group_vec, levels = unique_true_labels)


cellchat <- createCellChat(object = data_filter, meta = meta_filter, group.by = "fine_celltype")
cellchat@idents <- group_fac


groupSize <- as.numeric(table(cellchat@idents))


CellChatDB <- CellChatDB.human
CellChatDB.use <- subsetDB(CellChatDB, search = "Secreted Signaling")
cellchat@DB <- CellChatDB.use


cellchat <- subsetData(cellchat)
cellchat <- identifyOverExpressedGenes(cellchat)
cellchat <- identifyOverExpressedInteractions(cellchat)


cellchat <- computeCommunProb(cellchat, type = "triMean")

cellchat <- filterCommunication(cellchat, min.cells = 10)
cellchat <- computeCommunProbPathway(cellchat)
cellchat <- aggregateNet(cellchat)


out_root <- "Total cell chat"

if (!dir.exists(out_root)) {
  dir.create(out_root, recursive = TRUE)
}

sub_dir <- file.path(out_root, "Pathway_LR_Contribution_Plots")
if (!dir.exists(sub_dir)) {
  dir.create(sub_dir, recursive = TRUE)
}

#######6
total_net_count <- cellchat@net$count
total_net_weight <- cellchat@net$weight

row_sum <- rowSums(total_net_count)
col_sum <- colSums(total_net_count)
cell_total <- row_sum + col_sum

keep_cells <- names(cell_total)[cell_total > 0]

plot_count_mat <- total_net_count[keep_cells, keep_cells, drop = FALSE]
plot_weight_mat <- total_net_weight[keep_cells, keep_cells, drop = FALSE]

gs_all <- groupSize
names(gs_all) <- levels(cellchat@idents)
plot_gs <- gs_all[keep_cells]

pdf(file.path(out_root, "01_Global_Net_Count_Strength.pdf"), width = 16, height = 8)
par(mfrow = c(1,2), xpd = TRUE)
netVisual_circle(plot_count_mat, vertex.weight = plot_gs, weight.scale = T, label.edge = F, vertex.label.cex = 1.05, title.name = "Total Number of L-R Interactions")
netVisual_circle(plot_weight_mat, vertex.weight = plot_gs, weight.scale = T, label.edge = F, vertex.label.cex = 1.05, title.name = "Total Interaction Strength")
dev.off()

mat_weight <- cellchat@net$weight
pdf(file.path(out_root, "02_SingleGroup_Sender_Circle.pdf"), width = 20, height = 16)
par(mfrow = c(4,4), xpd = TRUE)
for(i in 1:nrow(mat_weight)){
  mat_tmp <- matrix(0, nrow = nrow(mat_weight), ncol = ncol(mat_weight), dimnames = dimnames(mat_weight))
  mat_tmp[i,] <- mat_weight[i,]
  netVisual_circle(mat_tmp, vertex.weight = groupSize, weight.scale = T, edge.weight.max = max(mat_weight), title.name = rownames(mat_weight)[i])
}
dev.off()

# ======================
# 7. CXCL
path_cxcl <- "CXCL"

pdf(file.path(out_root, "03_CXCL_Pathway_Circle.pdf"), width = 11, height = 9)
netVisual_aggregate(cellchat, signaling = path_cxcl, layout = "circle")
dev.off()

pdf(file.path(out_root, "03_CXCL_Pathway_Chord_All.pdf"), width = 14, height = 10)
netVisual_aggregate(cellchat, signaling = path_cxcl, layout = "chord")
dev.off()
pdf(file.path(out_root, "03_CXCL_Pathway_Heatmap.pdf"), width = 12, height = 9)
netVisual_heatmap(cellchat, signaling = path_cxcl, color.heatmap = "Reds")
dev.off()
lr_cxcl <- extractEnrichedLR(cellchat, signaling = path_cxcl, geneLR.return = F)
lr_top1 <- lr_cxcl[1,]
pdf(file.path(out_root, "03_CXCL_TopLR_Single_Circle.pdf"), width = 11, height = 9)
netVisual_individual(cellchat, signaling = path_cxcl, pairLR.use = lr_top1, layout = "circle")
dev.off()

# ======================
pathways.show <- "CXCL"

pairLR.CXCL <- extractEnrichedLR(cellchat, signaling = pathways.show, geneLR.return = FALSE)

LR.show <- pairLR.CXCL[1, ]


vertex.receiver = seq(1, 4)
pdf(file.path(out_root, "03_CXCL_Top1_LR_Hierarchy_Plot.pdf"), width = 14, height = 9)
netVisual_individual(
  cellchat,
  signaling = pathways.show,
  pairLR.use = LR.show,
  vertex.receiver = vertex.receiver,
  layout = "hierarchy" 
)
dev.off()





## 7.2 VEGF
path_vegf <- "VEGF"
pdf(file.path(out_root, "04_VEGF_Pathway_Circle.pdf"), width = 11, height = 9)
netVisual_aggregate(cellchat, signaling = path_vegf, layout = "circle")
dev.off()
pdf(file.path(out_root, "04_VEGF_Pathway_Chord_All.pdf"), width = 14, height = 10)
netVisual_aggregate(cellchat, signaling = path_vegf, layout = "chord")
dev.off()

# ======================
# 8. 

total_cell <- length(levels(cellchat@idents))
all_target <- 1:total_cell


pdf(file.path(out_root, "05_CXCL_Bubble_AllTargets.pdf"), width = 15, height = 10)
netVisual_bubble(cellchat, targets.use = all_target, signaling = "CXCL", remove.isolate = F)
dev.off()

pdf(file.path(out_root, "05_CXCL_Gene_Chord_All.pdf"), width = 15, height = 11)
netVisual_chord_gene(cellchat, targets.use = all_target, signaling = "CXCL", lab.cex = 0.4, legend.pos.y = 32)
dev.off()


# ======================
# 9. 
cellchat <- netAnalysis_computeCentrality(cellchat, slot.name = "netP")


pdf(file.path(out_root, "06_CXCL_SignalingRole_Net.pdf"), width = 12, height = 5)
netAnalysis_signalingRole_network(cellchat, signaling = "CXCL", width = 9, height = 3, font.size = 11)
dev.off()

gg_global_scatter <- netAnalysis_signalingRole_scatter(cellchat)
gg_cxcl_scatter <- netAnalysis_signalingRole_scatter(cellchat, signaling = c("CXCL","CCL"))
ggsave(file.path(out_root, "06_Global_Send_Receive_Scatter.pdf"), gg_global_scatter, width = 8, height = 7, dpi = 300)
ggsave(file.path(out_root, "06_CXCL_CCL_Send_Receive_Scatter.pdf"), gg_cxcl_scatter, width = 8, height = 7, dpi = 300)


ht_out <- netAnalysis_signalingRole_heatmap(cellchat, pattern = "outgoing", width = 14, height = 10)
ht_in <- netAnalysis_signalingRole_heatmap(cellchat, pattern = "incoming", width = 14, height = 10)


pdf(file.path(out_root, "06_Outgoing_Signal_Heatmap.pdf"), width = 14, height = 10)
ComplexHeatmap::draw(ht_out)
dev.off()

pdf(file.path(out_root, "06_Incoming_Signal_Heatmap.pdf"), width = 14, height = 10)
ComplexHeatmap::draw(ht_in)
dev.off()

# ======================
# 10. 

if (!reticulate::py_module_available("umap")) {
  reticulate::py_install(packages = 'umap-learn')
}


all_pathways <- cellchat@netP$pathways
for(p in all_pathways){
  gg_contrib <- netAnalysis_contribution(cellchat, signaling = p)
  ggsave(file.path(sub_dir, paste0(p,"_LR_Contribution.pdf")), 
         gg_contrib, width = 7, height = 5, dpi = 300)
}

pathway_names <- cellchat@netP$pathways
calc_flow <- function(pname){
  if(!pname %in% names(cellchat@netP$prob)){
    return(0)
  }
  sum(cellchat@netP$prob[[pname]])
}
path_total_strength <- sapply(pathway_names, calc_flow)

flow_data <- data.frame(
  pathway = pathway_names,
  total_flow = path_total_strength
)
flow_data <- flow_data[order(flow_data$total_flow, decreasing = TRUE), ]


gg_path_flow <- ggplot(flow_data, aes(x = reorder(pathway, -total_flow), y = total_flow)) +
  geom_col(fill = "#2E86AB") +
  labs(x = "Signaling Pathway", y = "Total Interaction Strength") +
  theme_bw() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))
ggsave(file.path(out_root, "07_Global_Pathway_Total_Flow.pdf"), gg_path_flow, width = 13, height = 8, dpi = 300)



pathways.show <- c("CXCL")


cellchat <- netAnalysis_computeCentrality(cellchat, slot.name = "netP") 


pdf(file.path(out_root, "08_SignalingRole_Network_CXCL.pdf"), width = 12, height = 4)
netAnalysis_signalingRole_network(cellchat, signaling = pathways.show, width = 8, height = 2.5, font.size = 10)
dev.off()


gg1 <- netAnalysis_signalingRole_scatter(cellchat)
gg2 <- netAnalysis_signalingRole_scatter(cellchat, signaling = c("CXCL", "CCL"))
pdf(file.path(out_root, "09_SignalingRole_Scatter.pdf"), width = 14, height = 7)
print(gg1 + gg2)
dev.off()


ht1 <- netAnalysis_signalingRole_heatmap(cellchat, pattern = "outgoing")
ht2 <- netAnalysis_signalingRole_heatmap(cellchat, pattern = "incoming")
pdf(file.path(out_root, "10_SignalingRole_Heatmap.pdf"), width = 16, height = 10)
print(ht1 + ht2)
dev.off()

pdf(file.path(out_root, "11_SelectK_Outgoing.pdf"), width = 10, height = 6)
selectK(cellchat, pattern = "outgoing")
dev.off()
nPatterns = 3
cellchat <- identifyCommunicationPatterns(cellchat, pattern = "outgoing", k = nPatterns)

pdf(file.path(out_root, "12_RiverPlot_outgoing.pdf"), width = 14, height = 8)
netAnalysis_river(cellchat, pattern = "outgoing")
dev.off()


pdf(file.path(out_root, "12_DotPlot_Outgoing.pdf"), width = 14, height = 8)
netAnalysis_dot(cellchat, pattern = "outgoing")
dev.off()

# ==========
pdf(file.path(out_root, "13_SelectK_Incoming.pdf"), width = 10, height = 6)
selectK(cellchat, pattern = "incoming")
dev.off()
nPatterns = 5
cellchat <- identifyCommunicationPatterns(cellchat, pattern = "incoming", k = nPatterns)
# 
pdf(file.path(out_root, "14_RiverPlot_Incoming.pdf"), width = 14, height = 8)
netAnalysis_river(cellchat, pattern = "incoming")
dev.off()
# 
pdf(file.path(out_root, "14_DotPlot_Incoming.pdf"), width = 14, height = 8)
netAnalysis_dot(cellchat, pattern = "incoming")
dev.off()

saveRDS(cellchat, file.path(out_root, "HCC_Full_Immune_Tumor_CellChat_Final.rds"))