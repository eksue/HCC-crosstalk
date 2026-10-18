rm(list = ls())
gc()
# ==============================================
# 1. 安装&加载依赖包（首次运行执行）
# ==============================================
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

# ==============================================
# 2. 【关键】设置你的根目录（只改这里！和你原来完全一致）
# ==============================================
root_dir <- "E:/LJR肝细胞癌GEO单细胞数据"
setwd(root_dir)

# ==============================================
# 3. 读取并处理 GSE125449（双样本10X格式）
# ==============================================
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

# 合并Set1+Set2，统一命名
obj1 <- merge(set1, y = set2, add.cell.ids = c("Set1", "Set2"), project = "GSE125449")
obj1$dataset <- "GSE125449"

# ==============================================
# 4. 读取并处理 GSE149614（矩阵+metadata格式）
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
# 5. 读取并处理 GSE151530（单样本10X格式）
# ==============================================
obj3 <- read_10x(
  barcodes = "GSE151530/GSE151530_barcodes.tsv",
  genes = "GSE151530/GSE151530_genes.tsv",
  matrix = "GSE151530/GSE151530_matrix.mtx",
  sample_name = "GSE151530"
)
obj3$dataset <- "GSE151530"

# ==============================================
# 6. 统一质控过滤（肝癌单细胞通用标准，函数完全不变）
# ==============================================
process_qc <- function(obj){
  # 线粒体基因比例
  obj[["percent.mt"]] <- PercentageFeatureSet(obj, pattern = "^MT-")
  # 过滤低质量细胞
  obj <- subset(obj, subset = nFeature_RNA > 200 & nFeature_RNA < 5000 & percent.mt < 10)
  # 标准化+高变基因
  obj <- NormalizeData(obj) %>% FindVariableFeatures(nfeatures=2000)
  return(obj)
}

obj1 <- process_qc(obj1)
obj2 <- process_qc(obj2)
obj3 <- process_qc(obj3)

# ==============================================
# 7. Harmony批次校正
# ==============================================
# 第一步：基础merge合并三个对象（无文件名改动）
combined <- merge(obj1, y = c(obj2, obj3), project = "HCC_3_GEO")

# 全局归一化、全局高变基因、全局缩放
combined <- NormalizeData(combined)
combined <- FindVariableFeatures(combined, nfeatures = 2000)
combined <- ScaleData(combined, features = VariableFeatures(combined))

# 原始PCA
combined <- RunPCA(combined, npcs = 50, verbose = FALSE)

# Harmony校正，批次变量：dataset
combined <- RunHarmony(
  object = combined,
  group.by.vars = "dataset",
  reduction.use = "pca",
  dims.use = 1:30,
)

# ==============================================
# 8. 基于Harmony结果降维聚类（参数和你原始完全一致）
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

# =====================================================================
# 查看统计信息（输出文字完全不变）
# =====================================================================
cat("========== 合并去批次后数据信息 ==========\n")
cat("总基因数量：", nrow(combined), "\n")
cat("总细胞数量：", ncol(combined), "\n")
cat("========================================\n")
print(combined)

# 查看每个数据集贡献多少细胞
table(combined$dataset)

# =====================【核心：保存文件名完全沿用你原始名称，不改名】=====================
saveRDS(combined, "HCC_3_datasets_final.rds")







combined <- readRDS("HCC_3_datasets_final.rds")
# ==============================================
# SingleR+Marker+手动三合一注释｜Seurat v5最终兼容版
# ==============================================
library(Seurat)
library(tidyverse)
library(SingleR)
library(celldex)

DefaultAssay(combined) <- "RNA"
combined <- JoinLayers(combined)

hpca.se <- HumanPrimaryCellAtlasData()
# v5规范写法：不写layer=数字，直接全图层提取标准化data
expr.mat <- LayerData(combined, assay = "RNA")

pred <- SingleR(test = expr.mat, ref = hpca.se, labels = hpca.se$label.main)
combined$SingleR_annot <- pred$labels

# 2.Marker基因集
markers_manual <- c(
  "EPCAM", "KRT19", "PROM1","CD24",             # 上皮/肿瘤
  "PECAM1", "VWF","PTH1R","PTPRB","STAB2",       # 内皮
  "COL1A1","FGF7",                             # 成纤维
  "CD3D", "CD3E", "CD8A","PTPRC","CD4","CD2",  # T
  "NKG7", "GNLY", "FGFBP2",                      # NK
  "CD79A", "MS4A1", "IGHM",                    # B
  "CD68", "CD163", "LYZ", "CD14","MARCO",      # 髓系/巨噬
  "FOXP3","IL10","NOS2","PTPRC","NCAM1","TOP2A",
  "APOC3","APOC1","FBP1","PROM1","ALDH1A1","ASGR1","CYP2C19","CYP3A4",   #肝细胞
  "GFAP" ,"ACTA2","COL1A1","DCN" ,   #肝星状细胞
  "KRT7","CFTR"  #胆管细胞
)

VlnPlot(combined, features = markers_manual, stack = TRUE, flip = TRUE, group.by = "seurat_clusters") + NoLegend()
ggsave("Marker_Violin_Annot.pdf", width = 16, height = 10)


combined@meta.data[["seurat_clusters"]]
# 3.38簇精准手动注释（依据你的Marker表达）
# 0~42 一共43个聚类，labels严格对应43个字符串，末尾无多余逗号
combined$cell_type_final <- factor(
  combined$seurat_clusters,
  levels = 0:42,
  labels = c(
    "CD8+T Cells",                 #0  CD3/CD8/NKG7/GNLY+
    "T Cells",                    #1  CD3/CD4+
    "CD8+T Cells",                #2  CD8+
    "Endothelial Cells",          #3  PECAM1/VWF+内皮
    "Macrophages (TAM)",          #4  CD68/CD163+TAM
    "Macrophages (TAM)",          #5 CD68/CD163+TAM
    "HSCs",                       #6  COL1A1/DCN/FGF7+肝星状细胞
    "B Cells",                    #7  CD79A  B细胞浆细胞
    "Hepatocytes",                #8  APOC3/FABP1+正常肝细胞
    "T Cells",                    #9 CD3D/CD4+ T细胞
    "Hepatocytes",                #10 肝细胞
    "Epithelial Cells",           #11 上皮
    "Tumor Epithelial Cells",     #12  EPCAM/KRT19/PROM1+肿瘤上皮
    "Macrophages (TAM)",         #13 TAM
    "Epithelial Cells",          #14  上皮
    "Macrophages (TAM)",          #15  CD68/CD163+TAM
    "B Cells",                    #16 B
    "Hepatocytes",                #17 APOC3/APOC1
    "Tumor Epithelial Cells",     #18 EPCAM/KRT19+肿瘤上皮
    "Epithelial Cells",           #19 CD24
    "CD8+T Cells",               #20 CD3/CD8+常规杀伤
    "Macrophages (TAM)",          #21 LYZ
    "NK Cells",                   #22 NKG7/GNLY/FGFBP2+NK
    "Hepatocytes",                #23 APOC3/APOC1/CYP3A4
    "Macrophages (TAM)",          #24 CD68/CD163+TAM
    "Tumor Epithelial Cells",     #25 EPCAM/KRT19+肿瘤上皮
    "Macrophages (TAM)",          #26 CD163富集 M2型TAM
    "NK Cells",                   #27 NKG7/GNLY+NK
    "NK Cells",                   #28 NKG7/GNLY+NK
    "Hepatocytes",                #29 CYP3A4
    "NK Cells",          #30 CD68/CD163+TAM
    "Macrophages (TAM)",          #31 CD163富集 M2型TAM
    "CD8+T Cells",               #32 CD3/CD8+常规杀伤T
    "Macrophages (TAM)",          #33 CD68/CD163+TAM
    "HSCs",                       #34 DCN+肝星状（原注释内皮描述错误，DCN是HSC标志）
    "Macrophages (TAM)",          #35 CD68/CD163+TAM
    "Macrophages (TAM)",          #36 CD4/CD68
    "B Cells",                    #37 CD79A极高 浆细胞
    "B Cells",                    #38 CD79A极高 浆细胞
    "B Cells",                    #39 CD79A极高 浆细胞
    "CD4+T Cells",               #40 CD4/CD3D/CD3E
    "Hepatocytes",                #41 APOC系列 代谢型肝细胞
    "HSCs"                        #42 HSCs
  )
)

# 4.绘图
biocols <- scales::hue_pal()(length(unique(combined$cell_type_final)))
p_cluster <- DimPlot(combined, label = TRUE, group.by = "seurat_clusters", raster = FALSE) + ggtitle("Clusters")
p_final <- DimPlot(combined, label = TRUE, repel = TRUE, group.by = "cell_type_final", cols = biocols, raster = FALSE) + ggtitle("Final Annotation (SingleR+Marker+Manual)")
ggsave("Final_Annotation.pdf", plot = p_cluster + p_final, width = 18, height = 8, dpi = 300)
saveRDS(combined, "HCC_final_annotated.rds")
# 5.Marker热图
markers <- FindAllMarkers(combined, only.pos = TRUE, min.pct = 0.25, logfc.threshold = 0.25)
# 找所有聚类差异基因
colnames(markers)
head(markers)
saveRDS(markers, "HCC_final_marker.rds")
# 修正：分组列名是 cluster 不是 groups
top5_markers <- markers %>% 
  group_by(cluster) %>% 
  top_n(n = 5, wt = avg_log2FC)

# 绘制Top5 Marker热图
p_heatmap <- DoHeatmap(combined, features = top5_markers$gene, label = TRUE, raster = FALSE) + NoLegend()
ggsave("Cluster_Marker_Heatmap.pdf", plot = p_heatmap, width = 18, height = 12, dpi = 300)
ggsave("Cluster_Marker_Heatmap.png", plot = p_heatmap, width = 18, height = 12, dpi = 300)






options(stringsAsFactors = FALSE)
library(Seurat)
library(pheatmap)
library(RColorBrewer)
library(dplyr)

# ====================== 1 读取单细胞对象，提取每类细胞上调Marker ======================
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
  # 先提取所有上调Marker，后续再按Z-score精选Top20
  marker_list[[ct]] <- rownames(deg)
}

# 所有Marker基因取交集做平均表达矩阵
all_marker_genes <- unlist(marker_list)
expr_mat <- AverageExpression(
  combined,
  features = all_marker_genes,
  group.by = "cell_type_final",
  assays = "RNA"
)$RNA

# 按行做Z-score标准化（基因维度跨细胞类型归一）
expr_z <- t(scale(t(expr_mat)))
saveRDS(expr_mat,"HCC_DEGs.rds")

# ====================== 2 列注释配色 ======================
col_anno_df <- data.frame(CellType = colnames(expr_z))
rownames(col_anno_df) <- colnames(expr_z)
cell_type_vec <- colnames(expr_z)
ann_colors <- list(
  CellType = setNames(
    RColorBrewer::brewer.pal(n = length(cell_type_vec), name = "Set3"),
    cell_type_vec
  )
)

# ====================== 3 核心：每类细胞只保留本列Z-score TOP10基因 ======================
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
  # 改为TOP20
  g_top20 <- head(g_sorted, n = 5)
  final_gene_order <- c(final_gene_order, g_top20)
  block_lengths <- c(block_lengths, length(g_top20))
}

expr_z <- expr_z[final_gene_order, , drop = FALSE]

# 行注释列名统一为CellType，和顶部注释共用配色，自动合并图例
anno_vec <- rep(cell_order, times = block_lengths)
row_anno_df <- data.frame(CellType = anno_vec, row.names = final_gene_order)

# ====================== 4 绘图：保留上下双侧注释、单图例、色阶带刻度 ======================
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
  # 隐藏行注释标题文字，只留色块
  annotation_names_row = FALSE,
  # Z-score图例刻度标注
  legend_breaks = c(-1, 0, 1, 2, 3),
  legend_labels = c("-1", "0", "1", "2", "3"),
  main = "Top Marker Gene Z-score Heatmap"
)
dev.off()

message("✅ 绘图完成：Top5双侧注释热图已输出")

.


# ==============================
# T/NK重新聚类与重新注释
# ==============================

library(Seurat)
library(dplyr)
library(ggplot2)

DefaultAssay(combined)<-"RNA"

# 1. 提取T和NK
tnk<-subset(
  combined,
  subset=cell_type_final%in%c("T Cells","NK Cells")
)

cat("T/NK细胞数量：",ncol(tnk),"\n")
print(table(tnk$cell_type_final))

# 2. 重新标准化
tnk<-NormalizeData(
  tnk,
  normalization.method="LogNormalize",
  scale.factor=10000,
  verbose=FALSE
)

# 3. 高变基因
tnk<-FindVariableFeatures(
  tnk,
  selection.method="vst",
  nfeatures=2000,
  verbose=FALSE
)

# 4. Scale
tnk<-ScaleData(
  tnk,
  features=VariableFeatures(tnk),
  verbose=FALSE
)

# 5. PCA
tnk<-RunPCA(
  tnk,
  features=VariableFeatures(tnk),
  npcs=30,
  verbose=FALSE
)

# 6. 邻居与聚类
tnk<-FindNeighbors(
  tnk,
  dims=1:20,
  verbose=FALSE
)

tnk<-FindClusters(
  tnk,
  resolution=0.3,
  verbose=FALSE
)

# 7. UMAP
tnk<-RunUMAP(
  tnk,
  dims=1:20,
  verbose=FALSE
)

# 8. 看重新聚类结果
p1<-DimPlot(
  tnk,
  reduction="umap",
  group.by="seurat_clusters",
  label=TRUE,
  repel=TRUE
)

p2<-DimPlot(
  tnk,
  reduction="umap",
  group.by="cell_type_final"
)

print(p1+p2)

# ==============================
# 9. 找每个新cluster的marker
# ==============================

Idents(tnk)<-"seurat_clusters"

tnk_markers<-FindAllMarkers(
  tnk,
  only.pos=TRUE,
  min.pct=0.20,
  logfc.threshold=0.25,
  test.use="wilcox"
)

tnk_markers<-tnk_markers%>%
  dplyr::filter(
    !grepl("^MT-",gene),
    !grepl("^RPL",gene),
    !grepl("^RPS",gene)
  )

top10<-tnk_markers%>%
  dplyr::group_by(cluster)%>%
  dplyr::slice_max(
    order_by=avg_log2FC,
    n=10,
    with_ties=FALSE
  )%>%
  dplyr::ungroup()

write.csv(
  tnk_markers,
  "T_NK_recluster_all_markers.csv",
  row.names=FALSE
)

write.csv(
  top10,
  "T_NK_recluster_top10_markers.csv",
  row.names=FALSE
)

print(
  top10%>%
    dplyr::select(cluster,gene,avg_log2FC,pct.1,pct.2)
)

# ==============================
# 10. 用经典marker检查新cluster
# ==============================

check_genes<-c(
  # T lineage
  "TRAC","LCK","LAT","TRBC1","TRBC2","CD247",
  
  # NK lineage
  "FCGR3A","FCER1G","TYROBP","XCL1","XCL2",
  "KLRF1","GNLY","NKG7","PRF1","GZMB"
)

check_genes<-check_genes[
  check_genes%in%rownames(tnk)
]

p_dot_tnk<-DotPlot(
  tnk,
  features=check_genes,
  group.by="seurat_clusters",
  dot.scale=7
)+
  scale_colour_gradient(
    low="lightgray",
    high="red"
  )+
  RotatedAxis()+
  theme_classic()

print(p_dot_tnk)

ggsave(
  "T_NK_recluster_marker_DotPlot.pdf",
  p_dot_tnk,
  width=11,
  height=5,
  device=cairo_pdf
)






combined <- readRDS("HCC_final_annotated.rds")

# 先切换到RNA assay
DefaultAssay(combined) <- "RNA"

# 确认基因是否存在
markers <- c("EPCAM", "KRT8", "KRT19", "PECAM1", "VWF", "PTH1R",
             "PTPRB","STAB2",
             "COL3A1", "DCN", "CD3D", "CD3E", "CD2", 
             "KLRD1", "LYZ", "CD68", "CD79A", 
             "IGHM", "MS4A1","CYP3A4")

# 检查基因是否存在
markers <- markers[markers %in% rownames(combined)]
print(markers) # 显示实际存在的基因

# 绘制UMAP基因表达图（前5个基因，EPCAM/KRT8/KRT19）
p_umap_gene <- FeaturePlot(
  combined,
  features = markers[1:3], # 这里填你要展示的基因
  reduction = "umap",
  ncol = 3,
  cols = c("lightgrey", "#fc4e2a"), # 浅灰→橙红，好看的配色
  raster = FALSE # 矢量图，更清晰
)

# 保存高清PDF/PNG
ggsave("UMAP_Gene_Expression_Top3.pdf", plot = p_umap_gene, width = 18, height = 6, dpi = 300)
ggsave("UMAP_Gene_Expression_Top3.png", plot = p_umap_gene, width = 18, height = 6, dpi = 300)

# 绘制所有marker基因（分两排，每排4个）
p_umap_all <- FeaturePlot(
  combined,
  features = markers,
  reduction = "umap",
  ncol = 4,
  cols = c("lightgrey", "#377eb8"), # 浅灰→蓝色，也很好看
  raster = FALSE
)

print(p_umap_all)
ggsave("UMAP_Gene_Expression_All.pdf", plot = p_umap_all, width = 20, height = 18, dpi = 300)
ggsave("UMAP_Gene_Expression_All.png", plot = p_umap_all, width = 18, height =18, dpi = 300)


# ==============================
# 🔥 终极版：彻底解决颜色报错的堆叠小提琴图
# ==============================
DefaultAssay(combined) <- "RNA"

# 1. 你的Marker基因
markers <- c("EPCAM", "KRT8", "KRT19",       # 上皮/肿瘤
             "PECAM1", "VWF",                # 内皮
             "COL1A1", "LUM",                # 成纤维
             "CD3D", "CD3E", "CD2",          # T细胞
             "GNLY", "KLRD1",                # NK
             "LYZ", "CD68", "MARCO",         # 巨噬细胞
             "CD79A", "IGHM", "MS4A1",    # B细胞
             "ASGR1","CYP2C19","CYP3A4"        #肝细胞
)
# 2. 按你真实的细胞类型设置levels，完全匹配
combined$celltype_ordered <- factor(
  combined$celltype,
  levels = c("Hepatocyte", "Endothelial", "Fibroblast", "T/NK", "Myeloid", "B")
)

# 3. 关键！直接去掉cols参数，让Seurat自动配色（彻底解决颜色数量问题）
VlnPlot(combined, 
        features = markers, 
        stack = TRUE, 
        flip = FALSE, 
        group.by = "celltype_ordered") + 
  NoLegend()

# 4. 保存高清图
ggsave("VlnPlot_AutoColor.pdf", width = 20, height = 12, dpi = 300)
# ==============================
# DotPlot：只展示T Cells和NK Cells，不展示CD4+T Cells和CD8+T Cells
# ==============================
library(Seurat)
library(ggplot2)

DefaultAssay(combined)<-"RNA"

marker_list<-list(
  "Tumor Epithelial Cells"=c("EPCAM","KRT19"),
  "Epithelial Cells"=c("KRT8"),
  "Endothelial Cells"=c("PECAM1","VWF"),
  "HSCs"=c("COL1A1","LUM"),
  "T Cells"=c("CD3D","CD3E","IL7R"),
  "NK Cells"=c("NKG7","KLRD1"),
  "Macrophages (TAM)"=c("LYZ","CD68","MARCO"),
  "B Cells"=c("CD79A","IGHM","MS4A1"),
  "Hepatocytes"=c("ASGR1","CYP3A4")
)

marker_list<-lapply(marker_list,function(x){
  x[x%in%rownames(combined)]
})

cat("实际用于绘图的Marker：\n")
print(marker_list)

markers_ordered<-unlist(marker_list,use.names=FALSE)
markers_ordered<-unique(markers_ordered)

celltype_top_to_bottom<-c(
  "Tumor Epithelial Cells",
  "Epithelial Cells",
  "Endothelial Cells",
  "HSCs",
  "T Cells",
  "NK Cells",
  "Macrophages (TAM)",
  "B Cells",
  "Hepatocytes"
)

combined$cell_type_dot<-as.character(combined$cell_type_final)

combined_plot<-subset(
  combined,
  subset=cell_type_final%in%celltype_top_to_bottom
)

combined_plot$cell_type_dot<-factor(
  as.character(combined_plot$cell_type_final),
  levels=rev(celltype_top_to_bottom)
)

print(table(combined_plot$cell_type_dot,useNA="ifany"))

p_dot<-DotPlot(
  combined_plot,
  features=markers_ordered,
  group.by="cell_type_dot",
  dot.scale=7
)+
  scale_colour_gradient(
    low="#D9D9D9",
    high="#E31A1C"
  )+
  scale_size(
    range=c(0.5,6)
  )+
  labs(
    x="Features",
    y="Identity",
    color="Average\nexpression",
    size="Percent\nexpressed"
  )+
  RotatedAxis()+
  theme_classic(base_size=11)+
  theme(
    axis.text.x=element_text(
      angle=45,
      hjust=1,
      vjust=1,
      size=9,
      color="black"
    ),
    axis.text.y=element_text(
      size=10,
      color="black"
    ),
    axis.title.x=element_text(size=13),
    axis.title.y=element_text(size=13),
    axis.ticks=element_blank(),
    axis.line=element_blank(),
    panel.grid=element_blank(),
    panel.border=element_rect(
      color="grey70",
      fill=NA,
      linewidth=0.6
    ),
    legend.position="bottom",
    legend.box="horizontal",
    legend.title=element_text(size=8),
    legend.text=element_text(size=7),
    plot.margin=margin(8,8,8,8)
  )

print(p_dot)

ggsave(
  "DotPlot_T_NK_specific_markers.pdf",
  plot=p_dot,
  width=13,
  height=6.5,
  device=cairo_pdf
)

ggsave(
  "DotPlot_T_NK_specific_markers.png",
  plot=p_dot,
  width=13,
  height=6.5,
  dpi=600,
  bg="white"
)

# ==============================
# 🔥 AddModuleScore 基因集评分 + 可视化
# ==============================
DefaultAssay(combined) <- "RNA"

# 1. 定义基因集（必须是列表格式）
# 这里用你的上皮/肿瘤特征基因
genes <- list(c("EPCAM", "KRT8","TP53","ALB"))

# 2. 对每个细胞进行基因集打分
combined <- AddModuleScore(
  combined,
  features = genes,    # 基因集
  ctrl = 100,          # 对照基因数量
  name = "EN_gene"     # 打分结果列名前缀
)

# 3. 查看结果（自动保存在 metadata 里）
# 结果列名 = EN_gene1
colnames(combined@meta.data)
tail(colnames(combined@meta.data))  # 看最后几列，能找到 EN_gene1


# ==============================
# 4. 可视化：小提琴图（按细胞类型）
# ==============================
VlnPlot(
  combined,
  features = "EN_gene1",    # 模块分数
  group.by = "cell_type_final",  # 用你完整注释的列（无NA）
  pt.size = 0,              # 去掉散点
  cols = scales::hue_pal()(length(unique(combined$cell_type_final)))
) + NoLegend()

# 保存图片
ggsave("VlnPlot_ModuleScore.pdf", width = 12, height = 6, dpi = 300)


# ==============================
# 5. 可视化：UMAP 基因集分数分布图
# ==============================
FeaturePlot(
  combined,
  features = "EN_gene1",
  reduction = "umap",
  cols = c("lightgrey", "#fc4e2a")  # 好看的配色
)

# 保存图片
ggsave("UMAP_ModuleScore.pdf", width = 10, height = 8, dpi = 300)




# ==============================
# 1. 先看清楚你 cell_type_final 里的所有真实细胞类型
# ==============================
# 这一步会打印出所有细胞类型，你可以看到完整的名字
print(unique(combined$cell_type_final))
library(ggplot2)
library(dplyr)

# ==============================
# 1. 统计细胞比例（使用无NA的 cell_type_manual）
# ==============================
meta_data <- combined@meta.data[, c("cell_type_final", "dataset", "orig.ident")]

celltype_prop <- meta_data %>%  
  group_by(orig.ident, dataset, cell_type_final) %>%  
  summarise(n = n(), .groups = "drop") %>%  
  group_by(orig.ident) %>%
  mutate(percentage = n / sum(n) * 100)

# ==============================
# 2. 自动生成匹配所有38种细胞类型的配色
# ==============================
# 直接从你的数据里取类型名，不会出现名字不匹配的问题
cell_types <- unique(combined$cell_type_final)
color_palette <- setNames(
  scales::hue_pal()(length(cell_types)),
  cell_types
)

# ==============================
# 3. 按样本的细胞比例堆叠图（修复版）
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
# 4. 按数据集汇总的平均细胞比例（修复版）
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
# 🔥 修复版：先判断Normal，再判断Tumor，避免误判
# ==============================
combined$group <- case_when(
  
  # 1. 优先识别Normal样本，避免被后面的Tumor规则覆盖
  grepl("N$|N_|Normal|Adj|NT|Paracancer|Non-tumor|NL", 
        combined$orig.ident, ignore.case = TRUE) ~ "Normal",
  
  # 2. 再识别Tumor样本
  grepl("T$|T_|Tumor|HCC|Cancer|Tumour|PT|Tum", 
        combined$orig.ident, ignore.case = TRUE) ~ "Tumor",
  
  # 兜底
  TRUE ~ "Unknown"
)


# 把 Unknown 全部改为 Tumor
combined$group[combined$group == "Unknown"] <- "Tumor"

# 重新设置因子顺序（去掉Unknown）
combined$group <- factor(combined$group, levels = c("Normal", "Tumor"))

# 查看最终结果 ✅
table(combined$dataset, combined$group)

library(ggplot2)
library(dplyr)

# 统计细胞比例
group_prop <- combined@meta.data %>%
  group_by(group, cell_type_final) %>%
  summarise(n = n(), .groups = "drop") %>%
  mutate(percent = n / sum(n) * 100)

# 自动生成配色
cell_types <- unique(combined$cell_type_final)
color_palette <- setNames(scales::hue_pal()(length(cell_types)), cell_types)

# 画图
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
# 1. 先计算 celltype_prop（按 orig.ident 分组）
# ==============================
meta_data <- combined@meta.data[, c("cell_type_final", "dataset", "orig.ident")]

celltype_prop <- meta_data %>%  
  group_by(orig.ident, dataset, cell_type_final) %>%  
  summarise(n = n(), .groups = "drop") %>%  
  group_by(orig.ident) %>%
  mutate(percentage = n / sum(n) * 100)

# 自动生成和你数据匹配的配色
cell_types <- unique(combined$cell_type_final)
color_palette <- setNames(
  scales::hue_pal()(length(cell_types)),
  cell_types
)

# ==============================
# 2. 按 orig.ident 分组画圆圈图并保存 PDF
# ==============================
pdf("Cell_Type_PieCharts_By_Sample.pdf", width = 18, height = 16)

# 布局：根据样本数量调整，比如4行4列
par(mfrow = c(4, 4), mar = c(1, 1, 2, 1))

unique_samples <- unique(celltype_prop$orig.ident)

for (sample_id in unique_samples) {
  
  df_sample <- celltype_prop %>% filter(orig.ident == sample_id)
  
  # 确保比例总和为100%
  ratio <- df_sample$percentage
  names(ratio) <- df_sample$cell_type_final
  
  # 标签：细胞名 + 百分比
  pielabel <- paste0(names(ratio), " ", round(ratio, 1), "%")
  
  # 颜色匹配，防止报错
  colors <- color_palette[names(ratio)]
  colors[is.na(colors)] <- "gray50"  # 找不到颜色时用灰色代替
  
  # 画圆圈图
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
dev.off()  # 保存并关闭PDF



table(combined$cell_type_final)

library(Seurat)
library(tidyverse)
library(patchwork)
library(harmony)
library(RColorBrewer)

# ======================
# 1. 提取细胞亚群
# ======================
sub_sce <- subset(combined, subset = cell_type_final == "Tumor Epithelial Cells")

# 过滤细胞数太少的样本（防报错）
keep_samples <- names(which(table(sub_sce$orig.ident) >= 20))
sub_sce <- sub_sce[, sub_sce$orig.ident %in% keep_samples]

# ======================
# 2. 标准流程：标准化+PCA+Harmony+聚类
# ======================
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
sub_sce <- FindClusters(sub_sce, resolution = 0.2)  # 自动分群
sub_sce <- RunUMAP(sub_sce, dims = 1:10, reduction = "harmony")
sub_sce <- JoinLayers(sub_sce)

# ======================
# 3. 自动配色：有多少亚群，生成多少颜色 ✅
# ======================
n_clusters <- length(unique(sub_sce$seurat_clusters))
my_colors <- colorRampPalette(brewer.pal(12, "Paired"))(n_clusters)

# ======================
# 4. 画图：左聚类 + 右样本（自动适配所有亚群）
# ======================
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
              group.by = "dataset",  # 按数据集分组
              label = F) +
  ggtitle("Dataset")

# ======================
# 5. 保存PDF
# ======================
pdf("Cell_Subcluster_UMAP_Epithelial Cells.pdf", width=16, height=6)
print(p1 + p2)
dev.off()

# ======================
# 6. 保存亚群对象
# ======================
saveRDS(sub_sce, "HCC_Subset_Final_Tumor Epithelial Cells.rds")





sub_sce <- readRDS("HCC_Subset_Final_Tumor Epithelial Cells.rds")
library(Seurat)
library(dplyr)
library(ggplot2)
library(ggrepel)
library(patchwork)

# ======================
# 1. 计算所有亚群的标记基因
# ======================
sce.markers <- FindAllMarkers(
  sub_sce,
  only.pos = FALSE,
  min.pct = 0.25,
  logfc.threshold = 0.5,
  group.by = "RNA_snn_res.0.2"
)

# 筛选显著基因
sce.markers <- sce.markers %>% filter(p_val_adj < 0.05)

# ======================
# 2. 提取每个cluster 上调TOP5基因（画热图用）
# ======================
top5 <- sce.markers %>% 
  group_by(cluster) %>% 
  top_n(5, avg_log2FC)

# ======================
# 3. 绘制 亚群TOP5基因热图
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
# 4. 绘制 多cluster关键基因散点图【重点修复tile配色】
# ======================
# 提前定义颜色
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
# 5. 两张图上下拼接保存
# ======================
pdf("Subcluster_DEG_Heatmap.pdf", width=16, height=10)
print(p_dot / p_heatmap)
dev.off()
# ======================
# 6. 单独保存热图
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
# 1. 计算亚群差异基因
# ======================
sce.markers <- FindAllMarkers(
  sub_sce,
  only.pos = FALSE,
  min.pct = 0.25,
  logfc.threshold = 0.5,
  group.by = "RNA_snn_res.0.2"
)

# 筛选显著基因
deg <- sce.markers %>% filter(p_val_adj < 0.05, abs(avg_log2FC) > 0.5)
cat("总显著差异基因数量：", nrow(deg), "\n")

# ======================
# 2. 导出全部差异基因总表
# ======================
write.csv(deg, "All_Cluster_DEG_total.csv", row.names = FALSE)
# ======================
# 2. 画差异基因散点图
# ======================
topgene <- deg %>%
  group_by(cluster) %>%
  slice_max(avg_log2FC, n=5) %>%
  bind_rows(deg %>% group_by(cluster) %>% slice_min(avg_log2FC, n=5))

# 1.提取分组+自动匹配同等数量颜色
ct_df <- data.frame(ctys=unique(deg$cluster))
# 根据实际cluster数量自动生成对应色
fill_col <- scales::hue_pal()(nrow(ct_df))

p_dot <- ggplot() +
  geom_col(data=deg %>% group_by(cluster) %>% summarise(low=min(avg_log2FC)-0.5, up=max(avg_log2FC)+0.5),
           aes(x=cluster, y=low), fill="#dcdcdc", alpha=0.6) +
  geom_col(data=deg %>% group_by(cluster) %>% summarise(low=min(avg_log2FC)-0.5, up=max(avg_log2FC)+0.5),
           aes(x=cluster, y=up), fill="#dcdcdc", alpha=0.6) +
  geom_jitter(aes(x=cluster, y=avg_log2FC, color=ifelse(avg_log2FC>0,"Up","Down")),
              deg, width=0.4, size=1.5) +
  scale_color_manual(values=c("Up"="#e03a3e","Down"="#2f559e")) +
  # 修复：aes映射分类+scale_fill手动配色，颜色长度和分组自动一致
  geom_tile(data=ct_df,aes(x=ctys, y=0, fill=ctys),height=0.6,show.legend=F) +
  scale_fill_manual(values = fill_col) +
  geom_text(data=ct_df,aes(x=ctys, y=0,label=ctys),size=4,fontface="bold",color="white") +
  geom_text_repel(aes(x=cluster,y=avg_log2FC,label=gene),data=topgene,size=3,max.overlaps=Inf) +
  labs(x="Cluster",y="avg_log2FC") + theme_classic() +
  theme(axis.text.x=element_blank(),axis.ticks.x=element_blank(),legend.title=element_blank())

# ======================
# 3. 画TOP5热图
# ======================
top5 <- deg %>% group_by(cluster) %>% top_n(5, avg_log2FC)
p_heatmap <- DoHeatmap(
  sub_sce, label=F, features=unique(top5$gene), group.by="RNA_snn_res.0.2",
  group.colors=c("#7CAE00","#00BFC4","#F8766D","#AB82FF")
) + scale_fill_gradientn(colors=c("#ceb0ff","white","#ff4628"))

# ======================
# 4. 多cluster GO富集分析（你要的核心代码）
# ======================
geneList <- split(deg$gene, deg$cluster)
all.genes <- unique(deg$gene)

id.map <- bitr(all.genes, fromType="SYMBOL", toType="ENTREZID", OrgDb=org.Hs.eg.db)
geneList.entrez <- lapply(geneList, function(gs){
  id.map$ENTREZID[match(gs, id.map$SYMBOL)] |> na.omit()
})

# 多组比较GO富集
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

# 富集气泡图
p_go <- dotplot(
  ego.compare, showCategory=7, x="Cluster", color="p.adjust"
) +
  scale_color_gradient(low="#f8766d", high="#00bfc4") +
  coord_flip() + theme_bw(base_size=12) +
  theme(axis.text.y=element_text(size=10), axis.text.x=element_text(hjust=0.5))

# ======================
# 5. 三张图合并保存
# ======================
pdf("Subcluster_Figures_GO.pdf", width=18, height=14)
print( (p_dot + p_heatmap) / p_go )
dev.off()

# ======================
# 6. 单独保存富集图
# ======================
ggsave("GO_Enrichment_4Clusters.pdf", p_go, width=10, height=8, dpi=300)

saveRDS(combined, "HCC_final_annotated_group.rds")






##############统计亚群致癌通路富集差异##################
library(Seurat)
library(GSVA)
library(msigdbr)
library(dplyr)
library(tidyr)
library(pheatmap)
library(ggplot2)
library(patchwork)
# 设定输出文件夹
output_folder <- "GSVA_Result_Output"
if (!dir.exists(output_folder)) {
  dir.create(output_folder)
}
# ===================== 1 读取Seurat肿瘤上皮对象 =====================
sub_sce<-readRDS("HCC_Subset_Final_Tumor Epithelial Cells.rds")
DefaultAssay(sub_sce)<-"RNA"

cluster_levels<-c("0","1","2","3","4","5","6","7")

sub_sce$seurat_clusters<-factor(
  as.character(sub_sce$seurat_clusters),
  levels=cluster_levels
)

meta_anno<-sub_sce@meta.data[,"seurat_clusters",drop=FALSE]

cat("各亚群细胞数量：\n")
print(table(sub_sce$seurat_clusters,useNA="ifany"))

# ===================== 2 读取全部KEGG通路（MSigDB C2） =====================
msig_c2 <- msigdbr(species = "Homo sapiens", collection = "C2")
kegg_gs_list_raw <- msig_c2 %>%
  filter(grepl("^KEGG_", gs_name)) %>%
  split(x = .$gene_symbol, f = .$gs_name)

# 提取标准化表达矩阵
expr_matrix <- as.matrix(GetAssayData(sub_sce, assay = "RNA", layer = "data"))
expr_matrix <- na.omit(expr_matrix)
zero_ratio <- rowMeans(expr_matrix == 0)
expr_matrix <- expr_matrix[zero_ratio < 0.9, ]
gene_var <- apply(expr_matrix, 1, var, na.rm = TRUE)
expr_filter <- expr_matrix[gene_var > 1e-8, ]

# 通路基因匹配过滤
expr_gene <- as.character(rownames(expr_filter))
kegg_gs_list <- lapply(kegg_gs_list_raw, function(gs) {
  gs_flat <- as.character(unlist(gs))
  intersect(gs_flat, expr_gene)
})
kegg_gs_list <- Filter(function(x) length(x)>=5 & length(x)<=100, kegg_gs_list)
cat("可用KEGG通路数量：",length(kegg_gs_list),"\n")

# ssGSEA打分
gsva_param <- ssgseaParam(
  exprData = expr_filter,
  geneSets = kegg_gs_list
)
gsva_result <- gsva(gsva_param)
saveRDS(gsva_result, "HCC_ssGSEA_KEGG_Correct.rds")
cat("✅ ssGSEA打分完成，原始结果已保存\n")

# 细胞-分簇对应表
cell_cluster_df <- tibble(
  CellID = colnames(gsva_result),
  Cluster = sub_sce$seurat_clusters
)

# 肝癌相关通路关键词筛选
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
cat("初筛后肝癌相关通路总数：", length(liver_path_list), "\n")

# 计算每个通路在8个亚群内的平均分矩阵
all_cluster_mean <- lapply(sort(unique(cell_cluster_df$Cluster)), function(clu) {
  cells <- filter(cell_cluster_df, Cluster == clu)$CellID
  rowMeans(gsva_liver_sub[, cells, drop = FALSE])
})
mean_mat <- do.call(cbind, all_cluster_mean)
colnames(mean_mat) <- sort(unique(cell_cluster_df$Cluster))
rownames(mean_mat) <- rownames(gsva_liver_sub)

# =====================【关键：按通路整体均值升序排序行】=====================
# 计算每条通路在所有cluster下的总均值
path_mean_total <- rowMeans(mean_mat)
# 按均值从小到大排序通路行索引
order_idx <- order(path_mean_total)
# 两个矩阵同步重排行，保证单细胞热图 & 分簇均值热图行完全一致
mean_mat_sorted <- mean_mat[order_idx, ]
gsva_liver_sub_sorted <- gsva_liver_sub[order_idx, ]

# Z-score标准化并截断至[-2, 2]，匹配图例
z_mat <- t(scale(t(mean_mat_sorted)))
z_mat[z_mat > 2] <- 2
z_mat[z_mat < -2] <- -2

# 分簇均值热图（行已按通路总均值排序）
# 开启pdf设备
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

# 关闭绘图设备，写入PDF
dev.off()
# 前置数据处理（整段一次性跑）
meta_anno_sorted <- meta_anno %>%
  tibble::rownames_to_column("CellID") %>%
  arrange(factor(seurat_clusters, levels = c("0","1","2","3","4","5","6","7")))
rownames(meta_anno_sorted) <- meta_anno_sorted$CellID
meta_anno_sorted$CellID <- NULL

gsva_mat_ordered <- gsva_liver_sub_sorted[, rownames(meta_anno_sorted)]

# 打开PDF
pdf("SingleCell_Pathway_Heatmap_SortedRow.pdf", width = 16, height = 0.4 * nrow(gsva_mat_ordered))

# 绘图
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

# 仅一次关闭
dev.off()
# 将通路打分存入Seurat对象
score_df <- as.data.frame(t(gsva_result))
sub_sce <- AddMetaData(sub_sce, metadata = score_df)
saveRDS(sub_sce, "HCC_TumorEpi_GSEA_KEGG_Final.rds")

message("✅ 全部分析完成：两张热图通路行均按照通路在所有亚群的总表达均值升序排列，图例固定-2~2")


#########gengxin#######tonglu######
##############统计亚群致癌通路富集差异##################

library(Seurat)
library(GSVA)
library(msigdbr)
library(dplyr)
library(tidyr)
library(tibble)
library(ComplexHeatmap)
library(circlize)
library(grid)
library(ragg)

# ===================== 0 输出文件夹 =====================
output_folder<-"GSVA_Result_Output"
if(!dir.exists(output_folder)){
  dir.create(output_folder,recursive=TRUE)
}

# ===================== 1 读取Seurat肿瘤上皮对象 =====================
sub_sce<-readRDS("HCC_Subset_Final_Tumor Epithelial Cells.rds")
DefaultAssay(sub_sce)<-"RNA"

cluster_levels<-c("0","1","2","3","4","5","6","7")

sub_sce$seurat_clusters<-factor(
  as.character(sub_sce$seurat_clusters),
  levels=cluster_levels
)

meta_anno<-sub_sce@meta.data[,"seurat_clusters",drop=FALSE]

cat("各亚群细胞数量：\n")
print(table(sub_sce$seurat_clusters,useNA="ifany"))

# ===================== 2 读取全部KEGG通路（MSigDB C2） =====================
msig_c2<-msigdbr(
  species="Homo sapiens",
  collection="C2"
)

kegg_gs_list_raw<-msig_c2%>%
  dplyr::filter(grepl("^KEGG_",gs_name))%>%
  split(
    x=.$gene_symbol,
    f=.$gs_name
  )

cat("原始KEGG gene sets：",length(kegg_gs_list_raw),"\n")

# ===================== 3 提取标准化表达矩阵 =====================
expr_matrix<-as.matrix(
  GetAssayData(
    sub_sce,
    assay="RNA",
    layer="data"
  )
)

# 去掉含NA基因
expr_matrix<-expr_matrix[
  rowSums(is.na(expr_matrix))==0,
  ,
  drop=FALSE
]

# 去掉90%以上细胞为0的基因
zero_ratio<-rowMeans(expr_matrix==0)

expr_matrix<-expr_matrix[
  zero_ratio<0.9,
  ,
  drop=FALSE
]

# 去掉低方差基因
gene_var<-apply(
  expr_matrix,
  1,
  var,
  na.rm=TRUE
)

expr_filter<-expr_matrix[
  is.finite(gene_var)&gene_var>1e-8,
  ,
  drop=FALSE
]

cat("进入ssGSEA的基因数量：",nrow(expr_filter),"\n")

# ===================== 4 通路基因匹配过滤 =====================
expr_gene<-rownames(expr_filter)

kegg_gs_list<-lapply(
  kegg_gs_list_raw,
  function(gs){
    gs_flat<-as.character(unlist(gs))
    intersect(gs_flat,expr_gene)
  }
)

kegg_gs_list<-Filter(
  function(x){
    length(x)>=5&length(x)<=100
  },
  kegg_gs_list
)

cat("可用KEGG通路数量：",length(kegg_gs_list),"\n")

# ===================== 5 ssGSEA打分 =====================
gsva_param<-ssgseaParam(
  exprData=expr_filter,
  geneSets=kegg_gs_list
)

gsva_result<-gsva(
  gsva_param,
  verbose=TRUE
)

saveRDS(
  gsva_result,
  file.path(
    output_folder,
    "HCC_ssGSEA_KEGG_Correct.rds"
  )
)

cat("ssGSEA打分完成\n")

# ===================== 6 细胞-分簇对应表 =====================
cell_cluster_df<-tibble(
  CellID=colnames(gsva_result),
  Cluster=sub_sce$seurat_clusters[
    match(
      colnames(gsva_result),
      colnames(sub_sce)
    )
  ]
)

cell_cluster_df$Cluster<-factor(
  cell_cluster_df$Cluster,
  levels=cluster_levels
)

# ===================== 7 肝癌相关通路关键词筛选 =====================
# 保持你原来的通路，不修改
liver_cancer_keywords<-c(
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

all_path_all<-rownames(gsva_result)

keep_liver_flag<-sapply(
  all_path_all,
  function(p){
    any(
      sapply(
        liver_cancer_keywords,
        function(k){
          grepl(
            k,
            p,
            ignore.case=FALSE
          )
        }
      )
    )
  }
)

liver_path_list<-all_path_all[
  keep_liver_flag
]

gsva_liver_sub<-gsva_result[
  liver_path_list,
  ,
  drop=FALSE
]

cat(
  "初筛后肝癌相关通路总数：",
  length(liver_path_list),
  "\n"
)

# ===================== 8 每个通路在8个亚群内平均ssGSEA =====================
all_cluster_mean<-lapply(
  cluster_levels,
  function(clu){
    
    cells<-cell_cluster_df%>%
      dplyr::filter(Cluster==clu)%>%
      dplyr::pull(CellID)
    
    if(length(cells)==0){
      return(
        rep(
          NA_real_,
          nrow(gsva_liver_sub)
        )
      )
    }
    
    rowMeans(
      gsva_liver_sub[
        ,
        cells,
        drop=FALSE
      ],
      na.rm=TRUE
    )
  }
)

mean_mat<-do.call(
  cbind,
  all_cluster_mean
)

colnames(mean_mat)<-cluster_levels
rownames(mean_mat)<-rownames(gsva_liver_sub)

# ===================== 9 Overall pathway intensity =====================
# 全部Tumor Epithelial Cells中该通路的平均原始ssGSEA得分
overall_intensity<-rowMeans(
  gsva_liver_sub,
  na.rm=TRUE
)

# ===================== 10 根据总体强度排序 =====================
# 总体强度由高到低
order_idx<-order(
  overall_intensity,
  decreasing=TRUE
)

mean_mat_sorted<-mean_mat[
  order_idx,
  ,
  drop=FALSE
]

gsva_liver_sub_sorted<-gsva_liver_sub[
  order_idx,
  ,
  drop=FALSE
]

overall_intensity_sorted<-overall_intensity[
  order_idx
]

# ===================== 11 Cluster mean Z-score =====================
z_mat<-t(
  scale(
    t(mean_mat_sorted)
  )
)

z_mat[!is.finite(z_mat)]<-0
z_mat[z_mat>2]<-2
z_mat[z_mat< -2]<- -2

# ===================== 12 单细胞ssGSEA Z-score =====================
# 你原代码标题写了Z-score，但实际上没做scale
# 这里真正执行row-wise Z-score
singlecell_z<-t(
  scale(
    t(gsva_liver_sub_sorted)
  )
)

singlecell_z[!is.finite(singlecell_z)]<-0
singlecell_z[singlecell_z>2]<-2
singlecell_z[singlecell_z< -2]<- -2

# ===================== 13 单细胞按cluster排序 =====================
meta_anno_sorted<-meta_anno%>%
  tibble::rownames_to_column("CellID")%>%
  dplyr::arrange(
    factor(
      seurat_clusters,
      levels=cluster_levels
    )
  )

cell_order<-meta_anno_sorted$CellID

# 只保留gsva矩阵实际存在的细胞
cell_order<-cell_order[
  cell_order%in%colnames(singlecell_z)
]

singlecell_z<-singlecell_z[
  ,
  cell_order,
  drop=FALSE
]

singlecell_cluster<-sub_sce$seurat_clusters[
  match(
    cell_order,
    colnames(sub_sce)
  )
]

singlecell_cluster<-factor(
  singlecell_cluster,
  levels=cluster_levels
)

# ===================== 14 输出排序结果 =====================
write.csv(
  data.frame(
    Pathway=rownames(mean_mat_sorted),
    mean_mat_sorted,
    check.names=FALSE
  ),
  file.path(
    output_folder,
    "Pathway_ClusterMean_Raw_SortedByOverallIntensity.csv"
  ),
  row.names=FALSE
)

write.csv(
  data.frame(
    Pathway=rownames(z_mat),
    z_mat,
    check.names=FALSE
  ),
  file.path(
    output_folder,
    "Pathway_ClusterMean_Zscore_SortedByOverallIntensity.csv"
  ),
  row.names=FALSE
)

write.csv(
  data.frame(
    Pathway=names(overall_intensity_sorted),
    OverallIntensity=as.numeric(
      overall_intensity_sorted
    )
  ),
  file.path(
    output_folder,
    "Pathway_OverallIntensity.csv"
  ),
  row.names=FALSE
)

# ===================== 15 简化通路名称用于绘图 =====================
# ===================== 15 美化通路名称 =====================
pretty_pathway_name<-function(x){
  x<-gsub("^KEGG_","",x)
  x<-gsub("_"," ",x)
  x<-tolower(x)
  x<-tools::toTitleCase(x)
  
  x<-gsub("P53","p53",x)
  x<-gsub("Mtor","mTOR",x)
  x<-gsub("Tgf Beta","TGF-beta",x)
  x<-gsub("Jak Stat","JAK-STAT",x)
  x<-gsub("Nf Kappa B","NF-kappa B",x)
  x<-gsub("Pi3k Akt","PI3K-AKT",x)
  x<-gsub("Wnt","Wnt",x)
  x<-gsub("Dna","DNA",x)
  x<-gsub("Mrna","mRNA",x)
  x<-gsub("Cytokine Cytokine Receptor Interaction","Cytokine-receptor interaction",x)
  x<-gsub("Fatty Acid Metabolism","Fatty acid metabolism",x)
  x<-gsub("Base Excision Repair","Base excision repair",x)
  x<-gsub("Focal Adhesion","Focal adhesion",x)
  x<-gsub("Cell Cycle","Cell cycle",x)
  x<-gsub("Dna Replication","DNA replication",x)
  x<-gsub("Notch Signaling","Notch signaling",x)
  x<-gsub("P53 Signaling","p53 signaling",x)
  x<-gsub("Mtor Signaling","mTOR signaling",x)
  x<-gsub("Tgf Beta Signaling","TGF-beta signaling",x)
  x<-gsub("Jak Stat Signaling","JAK-STAT signaling",x)
  x<-gsub("Wnt Signaling","Wnt signaling",x)
  x<-gsub("Ubiquitin Mediated Proteolysis","Ubiquitin-mediated proteolysis",x)
  x<-gsub("Glycolysis Gluconeogenesis","Glycolysis / Gluconeogenesis",x)
  x
}

pathway_display<-pretty_pathway_name(rownames(z_mat))
rownames(z_mat)<-pathway_display
rownames(singlecell_z)<-pathway_display

# ===================== 16 配色优化 =====================
# 热图颜色：更柔和的蓝-白-红
heat_col_fun<-circlize::colorRamp2(
  c(-2,0,2),
  c("#3B76AF","#F8F8F8","#C53A32")
)

cluster_colors<-c(
  "0"="#4E79A7",
  "1"="#F28E2B",
  "2"="#E15759",
  "3"="#76B7B2",
  "4"="#59A14F",
  "5"="#EDC948",
  "6"="#B07AA1",
  "7"="#FF9DA7"
)

# Overall intensity颜色：负值蓝，正值橙红
bar_fill<-ifelse(
  overall_intensity_sorted>=0,
  "#E07A5F",
  "#5B8CC0"
)

# 用于右侧条形图横轴范围
bar_lim<-range(c(overall_intensity_sorted,0),na.rm=TRUE)

# ===================== 17 右侧总体强度条形图 =====================
right_anno_mean<-rowAnnotation(
  `Overall intensity`=anno_barplot(
    overall_intensity_sorted,
    baseline=0,
    bar_width=0.72,
    gp=gpar(fill=bar_fill,col=NA),
    border=FALSE,
    axis=TRUE,
    axis_param=list(
      side="bottom",
      at=pretty(bar_lim,n=4),
      labels=pretty(bar_lim,n=4),
      gp=gpar(fontsize=8)
    )
  ),
  annotation_width=unit(45,"mm"),
  annotation_name_gp=gpar(fontsize=10,fontface="bold")
)

# ===================== 18 分簇均值热图（美化版） =====================
ht_mean<-Heatmap(
  z_mat,
  name="Pathway\nZ-score",
  col=heat_col_fun,
  cluster_rows=FALSE,
  cluster_columns=FALSE,
  show_row_names=TRUE,
  show_column_names=TRUE,
  row_names_side="left",
  row_names_gp=gpar(fontsize=9,col="#222222"),
  row_names_max_width=unit(70,"mm"),
  column_names_gp=gpar(fontsize=10,fontface="bold",col="#222222"),
  column_title="Tumor epithelial subclusters",
  column_title_gp=gpar(fontsize=13,fontface="bold"),
  rect_gp=gpar(col="white",lwd=1.2),
  width=unit(82,"mm"),
  height=unit(max(80,4.8*nrow(z_mat)),"mm"),
  heatmap_legend_param=list(
    title="Pathway\nZ-score",
    title_gp=gpar(fontsize=10,fontface="bold"),
    labels_gp=gpar(fontsize=9),
    at=c(-2,0,2),
    labels=c("-2","0","2"),
    legend_height=unit(36,"mm"),
    grid_width=unit(5,"mm"),
    grid_height=unit(5,"mm")
  )
)

# ===================== 19 保存分簇均值热图 PDF =====================
pdf(
  file.path(output_folder,"Pathway_Mean_Heatmap_With_OverallIntensity_Beautified.pdf"),
  width=11.5,
  height=max(6.5,0.38*nrow(z_mat))
)

draw(
  ht_mean+right_anno_mean,
  heatmap_legend_side="right",
  annotation_legend_side="right",
  padding=unit(c(8,10,8,8),"mm")
)

dev.off()

# ===================== 20 保存分簇均值热图 TIFF =====================
right_anno_mean_tiff<-rowAnnotation(
  `Overall intensity`=anno_barplot(
    overall_intensity_sorted,
    baseline=0,
    bar_width=0.72,
    gp=gpar(fill=bar_fill,col=NA),
    border=FALSE,
    axis=TRUE,
    axis_param=list(
      side="bottom",
      at=pretty(bar_lim,n=4),
      labels=pretty(bar_lim,n=4),
      gp=gpar(fontsize=8)
    )
  ),
  annotation_width=unit(45,"mm"),
  annotation_name_gp=gpar(fontsize=10,fontface="bold")
)

ragg::agg_tiff(
  file.path(output_folder,"Pathway_Mean_Heatmap_With_OverallIntensity_Beautified.tiff"),
  width=11.5,
  height=max(6.5,0.38*nrow(z_mat)),
  units="in",
  res=600,
  compression="lzw",
  background="white"
)

draw(
  ht_mean+right_anno_mean_tiff,
  heatmap_legend_side="right",
  annotation_legend_side="right",
  padding=unit(c(8,10,8,8),"mm")
)

dev.off()

# ===================== 21 Single-cell顶部cluster注释 =====================
top_anno<-HeatmapAnnotation(
  Cluster=singlecell_cluster,
  col=list(Cluster=cluster_colors),
  simple_anno_size=unit(4.5,"mm"),
  annotation_name_gp=gpar(fontsize=9,fontface="bold"),
  border=FALSE
)

# ===================== 22 Single-cell热图（美化版） =====================
ht_single<-Heatmap(
  singlecell_z,
  name="Pathway\nZ-score",
  col=heat_col_fun,
  cluster_rows=FALSE,
  cluster_columns=FALSE,
  show_row_names=TRUE,
  show_column_names=FALSE,
  row_names_side="left",
  row_names_gp=gpar(fontsize=8,col="#222222"),
  row_names_max_width=unit(70,"mm"),
  top_annotation=top_anno,
  column_split=singlecell_cluster,
  column_gap=unit(1,"mm"),
  use_raster=TRUE,
  raster_quality=4,
  rect_gp=gpar(col=NA),
  heatmap_legend_param=list(
    title="Pathway\nZ-score",
    title_gp=gpar(fontsize=10,fontface="bold"),
    labels_gp=gpar(fontsize=9),
    at=c(-2,0,2),
    labels=c("-2","0","2"),
    legend_height=unit(36,"mm"),
    grid_width=unit(5,"mm"),
    grid_height=unit(5,"mm")
  )
)

# ===================== 23 Single-cell右侧总体强度 =====================
right_anno_single<-rowAnnotation(
  `Overall intensity`=anno_barplot(
    overall_intensity_sorted,
    baseline=0,
    bar_width=0.72,
    gp=gpar(fill=bar_fill,col=NA),
    border=FALSE,
    axis=TRUE,
    axis_param=list(
      side="bottom",
      at=pretty(bar_lim,n=4),
      labels=pretty(bar_lim,n=4),
      gp=gpar(fontsize=8)
    )
  ),
  annotation_width=unit(45,"mm"),
  annotation_name_gp=gpar(fontsize=10,fontface="bold")
)

# ===================== 24 保存Single-cell PDF =====================
pdf(
  file.path(output_folder,"SingleCell_Pathway_Heatmap_With_OverallIntensity_Beautified.pdf"),
  width=18,
  height=max(6.5,0.38*nrow(singlecell_z))
)

draw(
  ht_single+right_anno_single,
  heatmap_legend_side="right",
  annotation_legend_side="right",
  padding=unit(c(8,10,8,8),"mm")
)

dev.off()

# ===================== 25 保存Single-cell TIFF =====================
right_anno_single_tiff<-rowAnnotation(
  `Overall intensity`=anno_barplot(
    overall_intensity_sorted,
    baseline=0,
    bar_width=0.72,
    gp=gpar(fill=bar_fill,col=NA),
    border=FALSE,
    axis=TRUE,
    axis_param=list(
      side="bottom",
      at=pretty(bar_lim,n=4),
      labels=pretty(bar_lim,n=4),
      gp=gpar(fontsize=8)
    )
  ),
  annotation_width=unit(45,"mm"),
  annotation_name_gp=gpar(fontsize=10,fontface="bold")
)

ragg::agg_tiff(
  file.path(output_folder,"SingleCell_Pathway_Heatmap_With_OverallIntensity_Beautified.tiff"),
  width=18,
  height=max(6.5,0.38*nrow(singlecell_z)),
  units="in",
  res=600,
  compression="lzw",
  background="white"
)

draw(
  ht_single+right_anno_single_tiff,
  heatmap_legend_side="right",
  annotation_legend_side="right",
  padding=unit(c(8,10,8,8),"mm")
)

dev.off()

# ===================== 26 将通路打分存入Seurat对象 =====================
score_df<-as.data.frame(
  t(gsva_result)
)

score_df<-score_df[
  colnames(sub_sce),
  ,
  drop=FALSE
]

sub_sce<-AddMetaData(
  sub_sce,
  metadata=score_df
)

saveRDS(
  sub_sce,
  file.path(
    output_folder,
    "HCC_TumorEpi_GSEA_KEGG_Final.rds"
  )
)

# ===================== 27 完成 =====================
message(
  "全部分析完成：",
  "\n1. 原来的KEGG通路筛选逻辑完全保留；",
  "\n2. 通路按全部Tumor epithelial cells的平均ssGSEA强度从高到低排列；",
  "\n3. 热图主体为各通路在cluster间的row Z-score；",
  "\n4. 最右侧Overall intensity为原始ssGSEA总体平均值；",
  "\n5. 分簇均值热图和单细胞热图使用完全一致的通路顺序。"
)



###ref基因（机器学习筛选的基因）在单细胞水平（不止肿瘤上皮细胞）表达情况####

# ===================== 1. 加载依赖包 =====================
# ===================== 全局加载包 =====================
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

# ===================== 全局输出文件夹 =====================
outref_dir <- "REFGENE"
dir.create(outref_dir, recursive = TRUE, showWarnings = FALSE)

# ===================== 3. 读取90个驱动基因列表 =====================
gene_all <- read.table("geneBrowser90.txt", header = F, stringsAsFactors = F)$V1

# ===================== 4. 直接读取预处理好的肿瘤上皮Seurat对象 =====================
sub_sce <- readRDS("HCC_Subset_Final_Tumor Epithelial Cells.rds")
# 固定聚类顺序0~7
cluster_levels <- c("0","1","2","3","4","5","6","7")
sub_sce$seurat_clusters <- factor(sub_sce$seurat_clusters, levels = cluster_levels)
Idents(sub_sce) <- sub_sce$seurat_clusters

# 打印各亚群细胞数量
cat("肿瘤上皮各亚群细胞计数：\n")
print(table(Idents(sub_sce)))

# 筛选对象内真实存在的90驱动基因，避免下标报错
obj_gene_list <- rownames(GetAssayData(sub_sce, layer = "counts"))
gene_valid <- intersect(gene_all, obj_gene_list)

# ============ 关键修改：不再用Seurat ScaleData，手动对矩阵每行做Z-score ============
# 提取log归一化data层
expr_raw <- GetAssayData(sub_sce, layer = "data")[gene_valid, ]
expr_mat <- as.matrix(expr_raw)

# 按【基因行】逐行计算Z-score标准化（每行均值0，标准差1）
zscore_row <- function(x) {
  (x - mean(x, na.rm = TRUE)) / sd(x, na.rm = TRUE)
}
expr_z <- t(apply(expr_mat, 1, zscore_row))
# 1、细胞按簇固定顺序：0 → 1 → 2 → 3 → 4 → 5 → 6 → 7
cell_meta <- sub_sce@meta.data %>%
  rownames_to_column("CellID") %>%
  select(CellID, cluster = seurat_clusters) %>%
  mutate(cluster = factor(cluster, levels = c("0","1","2","3","4","5","6","7")))

cell_order <- cell_meta %>% arrange(cluster) %>% pull(CellID)
expr_mat_ordered <- expr_z[, cell_order, drop = FALSE]

# 2、计算每个基因在8个cluster内平均Z-score
cluster_vec <- c("0","1","2","3","4","5","6","7")
mean_by_cluster <- sapply(cluster_vec, function(one_clu){
  cell_sub <- cell_meta %>% filter(cluster == one_clu) %>% pull(CellID)
  rowMeans(expr_mat_ordered[, cell_sub, drop = FALSE])
})
colnames(mean_by_cluster) <- paste0("C", cluster_vec)
rownames(mean_by_cluster) <- rownames(expr_mat_ordered)

# 3、按【最高表达所在簇 → 该簇表达由高到低】全局排序
max_cluster_index <- apply(mean_by_cluster, 1, which.max)
peak_score <- apply(mean_by_cluster, 1, max)
gene_sort_idx <- order(max_cluster_index, -peak_score)

# 整体排序后，只取前50个基因
expr_all_sorted <- expr_mat_ordered[gene_sort_idx, ]
expr_top50 <- expr_all_sorted[1:50, ]

# 列注释
col_anno <- data.frame(
  cluster = cell_meta$cluster[match(colnames(expr_top50), cell_meta$CellID)]
)
rownames(col_anno) <- colnames(expr_top50)

# 绘图（不含任何导出参数）
# 1. 先打开PDF画布
library(ComplexHeatmap)
ht_opt$message <- FALSE

# 固定0-7簇注释配色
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

# ===================== 模块2：亚群特异性驱动基因DotPlot 按簇峰值表达排序，取前50 =====================
mark_res <- FindAllMarkers(
  sub_sce,
  features = gene_valid,
  only.pos = TRUE,
  min.pct = 0.2,
  logfc.threshold = 0.25
)

# 1. 先拿到所有待筛选基因列表
all_candidate_genes <- unique(mark_res$gene)

# 2. 提取归一化表达矩阵
expr_mat <- GetAssayData(sub_sce, layer = "data")[all_candidate_genes, ]

# 3. 细胞与分簇对应
cell_df <- tibble(
  Cell = colnames(expr_mat),
  Cluster = sub_sce$seurat_clusters[match(colnames(expr_mat), colnames(sub_sce))]
)

# 4. 计算每个基因在0-7每一簇的平均分
cluster_list <- c("0","1","2","3","4","5","6","7")
mean_by_clu <- sapply(cluster_list, function(cid){
  cells_in <- filter(cell_df, Cluster == cid)$Cell
  rowMeans(expr_mat[, cells_in, drop = FALSE])
})
rownames(mean_by_clu) <- rownames(expr_mat)

# 5. 取每个基因8簇里最大均值，按最大值从高到低排序
peak_mean <- apply(mean_by_clu, 1, max)
gene_order_df <- tibble(
  gene = names(peak_mean),
  peak_score = peak_mean
) %>% arrange(desc(peak_score))

# 截取前50个基因
top50_gene <- head(gene_order_df$gene, 50)

# 绘图，Y轴从上到下就是峰值表达由高到低
p_dot <- DotPlot(sub_sce, features = top50_gene) +
  coord_flip() +
  theme_bw()

ggsave(file.path(outref_dir, "02_Top50_DotPlot_ByClusterMean.pdf"),
       p_dot, width = 9, height = 11)

# ===================== 模块3：核心肝癌驱动基因小提琴图 =====================
core_gene <- c("TP53", "CTNNB1", "FOXM1", "ZEB1", "TERT", "MYC","GPC3","FBP1","TOP2A","EZH2")
core_gene_filt <- intersect(core_gene, obj_gene_list)
p_vln <- VlnPlot(sub_sce, features = core_gene_filt, ncol = 3) +
  theme_bw() + NoLegend()
ggsave(file.path(outref_dir, "03_Core_Driver_Violin.pdf"), p_vln, width = 12, height = 7)

# ===================== 模块4：仅用90驱动基因 PCA → Harmony 批次校正 → UMAP降维 =====================
# 1 全基因PCA（不再限定features，使用对象内全部基因）
sub_sce <- RunPCA(sub_sce, verbose = FALSE)

# 2 Harmony批次校正，按样本orig.ident整合批次
sub_sce <- RunHarmony(
  object = sub_sce,
  group.by.vars = "orig.ident",
  dims.use = 1:30,
  verbose = FALSE
)

# 3 基于Harmony校正结果做UMAP降维
sub_sce <- RunUMAP(
  object = sub_sce,
  reduction = "harmony",
  dims = 1:30,
  verbose = FALSE
)

# ---------------------- 绘图1：分簇UMAP基础图 ----------------------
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

# ---------------------- 绘图2：批量标记你的90个驱动基因（分面FeaturePlot） ----------------------
# gene_valid 就是你筛选后的90个有效驱动基因列表
# 总基因列表
gene_all <- gene_valid
# 分3组，每组30个
g1 <- gene_all[1:30]
g2 <- gene_all[31:60]
g3 <- gene_all[61:90]

# 第1批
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

# 第2批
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

# 第3批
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



# ===================== 模块5：Slingshot伪时序轨迹（不固定起点+索引bug彻底修复） =====================
library(slingshot)
library(tidyverse)
# 不指定start.clus，由算法自动选择拓扑末端作为轨迹起点
sling_obj <- slingshot(
  Embeddings(sub_sce, "umap"),
  clusterLabels = Idents(sub_sce)
)

# 打印谱系分化链条（控制台输出分支先后顺序）
cat("===== Slingshot 分化谱系流向 =====\n")
print(sling_obj$lineages)

# 提取主干伪时序值
pt_mat <- slingPseudotime(sling_obj)
sub_sce$pseudotime <- pt_mat[, 1]

# 统计每个聚类伪时间均值
pt_cluster_summary <- aggregate(pseudotime ~ seurat_clusters, data = sub_sce@meta.data, FUN = mean)
# 按伪时间从小到大升序排列（数值越小分化越早）
pt_cluster_summary <- pt_cluster_summary[order(pt_cluster_summary$pseudotime), ]
# 强制重置行编号，从1开始，根除旧索引导致的取值错误
rownames(pt_cluster_summary) <- seq_len(nrow(pt_cluster_summary))

cat("\n===== 各簇伪时间均值（从小到大，越早分化越靠前） =====\n")
print(pt_cluster_summary)

# 精准读取排序后第一行，即为本次算法自动判定的最早起始簇
real_start_cluster <- pt_cluster_summary$seurat_clusters[1]
cat("\n✅ 本次轨迹算法自动识别起始簇：", real_start_cluster, "\n")

# 伪时间UMAP可视化
p_pseudo_umap <- FeaturePlot(sub_sce, features = "pseudotime") + 
  ggtitle("Pseudotime Trajectory") +
  theme_bw() +
  theme(
    plot.title = element_text(hjust = 0.5, face = "bold"),
    panel.grid = element_blank()
  )
ggsave(
  file.path(outref_dir, "06_Pseudotime_UMAP.pdf"),
  p_pseudo_umap,
  width = 7,
  height = 6
)

# 拟时序基因趋势曲线：过滤表达量为0的稀疏行，消除geom_smooth警告
expr_matrix <- t(GetAssayData(sub_sce, layer = "data")[core_gene_filt, ])
pseudo_df <- sub_sce@meta.data %>%
  select(pseudotime) %>%
  cbind(expr_matrix) %>%
  pivot_longer(
    cols = -pseudotime,
    names_to = "Gene",
    values_to = "Expression"
  ) %>%
  filter(Expression > 0)

p_pseudo_trend <- ggplot(pseudo_df, aes(x = pseudotime, y = Expression, color = Gene)) +
  geom_smooth(se = FALSE, linewidth = 1, method = "loess") +
  labs(x = "Pseudotime", y = "Normalized Expression") +
  theme_bw() +
  theme(
    legend.position = "right",
    panel.grid = element_blank(),
    plot.title = element_text(hjust = 0.5)
  )
ggsave(
  file.path(outref_dir, "07_Pseudotime_CoreGene_Trend.pdf"),
  p_pseudo_trend,
  width = 10,
  height = 6
)

# ===================== 运行完成提示 =====================
message("🎉 全部分析执行完毕！所有结果统一输出至：", normalizePath(outref_dir))
message("输出文件清单：")
message("1. 90驱动基因热图：01_TumorEpi_90Driver_Heatmap.pdf")
message("2. 差异驱动点图：02_Top_Driver_DotPlot.pdf")
message("3. 核心驱动小提琴：03_Core_Driver_Violin.pdf")
message("4. 驱动基因UMAP分群：04_DriverGene_UMAP_Cluster.pdf")
message("5. 核心基因UMAP表达：05_CoreDriver_UMAP_Expression.pdf")
message("6. 伪时间轨迹UMAP：06_Pseudotime_UMAP.pdf")
message("7. 伪时间基因趋势：07_Pseudotime_CoreGene_Trend.pdf")









library(Seurat)
library(tidyverse)
library(Matrix)
library(infercnv)
library(copykat)
library(SCEVAN)
library(ggplot2)
library(pheatmap)
library(RColorBrewer)
library(patchwork)

set.seed(123)

#============================== FAST参数 ==============================
N_REF<-200
MIN_SAMPLE_CELLS<-30
N_CORES_INFERCNV<-12
N_CORES_COPYKAT<-1
N_CORES_SCEVAN<-8

#============================== 1.读取combined ==============================
combined<-readRDS("HCC_final_annotated_group.rds")
DefaultAssay(combined)<-"RNA"
combined<-JoinLayers(combined)

cat("全部细胞数：",ncol(combined),"\n")
print(table(combined$cell_type_final))
print(table(combined$group))

#============================== 2.正常肝细胞reference ==============================
normal_hep_cells<-rownames(
  combined@meta.data[
    combined$group=="Normal"&
      combined$cell_type_final=="Hepatocytes",
    ,drop=FALSE
  ]
)

cat("combined中Normal Hepatocytes：",length(normal_hep_cells),"\n")

if(length(normal_hep_cells)<20){
  stop("Normal Hepatocytes数量少于20，停止分析")
}

set.seed(123)
if(length(normal_hep_cells)>N_REF){
  normal_hep_cells<-sample(normal_hep_cells,N_REF)
}

cat("FAST模式实际使用Normal Hepatocytes：",length(normal_hep_cells),"\n")

#============================== 3.基因坐标 ==============================
gene_order<-read.delim(
  "gene ordering file.txt",
  header=FALSE,
  sep="\t",
  stringsAsFactors=FALSE
)

colnames(gene_order)<-c("gene","chr","start","end")

gene_order<-gene_order%>%
  distinct(gene,.keep_all=TRUE)%>%
  filter(chr%in%c(paste0("chr",1:22),"chrX","chrY"))

#======================================================================
# PART I
# combined全部细胞快速inferCNV
#======================================================================

#============================== 4.按cell type分组 ==============================
combined$infercnv_group<-as.character(combined$cell_type_final)

combined$infercnv_group[
  colnames(combined)%in%normal_hep_cells
]<-"Normal_Hepatocyte"

print(table(combined$infercnv_group))

#============================== 5.raw counts ==============================
counts_all<-GetAssayData(
  combined,
  assay="RNA",
  layer="counts"
)

counts_all<-counts_all[
  Matrix::rowSums(counts_all)>0,
  ,drop=FALSE
]

common_gene<-intersect(
  rownames(counts_all),
  gene_order$gene
)

gene_order_all<-gene_order[
  match(common_gene,gene_order$gene),
  ,drop=FALSE
]

counts_all<-counts_all[
  gene_order_all$gene,
  ,drop=FALSE
]

#============================== 6.barcode ==============================
old_all<-colnames(counts_all)
new_all<-gsub("-","_",old_all)

if(anyDuplicated(new_all)>0){
  stop("全部细胞barcode替换后出现重复")
}

colnames(counts_all)<-new_all

cell_map_all<-data.frame(
  original=old_all,
  infercnv=new_all,
  stringsAsFactors=FALSE
)

anno_all<-data.frame(
  cell=new_all,
  group=combined$infercnv_group[
    match(old_all,colnames(combined))
  ],
  stringsAsFactors=FALSE
)

write.table(
  as.matrix(counts_all),
  "inferCNV_AllCells_data.txt",
  sep="\t",
  quote=FALSE,
  row.names=TRUE,
  col.names=NA
)

write.table(
  anno_all,
  "inferCNV_AllCells_annotations.txt",
  sep="\t",
  quote=FALSE,
  row.names=FALSE,
  col.names=FALSE
)

write.table(
  gene_order_all,
  "inferCNV_AllCells_gene_order.txt",
  sep="\t",
  quote=FALSE,
  row.names=FALSE,
  col.names=FALSE
)

rm(counts_all)
gc()

#============================== 7.快速运行all-cell inferCNV ==============================
infercnv_all<-CreateInfercnvObject(
  raw_counts_matrix="inferCNV_AllCells_data.txt",
  annotations_file="inferCNV_AllCells_annotations.txt",
  gene_order_file="inferCNV_AllCells_gene_order.txt",
  ref_group_names="Normal_Hepatocyte"
)

infercnv_all<-infercnv::run(
  infercnv_all,
  cutoff=0.05,
  out_dir="inferCNV_AllCells_FAST",
  cluster_by_groups=TRUE,
  denoise=TRUE,
  HMM=FALSE,
  num_threads=N_CORES_INFERCNV,
  analysis_mode="samples",
  plot_steps=FALSE,
  no_prelim_plot=TRUE,
  no_plot=TRUE
)

saveRDS(
  infercnv_all,
  "HCC_inferCNV_AllCells_FAST.rds"
)

#============================== 8.计算all-cell CNV score ==============================
library(Seurat)
library(tidyverse)
library(Matrix)
library(copykat)
library(SCEVAN)
library(ggplot2)
library(pheatmap)
library(RColorBrewer)
library(patchwork)
set.seed(123)
#============================== 参数 ==============================
OUT_DIR<-"inferCNV_AllCells_FAST"
N_REF<-200
CHUNK_SIZE<-1000
MAX_NORMAL_HEP_PLOT<-200
MAX_TUMOR_EPI_PLOT<-500
MAX_OTHER_TYPE_PLOT<-150
MAX_GENE_PER_CHR<-150
MIN_SAMPLE_CELLS<-30
N_CORES_COPYKAT<-1
N_CORES_SCEVAN<-8

dir.create(OUT_DIR,showWarnings=FALSE,recursive=TRUE)

#============================== 8.读取已完成all-cell inferCNV ==============================
infercnv_rds_1<-"HCC_inferCNV_AllCells_FAST.rds"
infercnv_rds_2<-file.path(OUT_DIR,"HCC_inferCNV_AllCells_FAST.rds")

if(file.exists(infercnv_rds_1)){
  infercnv_all<-readRDS(infercnv_rds_1)
}else if(file.exists(infercnv_rds_2)){
  infercnv_all<-readRDS(infercnv_rds_2)
}else{
  stop("没有找到HCC_inferCNV_AllCells_FAST.rds")
}

combined<-readRDS("HCC_final_annotated_group.rds")
DefaultAssay(combined)<-"RNA"
combined<-JoinLayers(combined)

expr_all<-infercnv_all@expr.data
gene_info<-infercnv_all@gene_order

cat("inferCNV矩阵：",nrow(expr_all),"genes ×",ncol(expr_all),"cells\n")
cat("combined细胞数：",ncol(combined),"\n")

#============================== 9.barcode映射 ==============================
cell_map_all<-data.frame(
  original=colnames(combined),
  infercnv=gsub("-","_",colnames(combined)),
  stringsAsFactors=FALSE
)

if(anyDuplicated(cell_map_all$infercnv)>0){
  stop("barcode将'-'替换为'_'后出现重复")
}

matched_cells<-sum(colnames(expr_all)%in%cell_map_all$infercnv)
cat("成功匹配inferCNV细胞：",matched_cells,"/",ncol(expr_all),"\n")

#============================== 10.combined正常肝细胞 ==============================
normal_hep_all<-rownames(
  combined@meta.data[
    combined$group=="Normal"&
      combined$cell_type_final=="Hepatocytes",
    ,drop=FALSE
  ]
)

normal_hep_all<-intersect(normal_hep_all,colnames(combined))

if(length(normal_hep_all)<20){
  stop("combined中Normal Hepatocytes少于20个")
}

set.seed(123)
if(length(normal_hep_all)>N_REF){
  normal_hep_ref<-sample(normal_hep_all,N_REF)
}else{
  normal_hep_ref<-normal_hep_all
}

cat("combined中Normal Hepatocytes：",length(normal_hep_all),"\n")
cat("CopyKAT/SCEVAN使用正常肝细胞：",length(normal_hep_ref),"\n")

#============================== 11.获取inferCNV真正reference ==============================
ref_idx_all<-unlist(infercnv_all@reference_grouped_cell_indices)
ref_cells_infer<-colnames(expr_all)[ref_idx_all]

if(length(ref_cells_infer)<20){
  stop("inferCNV对象中的reference cells少于20个")
}

ref_cells_original<-cell_map_all$original[
  match(ref_cells_infer,cell_map_all$infercnv)
]

cat("inferCNV对象中的reference cells：",length(ref_cells_infer),"\n")

#============================== 12.计算正常reference baseline ==============================
normal_baseline_all<-rowMeans(
  expr_all[,ref_cells_infer,drop=FALSE],
  na.rm=TRUE
)

#============================== 13.分块计算全部细胞CNV score ==============================
all_cells_infer<-colnames(expr_all)
cnv_vec_all<-numeric(length(all_cells_infer))
names(cnv_vec_all)<-all_cells_infer
block_start<-seq(1,length(all_cells_infer),by=CHUNK_SIZE)

for(i in seq_along(block_start)){
  s<-block_start[i]
  e<-min(s+CHUNK_SIZE-1,length(all_cells_infer))
  tmp<-expr_all[,s:e,drop=FALSE]
  tmp<-sweep(tmp,1,normal_baseline_all,FUN="-")
  cnv_vec_all[s:e]<-colMeans(tmp^2,na.rm=TRUE)
  rm(tmp)
  if(i%%10==0||e==length(all_cells_infer)){
    gc()
    cat("CNV score进度：",e,"/",length(all_cells_infer),"\n")
  }
}

CNV_all<-data.frame(
  infercnv_cell=names(cnv_vec_all),
  CNV_score=as.numeric(cnv_vec_all),
  stringsAsFactors=FALSE
)

CNV_all$cell<-cell_map_all$original[
  match(CNV_all$infercnv_cell,cell_map_all$infercnv)
]

CNV_all$cell_type<-as.character(
  combined$cell_type_final[
    match(CNV_all$cell,colnames(combined))
  ]
)

CNV_all$group<-as.character(
  combined$group[
    match(CNV_all$cell,colnames(combined))
  ]
)

CNV_all<-CNV_all%>%
  filter(!is.na(cell),!is.na(cell_type))

write.csv(
  CNV_all,
  file.path(OUT_DIR,"inferCNV_AllCells_CellLevel_CNVscore_FAST.csv"),
  row.names=FALSE
)

#============================== 14.CNV-high阈值 ==============================
normal_score_all<-CNV_all$CNV_score[
  CNV_all$infercnv_cell%in%ref_cells_infer
]

threshold_all<-as.numeric(
  quantile(normal_score_all,0.95,na.rm=TRUE)
)

CNV_all$CNV_status<-ifelse(
  CNV_all$CNV_score>threshold_all,
  "CNV-high",
  "CNV-low"
)

cat("Normal Hepatocyte 95% CNV threshold：",threshold_all,"\n")

write.csv(
  data.frame(CNV_threshold=threshold_all),
  file.path(OUT_DIR,"inferCNV_CNV_Threshold_FAST.csv"),
  row.names=FALSE
)

#============================== 15.按cell type统计CNV ==============================
celltype_CNV<-CNV_all%>%
  group_by(cell_type)%>%
  summarise(
    cell_number=n(),
    mean_CNV=mean(CNV_score,na.rm=TRUE),
    median_CNV=median(CNV_score,na.rm=TRUE),
    CNV_high_cells=sum(CNV_status=="CNV-high",na.rm=TRUE),
    CNV_high_fraction=mean(CNV_status=="CNV-high",na.rm=TRUE),
    .groups="drop"
  )%>%
  arrange(desc(median_CNV),desc(CNV_high_fraction))

print(celltype_CNV)

write.csv(
  celltype_CNV,
  file.path(OUT_DIR,"inferCNV_AllCells_CellType_CNV_Summary_FAST.csv"),
  row.names=FALSE
)

cat("CNV异常最高细胞类型：",celltype_CNV$cell_type[1],"\n")

#============================== 16.CNV score小提琴图 ==============================
q995<-quantile(CNV_all$CNV_score,0.995,na.rm=TRUE)
CNV_all$CNV_plot<-pmin(CNV_all$CNV_score,q995)

CNV_all$cell_type<-factor(
  CNV_all$cell_type,
  levels=rev(celltype_CNV$cell_type)
)

n_type<-length(unique(CNV_all$cell_type))
cell_cols<-colorRampPalette(brewer.pal(12,"Set3"))(n_type)

p_all<-ggplot(
  CNV_all,
  aes(x=cell_type,y=CNV_plot,fill=cell_type)
)+
  geom_violin(trim=FALSE,scale="width",color="black",linewidth=0.3)+
  geom_boxplot(width=0.1,fill="white",outlier.shape=NA)+
  geom_hline(yintercept=threshold_all,linetype="dashed")+
  scale_fill_manual(values=cell_cols)+
  coord_flip()+
  labs(
    x="Cell type",
    y="CNV abnormality score",
    title="inferCNV abnormality across cell types"
  )+
  theme_classic(base_size=14)+
  theme(legend.position="none")

ggsave(
  file.path(OUT_DIR,"inferCNV_AllCells_CNVscore_by_CellType_FAST.pdf"),
  p_all,
  width=9,
  height=8
)

#============================== 17.CNV-high比例图 ==============================
p_fraction<-ggplot(
  celltype_CNV,
  aes(x=reorder(cell_type,CNV_high_fraction),y=CNV_high_fraction)
)+
  geom_col(color="black",linewidth=0.4)+
  coord_flip()+
  scale_y_continuous(limits=c(0,1),labels=scales::percent_format())+
  labs(
    x="Cell type",
    y="CNV-high fraction",
    title="Fraction of CNV-high cells across cell types"
  )+
  theme_classic(base_size=14)

ggsave(
  file.path(OUT_DIR,"inferCNV_AllCells_CNVHighFraction_FAST.pdf"),
  p_fraction,
  width=8,
  height=7
)

#======================================================================
# 抽样绘制all-cell CNV landscape
#======================================================================

#============================== 18.heatmap metadata ==============================
heat_meta<-data.frame(
  infer_cell=colnames(expr_all),
  stringsAsFactors=FALSE
)

heat_meta$cell<-cell_map_all$original[
  match(heat_meta$infer_cell,cell_map_all$infercnv)
]

heat_meta$CellType<-as.character(
  combined$cell_type_final[
    match(heat_meta$cell,colnames(combined))
  ]
)

heat_meta<-heat_meta%>%
  filter(!is.na(cell),!is.na(CellType))

heat_meta$CellType[
  heat_meta$infer_cell%in%ref_cells_infer
]<-"Normal Hepatocyte"

#============================== 19.按cell type抽样 ==============================
set.seed(123)

normal_plot<-heat_meta%>%
  filter(CellType=="Normal Hepatocyte")

if(nrow(normal_plot)>MAX_NORMAL_HEP_PLOT){
  normal_plot<-slice_sample(normal_plot,n=MAX_NORMAL_HEP_PLOT)
}

tumor_plot<-heat_meta%>%
  filter(CellType=="Tumor Epithelial Cells")

if(nrow(tumor_plot)>MAX_TUMOR_EPI_PLOT){
  tumor_plot<-slice_sample(tumor_plot,n=MAX_TUMOR_EPI_PLOT)
}

other_plot<-heat_meta%>%
  filter(
    CellType!="Normal Hepatocyte",
    CellType!="Tumor Epithelial Cells"
  )%>%
  group_by(CellType)%>%
  group_modify(~{
    n_take<-min(nrow(.x),MAX_OTHER_TYPE_PLOT)
    slice_sample(.x,n=n_take)
  })%>%
  ungroup()

plot_meta<-bind_rows(normal_plot,tumor_plot,other_plot)%>%
  distinct(infer_cell,.keep_all=TRUE)

cat("抽样heatmap细胞数：",nrow(plot_meta),"\n")
print(table(plot_meta$CellType))

#============================== 20.固定cell type顺序 ==============================
type_order<-c(
  "Normal Hepatocyte",
  "Hepatocytes",
  "Epithelial Cells",
  "Tumor Epithelial Cells",
  "Endothelial Cells",
  "HSCs",
  "Macrophages (TAM)",
  "B Cells",
  "T Cells",
  "CD4+T Cells",
  "CD8+T Cells",
  "NK Cells"
)

type_order<-type_order[
  type_order%in%unique(plot_meta$CellType)
]

type_order<-c(
  type_order,
  setdiff(unique(plot_meta$CellType),type_order)
)

plot_meta$CellType<-factor(
  plot_meta$CellType,
  levels=type_order
)

plot_meta<-plot_meta%>%
  arrange(CellType)

#============================== 21.按染色体抽样基因 ==============================
gene_info$gene<-rownames(gene_info)

chr_order<-c(
  paste0("chr",1:22),
  "chrX",
  "chrY"
)

gene_info$chr<-factor(
  gene_info$chr,
  levels=chr_order
)

gene_info<-gene_info%>%
  filter(
    gene%in%rownames(expr_all),
    !is.na(chr)
  )%>%
  arrange(chr,start)

gene_plot_df<-gene_info%>%
  group_by(chr)%>%
  group_modify(~{
    if(nrow(.x)<=MAX_GENE_PER_CHR){
      return(.x)
    }
    idx<-unique(
      round(
        seq(1,nrow(.x),length.out=MAX_GENE_PER_CHR)
      )
    )
    .x[idx,,drop=FALSE]
  })%>%
  ungroup()

plot_genes<-gene_plot_df$gene
plot_cells<-plot_meta$infer_cell

expr_plot<-expr_all[
  plot_genes,
  plot_cells,
  drop=FALSE
]

cat(
  "heatmap矩阵：",
  nrow(expr_plot),
  "genes ×",
  ncol(expr_plot),
  "cells\n"
)

#============================== 22.染色体和cell type分隔 ==============================
chr_count<-table(gene_plot_df$chr)
chr_count<-chr_count[chr_count>0]
chr_gap<-cumsum(as.integer(chr_count))

if(length(chr_gap)>1){
  chr_gap<-chr_gap[-length(chr_gap)]
}

type_count<-table(plot_meta$CellType)
type_count<-type_count[type_count>0]
type_gap<-cumsum(as.integer(type_count))

if(length(type_gap)>1){
  type_gap<-type_gap[-length(type_gap)]
}

#============================== 23.annotation ==============================
annotation_row<-data.frame(
  CellType=plot_meta$CellType
)

rownames(annotation_row)<-plot_meta$infer_cell

celltype_levels<-levels(
  droplevels(plot_meta$CellType)
)

annotation_colors<-list(
  CellType=setNames(
    colorRampPalette(brewer.pal(12,"Set3"))(
      length(celltype_levels)
    ),
    celltype_levels
  )
)

#============================== 24.CNV heatmap颜色 ==============================
cnv_colors<-colorRampPalette(
  c(
    "#2166AC",
    "#67A9CF",
    "#D1E5F0",
    "white",
    "#FDDBC7",
    "#EF8A62",
    "#B2182B"
  )
)(100)

dev_max<-quantile(
  abs(expr_plot-1),
  0.995,
  na.rm=TRUE
)

dev_max<-max(as.numeric(dev_max),0.1)

breaks<-seq(
  1-dev_max,
  1+dev_max,
  length.out=101
)

#============================== 25.输出抽样CNV heatmap ==============================
#============================== 25.输出抽样CNV heatmap ==============================

#仅用于绘图的显示范围，不修改原始expr_plot
center<-1

dev_max<-quantile(
  abs(expr_plot-center),
  0.99,
  na.rm=TRUE
)

dev_max<-as.numeric(dev_max)

#防止颜色范围过宽导致图太淡
dev_max<-max(dev_max,0.08)
dev_max<-min(dev_max,0.18)

cat("CNV heatmap显示范围：", round(center-dev_max,3),"至", round(center+dev_max,3), "\n")

#更强的红-白-蓝颜色
cnv_colors<-colorRampPalette(
  c("#053061", "#2166AC","#4393C3","#92C5DE", "#D1E5F0", "#FFFFFF","#FDDBC7", "#F4A582", "#D6604D","#B2182B","#67001F"
  )
)(200)

breaks<-seq(
  center-dev_max,
  center+dev_max,
  length.out=201
)

#只截断显示范围，不改变原始inferCNV结果
expr_plot_display<-expr_plot

expr_plot_display[
  expr_plot_display<center-dev_max
]<-center-dev_max

expr_plot_display[
  expr_plot_display>center+dev_max
]<-center+dev_max

#增加细胞类型之间的黑色分隔效果
pdf_file<-file.path(
  OUT_DIR,
  "inferCNV_AllCells_Sampled_CellType_Heatmap_FAST.pdf"
)

cairo_pdf(
  pdf_file,
  width=20,
  height=14
)

pheatmap(
  t(expr_plot_display),
  scale="none",
  cluster_rows=FALSE,
  cluster_cols=FALSE,
  annotation_row=annotation_row,
  annotation_colors=annotation_colors,
  gaps_row=type_gap,
  gaps_col=chr_gap,
  color=cnv_colors,
  breaks=breaks,
  border_color=NA,
  show_rownames=FALSE,
  show_colnames=FALSE,
  annotation_names_row=FALSE,
  annotation_legend=TRUE,
  legend=TRUE,
  fontsize=8,
  main="inferCNV landscape across cell types"
)
dev.off()

write.csv(plot_meta,file.path(OUT_DIR,"inferCNV_Sampled_Cell_Metadata_FAST.csv"),row.names=FALSE)

cat("已输出：", pdf_file,"\n")



#============================== 26.CNV结果回填combined ==============================
score_map<-setNames(
  CNV_all$CNV_score,
  CNV_all$cell
)

status_map<-setNames(
  CNV_all$CNV_status,
  CNV_all$cell
)

combined$inferCNV_score<-score_map[
  colnames(combined)
]

combined$inferCNV_status<-status_map[
  colnames(combined)
]

saveRDS(
  combined,
  file.path(OUT_DIR,"HCC_AllCells_inferCNV_Score_Annotated.rds")
)

#======================================================================
# PART II Tumor Epithelial Cells三算法
#======================================================================

#============================== 27.提取Tumor Epithelial Cells ==============================
tumor_epi<-subset(
  combined,
  subset=cell_type_final=="Tumor Epithelial Cells"
)

DefaultAssay(tumor_epi)<-"RNA"
tumor_epi<-JoinLayers(tumor_epi)

cat("Tumor Epithelial Cells：",ncol(tumor_epi),"\n")
print(table(tumor_epi$seurat_clusters))
print(table(tumor_epi$orig.ident))

saveRDS(
  tumor_epi,
  file.path(OUT_DIR,"HCC_TumorEpithelial_Candidate_FAST.rds")
)

#============================== 28.inferCNV作为第一票 ==============================
tumor_epi$inferCNV_call<-case_when(
  tumor_epi$inferCNV_score>threshold_all~"Malignant",
  !is.na(tumor_epi$inferCNV_score)~"Non-malignant",
  TRUE~NA_character_
)

cat("\n========== inferCNV ==========\n")
print(table(tumor_epi$inferCNV_call,useNA="ifany"))

#============================== 29.inferCNV cluster统计 ==============================
infer_cluster_summary<-tumor_epi@meta.data%>%
  group_by(seurat_clusters)%>%
  summarise(
    total_cells=n(),
    median_CNV=median(inferCNV_score,na.rm=TRUE),
    mean_CNV=mean(inferCNV_score,na.rm=TRUE),
    inferCNV_malignant=sum(inferCNV_call=="Malignant",na.rm=TRUE),
    inferCNV_fraction=mean(inferCNV_call=="Malignant",na.rm=TRUE),
    .groups="drop"
  )%>%
  arrange(desc(inferCNV_fraction),desc(median_CNV))

print(infer_cluster_summary)

write.csv(
  infer_cluster_summary,
  file.path(OUT_DIR,"HCC_TumorEpithelial_inferCNV_ClusterSummary_FAST.csv"),
  row.names=FALSE
)

#======================================================================
# CopyKAT
#======================================================================
#============================== 30.CopyKAT参数 ==============================
if(.Platform$OS.type=="windows"){
  N_CORES_COPYKAT<-1
}else{
  N_CORES_COPYKAT<-8
}

cat("当前系统：",.Platform$OS.type,"\n")
cat("CopyKAT cores：",N_CORES_COPYKAT,"\n")

tumor_epi_ck<-subset(tumor_epi,subset=group=="Tumor")
sample_list<-unique(as.character(tumor_epi_ck$orig.ident))
COPYKAT_DIR<-file.path(OUT_DIR,"CopyKAT_TumorEpithelial_FAST")
dir.create(COPYKAT_DIR,showWarnings=FALSE,recursive=TRUE)

copykat_pred_list<-list()
old_wd<-getwd()

#============================== 31.CopyKAT逐样本运行 ==============================
for(sample_i in sample_list){
  message("\n==============================")
  message("CopyKAT：",sample_i)
  message("==============================")
  
  query_cells<-colnames(tumor_epi)[tumor_epi$orig.ident==sample_i]
  message("Tumor epithelial cells：",length(query_cells))
  
  if(length(query_cells)<MIN_SAMPLE_CELLS){
    message("Skip：cells < ",MIN_SAMPLE_CELLS)
    next
  }
  
  result_csv<-file.path(COPYKAT_DIR,paste0(make.names(sample_i),"_prediction.csv"))
  
  if(file.exists(result_csv)){
    message("已有CopyKAT结果，直接读取：",result_csv)
    tmp_result<-tryCatch(
      read.csv(result_csv,stringsAsFactors=FALSE),
      error=function(e)NULL
    )
    
    if(!is.null(tmp_result)&&nrow(tmp_result)>0&&all(c("cell","copyKAT_raw")%in%colnames(tmp_result))){
      copykat_pred_list[[sample_i]]<-tmp_result
      next
    }else{
      message("已有文件为空或格式异常，将重新运行")
    }
  }
  
  ref_use<-setdiff(normal_hep_ref,query_cells)
  cells_use<-unique(c(query_cells,ref_use))
  cells_use<-intersect(cells_use,colnames(combined))
  
  message("Reference cells：",length(ref_use))
  message("CopyKAT total cells：",length(cells_use))
  
  tmp<-subset(combined,cells=cells_use)
  DefaultAssay(tmp)<-"RNA"
  tmp<-JoinLayers(tmp)
  
  rawmat<-GetAssayData(tmp,assay="RNA",layer="counts")
  rawmat<-rawmat[Matrix::rowSums(rawmat)>0,,drop=FALSE]
  
  ref_use<-intersect(ref_use,colnames(rawmat))
  
  if(length(ref_use)<20){
    message("Skip ",sample_i,": available normal references < 20")
    rm(tmp,rawmat)
    gc()
    next
  }
  
  sample_dir<-file.path(COPYKAT_DIR,make.names(sample_i))
  dir.create(sample_dir,recursive=TRUE,showWarnings=FALSE)
  
  setwd(sample_dir)
  
  ck<-tryCatch(
    copykat::copykat(
      rawmat=rawmat,
      id.type="S",
      cell.line="no",
      ngene.chr=5,
      min.gene.per.cell=200,
      LOW.DR=0.05,
      UP.DR=0.1,
      win.size=25,
      norm.cell.names=ref_use,
      KS.cut=0.1,
      sam.name=paste0("HCC_",make.names(sample_i)),
      distance="euclidean",
      output.seg="FALSE",
      plot.genes="FALSE",
      genome="hg20",
      n.cores=N_CORES_COPYKAT
    ),
    error=function(e){
      message("CopyKAT ERROR ",sample_i,": ",e$message)
      NULL
    }
  )
  
  setwd(old_wd)
  rm(tmp,rawmat)
  gc()
  
  if(is.null(ck)){
    message("CopyKAT失败：",sample_i)
    next
  }
  
  saveRDS(
    ck,
    file.path(COPYKAT_DIR,paste0(make.names(sample_i),"_copykat.rds"))
  )
  
  if(is.null(ck$prediction)){
    message("CopyKAT prediction为空：",sample_i)
    rm(ck)
    gc()
    next
  }
  
  pred<-as.data.frame(ck$prediction)
  
  message("CopyKAT prediction rows：",nrow(pred))
  message("CopyKAT prediction columns：",paste(colnames(pred),collapse=", "))
  
  if("cell.names"%in%colnames(pred)){
    pred$cell<-as.character(pred$cell.names)
  }else if("cell"%in%colnames(pred)){
    pred$cell<-as.character(pred$cell)
  }else{
    pred$cell<-rownames(pred)
  }
  
  if(!"copykat.pred"%in%colnames(pred)){
    message("copykat.pred不存在：",sample_i)
    rm(ck,pred)
    gc()
    next
  }
  
  pred_out<-data.frame(
    cell=as.character(pred$cell),
    copyKAT_raw=as.character(pred$copykat.pred),
    sample=sample_i,
    stringsAsFactors=FALSE
  )
  
  pred_out<-pred_out[pred_out$cell%in%query_cells,,drop=FALSE]
  
  message("成功映射回Tumor epithelial：",nrow(pred_out),"/",length(query_cells))
  
  if(nrow(pred_out)==0){
    message("WARNING：CopyKAT结果无法映射到query cells：",sample_i)
    rm(ck,pred,pred_out)
    gc()
    next
  }
  
  write.csv(pred_out,result_csv,row.names=FALSE)
  copykat_pred_list[[sample_i]]<-pred_out
  
  rm(ck,pred,pred_out)
  gc()
}

setwd(old_wd)

#============================== 32.合并CopyKAT结果 ==============================
if(length(copykat_pred_list)>0){
  copykat_df<-bind_rows(copykat_pred_list)
}else{
  copykat_df<-data.frame(
    cell=character(0),
    copyKAT_raw=character(0),
    sample=character(0),
    stringsAsFactors=FALSE
  )
}

cat("\nCopyKAT成功获得prediction的细胞数：",nrow(copykat_df),"\n")
cat("成功样本数：",length(copykat_pred_list),"/",length(sample_list),"\n")

if(nrow(copykat_df)>0){
  print(table(copykat_df$copyKAT_raw,useNA="ifany"))
}

write.csv(
  copykat_df,
  file.path(OUT_DIR,"HCC_CopyKAT_TumorEpithelial_FAST.csv"),
  row.names=FALSE
)

#============================== 33.安全回填tumor_epi ==============================
tumor_epi$copyKAT_raw<-rep(NA_character_,ncol(tumor_epi))

if(nrow(copykat_df)>0){
  copykat_df<-copykat_df%>%dplyr::distinct(cell,.keep_all=TRUE)
  
  match_idx<-match(colnames(tumor_epi),copykat_df$cell)
  valid_idx<-which(!is.na(match_idx))
  
  tumor_epi$copyKAT_raw[valid_idx]<-
    copykat_df$copyKAT_raw[match_idx[valid_idx]]
}

tumor_epi$copyKAT_call<-case_when(
  tolower(tumor_epi$copyKAT_raw)=="aneuploid"~"Malignant",
  tolower(tumor_epi$copyKAT_raw)=="diploid"~"Non-malignant",
  TRUE~NA_character_
)

cat("\n========== CopyKAT最终结果 ==========\n")
print(table(tumor_epi$copyKAT_call,useNA="ifany"))

cat(
  "有CopyKAT结果：",
  sum(!is.na(tumor_epi$copyKAT_call)),
  "/",
  ncol(tumor_epi),
  "\n"
)

cat(
  "CopyKAT覆盖率：",
  round(100*mean(!is.na(tumor_epi$copyKAT_call)),2),
  "%\n"
)

#============================== 34.按cluster查看CopyKAT ==============================
copykat_cluster_summary<-tumor_epi@meta.data%>%
  group_by(seurat_clusters)%>%
  summarise(
    total_cells=n(),
    CopyKAT_available=sum(!is.na(copyKAT_call)),
    CopyKAT_aneuploid=sum(copyKAT_call=="Malignant",na.rm=TRUE),
    CopyKAT_diploid=sum(copyKAT_call=="Non-malignant",na.rm=TRUE),
    CopyKAT_aneuploid_fraction=ifelse(
      CopyKAT_available>0,
      CopyKAT_aneuploid/CopyKAT_available,
      NA_real_
    ),
    .groups="drop"
  )

print(copykat_cluster_summary)

write.csv(
  copykat_cluster_summary,
  file.path(OUT_DIR,"HCC_TumorEpithelial_CopyKAT_ClusterSummary_FAST.csv"),
  row.names=FALSE
)

#============================== 35.保存Checkpoint ==============================
saveRDS(
  tumor_epi,
  file.path(OUT_DIR,"HCC_TumorEpithelial_after_CopyKAT_FAST.rds")
)

cat("\nCopyKAT完成，可以继续SCEVAN。\n")

#======================================================================
# SCEVAN
#======================================================================

#============================== 32.SCEVAN准备 ==============================
SCEVAN_DIR<-file.path(OUT_DIR,"SCEVAN_TumorEpithelial_FAST")
dir.create(SCEVAN_DIR,showWarnings=FALSE,recursive=TRUE)

scevan_pred_list<-list()

#============================== 33.SCEVAN按样本运行 ==============================
for(sample_i in sample_list){
  message("SCEVAN：",sample_i)
  
  query_cells<-colnames(tumor_epi)[
    tumor_epi$orig.ident==sample_i
  ]
  
  if(length(query_cells)<MIN_SAMPLE_CELLS){
    message("Skip：cells < ",MIN_SAMPLE_CELLS)
    next
  }
  
  result_csv<-file.path(
    SCEVAN_DIR,
    paste0(make.names(sample_i),"_prediction.csv")
  )
  
  if(file.exists(result_csv)){
    message("已有SCEVAN结果，直接读取")
    scevan_pred_list[[sample_i]]<-read.csv(
      result_csv,
      stringsAsFactors=FALSE
    )
    next
  }
  
  cells_use<-unique(
    c(query_cells,normal_hep_ref)
  )
  
  tmp<-subset(
    combined,
    cells=cells_use
  )
  
  DefaultAssay(tmp)<-"RNA"
  tmp<-JoinLayers(tmp)
  
  count_mtx<-GetAssayData(
    tmp,
    assay="RNA",
    layer="counts"
  )
  
  count_mtx<-count_mtx[
    Matrix::rowSums(count_mtx)>0,
    ,
    drop=FALSE
  ]
  
  scevan_dir<-file.path(
    SCEVAN_DIR,
    make.names(sample_i)
  )
  
  dir.create(
    scevan_dir,
    recursive=TRUE,
    showWarnings=FALSE
  )
  
  sce_res<-tryCatch(
    SCEVAN::pipelineCNA(
      count_mtx=count_mtx,
      sample=paste0("HCC_",make.names(sample_i)),
      par_cores=N_CORES_SCEVAN,
      norm_cells=normal_hep_ref,
      FIXED_NORMAL_CELLS=FALSE,
      SUBCLONES=FALSE,
      ClonalCN=FALSE,
      plotTree=FALSE,
      organism="human",
      output_dir=scevan_dir
    ),
    error=function(e){
      message(
        "SCEVAN ERROR ",
        sample_i,
        ": ",
        e$message
      )
      NULL
    }
  )
  
  rm(tmp,count_mtx)
  gc()
  
  if(is.null(sce_res)){
    next
  }
  
  saveRDS(
    sce_res,
    file.path(
      SCEVAN_DIR,
      paste0(make.names(sample_i),"_SCEVAN.rds")
    )
  )
  
  if(is.list(sce_res)&&"classDf"%in%names(sce_res)){
    sce_df<-as.data.frame(sce_res$classDf)
  }else if(is.data.frame(sce_res)){
    sce_df<-as.data.frame(sce_res)
  }else{
    message("无法识别SCEVAN输出：",sample_i)
    rm(sce_res)
    gc()
    next
  }
  
  if(!"class"%in%colnames(sce_df)){
    message("SCEVAN没有class列：",sample_i)
    print(colnames(sce_df))
    rm(sce_res,sce_df)
    gc()
    next
  }
  
  if("cell"%in%colnames(sce_df)){
    sce_df$cell_id<-as.character(sce_df$cell)
  }else if("cell.names"%in%colnames(sce_df)){
    sce_df$cell_id<-as.character(sce_df$cell.names)
  }else{
    sce_df$cell_id<-rownames(sce_df)
  }
  
  pred_out<-data.frame(
    cell=sce_df$cell_id,
    SCEVAN_raw=as.character(sce_df$class),
    sample=sample_i,
    stringsAsFactors=FALSE
  )
  
  pred_out<-pred_out[
    pred_out$cell%in%query_cells,
    ,
    drop=FALSE
  ]
  
  write.csv(
    pred_out,
    result_csv,
    row.names=FALSE
  )
  
  scevan_pred_list[[sample_i]]<-pred_out
  
  rm(sce_res,sce_df,pred_out)
  gc()
}

if(length(scevan_pred_list)>0){
  scevan_df<-bind_rows(scevan_pred_list)
}else{
  scevan_df<-data.frame(
    cell=character(),
    SCEVAN_raw=character(),
    sample=character()
  )
}

write.csv(
  scevan_df,
  file.path(OUT_DIR,"HCC_SCEVAN_TumorEpithelial_FAST.csv"),
  row.names=FALSE
)

scevan_map<-setNames(
  scevan_df$SCEVAN_raw,
  scevan_df$cell
)

tumor_epi$SCEVAN_raw<-scevan_map[
  colnames(tumor_epi)
]

tumor_epi$SCEVAN_call<-case_when(
  tolower(tumor_epi$SCEVAN_raw)%in%
    c("tumor","malignant")~"Malignant",
  tolower(tumor_epi$SCEVAN_raw)%in%
    c("normal","non-malignant","nonmalignant")~"Non-malignant",
  TRUE~NA_character_
)

cat("\n========== SCEVAN ==========\n")
print(table(tumor_epi$SCEVAN_call,useNA="ifany"))

#======================================================================
# 三算法Consensus
#======================================================================

#============================== 34.转换vote ==============================
tumor_epi$inferCNV_vote<-case_when(
  tumor_epi$inferCNV_call=="Malignant"~1,
  tumor_epi$inferCNV_call=="Non-malignant"~0,
  TRUE~NA_real_
)

tumor_epi$copyKAT_vote<-case_when(
  tumor_epi$copyKAT_call=="Malignant"~1,
  tumor_epi$copyKAT_call=="Non-malignant"~0,
  TRUE~NA_real_
)

tumor_epi$SCEVAN_vote<-case_when(
  tumor_epi$SCEVAN_call=="Malignant"~1,
  tumor_epi$SCEVAN_call=="Non-malignant"~0,
  TRUE~NA_real_
)

vote_matrix<-cbind(
  inferCNV=tumor_epi$inferCNV_vote,
  CopyKAT=tumor_epi$copyKAT_vote,
  SCEVAN=tumor_epi$SCEVAN_vote
)

tumor_epi$n_algorithm_available<-rowSums(
  !is.na(vote_matrix)
)

tumor_epi$malignant_votes<-rowSums(
  vote_matrix,
  na.rm=TRUE
)

#============================== 35.Consensus分类 ==============================
tumor_epi$Malignant_consensus<-case_when(
  tumor_epi$n_algorithm_available==3&
    tumor_epi$malignant_votes==3~
    "High-confidence malignant",
  tumor_epi$n_algorithm_available==3&
    tumor_epi$malignant_votes==2~
    "Consensus malignant",
  tumor_epi$n_algorithm_available==3&
    tumor_epi$malignant_votes==1~
    "Uncertain",
  tumor_epi$n_algorithm_available==3&
    tumor_epi$malignant_votes==0~
    "Non-malignant-like",
  tumor_epi$n_algorithm_available==2&
    tumor_epi$malignant_votes==2~
    "Consensus malignant",
  tumor_epi$n_algorithm_available==2&
    tumor_epi$malignant_votes==1~
    "Uncertain",
  tumor_epi$n_algorithm_available==2&
    tumor_epi$malignant_votes==0~
    "Non-malignant-like",
  TRUE~"Insufficient"
)

tumor_epi$high_confidence_malignant<-
  tumor_epi$n_algorithm_available==3&
  tumor_epi$malignant_votes==3

tumor_epi$main_malignant<-
  tumor_epi$n_algorithm_available>=2&
  tumor_epi$malignant_votes>=2

cat("\n========== Consensus ==========\n")
print(table(tumor_epi$Malignant_consensus,useNA="ifany"))

#============================== 36.cluster统计 ==============================
safe_fraction<-function(x){
  if(all(is.na(x))){
    return(NA_real_)
  }
  mean(x,na.rm=TRUE)
}

cluster_summary<-tumor_epi@meta.data%>%
  group_by(seurat_clusters)%>%
  summarise(
    total_cells=n(),
    median_CNV=median(inferCNV_score,na.rm=TRUE),
    inferCNV_fraction=safe_fraction(inferCNV_call=="Malignant"),
    CopyKAT_fraction=safe_fraction(copyKAT_call=="Malignant"),
    SCEVAN_fraction=safe_fraction(SCEVAN_call=="Malignant"),
    high_conf_fraction=mean(high_confidence_malignant,na.rm=TRUE),
    consensus_fraction=mean(main_malignant,na.rm=TRUE),
    .groups="drop"
  )%>%
  arrange(
    desc(consensus_fraction),
    desc(high_conf_fraction),
    desc(median_CNV)
  )

cluster_summary$cluster_status<-case_when(
  cluster_summary$consensus_fraction>=0.70~
    "Malignant cluster",
  cluster_summary$consensus_fraction<0.30~
    "Non-malignant-like cluster",
  TRUE~
    "Mixed/Uncertain cluster"
)

print(cluster_summary)

write.csv(
  cluster_summary,
  file.path(
    OUT_DIR,
    "HCC_TumorEpithelial_ThreeAlgorithms_ClusterSummary_FAST.csv"
  ),
  row.names=FALSE
)

#============================== 37.cluster恶性比例图 ==============================
p_cluster<-ggplot(
  cluster_summary,
  aes(
    x=reorder(
      as.character(seurat_clusters),
      consensus_fraction
    ),
    y=consensus_fraction,
    fill=cluster_status
  )
)+
  geom_col(color="black",linewidth=0.4)+
  geom_hline(
    yintercept=c(0.30,0.70),
    linetype="dashed"
  )+
  coord_flip()+
  scale_y_continuous(
    limits=c(0,1),
    labels=scales::percent_format()
  )+
  labs(
    x="Tumor Epithelial cluster",
    y="Consensus malignant fraction (>=2/3)",
    title="Three-algorithm malignant fraction"
  )+
  theme_classic(base_size=14)

ggsave(
  file.path(
    OUT_DIR,
    "HCC_TumorEpithelial_Cluster_MalignantFraction_FAST.pdf"
  ),
  p_cluster,
  width=8,
  height=6
)

#============================== 38.三算法UMAP ==============================
binary_cols<-c(
  "Malignant"="#D73027",
  "Non-malignant"="#BDBDBD"
)

p1<-DimPlot(
  tumor_epi,
  reduction="umap",
  group.by="inferCNV_call",
  cols=binary_cols,
  raster=FALSE
)+ggtitle("inferCNV")

p2<-DimPlot(
  tumor_epi,
  reduction="umap",
  group.by="copyKAT_call",
  cols=binary_cols,
  raster=FALSE
)+ggtitle("CopyKAT")

p3<-DimPlot(
  tumor_epi,
  reduction="umap",
  group.by="SCEVAN_call",
  cols=binary_cols,
  raster=FALSE
)+ggtitle("SCEVAN")

consensus_cols<-c(
  "High-confidence malignant"="#B2182B",
  "Consensus malignant"="#EF8A62",
  "Uncertain"="#FDB863",
  "Non-malignant-like"="#BDBDBD",
  "Insufficient"="#E0E0E0"
)

p4<-DimPlot(
  tumor_epi,
  reduction="umap",
  group.by="Malignant_consensus",
  cols=consensus_cols,
  raster=FALSE
)+ggtitle("Three-algorithm consensus")

pdf(
  file.path(
    OUT_DIR,
    "HCC_TumorEpithelial_ThreeAlgorithms_UMAP_FAST.pdf"
  ),
  width=16,
  height=12
)

print((p1+p2)/(p3+p4))
dev.off()

#============================== 39.Vote UMAP ==============================
p_vote<-FeaturePlot(
  tumor_epi,
  features="malignant_votes",
  reduction="umap",
  min.cutoff=0,
  max.cutoff=3,
  raster=FALSE
)+ggtitle("Malignant algorithm votes")

ggsave(
  file.path(
    OUT_DIR,
    "HCC_TumorEpithelial_MalignantVotes_FAST.pdf"
  ),
  p_vote,
  width=7,
  height=6
)

#============================== 40.cell-level结果 ==============================
cell_result<-tumor_epi@meta.data%>%
  rownames_to_column("cell")%>%
  dplyr::select(
    any_of(
      c(
        "cell",
        "orig.ident",
        "dataset",
        "seurat_clusters",
        "inferCNV_score",
        "inferCNV_call",
        "copyKAT_raw",
        "copyKAT_call",
        "SCEVAN_raw",
        "SCEVAN_call",
        "malignant_votes",
        "n_algorithm_available",
        "Malignant_consensus",
        "high_confidence_malignant",
        "main_malignant"
      )
    )
  )

write.csv(
  cell_result,
  file.path(
    OUT_DIR,
    "HCC_TumorEpithelial_ThreeAlgorithms_CellConsensus_FAST.csv"
  ),
  row.names=FALSE
)

#============================== 41.3/3高可信度验证集 ==============================
high_conf_cells<-colnames(tumor_epi)[
  tumor_epi$high_confidence_malignant%in%TRUE
]

if(length(high_conf_cells)>0){
  high_conf_sce<-subset(
    tumor_epi,
    cells=high_conf_cells
  )
}else{
  high_conf_sce<-NULL
}

saveRDS(
  high_conf_sce,
  file.path(
    OUT_DIR,
    "HCC_TumorEpithelial_HighConfidence_3of3_FAST.rds"
  )
)

write.table(
  high_conf_cells,
  file.path(
    OUT_DIR,
    "HCC_TumorEpithelial_HighConfidence_3of3_FAST.txt"
  ),
  quote=FALSE,
  row.names=FALSE,
  col.names=FALSE
)

#============================== 42.>=2/3主恶性细胞 ==============================
main_cells<-colnames(tumor_epi)[
  tumor_epi$main_malignant%in%TRUE
]

if(length(main_cells)>0){
  malignant_sce<-subset(
    tumor_epi,
    cells=main_cells
  )
}else{
  malignant_sce<-NULL
}

saveRDS(
  malignant_sce,
  file.path(
    OUT_DIR,
    "HCC_TumorEpithelial_Consensus_GE2of3_FAST.rds"
  )
)

write.table(
  main_cells,
  file.path(
    OUT_DIR,
    "HCC_TumorEpithelial_Consensus_GE2of3_FAST.txt"
  ),
  quote=FALSE,
  row.names=FALSE,
  col.names=FALSE
)

#============================== 43.恶性cluster ==============================
malignant_clusters<-cluster_summary%>%
  filter(cluster_status=="Malignant cluster")%>%
  pull(seurat_clusters)%>%
  as.character()

write.table(
  malignant_clusters,
  file.path(
    OUT_DIR,
    "HCC_TumorEpithelial_MalignantClusters_FAST.txt"
  ),
  quote=FALSE,
  row.names=FALSE,
  col.names=FALSE
)

#============================== 44.保存完整三算法对象 ==============================
saveRDS(
  tumor_epi,
  file.path(
    OUT_DIR,
    "HCC_TumorEpithelial_ThreeAlgorithms_FAST.rds"
  )
)

#============================== 45.最终统计 ==============================
cat("\n====================================================\n")
cat("分析完成\n")
cat("结果目录：",normalizePath(OUT_DIR),"\n")
cat("All-cell inferCNV细胞数：",nrow(CNV_all),"\n")
cat("CNV异常最高细胞类型：",celltype_CNV$cell_type[1],"\n")
cat("Tumor Epithelial Cells：",ncol(tumor_epi),"\n")
cat("3/3 High-confidence malignant：",length(high_conf_cells),"\n")
cat(">=2/3 Consensus malignant：",length(main_cells),"\n")
cat(">=2/3恶性比例：",round(100*length(main_cells)/ncol(tumor_epi),2),"%\n")
cat("恶性clusters：",paste(malignant_clusters,collapse=", "),"\n")
cat("====================================================\n")




# ==============================================================================
#        Monocle3 拟时序轨迹 + 动态基因模块 + GO/KEGG富集分析
#        HCC Tumor epithelial cells
# ==============================================================================
rm(list=ls())
gc()
# ==============================================================================
# Monocle3 pseudotime + Dynamic gene module + GO/KEGG combined heatmap
# HCC tumor epithelial cells
# ==============================================================================

rm(list=ls())
gc()

library(Seurat)
library(monocle3)
library(SeuratWrappers)
library(ggplot2)
library(dplyr)
library(tidyverse)
library(ComplexHeatmap)
library(circlize)
library(grid)
library(clusterProfiler)
library(org.Hs.eg.db)

#===============================================================================
# 1. 读取Seurat数据
#===============================================================================

sub_sce <- readRDS("HCC_Subset_Final_Tumor Epithelial Cells.rds")

DimPlot(
  sub_sce,
  group.by="RNA_snn_res.0.2",
  label=TRUE
)

#===============================================================================
# 2. Seurat转换Monocle3 CDS
#===============================================================================

cds <- as.cell_data_set(sub_sce)

cell_names <- colnames(cds)

cds@clusters$UMAP$clusters <-
  factor(
    sub_sce$RNA_snn_res.0.2[cell_names]
  )

cds@clusters$UMAP$partitions <-
  factor(
    rep(1,length(cell_names))
  )

names(cds@clusters$UMAP$partitions)<-
  cell_names

cds <- estimate_size_factors(cds)

cds@rowRanges@elementMetadata$gene_short_name <-
  rownames(cds)

#===============================================================================
# 3. 构建拟时序轨迹
#===============================================================================

cds <- learn_graph(
  cds,
  use_partition=FALSE
)

cds <- order_cells(cds)

p1 <- plot_cells(
  cds,
  color_cells_by="pseudotime",
  label_cell_groups=FALSE,
  label_leaves=FALSE,
  label_branch_points=FALSE
)

ggsave(
  "Monocle3_pseudotime.pdf",
  p1,
  width=7,
  height=5
)

sub_sce$pseudotime <-
  pseudotime(cds)

p2 <- FeaturePlot(
  sub_sce,
  features="pseudotime",
  cols=c("blue","red")
)

ggsave(
  "UMAP_pseudotime.pdf",
  p2,
  width=7,
  height=5
)

#===============================================================================
# 4. Monocle3筛选拟时序动态基因
#===============================================================================
suppressPackageStartupMessages({
  library(Seurat)
  library(monocle3)
  library(SeuratWrappers)
  library(ggplot2)
  library(dplyr)
  library(pheatmap)
  library(ClusterGVis)
  library(clusterProfiler)
  library(org.Hs.eg.db) # 人类注释库，肝癌专用
})

# ========== 1. 工作目录 & 加载肝癌肿瘤上皮Seurat对象 ==========
# 你的肝癌上皮子集rds
seurat_obj <- readRDS("HCC_Subset_Final_Tumor Epithelial Cells.rds")

# 区分度配色（细胞亚型/UMAP绘图）
dimCols <- c(
  "#E41A1C", "#377EB8", "#4DAF4A", "#984EA3", "#FF7F00", "#A65628",
  "#F781BF", "#999999", "#66C2A5", "#FC8D62", "#8DA0CB", "#E78AC3",
  "#A6D854", "#FFD92F", "#E5C494", "#B3B3B3", "#7FC97F", "#BEAED4",
  "#FDC086", "#386CB0", "#F0027F", "#BF5B17", "#666666", "#1B9E77",
  "#D95F02", "#7570B3", "#E7298A", "#66A61E", "#E6AB02", "#A6761D",
  "#A6CEE3", "#1F78B4", "#B2DF8A", "#33A02C", "#FB9A99", "#E31A1C",
  "#FDBF6F", "#CAB2D6", "#6A3D9A", "#FFFF99", "#B15928", "#8DD3C7",
  "#FFFFB3", "#BEBADA", "#FB8072", "#80B1D3", "#FDB462", "#B3DE69",
  "#FCCDE5", "#D9D9D9", "#BC80BD", "#CCEBC5", "#FFED6F", "#FBB4AE",
  "#B3CDE3", "#DECBE4", "#FED9A6", "#FFFFCC", "#E5D8BD", "#FDDAEC",
  "#F2F2F2", "#B3E2CD", "#FDCDAC", "#CBD5E8", "#F4CAE4", "#E6F5C9",
  "#FFF2AE", "#F1E2CC", "#CCCCCC"
)

# ========== 2. Seurat转Monocle3 CDS（肝癌上皮） ==========
expression_matrix <- LayerData(seurat_obj, assay = "RNA", layer = "counts")
cell_metadata <- seurat_obj@meta.data
gene_annotation <- data.frame(gene_short_name = rownames(expression_matrix))
rownames(gene_annotation) <- rownames(expression_matrix)

# 构建CDS
cds <- new_cell_data_set(
  expression_matrix,
  cell_metadata = cell_metadata,
  gene_metadata = gene_annotation
)

# 导入Seurat降维结果
cds@int_colData$reducedDims$PCA <- seurat_obj@reductions$pca@cell.embeddings
int.embed <- Embeddings(seurat_obj, reduction = "umap")
cds@int_colData$reducedDims$UMAP <- int.embed

# 预处理PCA
cds <- preprocess_cds(cds, num_dim = 50)

# UMAP细胞亚型图
plot_cells(cds,
           reduction_method = "UMAP",
           group_label_size = 3,
           color_cells_by = "RNA_snn_res.0.2", # 你的分簇分辨率
           show_trajectory_graph = FALSE,
           cell_size = 0.4) +
  ggtitle('HCC Tumor Epithelial UMAP') +
  scale_color_manual(values = dimCols) +
  theme(plot.title = element_text(hjust = 0.5))

# ========== 3. Monocle3 轨迹构建、拟时序计算 ==========
# Leiden聚类
cds <- cluster_cells(cds,
                     reduction_method = 'UMAP',
                     k = 20,
                     cluster_method = "leiden",
                     partition_qval = 0.05)
cat("Number of trajectory partitions:", length(unique(partitions(cds, reduction_method = "UMAP"))), "\n")

# 学习轨迹图
message("learn_graph start ...")
cds <- learn_graph(cds, learn_graph_control = NULL)

# 轨迹结构绘图
plot_cells(cds,
           color_cells_by = "RNA_snn_res.0.2",
           group_label_size = 3,
           cell_size = 0.4,
           label_cell_groups = FALSE,
           label_leaves = TRUE,
           label_branch_points = TRUE,
           reduction_method = "UMAP") +
  ggtitle('HCC Malignant Epithelial Trajectory') +
  scale_color_manual(values = dimCols) +
  theme(plot.title = element_text(hjust = 0.5))

# 设定轨迹起点（替换为你的早期恶性细胞簇，自行修改簇名）
root_cluster <- "3"
cell_ids <- which(cds@colData[, "RNA_snn_res.0.2"] == root_cluster)
closest_vertex <- cds@principal_graph_aux[["UMAP"]]$pr_graph_cell_proj_closest_vertex
closest_vertex <- as.matrix(closest_vertex[colnames(cds), ])
root_pr_nodes <- igraph::V(principal_graph(cds)[["UMAP"]])$name[
  as.numeric(names(which.max(table(closest_vertex[cell_ids,]))))
]

# 计算拟时序
cds <- order_cells(cds, root_pr_nodes = root_pr_nodes)
# 拟时序回存Seurat（和你之前代码统一）
seurat_obj$pseudotime <- pseudotime(cds)

# 拟时序UMAP图
plot_cells(cds,
           color_cells_by = "pseudotime",
           label_cell_groups = FALSE,
           label_leaves = FALSE,
           label_branch_points = FALSE,
           graph_label_size = 1.5,
           show_trajectory_graph = TRUE)

# ========== 4. Moran's I筛选沿拟时序波动显著基因 ==========
marker_test_res <- graph_test(cds,
                              neighbor_graph = "principal_graph",
                              cores = 10)

# 筛选标准：q<0.01，Morans I>0.2
deg_sig <- marker_test_res %>%
  dplyr::filter(q_value < 0.01 & morans_I > 0.2) %>%
  arrange(-morans_I)

genelist <- pull(deg_sig, gene_short_name) %>% as.character()

# ========== 5. ClusterGVis 构建时序矩阵、Kmeans趋势聚类 ==========
# 重新构建时序矩阵+聚类
pre_pseudotime_matrix <- getFromNamespace("pre_pseudotime_matrix", "ClusterGVis")
mat <- pre_pseudotime_matrix(cds_obj = cds, gene_list = genelist)
# 重新执行Kmeans，clusterNum=5
ck <- clusterData(obj = as.data.frame(mat),
                  clusterMethod = "kmeans",
                  clusterNum = 5)

# 正确提取分组（核心修复）
cluster_vec <- unlist(ck$cluster)
# 查看是否有分组数值，正常会输出1/2/3/4/5
unique(cluster_vec)
# 覆盖ck的cluster为字符向量，匹配注释
ck$cluster <- as.character(cluster_vec)
# ========== 1. 读入固定90个标记基因 ==========
markGenes <- readLines("geneBrowser90.txt")
markGenes <- markGenes[markGenes != ""]
markGenes <- intersect(markGenes, rownames(mat))

length(markGenes)

# ========== 6. GO富集保留，KEGG改为自定义固定通路 ==========
enrichKEGG <- NULL
enrichGO <- NULL
topn <- 5

# GO-BP 富集
message("GO-Biological Process enrichment ...")
enrichGO <- enrichCluster(object = ck,
                          OrgDb = org.Hs.eg.db,
                          keyType = "SYMBOL",
                          type = "BP",
                          pvalueCutoff = 0.05,
                          topn = 200,
                          seed = 1314)

enrichGO <- enrichGO %>%
  group_by(group) %>%
  slice_head(n = topn)

# 自定义固定KEGG通路
custom_kegg_anno <- data.frame(
  group = rep(c(1, 2, 3, 4, 5), each = 3),
  term = c(
    "Apoptosis",
    "Base excision repair",
    "Cell cycle",
    
    "Cytokine receptor interaction",
    "DNA replication",
    "Fatty acid metabolism",
    
    "Focal adhesion",
    "Glycolysis / Gluconeogenesis",
    "Jak-STAT signaling pathway",
    
    "mTOR signaling pathway",
    "Notch signaling pathway",
    "p53 signaling pathway",
    
    "TGF-beta signaling pathway",
    "Ubiquitin mediated proteolysis",
    "Wnt signaling pathway"
  ),
  pvalue = rep(0.01, 15)
)

enrichKEGG <- custom_kegg_anno

# ========== 7. 绘制复合拟时序热图 ==========
goCol = "#C6307C"
keggCol = "#378F67"

pdf("HCC_Pseudotime_ComplexHeatmap_GO_KEGG.pdf", width = 14, height = 32)

visCluster(object = ck,
           plotType = "both",
           annoTermData = enrichGO,
           annoKeggData = enrichKEGG,
           htColList = list(col_range = c(-2, 0, 2),
                            col_color = c("#08519C", "white", "#A50F15")),
           lineSide = "left",
           show_row_dend = FALSE,
           addSampleAnno = FALSE,
           goSize = "pval",
           keggSize = "pval",
           goCol = goCol,
           keggCol = keggCol,
           markGenes = markGenes)

dev.off()

# 导出基因-聚类表
gene_cluster_df <- data.frame(
  gene = rownames(mat),
  Cluster = ck$cluster
)

write.csv(gene_cluster_df, "HCC_Pseudotime_Gene_Cluster.csv", row.names = F)

table(gene_cluster_df$Cluster)



# 先把list转为普通向量
cluster_vec <- unlist(ck$cluster)
# 提取真实分组
real_cluster <- unique(as.numeric(cluster_vec))
real_cluster <- sort(real_cluster)

# 通路分组
anno_cluster <- unique(as.numeric(enrichKEGG$group))
anno_cluster <- sort(anno_cluster)

print("真实聚类分组：")
print(real_cluster)
print("注释分组：")
print(anno_cluster)
print("交集：")
print(intersect(real_cluster, anno_cluster))



# ==============================================================================
#  【修复替换版】第4步：WGCNA基因共表达模块（避开monocle3 find_gene_modules报错）
# ==============================================================================
library(pheatmap)
library(tibble)
library(stringr)
library(WGCNA)

# 复用你前面热图已经标准化平滑好的矩阵：pt.matrix
# 转置WGCNA标准格式：行=细胞，列=基因
wgcna_input <- t(pt.matrix)
colnames(wgcna_input) <- genes_subset

# 1. WGCNA软阈值筛选
powers = c(1:10, seq(12,20,2))
sft <- pickSoftThreshold(wgcna_input, powerVector = powers, verbose = 0)
softPower <- sft$powerEstimate
# 兜底：估算失败固定值
if(is.na(softPower)) softPower <- 10

# 2. 构建共表达网络 & 分模块
adj <- adjacency(wgcna_input, power = softPower)
TOM <- TOMsimilarity(adj)
dissTOM <- 1 - TOM
geneTree <- hclust(as.dist(dissTOM), method = "ward.D2")
dynamicMods <- cutreeDynamic(dendro = geneTree, distM = dissTOM, deepSplit = 2, pamRespectsDendro = FALSE)

# 模块-基因对应表
gene_module_df <- data.frame(
  gene = genes_subset,
  module = paste0("Module_", dynamicMods)
)

# 3. 计算每个模块在各个细胞簇的平均表达量
# 提取细胞分组信息
cell_meta <- tibble(
  cell = colnames(cds),
  cluster = colData(cds)$RNA_snn_res.0.2
)

# 原始count归一化表达矩阵
raw_expr <- t(exprs(cds))
raw_expr_df <- as.data.frame(raw_expr)
raw_expr_df$cell <- rownames(raw_expr_df)

# 合并分组与表达
merge_df <- merge(cell_meta, raw_expr_df, by = "cell")
cluster_list <- unique(merge_df$cluster)
module_list <- unique(gene_module_df$module)

# 构建聚合矩阵
agg_mat <- matrix(0, nrow = length(module_list), ncol = length(cluster_list))
rownames(agg_mat) <- module_list
colnames(agg_mat) <- paste0("Cluster_", cluster_list)

for(mod in module_list){
  mod_genes <- gene_module_df$gene[gene_module_df$module == mod]
  for(clu in cluster_list){
    sub <- merge_df[merge_df$cluster == clu, mod_genes]
    agg_mat[mod, paste0("Cluster_",clu)] <- mean(as.matrix(sub), na.rm = T)
  }
}

# 4. 绘制模块-细胞簇表达热图（方格内显示数值）
pdf("Pseudotime_Gene_Modules_WGCNA.pdf", width = 10, height = 8)
pheatmap(
  agg_mat,
  scale = "column",
  cluster_rows = TRUE,
  cluster_cols = TRUE,
  clustering_method = "ward.D2",
  treeheight_row = 20,
  treeheight_col = 20,
  fontsize = 8,
  display_numbers = TRUE,    # 开启格子数字
  number_color = "black",     # 数字颜色
  fontsize_number = 6,        # 数字字号大小
  border_color = "white"
)
dev.off()

# 可选：导出模块基因列表用于富集分析
write.csv(gene_module_df, "Gene_Module_List.csv", row.names = F)

# 读取模块基因对应表（前面write.csv保存的）
gene_module_df <- read.csv("Gene_Module_List.csv", header = T)

# ----------------------
# 分组导出：每个高表达模块单独csv
# ----------------------
mod5_all_genes <- subset(gene_module_df, module == "Module_5")
write.csv(mod5_all_genes, "Module5_AllGenes_Cluster5_PeakSubset.csv", row.names = F)
library(dplyr)

# 1. 先获取每个基因在Cluster2、Cluster5平均表达【修复Seurat5 slot报错】
expr_mat <- GetAssayData(sub_sce, assay = "RNA", layer = "data")
meta <- sub_sce@meta.data

# 计算两个亚群基因均值
mean_c2 <- rowMeans(expr_mat[, rownames(meta[meta$RNA_snn_res.0.2 == "2", ]), drop=F])
mean_c5 <- rowMeans(expr_mat[, rownames(meta[meta$RNA_snn_res.0.2 == "5", ]), drop=F])

gene_exp_df <- data.frame(
  gene = names(mean_c2),
  mean_Cluster2 = mean_c2,
  mean_Cluster5 = mean_c5
)

# 合并模块信息
gene_module_df <- merge(gene_module_df, gene_exp_df, by = "gene")

# 2. Module5中：Cluster2显著更高的基因（晚期终点特征）
c2mod5_genes <- subset(
  gene_module_df,
  module == "Module_5" & mean_Cluster2 > mean_Cluster5
)
write.csv(c2mod5_genes, "HighExp_Module5_Specific_Cluster2.csv", row.names = F)

# 3. Module5中：Cluster5相对更高的基因（中间过渡亚群特征）
c5mod5_genes <- subset(
  gene_module_df,
  module == "Module_5" & mean_Cluster5 > mean_Cluster2
)
write.csv(c5mod5_genes, "HighExp_Module5_Specific_Cluster5.csv", row.names = F)


# ==============================================================================
#  【续写】第5步（可选）：画指定基因（如AFP、GPC3等）
# ==============================================================================
# 你想画哪些基因，直接改这里！
my_genes <- c("AFP", "GPC3", "EPCAM", "ALB", "FABP1", "FBP1","TOP2A","APOE")

plist_custom <- list()

for (g in my_genes) {
  if (!g %in% rownames(cds)) next
  
  p <- plot_genes_in_pseudotime(
    cds[g, ],
    color_cells_by = "RNA_snn_res.0.2"
  ) +
    scale_color_manual(values = mycols) +
    labs(x = "Pseudotime", y = "Expression") +
    theme_bw(base_size = 13) +
    theme(
      strip.background = element_blank(),
      strip.text = element_text(face = "bold"),
      panel.grid = element_blank()
    )
  plist_custom[[g]] <- p
}

# 拼图并保存
if(length(plist_custom)>0){
  custom_plot <- wrap_plots(plist_custom, ncol = 2)
  pdf("Pseudotime_Custom_Genes.pdf", width = 12, height = 14)
  print(custom_plot)
  dev.off()
}




#############################MonMonocle3gengxin###################
rm(list=ls());gc()
options(stringsAsFactors=FALSE)
suppressPackageStartupMessages({
  library(Seurat)
  library(monocle3)
  library(SeuratWrappers)
  library(ClusterGVis)
  library(clusterProfiler)
  library(org.Hs.eg.db)
  library(ggplot2)
  library(dplyr)
  library(tidyr)
  library(tibble)
  library(ComplexHeatmap)
  library(circlize)
  library(grid)
  library(igraph)
  library(ragg)
  library(patchwork)
})
set.seed(1314)

# ==================== 输出目录 ====================
out_dir<-"Monocle3"
dir.create(out_dir,recursive=TRUE,showWarnings=FALSE)

# ==================== 参数 ====================
input_file<-"HCC_Subset_Final_Tumor Epithelial Cells.rds"
cluster_col<-"RNA_snn_res.0.2"
root_cluster<-"3"
cluster_num<-5
moran_q_cutoff<-0.01
moran_I_cutoff<-0.2
go_topn<-4
kegg_topn<-4
cores_use<-8

# ==================== 1. 读取Seurat对象 ====================
sub_sce<-readRDS(input_file)
DefaultAssay(sub_sce)<-"RNA"
if(!cluster_col%in%colnames(sub_sce@meta.data))stop("不存在分群列：",cluster_col)

cat("Tumor epithelial cells:",ncol(sub_sce),"\n")
cat("Clusters:\n")
print(table(sub_sce@meta.data[[cluster_col]],useNA="ifany"))

# ==================== 2. Seurat转Monocle3 ====================
cds<-as.cell_data_set(sub_sce)
cell_names<-colnames(cds)

cds@clusters$UMAP$clusters<-factor(
  as.character(sub_sce@meta.data[cell_names,cluster_col])
)

cds@clusters$UMAP$partitions<-factor(rep(1,length(cell_names)))
names(cds@clusters$UMAP$partitions)<-cell_names

cds@rowRanges@elementMetadata$gene_short_name<-rownames(cds)
cds<-estimate_size_factors(cds)

# ==================== 3. 学习拟时序轨迹 ====================
cds<-learn_graph(
  cds,
  use_partition=FALSE
)

if(!root_cluster%in%as.character(unique(colData(cds)[[cluster_col]]))){
  stop("root_cluster不存在：",root_cluster)
}

root_cells<-colnames(cds)[
  as.character(colData(cds)[[cluster_col]])==root_cluster
]

closest_vertex<-cds@principal_graph_aux[["UMAP"]]$pr_graph_cell_proj_closest_vertex
closest_vertex<-as.matrix(
  closest_vertex[colnames(cds),,drop=FALSE]
)

root_vertex_table<-table(
  closest_vertex[root_cells,]
)

root_vertex_id<-as.numeric(
  names(
    which.max(root_vertex_table)
  )
)

root_pr_nodes<-igraph::V(
  principal_graph(cds)[["UMAP"]]
)$name[root_vertex_id]

cds<-order_cells(
  cds,
  root_pr_nodes=root_pr_nodes
)

pt<-pseudotime(cds)
sub_sce$pseudotime<-pt[colnames(sub_sce)]

write.csv(
  data.frame(
    Cell=names(pt),
    Pseudotime=as.numeric(pt)
  ),
  file.path(out_dir,"01_Cell_Pseudotime.csv"),
  row.names=FALSE
)

# ==================== 4. 轨迹图 ====================
p_cluster<-plot_cells(
  cds,
  color_cells_by=cluster_col,
  label_cell_groups=TRUE,
  label_leaves=FALSE,
  label_branch_points=FALSE,
  show_trajectory_graph=TRUE,
  cell_size=0.35
)+
  ggtitle("Tumor epithelial trajectory")+
  theme_classic()+
  theme(plot.title=element_text(hjust=0.5,face="bold"))

ggsave(
  file.path(out_dir,"02_Monocle3_Trajectory_Clusters.pdf"),
  p_cluster,
  width=7,
  height=5
)

p_pt<-plot_cells(
  cds,
  color_cells_by="pseudotime",
  label_cell_groups=FALSE,
  label_leaves=FALSE,
  label_branch_points=FALSE,
  show_trajectory_graph=TRUE,
  cell_size=0.35
)+
  ggtitle("Tumor epithelial pseudotime")+
  theme_classic()+
  theme(plot.title=element_text(hjust=0.5,face="bold"))

ggsave(
  file.path(out_dir,"03_Monocle3_Pseudotime.pdf"),
  p_pt,
  width=7,
  height=5
)

ggsave(
  file.path(out_dir,"03_Monocle3_Pseudotime.png"),
  p_pt,
  width=7,
  height=5,
  dpi=600,
  bg="white"
)

# ==================== 5. Moran's I动态基因 ====================
graph_res<-graph_test(
  cds,
  neighbor_graph="principal_graph",
  cores=cores_use
)

graph_res$gene_short_name<-rowData(cds)$gene_short_name[
  match(
    rownames(graph_res),
    rownames(cds)
  )
]

deg_sig<-graph_res%>%
  tibble::rownames_to_column("gene_id")%>%
  dplyr::filter(
    q_value<moran_q_cutoff,
    morans_I>moran_I_cutoff,
    !is.na(gene_short_name),
    gene_short_name!=""
  )%>%
  dplyr::arrange(dplyr::desc(morans_I))

genelist<-unique(as.character(deg_sig$gene_short_name))
genelist<-intersect(genelist,rownames(cds))

cat("Significant dynamic genes:",length(genelist),"\n")

if(length(genelist)<50){
  stop(
    "动态基因数量少于50。建议降低morans_I_cutoff，目前为：",
    moran_I_cutoff
  )
}

write.csv(
  deg_sig,
  file.path(out_dir,"04_Pseudotime_Dynamic_Genes_Moran.csv"),
  row.names=FALSE
)

# ==================== 6. 构建拟时序平滑矩阵 ====================
pre_pseudotime_matrix<-getFromNamespace(
  "pre_pseudotime_matrix",
  "ClusterGVis"
)

mat<-pre_pseudotime_matrix(
  cds_obj=cds,
  gene_list=genelist
)

mat<-as.matrix(mat)
mat<-mat[
  rowSums(!is.finite(mat))==0,
  ,
  drop=FALSE
]

cat("Genes retained in pseudotime matrix:",nrow(mat),"\n")

# ==================== 7. 动态基因K-means模块 ====================
ck<-clusterData(
  obj=as.data.frame(mat),
  clusterMethod="kmeans",
  clusterNum=cluster_num
)

cat("ck$cluster结构：\n")
print(str(ck$cluster))

# ck$cluster是list：每个元素对应一个动态模块，其中存放该模块的基因
cluster_list<-ck$cluster

if(!is.list(cluster_list)){
  stop("ck$cluster不是list，请运行str(ck$cluster)检查ClusterGVis返回结构。")
}

# 如果list没有模块名称，则自动命名C1-Cn
if(is.null(names(cluster_list))||any(names(cluster_list)=="")){
  names(cluster_list)<-paste0("C",seq_along(cluster_list))
}

cat("动态模块名称：\n")
print(names(cluster_list))

# 将list转换为“Gene-Cluster”对应表
gene_cluster_df<-dplyr::bind_rows(
  lapply(seq_along(cluster_list),function(i){
    genes_i<-as.character(cluster_list[[i]])
    data.frame(
      gene=genes_i,
      Cluster=i,
      ClusterName=names(cluster_list)[i],
      stringsAsFactors=FALSE
    )
  })
)

# 只保留mat中实际存在的基因
gene_cluster_df<-gene_cluster_df%>%
  dplyr::filter(gene%in%rownames(mat))%>%
  dplyr::distinct(gene,.keep_all=TRUE)

# 检查是否覆盖全部动态基因
missing_genes<-setdiff(rownames(mat),gene_cluster_df$gene)

if(length(missing_genes)>0){
  warning(
    length(missing_genes),
    "个mat中的基因未找到cluster归属。"
  )
}

# 构建“基因名 -> cluster编号”的命名向量
cluster_vec<-gene_cluster_df$Cluster
names(cluster_vec)<-gene_cluster_df$gene

# 按mat行顺序重新排列
cluster_vec<-cluster_vec[rownames(mat)]

# 检查
if(any(is.na(cluster_vec))){
  stop(
    "仍有",
    sum(is.na(cluster_vec)),
    "个基因没有cluster编号，请检查ck$cluster结构。"
  )
}

cat("Dynamic module gene numbers:\n")
print(table(cluster_vec))

write.csv(
  gene_cluster_df,
  file.path(out_dir,"05_Pseudotime_Gene_Cluster.csv"),
  row.names=FALSE
)

# ==================== 8. 按拟时序峰值自动排序模块 ====================
cluster_ids<-sort(unique(cluster_vec))

peak_position<-vapply(
  cluster_ids,
  function(k){
    genes_k<-names(cluster_vec)[cluster_vec==k]
    genes_k<-intersect(genes_k,rownames(mat))
    
    if(length(genes_k)==0){
      return(NA_real_)
    }
    
    # 每个模块所有基因在每一个拟时序位置的平均表达
    module_profile<-colMeans(
      mat[genes_k,,drop=FALSE],
      na.rm=TRUE
    )
    
    if(all(!is.finite(module_profile))){
      return(NA_real_)
    }
    
    which.max(module_profile)
  },
  numeric(1)
)

names(peak_position)<-as.character(cluster_ids)

cat("各模块拟时序峰值位置：\n")
print(peak_position)

peak_position<-peak_position[is.finite(peak_position)]

if(length(peak_position)==0){
  stop("无法计算任何模块的拟时序峰值。")
}

# 峰值从早到晚排列
cluster_order<-as.integer(
  names(
    sort(
      peak_position,
      decreasing=FALSE
    )
  )
)

cat(
  "模块从Early到Late的顺序：",
  paste(cluster_order,collapse=" -> "),
  "\n"
)

peak_df<-data.frame(
  Cluster=as.integer(names(peak_position)),
  PeakPosition=as.numeric(peak_position),
  stringsAsFactors=FALSE
)

peak_df<-peak_df[
  order(peak_df$PeakPosition),
  ,
  drop=FALSE
]

write.csv(
  peak_df,
  file.path(out_dir,"06_Module_Pseudotime_Peak_Order.csv"),
  row.names=FALSE
)


# ==================== 9. GO-BP真实富集 ====================
enrichGO<-enrichCluster(
  object=ck,
  OrgDb=org.Hs.eg.db,
  keyType="SYMBOL",
  type="BP",
  pvalueCutoff=0.05,
  topn=100,
  seed=1314
)

if(!is.null(enrichGO)&&nrow(enrichGO)>0){
  enrichGO<-enrichGO%>%
    dplyr::group_by(group)%>%
    dplyr::arrange(pvalue,.by_group=TRUE)%>%
    dplyr::slice_head(n=go_topn)%>%
    dplyr::ungroup()
  write.csv(
    enrichGO,
    file.path(out_dir,"07_GO_BP_Enrichment.csv"),
    row.names=FALSE
  )
}else{
  warning("没有获得显著GO-BP结果。")
}

# ==================== 10. KEGG真实富集 ====================
# ==================== 10. KEGG富集：仅展示HCC相关通路 ====================
hcc_kegg_pool<-c(
  "Hepatocellular carcinoma",
  "Pathways in cancer",
  "Proteoglycans in cancer",
  "Wnt signaling pathway",
  "PI3K-Akt signaling pathway",
  "mTOR signaling pathway",
  "p53 signaling pathway",
  "Cell cycle",
  "Apoptosis",
  "TGF-beta signaling pathway",
  "Notch signaling pathway",
  "MAPK signaling pathway",
  "Hippo signaling pathway",
  "Ras signaling pathway",
  "HIF-1 signaling pathway",
  "VEGF signaling pathway",
  "NF-kappa B signaling pathway",
  "JAK-STAT signaling pathway",
  "TNF signaling pathway",
  "IL-17 signaling pathway",
  "Chemokine signaling pathway",
  "Cytokine-cytokine receptor interaction",
  "Toll-like receptor signaling pathway",
  "Focal adhesion",
  "ECM-receptor interaction",
  "Regulation of actin cytoskeleton",
  "Cellular senescence",
  "Glycolysis / Gluconeogenesis",
  "Oxidative phosphorylation",
  "Fatty acid metabolism",
  "Fatty acid degradation",
  "Fatty acid biosynthesis",
  "Cholesterol metabolism",
  "Glutathione metabolism",
  "Pentose phosphate pathway",
  "Carbon metabolism",
  "Bile secretion",
  "Complement and coagulation cascades",
  "Ferroptosis",
  "Autophagy - animal",
  "DNA replication",
  "Base excision repair",
  "Nucleotide excision repair",
  "Mismatch repair",
  "Homologous recombination",
  "Ubiquitin mediated proteolysis",
  "AMPK signaling pathway",
  "FoxO signaling pathway"
)

norm_term<-function(x){
  tolower(trimws(gsub("\\s+"," ",x)))
}

hcc_pool_norm<-norm_term(hcc_kegg_pool)

run_kegg_one_cluster<-function(k,genes){
  conv<-clusterProfiler::bitr(
    genes,
    fromType="SYMBOL",
    toType="ENTREZID",
    OrgDb=org.Hs.eg.db
  )
  if(is.null(conv)||nrow(conv)<5)return(NULL)
  
  ek<-tryCatch(
    clusterProfiler::enrichKEGG(
      gene=unique(conv$ENTREZID),
      organism="hsa",
      keyType="kegg",
      pvalueCutoff=1,
      pAdjustMethod="BH",
      qvalueCutoff=1
    ),
    error=function(e)NULL
  )
  
  if(is.null(ek))return(NULL)
  
  ekdf<-as.data.frame(ek)
  if(nrow(ekdf)==0)return(NULL)
  
  ekdf$group<-paste0("C",k)
  ekdf
}

kegg_all_list<-lapply(
  sort(unique(cluster_vec)),
  function(k){
    genes_k<-names(cluster_vec)[cluster_vec==k]
    run_kegg_one_cluster(k,genes_k)
  }
)

kegg_all_list<-Filter(
  function(x)!is.null(x)&&nrow(x)>0,
  kegg_all_list
)

if(length(kegg_all_list)>0){
  
  kegg_all_df<-dplyr::bind_rows(kegg_all_list)
  
  write.csv(
    kegg_all_df,
    file.path(out_dir,"08_KEGG_All_Enrichment.csv"),
    row.names=FALSE
  )
  
  enrichKEGG_df<-kegg_all_df%>%
    dplyr::mutate(
      term_norm=norm_term(Description)
    )%>%
    dplyr::filter(
      term_norm%in%hcc_pool_norm,
      p.adjust<0.05
    )%>%
    dplyr::group_by(group)%>%
    dplyr::arrange(
      p.adjust,
      pvalue,
      .by_group=TRUE
    )%>%
    dplyr::slice_head(n=kegg_topn)%>%
    dplyr::ungroup()%>%
    dplyr::transmute(
      group=group,
      term=Description,
      pvalue=pvalue,
      p.adjust=p.adjust
    )
  
  if(nrow(enrichKEGG_df)>0){
    
    write.csv(
      enrichKEGG_df,
      file.path(out_dir,"08_KEGG_HCC_Filtered_Enrichment.csv"),
      row.names=FALSE
    )
    
    cat("HCC相关KEGG结果：\n")
    print(
      enrichKEGG_df%>%
        dplyr::select(
          group,
          term,
          p.adjust
        )
    )
    
    cat("\n各动态模块保留KEGG数量：\n")
    print(table(enrichKEGG_df$group))
    
  }else{
    enrichKEGG_df<-NULL
    warning("FDR<0.05后没有HCC相关KEGG通路。")
  }
  
}else{
  kegg_all_df<-NULL
  enrichKEGG_df<-NULL
  warning("没有获得KEGG富集结果。")
}

# ==================== 11. 选择代表基因 ====================
moran_df<-deg_sig%>%
  dplyr::transmute(
    gene=gene_short_name,
    morans_I=morans_I
  )%>%
  dplyr::distinct(gene,.keep_all=TRUE)

mark_df<-gene_cluster_df%>%
  dplyr::left_join(
    moran_df,
    by="gene"
  )

if(file.exists("geneBrowser90.txt")){
  mark_pool<-readLines("geneBrowser90.txt")
  mark_pool<-trimws(mark_pool)
  mark_pool<-mark_pool[mark_pool!=""]
  mark_pool<-intersect(mark_pool,mark_df$gene)
}else{
  mark_pool<-character(0)
}

markGenes<-character(0)

for(k in sort(unique(cluster_vec))){
  tmp<-mark_df%>%
    dplyr::filter(Cluster==k)%>%
    dplyr::arrange(dplyr::desc(morans_I))
  
  tmp90<-tmp%>%
    dplyr::filter(gene%in%mark_pool)
  
  if(nrow(tmp90)>=3){
    genes_k<-head(tmp90$gene,3)
  }else{
    genes_k<-unique(
      c(
        tmp90$gene,
        tmp$gene
      )
    )
    genes_k<-head(genes_k,3)
  }
  
  markGenes<-c(
    markGenes,
    genes_k
  )
}

markGenes<-unique(markGenes)
markGenes<-markGenes[markGenes%in%rownames(mat)]

write.csv(
  data.frame(Gene=markGenes),
  file.path(out_dir,"09_Heatmap_Marked_Genes.csv"),
  row.names=FALSE
)

cat("Marked genes:",paste(markGenes,collapse=", "),"\n")


# ==================== 12. 修复模块、GO、KEGG格式 ====================
while(dev.cur()>1)dev.off()

module_cols<-c(
  C1="#D95F02",
  C2="#7570B3",
  C3="#1B9E77",
  C4="#E6AB02",
  C5="#E7298A"
)

# visCluster的clusterOrder必须是数字
cluster_order_vis<-as.integer(cluster_order)

# 将任何形式的group统一转换成C1-C5
group_to_C<-function(x){
  x<-as.character(x)
  num<-stringr::str_extract(x,"\\d+")
  paste0("C",num)
}

# GO
if(!is.null(enrichGO)&&nrow(enrichGO)>0){
  enrichGO$group<-group_to_C(enrichGO$group)
  enrichGO<-enrichGO[
    !is.na(enrichGO$group)&
      enrichGO$group%in%paste0("C",seq_len(cluster_num)),
    ,
    drop=FALSE
  ]
  enrichGO$group<-factor(
    enrichGO$group,
    levels=paste0("C",cluster_order_vis)
  )
  enrichGO<-enrichGO%>%
    dplyr::arrange(group,pvalue)
  enrichGO$group<-as.character(enrichGO$group)
  go_cols<-unname(module_cols[enrichGO$group])
}else{
  enrichGO<-NULL
  go_cols<-NULL
}

# KEGG
if(!is.null(enrichKEGG_df)&&nrow(enrichKEGG_df)>0){
  enrichKEGG_df$group<-group_to_C(enrichKEGG_df$group)
  enrichKEGG_df<-enrichKEGG_df[
    !is.na(enrichKEGG_df$group)&
      enrichKEGG_df$group%in%paste0("C",seq_len(cluster_num)),
    ,
    drop=FALSE
  ]
  enrichKEGG_df$group<-factor(
    enrichKEGG_df$group,
    levels=paste0("C",cluster_order_vis)
  )
  enrichKEGG_df<-enrichKEGG_df%>%
    dplyr::arrange(group,pvalue)
  enrichKEGG_df$group<-as.character(enrichKEGG_df$group)
  kegg_cols<-unname(module_cols[enrichKEGG_df$group])
}else{
  enrichKEGG_df<-NULL
  kegg_cols<-NULL
}

# ==================== 13. 严格检查 ====================
cat("热图动态模块顺序：",
    paste0("C",cluster_order_vis,collapse=" -> "),"\n")

cat("GO group：\n")
if(!is.null(enrichGO))print(table(enrichGO$group))

cat("KEGG group：\n")
if(!is.null(enrichKEGG_df))print(table(enrichKEGG_df$group))

cat("GO term数量：",
    ifelse(is.null(enrichGO),0,nrow(enrichGO)),
    "；颜色数量：",
    ifelse(is.null(go_cols),0,length(go_cols)),"\n")

cat("KEGG term数量：",
    ifelse(is.null(enrichKEGG_df),0,nrow(enrichKEGG_df)),
    "；颜色数量：",
    ifelse(is.null(kegg_cols),0,length(kegg_cols)),"\n")

if(!is.null(enrichGO)){
  if(!all(enrichGO$group%in%paste0("C",1:cluster_num))){
    stop("GO group不是C1-C5。")
  }
  if(length(go_cols)!=nrow(enrichGO)){
    stop("GO颜色数量和GO term数量不一致。")
  }
}

if(!is.null(enrichKEGG_df)){
  if(!all(enrichKEGG_df$group%in%paste0("C",1:cluster_num))){
    stop("KEGG group不是C1-C5。")
  }
  if(length(kegg_cols)!=nrow(enrichKEGG_df)){
    stop("KEGG颜色数量和KEGG term数量不一致。")
  }
}

# ==================== 14. 复合拟时序图函数 ====================
plot_pseudotime_complex<-function(){
  args<-list(
    object=ck,
    plotType="both",
    clusterOrder=cluster_order_vis,
    htColList=list(
      col_range=c(-2,0,2),
      col_color=c("#2166AC","#F7F7F7","#B2182B")
    ),
    border=TRUE,
    lineSide="left",
    lineSize=0.06,
    lineCol="grey85",
    addMline=TRUE,
    mlineSize=1.1,
    mlineCol="#C7372F",
    setMd="median",
    textboxPos=c(0.5,0.82),
    textboxSize=7,
    panelArg=c(2.2,0.15,3.8,"white","grey70"),
    ctAnnoCol=unname(module_cols),
    markGenes=markGenes,
    markGenesSide="right",
    genesGp=c("italic",7,NA),
    showRowNames=FALSE,
    show_row_dend=FALSE,
    addSampleAnno=FALSE,
    clusterColumns=FALSE,
    annnoblockText=TRUE,
    annnoblockGp=c("white",7),
    wordWrap=TRUE,
    addNewLine=TRUE,
    termTextLimit=c(8,22)
  )
  
  if(!is.null(enrichGO)&&nrow(enrichGO)>0){
    args$annoTermData<-enrichGO
    args$annoTermMside<-"right"
    args$byGo<-"anno_link"
    args$goCol<-go_cols
    args$goSize<-"pval"
    args$termAnnoArg<-c("#F7F7F7","#BDBDBD")
  }
  
  if(!is.null(enrichKEGG_df)&&nrow(enrichKEGG_df)>0){
    args$annoKeggData<-enrichKEGG_df
    args$annoKeggMside<-"right"
    args$byKegg<-"anno_link"
    args$keggCol<-kegg_cols
    args$keggSize<-"pval"
    args$keggAnnoArg<-c("#F7F7F7","#BDBDBD")
  }
  
  do.call(ClusterGVis::visCluster,args)
}

# ==================== 15. 先测试 ====================
plot_pseudotime_complex()

# ==================== 16. 保存PDF ====================
pdf(
  file.path(
    out_dir,
    "10_HCC_Pseudotime_Trend_Heatmap_GO_KEGG_Final.pdf"
  ),
  width=20,
  height=12
)

plot_pseudotime_complex()
dev.off()

# ==================== 17. 保存TIFF ====================
ragg::agg_tiff(
  file.path(
    out_dir,
    "10_HCC_Pseudotime_Trend_Heatmap_GO_KEGG_Final.tiff"
  ),
  width=20,
  height=12,
  units="in",
  res=600,
  compression="lzw",
  background="white"
)

plot_pseudotime_complex()
dev.off()

cat("复合拟时序图已保存到：",normalizePath(out_dir),"\n")


# ==================== 17. 指定基因拟时序曲线 ====================
my_genes<-c(
  "AFP",
  "GPC3",
  "EPCAM",
  "ALB",
  "FABP1",
  "FBP1",
  "TOP2A",
  "APOE"
)

my_genes<-my_genes[
  my_genes%in%rownames(cds)
]

if(length(my_genes)>0){
  plist<-lapply(
    my_genes,
    function(g){
      plot_genes_in_pseudotime(
        cds[g,],
        color_cells_by=cluster_col
      )+
        labs(
          title=g,
          x="Pseudotime",
          y="Expression"
        )+
        theme_classic(base_size=11)+
        theme(
          plot.title=element_text(
            face="bold",
            hjust=0.5
          ),
          legend.position="none"
        )
    }
  )
  
  names(plist)<-my_genes
  
  p_gene<-patchwork::wrap_plots(
    plist,
    ncol=2
  )
  
  ggsave(
    file.path(
      out_dir,
      "11_Pseudotime_Selected_Genes.pdf"
    ),
    p_gene,
    width=12,
    height=max(
      6,
      3*ceiling(length(plist)/2)
    )
  )
}

# ==================== 18. 保存对象 ====================
saveRDS(
  cds,
  file.path(
    out_dir,
    "HCC_TumorEpithelial_Monocle3_Final.rds"
  )
)

saveRDS(
  ck,
  file.path(
    out_dir,
    "HCC_Pseudotime_DynamicCluster_Final.rds"
  )
)

saveRDS(
  sub_sce,
  file.path(
    out_dir,
    "HCC_TumorEpithelial_With_Pseudotime.rds"
  )
)

# ==================== 19. 保存参数 ====================
parameter_df<-data.frame(
  Parameter=c(
    "Input file",
    "Cluster column",
    "Root cluster",
    "Dynamic modules",
    "Moran q cutoff",
    "Moran I cutoff",
    "GO top terms/module",
    "KEGG top terms/module"
  ),
  Value=c(
    input_file,
    cluster_col,
    root_cluster,
    cluster_num,
    moran_q_cutoff,
    moran_I_cutoff,
    go_topn,
    kegg_topn
  )
)

write.csv(
  parameter_df,
  file.path(
    out_dir,
    "00_Analysis_Parameters.csv"
  ),
  row.names=FALSE
)

capture.output(
  sessionInfo(),
  file=file.path(
    out_dir,
    "00_sessionInfo.txt"
  )
)

cat("\n============================================\n")
cat("Monocle3 analysis completed.\n")
cat("Output folder:",normalizePath(out_dir),"\n")
cat("Root cluster:",root_cluster,"\n")
cat("Dynamic genes:",length(genelist),"\n")
cat("Dynamic modules:",cluster_num,"\n")
cat("Module order:",paste(cluster_order,collapse=" -> "),"\n")
cat("GO terms:",ifelse(is.null(enrichGO),0,nrow(enrichGO)),"\n")
cat("KEGG terms:",ifelse(is.null(enrichKEGG_df),0,nrow(enrichKEGG_df)),"\n")
cat("============================================\n")






#hdWGCNA
# 清空环境
library(WGCNA)
library(hdWGCNA)
library(tidyverse)
library(cowplot)
library(patchwork)
library(Seurat)
library(harmony)
set.seed(12345)
# enableWGCNAThreads(nThreads = 8) # 根据CPU核心数按需开启多核

# ===================== 新建输出文件夹 =====================
if(!dir.exists("hdWGCNA")){
  dir.create("hdWGCNA")
}
dir.create("hdWGCNA/plots", showWarnings = FALSE)
dir.create("hdWGCNA/tables", showWarnings = FALSE)
dir.create("hdWGCNA/enrichment_plots", showWarnings = FALSE)
dir.create("hdWGCNA/network_files", showWarnings = FALSE)

# 读取对象
combined <- readRDS("HCC_final_annotated_group.rds")

# 指定hdWGCNA输入为全部单细胞数据集
scRNA <- combined
# 查看注释统计，确认标签
table(scRNA$cell_type_final)

# 检测PCA是否存在，不存在则重新归一化+PCA
if (!"pca" %in% Reductions(scRNA)) {
  scRNA <- ScaleData(scRNA, features = VariableFeatures(scRNA), verbose = FALSE)
  scRNA <- RunPCA(scRNA, features = VariableFeatures(scRNA), verbose = FALSE)
}

# 正确格式Harmony批次校正
scRNA <- RunHarmony(
  object = scRNA,
  group.by.vars = "orig.ident",
)

# 可选：生成整合后UMAP，后续绘图使用
scRNA <- RunUMAP(
  scRNA,
  reduction = "harmony",
  dims = 1:30,
  reduction.name = "umap_harmony",
  verbose = FALSE
)

# 设定绘图分组
Idents(scRNA) <- "cell_type_final"
p_umap <- DimPlot(scRNA,reduction = 'umap_harmony',
                  label = TRUE,pt.size = 0.5) + NoLegend()
# 保存初始UMAP图
pdf("hdWGCNA/plots/00_cell_type_final_UMAP.pdf", width = 9, height = 6)
print(p_umap)
dev.off()

# Seurat v5 兼容修复
scRNA <- SeuratObject::UpdateSeuratObject(scRNA)

# 初始化hdWGCNA
seurat_obj <- SetupForWGCNA(
  scRNA,
  gene_select = "fraction",
  fraction = 0.05, # 保留在≥5%细胞中表达的基因
  wgcna_name = "Tumor Epithelial Cells"
)

#==================== 2. 构建元细胞 Metacell ====================
seurat_obj <- MetacellsByGroups(
  seurat_obj = seurat_obj,
  group.by = c("cell_type_final", "orig.ident"), # 已替换为 cell_type_final
  reduction = 'harmony', 
  k = 25, 
  max_shared = 10, 
  ident.group = 'cell_type_final',
  min_cells = 100 # 细胞数过少亚群自动过滤
)

# 元细胞表达矩阵归一化
seurat_obj <- NormalizeMetacells(seurat_obj)

#==================== 3. 锁定目标亚群：上皮细胞 ====================
target_celltype = "Tumor Epithelial Cells"

seurat_obj <- SetDatExpr(
  seurat_obj,
  group_name = target_celltype, 
  group.by='cell_type_final',
  assay = 'RNA',
  slot = 'data'
)

#==================== 4. 软阈值筛选 ====================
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

# 构建WGCNA网络，软阈值沿用之前取值6
seurat_obj <- ConstructNetwork(
  seurat_obj,
  soft_power = 12, 
  tom_outdir = "hdWGCNA/network_files/TOM",
  tom_name = 'Tumor_Epi', 
  overwrite_tom = TRUE
)

# 模块树状图
pdf("hdWGCNA/plots/02_Module_Dendrogram.pdf", width = 14, height = 6)
PlotDendrogram(seurat_obj, main='肿瘤上皮细胞 hdWGCNA 基因共表达树状图')
dev.off()

#==================== 5. 模块特征基因ME、校正hME计算 ====================
seurat_obj <- ModuleEigengenes(
  seurat_obj,
  group.by.vars="orig.ident" # 按样本批量校正
)

hMEs <- GetMEs(seurat_obj)
write.csv(as.data.frame(hMEs), "hdWGCNA/tables/hME_Module_Eigengenes.csv", row.names = T)

# 分组列替换为 cell_type_final
seurat_obj <- ModuleConnectivity(
  seurat_obj,
  group.by = 'cell_type_final', 
  group_name = target_celltype
)

# 模块重命名
seurat_obj <- ResetModuleNames(
  seurat_obj,
  new_name = "TumorEpi_MOD"
)

# 绘制各模块kME排序基因图
p_kme <- PlotKMEs(seurat_obj, ncol=4)
pdf("hdWGCNA/plots/03_Module_kME_Gene_Rank.pdf", width = 16, height = 12)
print(p_kme)
dev.off()

# 剔除灰色模块（无归类基因）
modules <- GetModules(seurat_obj) %>% 
  subset(module != 'grey')
write.csv(modules, "hdWGCNA/tables/Gene_Module_Assignment.csv", row.names = F)
head(modules[,1:6])

# 提取每个模块前20个枢纽基因
hub_df <- GetHubGenes(seurat_obj, n_hubs = 20)
write.csv(hub_df, "hdWGCNA/tables/Top20_HubGenes_PerModule.csv", row.names = F)
head(hub_df)
# 提取每个模块前50个枢纽基因
hub_df <- GetHubGenes(seurat_obj, n_hubs = 50)
write.csv(hub_df, "hdWGCNA/tables/Top50_HubGenes_PerModule.csv", row.names = F)
head(hub_df)


# 中间结果保存
saveRDS(seurat_obj, file = 'hdWGCNA/hdWGCNA_TumorEpithelial_object.rds')


seurat_obj <- readRDS("hdWGCNA/hdWGCNA_TumorEpithelial_object.rds")
#==================== 6. 模块打分 UCell ====================
library(UCell)
seurat_obj <- ModuleExprScore(
  seurat_obj,
  n_genes = 25,
  method='UCell'
)

# 模块特征基因UMAP特征图
plot_list <- ModuleFeaturePlot(
  seurat_obj,
  features='hMEs',
  order=TRUE
)
p_hme_umap <- wrap_plots(plot_list, ncol=4)
pdf("hdWGCNA/plots/04_Module_hME_UMAP.pdf", width = 16, height = 10)
print(p_hme_umap)
dev.off()

# 枢纽基因打分特征图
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

# 不同样本模块表达雷达图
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

# 模块相关性热图
pdf("hdWGCNA/plots/07_Module_Correlation_Heatmap.pdf", width = 9, height = 8)
ModuleCorrelogram(seurat_obj)
dev.off()

# 模块表达点图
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

# 模块内部基因网络图（自动输出到子文件夹）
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
future::plan("sequential") # 串行运行，规避并行内存溢出
# 枢纽基因互作网络
set.seed(123456)
pdf("hdWGCNA/plots/09_AllModule_HubGene_Network.pdf", width = 14, height = 14)
HubGeneNetworkPlot(
  seurat_obj,
  n_hubs = 10,        # 每个模块枢纽基因从2 → 10，增加核心节点
  n_other = 20,       # 配套关联基因从2 → 20，扩充网络规模
  edge_prop = 0.5,   # 放宽阈值，保留前50%相关性边，连线更丰富
  mods = 'all',

)
dev.off()
library(igraph)
# ========== 2. 完全相同参数，仅关闭绘图，只提取网络对象 ==========
set.seed(123456)
net_graph <- HubGeneNetworkPlot(
  seurat_obj,
  n_hubs = 10,
  n_other = 20,
  edge_prop = 0.5,
  mods = 'all',
  return_graph = TRUE # 返回igraph网络结构
)

# ========== 3. 从igraph提取节点、边表格并导出 ==========
library(igraph)
# 提取原始节点与边
node_table <- igraph::as_data_frame(net_graph, what = "vertices")
edge_table <- igraph::as_data_frame(net_graph, what = "edges")


# 导出最终匹配文件
write.csv(node_table, "hdWGCNA/plots/HubNetwork_Nodes.csv", row.names = F, fileEncoding = "UTF-8")
write.csv(edge_filter, "hdWGCNA/plots/HubNetwork_Edges.csv", row.names = F, fileEncoding = "UTF-8")

library(dplyr)

# 读取节点表与原始边表
node_df <- read.csv("hdWGCNA/plots/HubNetwork_Nodes.csv", fileEncoding = "UTF-8")
edge_df <- read.csv("hdWGCNA/plots/HubNetwork_Edges.csv", fileEncoding = "UTF-8")

# 提取所有hub基因名称
hub_genes <- node_df %>% filter(geneset == "hub") %>% pull(name)

# 筛选条件：from 或 to 任意一个属于hub基因 且 相关系数value > 0.5
edge_filter <- edge_df %>%
  filter(
    (from %in% hub_genes) | (to %in% hub_genes),
    value > 0.5
  )

# 导出筛选后的边文件
write.csv(
  edge_filter,
  "hdWGCNA/plots/HubNetwork_Edges_HubInvolved_Val0.5.csv",
  row.names = FALSE,
  fileEncoding = "UTF-8"
)




# 模块基因UMAP聚类
seurat_obj <- RunModuleUMAP(
  seurat_obj,
  n_hubs = 20,
  n_neighbors=30,
  min_dist=0.1
)
umap_df <- GetModuleUMAP(seurat_obj)

# ========== 1. 导出全部基因UMAP与模块信息总表 ==========
write.csv(
  umap_df,
  file = "hdWGCNA/network_files/Module_Gene_UMAP_AllGenes.csv",
  row.names = FALSE
)

# 筛选每个模块 kME 排名前20的核心Hub基因用来标注（避免文字过多杂乱）
top_hub_genes <- umap_df %>%
  group_by(module) %>%
  slice_max(order_by = kME, n = 20) %>%
  ungroup()

# ========== 2. 导出各模块Top20枢纽基因子集CSV ==========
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
  # 只给Top枢纽基因添加基因名文本
  geom_text(
    data = top_hub_genes,
    aes(label = gene),
    size = 3.2,
    check_overlap = TRUE,  # 重叠文字自动隐藏防拥挤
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


#==================== 7. GO/通路富集分析 ====================
library(hdWGCNA)
library(dplyr)
library(ggplot2)
library(stringr)

seurat_obj <- readRDS("hdWGCNA/hdWGCNA_TumorEpithelial_object.rds")
enrich_df <- GetEnrichrTable(seurat_obj)

# 筛选GO-BP，每个模块取Top2 FDR最显著通路
bp_plot_df <- enrich_df %>%
  dplyr::filter(db == "GO_Biological_Process_2026") %>%
  group_by(module) %>%
  slice_min(Adjusted.P.value, n = 2) %>%
  ungroup() %>%
  mutate(
    neg_log10_FDR = -log10(Adjusted.P.value)
  ) %>%
  # 关键1：先按模块排序，同module通路集中，再转因子固定Y轴顺序
  arrange(module, desc(neg_log10_FDR)) %>%
  mutate(Term = factor(Term, levels = unique(Term)))

# 绘图：保留magma紫橙配色，Y轴按模块分组排序
p_fdr_dot <- ggplot(bp_plot_df, aes(x = module, y = Term)) +
  geom_point(aes(color = neg_log10_FDR, size = Overlap)) +
  # 恢复原图同款紫橙渐变magma，不使用红蓝
  scale_color_viridis_c(option = "Plasma", trans = "reverse", name = "-log10(FDR)")+
  scale_size_discrete(name = "Overlap Genes") +
  labs(title = "GO Biological Process Enrichment (FDR adjusted)",
       x = "WGCNA Gene Module", y = "GO Biological Process Term") +
  theme_bw() +
  theme(
    plot.title = element_text(hjust = 0.5),
    axis.text.y = element_text(size = 8)
  )

# 导出图片
ggsave("hdWGCNA/plots/13_Module_GO_BP_FDR_DotPlot_ModuleSort.pdf",
       plot = p_fdr_dot, width = 14, height = 9)
print(p_fdr_dot)



##0622GSEA富集没跑完
library(hdWGCNA)
library(fgsea)
library(stringr)
library(dplyr)
library(patchwork)
library(purrr)
library(tidyr)
library(ggplot2)

# 清空卡死绘图设备，防止PDF半截损坏
while(dev.cur() > 1){
  dev.off()
}

# 创建输出文件夹
dir.create("hdWGCNA/tables", recursive = TRUE, showWarnings = FALSE)
dir.create("hdWGCNA/plots", recursive = TRUE, showWarnings = FALSE)

#==================== 工具函数【正确手动计算GSEA富集曲线，确保列存在】====================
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

# 提取通路基因位置竖线数据
get_gsea_gene_pos <- function(pathway_name, pathway_genes, stats){
  pos <- match(pathway_genes, names(stats))
  pos <- pos[!is.na(pos)]
  tibble(
    rank = pos,
    pathway = pathway_name
  )
}

#==================== 参数设置 ====================
mod_list <- c("TumorEpi_MOD1", "TumorEpi_MOD2", "TumorEpi_MOD3", "TumorEpi_MOD4","TumorEpi_MOD5")
topN <- 6   # 上调、下调各展示TOP6显著通路
go_pathways <- gmtPathways("GO_Biological_Process_2026.txt")
names(go_pathways) <- str_replace(names(go_pathways), " \\s*\\([^\\)]+\\)", "")

#==================== 循环：一个模块一张PDF（上调+下调同页） ====================
for(cur_mod in mod_list){
  message(paste0("========== 正在处理模块：", cur_mod, " =========="))
  
  modules <- GetModules(seurat_obj) %>% filter(module != "grey")
  mod_sub <- modules %>% filter(module == cur_mod)
  
  # 适配你的基因列名 gene_name
  gene_kme <- mod_sub %>% dplyr::select(gene_name, all_of(paste0("kME_", cur_mod)))
  ranks <- gene_kme[[2]]
  names(ranks) <- gene_kme$gene_name
  ranks <- sort(ranks, decreasing = TRUE)
  
  # GSEA全局富集
  gsea_res <- fgsea(
    pathways = go_pathways,
    stats = ranks,
    minSize = 3,
    maxSize = 500
  )
  
  # 筛选上调、下调显著通路
  sig_down <- gsea_res %>% filter(padj < 0.05, NES < 0) %>% slice_min(NES, n = topN)
  sig_up   <- gsea_res %>% filter(padj < 0.05, NES > 0) %>% slice_max(NES, n = topN)
  
  # 初始化绘图对象
  p_down_curve <- NULL; p_down_pos <- NULL
  p_up_curve   <- NULL; p_up_pos   <- NULL
  
  # ---------------- 下调绘图（低kME富集） ----------------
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
  
  # ---------------- 上调绘图（高kME富集） ----------------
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
  
  # ---------------- 自适应拼图（四种组合情况） ----------------
  if(!is.null(p_down_curve) & !is.null(p_up_curve)){
    top_row  <- p_down_curve + p_up_curve
    bot_row  <- p_down_pos + p_up_pos
    p_total  <- (top_row / bot_row) + plot_layout(heights = c(4, 1))
  }else if(!is.null(p_down_curve)){
    p_total  <- p_down_curve / p_down_pos + plot_layout(heights = c(4, 1))
  }else if(!is.null(p_up_curve)){
    p_total  <- p_up_curve / p_up_pos + plot_layout(heights = c(4, 1))
  }else{
    message(paste0(cur_mod, " 上调、下调均无显著GO通路，跳过绘图"))
    # 修复CSV导出：展开leadingEdge列表列
    gsea_export <- gsea_res %>% rowwise() %>% mutate(leadingEdge = paste(leadingEdge, collapse = ";")) %>% ungroup
    write.csv(gsea_export, paste0("hdWGCNA/tables/", cur_mod, "_GSEA_AllResult.csv"), row.names = F)
    next
  }
  
  # 保存PDF，cairo_pdf避免Windows损坏
  ggsave(
    filename = paste0("hdWGCNA/plots/15_", cur_mod, "_GSEA_UpDown_Both.pdf"),
    plot = p_total,
    width = 25,
    height = 10,
    dpi = 300,
    device = cairo_pdf
  )
  message(paste0(cur_mod, " 上调+下调合并GSEA图已保存"))
  
  # ========== 修复CSV导出报错核心代码 ==========
  gsea_export <- gsea_res %>% 
    rowwise() %>% 
    mutate(leadingEdge = paste(leadingEdge, collapse = ";")) %>% 
    ungroup
  write.csv(gsea_export, paste0("hdWGCNA/tables/", cur_mod, "_GSEA_AllResult.csv"), row.names = F)
}

message("🎉 全部模块处理完成，每个模块一张PDF，同时包含上调、下调多通路GSEA图")





#==================== 9. 转录因子调控网络（TF-靶基因调控子Regulon） ====================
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

# 全局内存扩容，防止并行报错
options(future.globals.maxSize = 25 * 1024^3)
future::plan("sequential")

# 1. 定义细胞类型 & 读取rds对象
target_celltype <- "Tumor Epithelial Cells"
seurat_obj <- readRDS("hdWGCNA/hdWGCNA_TumorEpithelial_object.rds")

# 2. 修复JASPAR：只保留人源Homo sapiens CORE基序（关键！剔除脊椎动物杂TF）
jaspar <- JASPAR2024()
sq24 <- dbConnect(SQLite(), db(jaspar))
pfm_core <- TFBSTools::getMatrixSet(
  sq24,
  list(
    species = "Homo sapiens",  # 只人类，去掉vertebrates
    collection = "CORE"
  )
)
pfm_core <- pfm_core[!duplicated(names(pfm_core))]
dbDisconnect(sq24)

# 3. 基序扫描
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

# 4. 修复assay警告，强制指定RNA assay，消除表达矩阵偏差
seurat_obj <- SetDatExpr(
  seurat_obj,
  group.by = 'cell_type_final',
  group_name = target_celltype,
  assay = "RNA"
)

# XGBoost参数微调：降低正则alpha，捕捉弱TF-靶关联
model_params <- list(
  objective = 'reg:squarederror',
  max_depth = 2,   # 从1→2，提升拟合能力
  eta = 0.1,
  nthread=16,
  alpha=0.1        # 从0.5→0.1，减少正则，保留弱相关调控
)

# XGBoost构建TF调控网络
seurat_obj <- ConstructTFNetwork(seurat_obj, model_params)
results <- GetTFNetwork(seurat_obj)
write.csv(results, "hdWGCNA/tables/TF_Network_Regulon.csv", row.names = F)
head(results)

# 5. 核心修复：放宽reg_thresh、扩大n_tfs，保住HNF4A/MYC靶基因
seurat_obj <- AssignTFRegulons(
  seurat_obj,
  strategy = "A",
  reg_thresh = 0.001,  # 0.01 → 0.001，大幅放宽阈值
  n_tfs = 50           # 10 → 50，纳入更多TF（包含HNF4A/MYC）
)

# ===================== 新增1：导出TP53/MYC regulon靶基因列表 =====================
# 5. 核心修复：放宽reg_thresh、扩大n_tfs，保住HNF4A/MYC靶基因
seurat_obj <- AssignTFRegulons(
  seurat_obj,
  strategy = "A",
  reg_thresh = 0.001,  # 0.01 → 0.001，大幅放宽阈值
  n_tfs = 50           # 10 → 50，纳入更多TF（包含HNF4A/MYC）
)

# ===================== 新增1：导出TP53/MYC regulon靶基因列表（修复无GetRegulonTargets报错） =====================
# 读取完整TF调控网络表（hdWGCNA原生函数，所有版本通用）
tf_net_full <- GetTFNetwork(seurat_obj)

# 筛选目标TF：TP53、MYC
tf_target_raw <- tf_net_full[tf_net_full$tf %in% c("TP53", "MYC"), ]

# 区分正负调控：cor>0 正向激活；cor<0 负向抑制
# 1. 给数据新增TF_Group标签，区分TP53/MYC正负调控
tf_target_raw$TF_Group <- dplyr::case_when(
  tf_target_raw$tf == "TP53" & tf_target_raw$Cor > 0 ~ "TP53_pos",
  tf_target_raw$tf == "TP53" & tf_target_raw$Cor < 0 ~ "TP53_neg",
  tf_target_raw$tf == "MYC"  & tf_target_raw$Cor > 0 ~ "MYC_pos",
  tf_target_raw$tf == "MYC"  & tf_target_raw$Cor < 0 ~ "MYC_neg",
  TRUE ~ "Other_TF"
)

# 2. 筛选仅保留TP53/MYC，重命名gene列为target_gene统一下游代码
all_tf_target_df <- subset(tf_target_raw, TF_Group != "Other_TF")
colnames(all_tf_target_df)[colnames(all_tf_target_df) == "gene"] <- "target_gene"
# 保留核心信息列
all_tf_target_df <- all_tf_target_df[, c("tf", "target_gene", "Cor", "TF_Group")]
colnames(all_tf_target_df)[3] <- "cor" # 统一小写cor，和后续绘图变量名匹配

# 3. 导出靶基因总表
write.csv(all_tf_target_df, "hdWGCNA/tables/TP53_MYC_Regulon_TargetGenes.csv", row.names = F)

# 4. 匹配WGCNA模块（target_gene对应modules_all的gene_name）
modules_all <- GetModules(seurat_obj)
all_tf_target_df <- dplyr::left_join(
  all_tf_target_df,
  modules_all[, c("gene_name", "module")],
  by = c("target_gene" = "gene_name")
)

# 5. 统计各模块靶基因数量
tf_module_count <- all_tf_target_df %>%
  dplyr::filter(module != "grey") %>%
  dplyr::count(TF_Group, module)
write.csv(tf_module_count, "hdWGCNA/tables/TF_Target_Module_Intersect.csv", row.names = F)

# 6. 绘制模块堆叠柱状图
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

# 重新计算正向、负向调控子AUCell分数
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

# 重新提取分数矩阵
pos_regulon_scores <- GetRegulonScores(seurat_obj, target_type='positive')
neg_regulon_scores <- GetRegulonScores(seurat_obj, target_type='negative')

# 验证：查看TF列名，此时不再是NULL
colnames(pos_regulon_scores)
colnames(neg_regulon_scores)

# ===================== 新增3：Regulatory Score全局分布直方图（解释分数偏低） =====================
pos_regulon_scores <- GetRegulonScores(seurat_obj, target_type='positive')
neg_regulon_scores <- GetRegulonScores(seurat_obj, target_type='negative')
# 提取TP53、MYC分数绘图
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

# ===================== 4. 调控子柱状图：TP53+MYC合并输出，适配你原图 =====================
# 原图：16_TF_Regulon_BarPlot_Fixed.pdf
p1 <- RegulonBarPlot(seurat_obj, selected_tf='TP53', cutoff=0.01)
p2 <- RegulonBarPlot(seurat_obj, selected_tf='MYC', cutoff=0.01)
p_tf_bar <- p1 | p2
# 合并直方图+柱状大图一起输出（完整补充图）
p_combined_bar_hist <- (p_score_hist / p_tf_bar) + plot_layout(heights = c(1,4))
pdf("hdWGCNA/plots/16_TF_Regulon_BarPlot_Fixed1.pdf", width = 20, height = 18)
print(p_combined_bar_hist)
dev.off()


pos_regulon_scores <- GetRegulonScores(seurat_obj, target_type='positive')
neg_regulon_scores <- GetRegulonScores(seurat_obj, target_type='negative')

# 查看所有存在的TF调控子名称
colnames(pos_regulon_scores)
colnames(neg_regulon_scores)

# ===================== 6. 批量输出MYC + TP53 FeaturePlot =====================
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

# TP53 补充FeaturePlot（原代码缺失，补齐对照）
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

# ===================== 7. TF层级调控网络 =====================
# MYC单层网络
pdf("hdWGCNA/plots/18_MYC_TF_Network_Depth1_Fixed.pdf", width = 10, height = 10)
p <- TFNetworkPlot(seurat_obj, selected_tfs = cur_tf)
print(p)
dev.off()

# TP53单层网络【修改重点：更换cur_tf与输出文件名】
cur_tf2 <- "TP53"
pdf("hdWGCNA/plots/18_TP53_TF_Network_Depth1_Fixed.pdf", width = 10, height = 10)
p <- TFNetworkPlot(seurat_obj, selected_tfs = cur_tf2)
print(p)
dev.off()

# MYC多深度网络1-3
p1 <- TFNetworkPlot(seurat_obj, selected_tfs=cur_tf, depth=1, no_labels=TRUE)
p2 <- TFNetworkPlot(seurat_obj, selected_tfs=cur_tf, depth=2, no_labels=TRUE)
p3 <- TFNetworkPlot(seurat_obj, selected_tfs=cur_tf, depth=3, no_labels=TRUE)
p_tf_depth_myc <- p1 | p2 | p3
pdf("hdWGCNA/plots/19_MYC_Network_Depth_1-3_Fixed.pdf", width = 30, height = 10)
print(p_tf_depth_myc)
dev.off()

# 补充TP53多深度调控网络（成对对照）
pA1 <- TFNetworkPlot(seurat_obj, selected_tfs=cur_tf2, depth=1, no_labels=TRUE)
pA2 <- TFNetworkPlot(seurat_obj, selected_tfs=cur_tf2, depth=2, no_labels=TRUE)
pA3 <- TFNetworkPlot(seurat_obj, selected_tfs=cur_tf2, depth=3, no_labels=TRUE)
p_tf_depth_tp53 <- pA1 | pA2 | pA3
pdf("hdWGCNA/plots/19_TP53_Network_Depth_1-3_Fixed.pdf", width = 30, height = 10)
print(p_tf_depth_tp53)
dev.off()

# ===================== 新增4：TF调控网络叠加WGCNA模块颜色 =====================
library(ggplot2)
library(patchwork)
library(dplyr)
library(tidyr)

# ===================== 固定模块配色（和你之前统一） =====================
gocol_full <- c("#C6307C", "#D0AFC4", "#4991C1", "#FE7F0E", "#89558D",
                "#AFC2D9", "#435B95", "#79B99D", "#D1D097", "#C4B6D0",
                "#B4C8E1", "#835B53")

#======================================================================
# 图1：TP53/MYC靶基因 归属WGCNA模块堆叠柱状图
# 输入对象：all_tf_target_df（之前导出的TF靶基因表，含TF_Group + module）
#======================================================================
tf_module_count <- all_tf_target_df %>%
  filter(module != "grey") %>%
  count(TF_Group, module)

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
# 图2：UMAP FeaturePlot：TF基因表达 + 正负regulon活性（TP53 + MYC成对输出）
#======================================================================
# -------- MYC --------
seurat_obj$MYC_expr <- FetchData(seurat_obj, "MYC")[,1]
seurat_obj$MYC_pos_score <- pos_regulon_scores[, "MYC"]
seurat_obj$MYC_neg_score <- neg_regulon_scores[, "MYC"]

p1_myc <- FeaturePlot(seurat_obj, features = "MYC_expr") + ggtitle("MYC expression") + umap_theme()
p2_myc <- FeaturePlot(seurat_obj, features = "MYC_pos_score", cols = c("lightgrey", "tomato")) + ggtitle("MYC positive regulon") + umap_theme()
p3_myc <- FeaturePlot(seurat_obj, features = "MYC_neg_score", cols = c("lightgrey", "seagreen")) + ggtitle("MYC negative regulon") + umap_theme()
p_myc_feat <- p1_myc | p2_myc | p3_myc

pdf("hdWGCNA/plots/MYC_Regulon_UMAP_FeaturePlot.pdf", width = 16, height = 5)
print(p_myc_feat)
dev.off()

# -------- TP53 --------
seurat_obj$TP53_expr <- FetchData(seurat_obj, "TP53")[,1]
seurat_obj$TP53_pos_score <- pos_regulon_scores[, "TP53"]
seurat_obj$TP53_neg_score <- neg_regulon_scores[, "TP53"]

p1_tp53 <- FeaturePlot(seurat_obj, features = "TP53_expr") + ggtitle("TP53 expression") + umap_theme()
p2_tp53 <- FeaturePlot(seurat_obj, features = "TP53_pos_score", cols = c("lightgrey", "tomato")) + ggtitle("TP53 positive regulon") + umap_theme()
p3_tp53 <- FeaturePlot(seurat_obj, features = "TP53_neg_score", cols = c("lightgrey", "seagreen")) + ggtitle("TP53 negative regulon") + umap_theme()
p_tp53_feat <- p1_tp53 | p2_tp53 | p3_tp53

pdf("hdWGCNA/plots/TP53_Regulon_UMAP_FeaturePlot.pdf", width = 16, height = 5)
print(p_tp53_feat)
dev.off()

################补充分析#################
library(ggplot2)
library(patchwork)
library(dplyr)
library(tidyr)

# ===================== 固定模块配色（和你之前统一） =====================
gocol_full <- c("#C6307C", "#D0AFC4", "#4991C1", "#FE7F0E", "#89558D",
                "#AFC2D9", "#435B95", "#79B99D", "#D1D097", "#C4B6D0",
                "#B4C8E1", "#835B53")

#======================================================================
# 图1：TP53/MYC靶基因 归属WGCNA模块堆叠柱状图
# 输入对象：all_tf_target_df（之前导出的TF靶基因表，含TF_Group + module）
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
# 图2：Regulon活性分数 在各个WGCNA模块的箱线图（重点！串联hdWGCNA + TF调控）
#======================================================================
# 1. 提取ME矩阵 + 绑定正确细胞barcode
me_df <- seurat_obj@misc[["Tumor Epithelial Cells"]]$MEs
me_df$cell <- rownames(me_df)   # 把行名barcode新建为cell列

# 2. 构建regulon分数表格
score_cell_df <- data.frame(
  cell = rownames(pos_regulon_scores),
  TP53_pos = pos_regulon_scores[, "TP53"],
  MYC_pos  = pos_regulon_scores[, "MYC"],
  TP53_neg = neg_regulon_scores[, "TP53"],
  MYC_neg  = neg_regulon_scores[, "MYC"]
)

# 3. 左表合并
comb_df <- dplyr::left_join(score_cell_df, me_df, by = "cell")


# 跑四次结果，四组都要跑MOD1_MYC_pos,MOD1_TP53_pos,MOD5_MYC_neg,MOD5_TP53_neg  相关性散点（替换成你的模块名称）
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









###############hdWGCNA xin################

#hdWGCNA
# 直接修改原始 hdWGCNA 脚本；未清空工作空间，避免误删已有对象
library(WGCNA)
library(hdWGCNA)
library(tidyverse)
library(cowplot)
library(patchwork)
library(Seurat)
library(harmony)
library(igraph)
library(fgsea)
set.seed(12345)
options(future.globals.maxSize = 25 * 1024^3)
future::plan("sequential")
# enableWGCNAThreads(nThreads = 8) # 根据CPU核心数按需开启多核

# ===================== 新建输出文件夹 =====================
if(!dir.exists("hdWGCNA1008")){
  dir.create("hdWGCNA1008")
}
dir.create("hdWGCNA1008/plots", showWarnings = FALSE)
dir.create("hdWGCNA1008/tables", showWarnings = FALSE)
dir.create("hdWGCNA1008/enrichment_plots", showWarnings = FALSE)
dir.create("hdWGCNA1008/network_files", showWarnings = FALSE)
dir.create("hdWGCNA1008/scMLnet", showWarnings = FALSE)
dir.create("hdWGCNA1008/scMLnet/tables", recursive = TRUE, showWarnings = FALSE)
dir.create("hdWGCNA1008/scMLnet/plots", recursive = TRUE, showWarnings = FALSE)
dir.create("hdWGCNA1008/scMLnet/pairs", recursive = TRUE, showWarnings = FALSE)

# 读取对象
combined <- readRDS("HCC_final_annotated_group.rds")
# RNA counts 是 scMLnet 使用的原始输入；Harmony 仅供 hdWGCNA 元细胞降维。
stopifnot(inherits(combined, "Seurat"),
          all(c("cell_type_final", "orig.ident") %in% colnames(combined@meta.data)))
combined <- SeuratObject::UpdateSeuratObject(combined)
DefaultAssay(combined) <- "RNA"

# 指定hdWGCNA输入为全部单细胞数据集
scRNA <- combined
# 查看注释统计，确认标签
table(scRNA$cell_type_final)

# 检测PCA是否存在，不存在则重新归一化+PCA
if (!"pca" %in% Reductions(scRNA)) {
  if (!length(VariableFeatures(scRNA))) {
    scRNA <- NormalizeData(scRNA, verbose = FALSE)
    scRNA <- FindVariableFeatures(scRNA, verbose = FALSE)
  }
  scRNA <- ScaleData(scRNA, features = VariableFeatures(scRNA), verbose = FALSE)
  scRNA <- RunPCA(scRNA, features = VariableFeatures(scRNA), verbose = FALSE)
}

# 已有 Harmony 不重复计算；保留原项目使用的 orig.ident 批次键
if (!"harmony" %in% Reductions(scRNA)) {
  scRNA <- RunHarmony(
    object = scRNA,
    group.by.vars = "orig.ident"
  )
}

# 可选：生成整合后UMAP，后续绘图使用
if (!"umap_harmony" %in% Reductions(scRNA)) {
  hd_dims <- seq_len(min(30L, ncol(Embeddings(scRNA, "harmony"))))
  scRNA <- RunUMAP(
    scRNA,
    reduction = "harmony",
    dims = hd_dims,
    reduction.name = "umap_harmony",
    verbose = FALSE
  )
}

# 设定绘图分组
Idents(scRNA) <- "cell_type_final"
p_umap <- DimPlot(scRNA,reduction = 'umap_harmony',
                  label = TRUE,pt.size = 0.5) + NoLegend()
# 保存初始UMAP图
pdf("hdWGCNA1008/plots/00_cell_type_final_UMAP.pdf", width = 9, height = 6)
print(p_umap)
dev.off()

# Seurat 对象已在读入阶段更新，不再次运行 UpdateSeuratObject()

# 初始化hdWGCNA
seurat_obj <- SetupForWGCNA(
  scRNA,
  gene_select = "fraction",
  fraction = 0.05, # 保留在≥5%细胞中表达的基因
  wgcna_name = "Tumor Epithelial Cells"
)

#==================== 2. 构建元细胞 Metacell ====================
seurat_obj <- MetacellsByGroups(
  seurat_obj = seurat_obj,
  group.by = c("cell_type_final", "orig.ident"), # 已替换为 cell_type_final
  reduction = 'harmony', 
  k = 25, 
  max_shared = 10, 
  ident.group = 'cell_type_final',
  min_cells = 100 # 细胞数过少亚群自动过滤
)

# 元细胞表达矩阵归一化
seurat_obj <- NormalizeMetacells(seurat_obj)

#==================== 3. 锁定目标亚群：上皮细胞 ====================
target_celltype = "Tumor Epithelial Cells"

seurat_obj <- SetDatExpr(
  seurat_obj,
  group_name = target_celltype, 
  group.by='cell_type_final',
  assay = 'RNA',
  slot = 'data'
)

#==================== 4. 软阈值筛选 ====================
seurat_obj <- TestSoftPowers(
  seurat_obj,
  powers = c(seq(1, 10, by = 1), seq(12, 30, by = 2)),
  networkType = 'unsigned'
)

plot_list <- PlotSoftPowers(seurat_obj)
p_soft <- wrap_plots(plot_list, ncol=2)
pdf("hdWGCNA1008/plots/01_SoftPower_Selection.pdf", width = 12, height = 5)
print(p_soft)
dev.off()

power_table <- GetPowerTable(seurat_obj)
write.csv(power_table, file = "hdWGCNA1008/tables/SoftPower_Table.csv", row.names = F)
head(power_table)

# 构建WGCNA网络：保留原脚本实际使用的 soft_power=12（不是旧注释中的6）
seurat_obj <- ConstructNetwork(
  seurat_obj,
  soft_power = 12, 
  tom_outdir = "hdWGCNA1008/network_files/TOM",
  tom_name = 'Tumor_Epi', 
  overwrite_tom = TRUE
)

# 模块树状图
pdf("hdWGCNA1008/plots/02_Module_Dendrogram.pdf", width = 14, height = 6)
PlotDendrogram(seurat_obj, main='肿瘤上皮细胞 hdWGCNA 基因共表达树状图')
dev.off()

#==================== 5. 模块特征基因ME、校正hME计算 ====================
seurat_obj <- ModuleEigengenes(
  seurat_obj,
  group.by.vars="orig.ident" # 按样本批量校正
)

hMEs <- GetMEs(seurat_obj)
write.csv(as.data.frame(hMEs), "hdWGCNA1008/tables/hME_Module_Eigengenes.csv", row.names = T)

# 分组列替换为 cell_type_final
seurat_obj <- ModuleConnectivity(
  seurat_obj,
  group.by = 'cell_type_final', 
  group_name = target_celltype
)

# 模块重命名
seurat_obj <- ResetModuleNames(
  seurat_obj,
  new_name = "TumorEpi_MOD"
)

# 绘制各模块kME排序基因图
p_kme <- PlotKMEs(seurat_obj, ncol=4)
pdf("hdWGCNA1008/plots/03_Module_kME_Gene_Rank.pdf", width = 16, height = 12)
print(p_kme)
dev.off()

# 剔除灰色模块（无归类基因）
modules <- GetModules(seurat_obj) %>% 
  subset(module != 'grey')
write.csv(modules, "hdWGCNA1008/tables/Gene_Module_Assignment.csv", row.names = F)
head(modules[,1:6])

# 同时导出每模块 Top20 / Top50 Hub 基因；不覆盖 hub_df
hub20_df <- GetHubGenes(seurat_obj, n_hubs = 20)
hub50_df <- GetHubGenes(seurat_obj, n_hubs = 50)
write.csv(hub20_df, "hdWGCNA1008/tables/Top20_HubGenes_PerModule.csv", row.names = FALSE)
write.csv(hub50_df, "hdWGCNA1008/tables/Top50_HubGenes_PerModule.csv", row.names = FALSE)


# 中间结果保存
saveRDS(seurat_obj, file = 'hdWGCNA1008/hdWGCNA_TumorEpithelial_object.rds')


# 不重复读回刚保存的对象，继续使用含模块参数的 seurat_obj
#==================== 6. 模块打分 UCell ====================
library(UCell)
seurat_obj <- ModuleExprScore(
  seurat_obj,
  n_genes = 25,
  method='UCell'
)

# 模块特征基因UMAP特征图
plot_list <- ModuleFeaturePlot(
  seurat_obj,
  features='hMEs',
  order=TRUE
)
p_hme_umap <- wrap_plots(plot_list, ncol=4)
pdf("hdWGCNA1008/plots/04_Module_hME_UMAP.pdf", width = 16, height = 10)
print(p_hme_umap)
dev.off()

# 枢纽基因打分特征图
plot_list <- ModuleFeaturePlot(
  seurat_obj,
  features='scores',
  order='shuffle',
  ucell = TRUE
)
p_hubscore_umap <- wrap_plots(plot_list, ncol=4)
pdf("hdWGCNA1008/plots/05_HubScore_UMAP.pdf", width = 16, height = 10)
print(p_hubscore_umap)
dev.off()

# 不同样本模块表达雷达图
seurat_obj$cluster <- do.call(rbind, strsplit(as.character(seurat_obj$orig.ident), ' '))[,1]
pdf("hdWGCNA1008/plots/06_Module_RadarPlot_Sample.pdf", width = 10, height = 8)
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

# 模块相关性热图
pdf("hdWGCNA1008/plots/07_Module_Correlation_Heatmap.pdf", width = 9, height = 8)
ModuleCorrelogram(seurat_obj)
dev.off()

# 模块表达点图
MEs <- GetMEs(seurat_obj, harmonized=TRUE)
modules <- GetModules(seurat_obj)
mods <- levels(modules$module); mods <- mods[mods != 'grey']
# 按 barcode 对齐并覆盖同名列，重复运行不会发生重复列名
common_cells <- intersect(rownames(seurat_obj@meta.data), rownames(MEs))
for (nm in colnames(MEs)) {
  seurat_obj@meta.data[[nm]] <- NA_real_
  seurat_obj@meta.data[common_cells, nm] <- MEs[common_cells, nm]
}

p_dot <- DotPlot(seurat_obj, features=mods, group.by = 'cell_type_final')
p_dot <- p_dot +
  RotatedAxis() +
  scale_color_gradient2(high='red', mid='grey95', low='blue')
pdf("hdWGCNA1008/plots/08_Module_DotPlot.pdf", width = 10, height = 5)
print(p_dot)
dev.off()

# 模块内部基因网络图（自动输出到子文件夹）
ModuleNetworkPlot(
  seurat_obj, 
  outdir='hdWGCNA1008/network_files/TumorEpi_ModuleNetworks',
  n_inner = 20,
  n_outer = 30,
  n_conns = Inf,
  plot_size=c(10,10),
  vertex.label.cex=1
)






# 并行与内存参数已在文件顶部统一设置，避免重复覆盖
# 枢纽基因互作网络：只生成一次 igraph，复用于绘图与边表导出。
set.seed(123456)
net_graph <- HubGeneNetworkPlot(
  seurat_obj,
  n_hubs = 10,
  n_other = 20,
  edge_prop = 0.5,
  mods = 'all',
  return_graph = TRUE
)
node_table <- igraph::as_data_frame(net_graph, what = "vertices")
edge_table <- igraph::as_data_frame(net_graph, what = "edges")
write.csv(node_table, "hdWGCNA1008/network_files/HubNetwork_Nodes.csv", row.names = FALSE)
write.csv(edge_table, "hdWGCNA1008/network_files/HubNetwork_Edges.csv", row.names = FALSE)
# 不假定所有 igraph 版本的边权列叫 value；缺失则不执行权重过滤
hub_col <- intersect(c("geneset", "gene_set"), names(node_table))
hub_genes <- if (length(hub_col) && "name" %in% names(node_table)) {
  node_table$name[as.character(node_table[[hub_col[1]]]) == "hub"]
} else character()
if (all(c("from", "to", "value") %in% names(edge_table)) && length(hub_genes)) {
  edge_filter <- edge_table %>%
    filter((from %in% hub_genes | to %in% hub_genes) & value > 0.5)
  write.csv(edge_filter,
            "hdWGCNA1008/network_files/HubNetwork_Edges_HubInvolved_Val0.5.csv",
            row.names = FALSE)
}
pdf("hdWGCNA1008/plots/09_AllModule_HubGene_Network.pdf", width = 14, height = 14)
plot(net_graph, layout = igraph::layout_with_fr(net_graph),
     edge.color = if ("color" %in% igraph::edge_attr_names(net_graph)) {
       igraph::edge_attr(net_graph, "color")
     } else "grey75",
     vertex.size = if ("size" %in% igraph::vertex_attr_names(net_graph)) {
       igraph::vertex_attr(net_graph, "size")
     } else 3,
     vertex.label.cex = 0.65,
     vertex.label.color = "grey25")
dev.off()

# 模块基因UMAP聚类
seurat_obj <- RunModuleUMAP(
  seurat_obj,
  n_hubs = 20,
  n_neighbors=30,
  min_dist=0.1
)
umap_df <- GetModuleUMAP(seurat_obj)

# ========== 1. 导出全部基因UMAP与模块信息总表 ==========
write.csv(
  umap_df,
  file = "hdWGCNA1008/network_files/Module_Gene_UMAP_AllGenes.csv",
  row.names = FALSE
)

# 筛选每个模块 kME 排名前20的核心Hub基因用来标注（避免文字过多杂乱）
top_hub_genes <- umap_df %>%
  group_by(module) %>%
  slice_max(order_by = kME, n = 20) %>%
  ungroup()

# ========== 2. 导出各模块Top20枢纽基因子集CSV ==========
write.csv(
  top_hub_genes,
  file = "hdWGCNA1008/network_files/Module_Top20_HubGenes_UMAP.csv",
  row.names = FALSE
)

p_module_umap <- ggplot(umap_df, aes(x=UMAP1, y=UMAP2)) +
  geom_point(
    color=umap_df$color,
    size=pmax(abs(umap_df$kME)*2, 0.25),
    alpha = 0.7
  ) +
  # 只给Top枢纽基因添加基因名文本
  geom_text(
    data = top_hub_genes,
    aes(label = gene),
    size = 3.2,
    check_overlap = TRUE,  # 重叠文字自动隐藏防拥挤
    fontface = "bold"
  ) +
  umap_theme()

pdf("hdWGCNA1008/plots/11_Module_Gene_UMAP.pdf", width = 12, height = 10)
print(p_module_umap)
dev.off()

pdf("hdWGCNA1008/plots/12_Module_Connectivity_Network.pdf", width = 12, height = 10)
ModuleUMAPPlot(
  seurat_obj,
  edge.alpha=0.25,
  sample_edges=TRUE,
  edge_prop=0.1,
  label_hubs=2 ,
  keep_grey_edges=FALSE
)
dev.off()


#==================== 7. GO/通路富集分析 ====================
# 原脚本直接 GetEnrichrTable 但未 RunEnrichr：首次运行应先生成结果
# Enrichr 为在线服务；不可达时仅跳过本图，不影响 hdWGCNA 或 scMLnet
GO_DB <- "GO_Biological_Process_2026"
enrich_df <- tryCatch(GetEnrichrTable(seurat_obj), error = function(e) NULL)
if (is.null(enrich_df) || !nrow(enrich_df)) {
  if (requireNamespace("enrichR", quietly = TRUE)) {
    seurat_obj <- tryCatch(
      RunEnrichr(seurat_obj, dbs = GO_DB, max_genes = 100),
      error = function(e) {message("Enrichr 不可用: ", conditionMessage(e)); seurat_obj}
    )
    enrich_df <- tryCatch(GetEnrichrTable(seurat_obj), error = function(e) NULL)
  }
}
if (is.null(enrich_df) || !nrow(enrich_df) || !GO_DB %in% enrich_df$db) {
  message("缺少 GO_Biological_Process_2026 的 Enrichr 结果，跳过 13 号图")
} else {
  
  # 筛选GO-BP，每个模块取Top2 FDR最显著通路
  enrich_df$overlap_count <- suppressWarnings(as.numeric(sub("/.*", "", as.character(enrich_df$Overlap))))
  bp_plot_df <- enrich_df %>%
    dplyr::filter(db == GO_DB) %>%
    group_by(module) %>%
    slice_min(Adjusted.P.value, n = 2) %>%
    ungroup() %>%
    mutate(
      neg_log10_FDR = -log10(Adjusted.P.value)
    ) %>%
    # 关键1：先按模块排序，同module通路集中，再转因子固定Y轴顺序
    arrange(module, desc(neg_log10_FDR)) %>%
    mutate(Term = factor(Term, levels = unique(Term)))
  
  # 绘图：保留magma紫橙配色，Y轴按模块分组排序
  p_fdr_dot <- ggplot(bp_plot_df, aes(x = module, y = Term)) +
    geom_point(aes(color = neg_log10_FDR, size = overlap_count)) +
    # 恢复原图同款紫橙渐变magma，不使用红蓝
    scale_color_viridis_c(option = "plasma", name = "-log10(FDR)")+
    scale_size_continuous(name = "Overlap Genes") +
    labs(title = "GO Biological Process Enrichment (FDR adjusted)",
         x = "WGCNA Gene Module", y = "GO Biological Process Term") +
    theme_bw() +
    theme(
      plot.title = element_text(hjust = 0.5),
      axis.text.y = element_text(size = 8)
    )
  
  # 导出图片
  ggsave("hdWGCNA1008/plots/13_Module_GO_BP_FDR_DotPlot_ModuleSort.pdf",
         plot = p_fdr_dot, width = 14, height = 9)
  print(p_fdr_dot)
}

# 该阶段后的结果写入最终 hdWGCNA 对象，不再重读旧中间文件
saveRDS(seurat_obj, 'hdWGCNA1008/hdWGCNA_TumorEpithelial_object.rds')

## GSEA 富集：沿用原脚本每个模块同页展示高/低 kME 通路的风格
# 清空卡死绘图设备，防止PDF半截损坏
while(dev.cur() > 1){
  dev.off()
}

#==================== GSEA 富集曲线：按照 fgsea 默认权重计算 running ES ====================
get_gsea_curve <- function(stats, pathway_name, pathway_genes) {
  hit <- names(stats) %in% pathway_genes
  if (!any(hit) || all(hit)) return(tibble(rank = integer(), enrichment_score = numeric(), pathway = character()))
  w <- abs(stats)
  if (sum(w[hit]) == 0) w[hit] <- 1
  step <- ifelse(hit, w / sum(w[hit]), -1 / sum(!hit))
  tibble(rank = seq_along(stats), enrichment_score = cumsum(step), pathway = pathway_name)
}

# 提取通路基因位置竖线数据
get_gsea_gene_pos <- function(pathway_name, pathway_genes, stats){
  pos <- match(pathway_genes, names(stats))
  pos <- pos[!is.na(pos)]
  tibble(
    rank = pos,
    pathway = pathway_name
  )
}

#==================== 参数设置 ====================
# 自动检测真实模块，不强行假设恰好 MOD1–MOD5
mod_list <- setdiff(unique(as.character(GetModules(seurat_obj)$module)), "grey")
topN <- 6  # 每侧 Top6，沿用原习惯
# 没有 GMT 时跳过 GSEA，避免中断下一步 scMLnet
go_gmt_file <- "GO_Biological_Process_2026.txt"
if (!file.exists(go_gmt_file)) {
  message("未找到 ", go_gmt_file, "；跳过原模块 GSEA，scMLnet 继续运行")
} else {
  go_pathways <- fgsea::gmtPathways(go_gmt_file)
  names(go_pathways) <- stringr::str_replace(names(go_pathways), "\\s*\\([^\\)]+\\)", "")
  
  #==================== 循环：一个模块一张PDF（上调+下调同页） ====================
  for(cur_mod in mod_list){
    message(paste0("========== 正在处理模块：", cur_mod, " =========="))
    
    modules <- GetModules(seurat_obj) %>% filter(module != "grey")
    mod_sub <- modules %>% filter(module == cur_mod)
    
    # 适配你的基因列名 gene_name
    kme_col <- paste0("kME_", cur_mod)
    if (!kme_col %in% names(mod_sub) || nrow(mod_sub) < 3) next
    gene_kme <- mod_sub %>% dplyr::select(gene_name, all_of(kme_col))
    ranks <- gene_kme[[2]]
    names(ranks) <- gene_kme$gene_name
    ranks <- sort(ranks[is.finite(ranks) & !duplicated(names(ranks))], decreasing = TRUE)
    
    # GSEA全局富集
    gsea_res <- fgsea::fgseaMultilevel(
      pathways = go_pathways,
      stats = ranks,
      minSize = 3,
      maxSize = 500
    )
    
    # 筛选上调、下调显著通路
    sig_down <- gsea_res %>% filter(padj < 0.05, NES < 0) %>% slice_min(NES, n = topN)
    sig_up   <- gsea_res %>% filter(padj < 0.05, NES > 0) %>% slice_max(NES, n = topN)
    
    # 初始化绘图对象
    p_down_curve <- NULL; p_down_pos <- NULL
    p_up_curve   <- NULL; p_up_pos   <- NULL
    
    # ---------------- 下调绘图（低kME富集） ----------------
    if(nrow(sig_down) > 0){
      curve_down <- map_dfr(sig_down$pathway, ~get_gsea_curve(ranks, .x, go_pathways[[.x]]))
      pos_down   <- map_dfr(sig_down$pathway, ~get_gsea_gene_pos(.x, go_pathways[[.x]], ranks))
      
      p_down_curve <- ggplot(curve_down, aes(x = rank, y = enrichment_score, color = pathway)) +
        geom_line(linewidth = 1.1) +
        geom_hline(yintercept = 0, linetype = "solid", linewidth = 0.3) +
        labs(title = "Enriched at lower module kME ranks", x = "Rank", y = "Running Enrichment Score", color = "GO Pathway") +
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
    
    # ---------------- 上调绘图（高kME富集） ----------------
    if(nrow(sig_up) > 0){
      curve_up <- map_dfr(sig_up$pathway, ~get_gsea_curve(ranks, .x, go_pathways[[.x]]))
      pos_up   <- map_dfr(sig_up$pathway, ~get_gsea_gene_pos(.x, go_pathways[[.x]], ranks))
      
      p_up_curve <- ggplot(curve_up, aes(x = rank, y = enrichment_score, color = pathway)) +
        geom_line(linewidth = 1.1) +
        geom_hline(yintercept = 0, linetype = "solid", linewidth = 0.3) +
        labs(title = "Enriched at higher module kME ranks", x = "Rank", y = "Running Enrichment Score", color = "GO Pathway") +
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
    
    # ---------------- 自适应拼图（四种组合情况） ----------------
    if(!is.null(p_down_curve) & !is.null(p_up_curve)){
      top_row  <- p_down_curve + p_up_curve
      bot_row  <- p_down_pos + p_up_pos
      p_total  <- (top_row / bot_row) + plot_layout(heights = c(4, 1))
    }else if(!is.null(p_down_curve)){
      p_total  <- p_down_curve / p_down_pos + plot_layout(heights = c(4, 1))
    }else if(!is.null(p_up_curve)){
      p_total  <- p_up_curve / p_up_pos + plot_layout(heights = c(4, 1))
    }else{
      message(paste0(cur_mod, " 上调、下调均无显著GO通路，跳过绘图"))
      # 修复CSV导出：展开leadingEdge列表列
      gsea_export <- gsea_res %>% rowwise() %>% mutate(leadingEdge = paste(leadingEdge, collapse = ";")) %>% ungroup()
      write.csv(gsea_export, paste0("hdWGCNA1008/tables/", cur_mod, "_GSEA_AllResult.csv"), row.names = F)
      next
    }
    
    # 保存PDF，cairo_pdf避免Windows损坏
    ggsave(
      filename = paste0("hdWGCNA1008/plots/15_", cur_mod, "_GSEA_UpDown_Both.pdf"),
      plot = p_total,
      width = 25,
      height = 10,
      dpi = 300,
      device = cairo_pdf
    )
    message(paste0(cur_mod, " 上调+下调合并GSEA图已保存"))
    
    # ========== 修复CSV导出报错核心代码 ==========
    gsea_export <- gsea_res %>% 
      rowwise() %>% 
      mutate(leadingEdge = paste(leadingEdge, collapse = ";")) %>% 
      ungroup()
    write.csv(gsea_export, paste0("hdWGCNA1008/tables/", cur_mod, "_GSEA_AllResult.csv"), row.names = F)
  }
  
} # end file.exists(go_gmt_file)
message("已完成原 hdWGCNA 模块绘图、GO 与可用的 kME-GSEA 阶段")


# ============================================================================
# HCC | hdWGCNA1008 | scMLnet 从第09部分开始的完整脚本
# 修改自你上传的原始 09-10 部分。保留 HCC 数据和 Figure 5E 四层网络。
# 【运行前】setwd("E:/UR肝细胞癌GEO单细胞数据")  # 请与电脑实际路径一致
# 【首次】TEST_MODE=TRUE：只测试 Endothelial Cells -> Tumor Epithelial Cells；
#                  每种细胞最多1000个、单核运行，结果放 scMLnet/test/。
# 【正式】TEST_MODE=FALSE：分析所有满足条件的细胞类型，不强制下采样；
#                  原始结果放 scMLnet/，与测试数据严格隔离。
# 仅执行 09/10，不重跑原有 hdWGCNA；需要已有 Seurat 原始对象和 hdWGCNA RDS。
# ============================================================================

TEST_MODE <- TRUE                        # 测试成功后改成 FALSE
REUSE_OBJECTS_IN_MEMORY <- TRUE          # 复用当前 RStudio 中的已加载对象

for (pkg in c("Seurat", "SeuratObject", "hdWGCNA", "Matrix", "dplyr", "ggplot2", "scMLnet")) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    stop("请先安装 R 包：", pkg, call. = FALSE)
  }
}
suppressPackageStartupMessages({
  library(Seurat)
  library(hdWGCNA)
  library(dplyr)
  library(ggplot2)
})

# ---- 09-0. 复用已存在的对象；否则加载原始 RDS（不会重算 WGCNA） ----
if (!REUSE_OBJECTS_IN_MEMORY ||
    !exists("scRNA", inherits = TRUE) || !inherits(scRNA, "Seurat")) {
  input_rds <- "HCC_final_annotated_group.rds"
  if (!file.exists(input_rds)) stop("缺少原始 HCC Seurat 文件：", input_rds,
                                    "\n当前工作目录：", getwd(), call. = FALSE)
  scRNA <- readRDS(input_rds)
  message("[输入] 读取原始细胞对象：", input_rds)
} else {
  message("[输入] 复用现有 scRNA 对象")
}

if (!REUSE_OBJECTS_IN_MEMORY ||
    !exists("seurat_obj", inherits = TRUE) || !inherits(seurat_obj, "Seurat")) {
  rds_candidates <- c(
    "hdWGCNA1008/hdWGCNA_TumorEpithelial_object.rds",
    "hdWGCNA/hdWGCNA_TumorEpithelial_object.rds"
  )
  rds_found <- rds_candidates[file.exists(rds_candidates)]
  if (!length(rds_found)) {
    stop("找不到 hdWGCNA 对象 RDS。已检查：\n",
         paste(rds_candidates, collapse = "\n"),
         "\n请确认之前保存的文件位置，无需重算 hdWGCNA。", call. = FALSE)
  }
  seurat_obj <- readRDS(rds_found[1])
  message("[输入] 读取现成 hdWGCNA 对象：", rds_found[1])
} else {
  message("[输入] 复用现有 seurat_obj 对象")
}

if (!all(c("cell_type_final", "orig.ident") %in% colnames(scRNA@meta.data))) {
  stop("scRNA@meta.data 缺少 cell_type_final 或 orig.ident 列", call. = FALSE)
}

target_celltype <- "Tumor Epithelial Cells"
if (!exists("hub20_df", inherits = TRUE) || is.null(hub20_df)) {
  hub20_df <- tryCatch(hdWGCNA::GetHubGenes(seurat_obj, n_hubs = 20),
                       error = function(e) {
                         warning("无法读取前20个 hub 基因，继续构建四层网络：", conditionMessage(e))
                         data.frame(gene_name = character())
                       })
}

#==================== 9. scMLnet：替代原 TF Network / Regulon 分析 ====================
# 【修改】此处替代原第9部分 JASPAR/MotifScan/ConstructTFNetwork/XGBoost/RegulonScores 等
# 【保留】此前 hdWGCNA、Hub network、模块 GO-GSEA 图与原路径/编号均不改变。
# scMLnet 实际推断：发送细胞(Ligand) -> 肿瘤上皮细胞(Receptor -> TF -> Target)
# 原论文 Figure 5E 仅参考分层的绘图形式；所有分子来自 HCC 单细胞数据。
if (!requireNamespace("scMLnet", quietly = TRUE)) {
  stop("没有安装 scMLnet，请先 remotes::install_github('SunXQlab/scMLnet')")
}
if (!requireNamespace("Matrix", quietly = TRUE)) stop("缺少 Matrix 包")

CFG <- list(
  out = if (TEST_MODE) "hdWGCNA1008/scMLnet/test" else "hdWGCNA1008/scMLnet",
  receiver = target_celltype,                 # 肿瘤上皮细胞
  sender_types = if (TEST_MODE) "Endothelial Cells" else NULL,  # 正式分析全部 sender
  shared_samples_only = TRUE,            # sender 和 receiver 至少来自同一样本
  min_cells_per_type = 100L,
  max_cells_per_type = if (TEST_MODE) 1000L else Inf,  # 测试限量；正式不下采样
  force_recompute_pairs = FALSE,
  scmlnet_pval = 0.05,
  scmlnet_logfc = 0.15,
  scmlnet_cores = 1L,                  # 【新增】限制 scMLnet 内部进程；1 = 不创建额外的 R worker
  scmlnet_db_dir = "hdWGCNA1008/scMLnet/database",     # 三份 TXT 直接位于此目录
  plot_max_paths = 200L,                 # 仅限制绘图密度，不过滤导出结果
  plot_label_per_layer = 7L,
  preferred_modules = NULL,              # 例如 c("TumorEpi_MOD1", "TumorEpi_MOD5")
  seed = 12345L
)
set.seed(CFG$seed)

# 【新增】即使只运行第9部分，也先建立输出目录（无需重跑 hdWGCNA）。
for (subdir in c("", "tables", "plots", "pairs", "logs")) {
  path <- if (nzchar(subdir)) file.path(CFG$out, subdir) else CFG$out
  dir.create(path, recursive = TRUE, showWarnings = FALSE)
  if (!dir.exists(path)) stop("输出文件夹无法创建：", path,
                              "\n当前工作目录：", getwd(), call. = FALSE)
}
message("[输出] ", normalizePath(CFG$out, winslash = "/"))

# 【提醒】当前任务管理器内存已达93%。先结束失败运行残留的 R worker，
# 再启动新分析；不要在 93% 内存压力下直接重新跑全量数据。
# 小规模测试/正式分析通过顶部 TEST_MODE 开关切换，输出互不覆盖。

`%||%` <- function(x, y) if (!is.null(x)) x else y
write_csv <- function(x, file) {
  path <- file.path(CFG$out, "tables", file)
  tryCatch(utils::write.csv(x, path, row.names = FALSE, fileEncoding = "UTF-8"),
           error = function(e) stop("CSV保存失败：", normalizePath(path, winslash = "/", mustWork = FALSE),
                                    "\n", conditionMessage(e), call. = FALSE))
  invisible(path)
}
save_plot <- function(plot, filename, width = 14, height = 10) {
  ggplot2::ggsave(file.path(CFG$out, "plots", filename),
                  plot = plot, width = width, height = height,
                  device = "pdf", limitsize = FALSE)
}
make_sparse_counts <- function(s) {
  if (!"RNA" %in% names(s@assays)) stop("对象没有 RNA assay；scMLnet 需要 RNA 原始 counts")
  # Seurat v5 多层 counts.* 需要合并，保持基因与细胞 barcode 不变
  if (inherits(s[["RNA"]], "Assay5")) {
    layers <- SeuratObject::Layers(s[["RNA"]], search = "^counts")
    if (length(layers) > 1) s <- SeuratObject::JoinLayers(s, assay = "RNA")
  }
  mat <- tryCatch(SeuratObject::GetAssayData(s, assay = "RNA", layer = "counts"),
                  error = function(e) NULL)
  if (is.null(mat) || !nrow(mat) || !ncol(mat)) stop("RNA/counts 缺失或为空，不能用 Harmony 值替代")
  if (!inherits(mat, "dgCMatrix")) mat <- methods::as(mat, "dgCMatrix")
  if (anyDuplicated(rownames(mat))) stop("基因名重复：请先统一 gene symbol 再运行 scMLnet")
  list(seurat=s, counts=mat)
}
# scMLnet 从原输入 scRNA 对象取 counts，而非 hdWGCNA 元细胞矩阵
prepared <- make_sparse_counts(scRNA)
scRNA <- prepared$seurat
counts <- prepared$counts
rm(prepared)  # 【优化】释放中间列表引用
gc(verbose = FALSE)
annot <- scRNA@meta.data[colnames(counts), c("cell_type_final", "orig.ident"), drop=FALSE]
colnames(annot) <- c("Cluster", "Sample")
annot$Cluster <- as.character(annot$Cluster)
annot$Sample <- as.character(annot$Sample)
if (anyNA(annot$Cluster) || anyNA(annot$Sample)) stop("细胞类型/样本标签有 NA，请先核对注释")
if (!CFG$receiver %in% annot$Cluster) stop("接收细胞在注释中不存在：", CFG$receiver)
write_csv(as.data.frame(table(annot$Cluster)), "HCC_CellType_Counts.csv")

mods <- GetModules(seurat_obj)
if (!all(c("gene_name", "module") %in% names(mods))) stop("GetModules() 缺少 gene_name 或 module")
mods <- dplyr::distinct(as.data.frame(mods), gene_name, .keep_all = TRUE)
hub_col <- intersect(c("gene_name", "gene", "Gene"), names(hub20_df))
hubs20 <- if (length(hub_col)) unique(as.character(hub20_df[[hub_col[1]]])) else character()
write_csv(mods, "hdWGCNA_Module_Assignments.csv")

find_scmlnet_database <- function(custom = NULL) {
  candidates <- c(custom, file.path("scMLnet", "database"), "database",
                  system.file("database", package = "scMLnet"))
  candidates <- unique(candidates[nzchar(candidates)])
  files <- c(LigRec = "LigRec.txt", RecTF = "RecTF.txt", TFTar = "TFTargetGene.txt")
  for (p in candidates) {
    paths <- file.path(p, files)
    if (all(file.exists(paths))) return(stats::setNames(normalizePath(paths), names(files)))
  }
  stop("没有找到 scMLnet 的三份原始知识库：LigRec.txt、RecTF.txt、TFTargetGene.txt。",
       " 请从官方 GitHub 仓库保留 database/ 目录并设置 CFG$scmlnet_db_dir。")
}
db <- find_scmlnet_database(CFG$scmlnet_db_dir)
message("scMLnet databases: ", paste(db, collapse = "; "))
writeLines(capture.output(sessionInfo()), file.path(CFG$out, "logs", "sessionInfo_start.txt"))
writeLines(capture.output(tools::md5sum(db)), file.path(CFG$out, "logs", "scMLnet_database_md5.txt"))
# ------------------- 【新增】限制 scMLnet 内部并行数 -------------------
# 官方 RunMLnet() 内部调用 detectCores()，再设置 cores = detectCores() - 1。
# future::plan("sequential") 不会影响这一内部 parallel 集群。
# 此处创建仅本脚本使用的 RunMLnet 局部副本，覆盖它所看到的
# detectCores() 返回值，从而进入原版 getHighExpGene() 的单核 t.test 分支。
# 不编辑安装包，不替换 t.test/Fisher/后续算法，也不影响其他 R 函数。
make_scmlnet_cpu_limited <- function(n_cores = 1L) {
  n_cores <- as.integer(n_cores)
  if (length(n_cores) != 1L || is.na(n_cores) || n_cores < 1L) {
    stop("CFG$scmlnet_cores 必须是 >=1 的整数", call. = FALSE)
  }
  original <- scMLnet::RunMLnet
  code_text <- paste(deparse(body(original), width.cutoff = 500L), collapse = "\n")
  # 版本检查：仅在与官方 cores_num <- detectCores() / ifelse 结构匹配时启用。
  if (!grepl("cores_num\\s*<-\\s*detectCores\\s*\\(", code_text, perl = TRUE) ||
      !grepl("cores\\s*=\\s*ifelse\\s*\\(", code_text, perl = TRUE) ||
      grepl("parallel::detectCores", code_text, fixed = TRUE)) {
    stop("当前 scMLnet::RunMLnet 的核数设置与官方版本不同；为避免意外全核并行，已停止。\n",
         "请查看 packageVersion('scMLnet') 及 print(scMLnet::RunMLnet)。",
         call. = FALSE)
  }
  fn_env <- new.env(parent = environment(original))
  fn_env$detectCores <- function(...) n_cores + 1L
  # 重新创建等价函数，而不是修改 scMLnet 命名空间中的原函数环境。
  fn <- eval(call("function", formals(original), body(original)), envir = fn_env)
  message("[scMLnet] 已限制内部 t 检验为 ", n_cores,
          " 核。单核时控制台应显示 'do T-test'，而非 'T-test in parallel'。")
  fn
}
run_ml_cpu_limited <- make_scmlnet_cpu_limited(CFG$scmlnet_cores)

# 官方 scMLnet 旧代码可能通过 Seurat 内部已移除的 _Seurat_LogNorm 实现归一化。
# 若 RunMLnet() 因版本冲突报错，不静默替换算法；需按 README 使用兼容环境。

senders <- CFG$sender_types
if (is.null(senders)) senders <- setdiff(unique(annot$Cluster), CFG$receiver)
senders <- unique(as.character(senders))
absent <- setdiff(senders, unique(annot$Cluster))
if (length(absent)) stop("这些 sender 不存在于实际注释：", paste(absent, collapse = ", "))
senders <- setdiff(senders, CFG$receiver)
if (!length(senders)) stop("没有可运行的 sender 细胞类型。")
sender_ids <- stats::setNames(make.names(senders, unique = TRUE), senders)
# 【新增】下采样测试与全量分析分开缓存，防止最终结果误用测试网络。
cache_suffix <- if (is.finite(CFG$max_cells_per_type)) {
  paste0("_cap", as.integer(CFG$max_cells_per_type))
} else ""

# 对一对细胞作相同样本限制 + 固定随机种子的下采样，不将两种细胞重新贴标签。
get_pair_cells <- function(sender, receiver) {
  a <- annot
  if (CFG$shared_samples_only) {
    shared <- intersect(unique(a$Sample[a$Cluster == sender]),
                        unique(a$Sample[a$Cluster == receiver]))
    a <- a[a$Sample %in% shared, , drop = FALSE]
  }
  if (!nrow(a)) return(NULL)
  a <- a[a$Cluster %in% c(sender, receiver), , drop = FALSE]
  n <- table(factor(a$Cluster, levels = c(sender, receiver)))
  if (any(n < CFG$min_cells_per_type)) return(NULL)
  if (is.finite(CFG$max_cells_per_type)) {
    cells <- unlist(lapply(c(sender, receiver), function(ct) {
      barcodes <- rownames(a)[a$Cluster == ct]
      if (length(barcodes) > CFG$max_cells_per_type) {
        sample(barcodes, CFG$max_cells_per_type)
      } else barcodes
    }), use.names = FALSE)
    a <- a[cells, , drop = FALSE]
  }
  a
}

# scMLnet 官方输出通常为具有3列的 dataframe；使用列位置解析，避免依赖大小写。
as_edge <- function(x, layer, sender) {
  null <- data.frame(from = character(), to = character(), sender = character(),
                     layer = character(), stringsAsFactors = FALSE)
  if (is.null(x) || length(x) == 0L) return(null)
  if (is.data.frame(x) || is.matrix(x)) {
    x <- as.data.frame(x, stringsAsFactors = FALSE)
    if (!nrow(x) || ncol(x) < 2L) return(null)
    out <- data.frame(from = as.character(x[[1]]), to = as.character(x[[2]]),
                      sender = sender, layer = layer, stringsAsFactors = FALSE)
  } else {
    # 某些版本可能仅返回 key 字符向量；仅在恰有一个下划线时做安全解析。
    x <- as.character(x)
    parts <- strsplit(x, "_", fixed = TRUE)
    parts <- parts[lengths(parts) == 2L]
    if (!length(parts)) return(null)
    out <- data.frame(from = vapply(parts, `[[`, character(1), 1L),
                      to = vapply(parts, `[[`, character(1), 2L),
                      sender = sender, layer = layer, stringsAsFactors = FALSE)
  }
  out <- out[!is.na(out$from) & !is.na(out$to) &
               nzchar(out$from) & nzchar(out$to), , drop = FALSE]
  unique(out)
}

all_edges <- list()
pair_stats <- list()
for (sender in senders) {
  message("\n[scMLnet] ", sender, " -> ", CFG$receiver)
  pair_annot <- get_pair_cells(sender, CFG$receiver)
  if (is.null(pair_annot)) {
    message("跳过：共同样本内任一组细胞数不足 ", CFG$min_cells_per_type)
    pair_stats[[sender]] <- data.frame(sender = sender, receiver = CFG$receiver,
                                       n_sender = 0L, n_receiver = 0L, status = "insufficient_shared_cells")
    next
  }
  message("[scMLnet] 本次输入细胞：", nrow(pair_annot),
          "；基因数：", nrow(counts),
          "；单核=", CFG$scmlnet_cores == 1L)
  bc <- data.frame(Barcode = rownames(pair_annot), Cluster = pair_annot$Cluster)
  # scMLnet 函数要求真实条形码与细胞类型两列。
  bc_path <- file.path(CFG$out, "pairs", paste0("barcodes_", sender_ids[[sender]], cache_suffix, ".tsv"))
  utils::write.table(bc, bc_path, sep = "\t", quote = FALSE, row.names = FALSE)
  pair_rds <- file.path(CFG$out, "pairs", paste0("scMLnet_", sender_ids[[sender]], cache_suffix, ".rds"))
  # 参数/细胞条形码/知识库 hash 一致时才复用缓存，避免阈值变化后误用旧结果。
  cache_meta <- list(sender = sender, receiver = CFG$receiver,
                     barcodes = rownames(pair_annot),
                     pval = CFG$scmlnet_pval, logfc = CFG$scmlnet_logfc,
                     db_md5 = unname(tools::md5sum(db)))
  cache <- if (file.exists(pair_rds) && !CFG$force_recompute_pairs) {
    tryCatch(readRDS(pair_rds), error = function(e) NULL)
  } else NULL
  use_cache <- is.list(cache) && !is.null(cache$meta) &&
    identical(cache$meta, cache_meta) && !is.null(cache$net)
  if (use_cache) {
    message("[scMLnet] 复用已验证缓存：", basename(pair_rds))
    net <- cache$net
  } else {
    if (!is.null(cache)) message("[scMLnet] 旧缓存不含匹配的参数/细胞信息，重新计算")
    pair_counts <- counts[, rownames(pair_annot), drop = FALSE]
    net <- tryCatch(run_ml_cpu_limited(
      GCMat = pair_counts, BarCluFile = bc_path,
      RecClu = CFG$receiver, LigClu = sender,
      pval = CFG$scmlnet_pval, logfc = CFG$scmlnet_logfc,
      LigRecLib = unname(db["LigRec"]),
      TFTarLib = unname(db["TFTar"]),
      RecTFLib = unname(db["RecTF"])),
      error = function(e) {
        stop("RunMLnet 失败（", sender, " -> ", CFG$receiver, "）：\n",
             conditionMessage(e),
             "\n当前 scMLnet 核心数：", CFG$scmlnet_cores,
             "。如出现新错误，请保留完整报错，不要将其直接视为并行问题。",
             call. = FALSE)
      })
    saveRDS(list(meta = cache_meta, net = net), pair_rds)
    rm(pair_counts)
  }
  rm(cache)
  if (!is.list(net) || length(net) < 3L) {
    stop("scMLnet 返回格式不符合预期：", sender, "；请执行 str(net) 检查版本。")
  }
  lr <- as_edge(net[["LigRec"]] %||% net[[1]], "Ligand_Receptor", sender)
  rt <- as_edge(net[["RecTF"]]  %||% net[[2]], "Receptor_TF", sender)
  tt <- as_edge(net[["TFTar"]] %||% net[[3]], "TF_Target", sender)
  out <- dplyr::bind_rows(lr, rt, tt)
  all_edges[[sender]] <- out
  utils::write.csv(out, file.path(CFG$out, "pairs", paste0("edges_", sender_ids[[sender]], cache_suffix, ".csv")), row.names = FALSE)
  nc <- table(bc$Cluster)
  pair_stats[[sender]] <- data.frame(sender = sender, receiver = CFG$receiver,
                                     n_sender = unname(nc[[sender]]), n_receiver = unname(nc[[CFG$receiver]]),
                                     n_LR = nrow(lr), n_RTF = nrow(rt), n_TFT = nrow(tt), status = "completed")
  message("LR=", nrow(lr), ", R-TF=", nrow(rt), ", TF-target=", nrow(tt))
  rm(net)
  gc(verbose = FALSE)
}
pair_summary <- dplyr::bind_rows(pair_stats)
write_csv(pair_summary, "scMLnet_Pair_Summary.csv")
edges <- dplyr::bind_rows(all_edges)
write_csv(edges, "scMLnet_All_Edges.csv")
if (!nrow(edges)) stop("scMLnet 未产生预测边；可先查看 pairs 与 scMLnet_Pair_Summary.csv。绝不生成空想的四层图。")

# ---------------------- 6. 四层完整路径 + hdWGCNA 模块关联 ------------------
# 只保留能够组成 ligand -> receptor -> TF -> target 的连续网络；严格按 sender 连接。
lr <- edges %>% dplyr::filter(.data$layer == "Ligand_Receptor") %>%
  dplyr::transmute(sender, ligand = from, receptor = to)
rt <- edges %>% dplyr::filter(.data$layer == "Receptor_TF") %>%
  dplyr::transmute(sender, receptor = from, tf = to)
tt <- edges %>% dplyr::filter(.data$layer == "TF_Target") %>%
  dplyr::transmute(sender, tf = from, target_gene = to)
# 先约束每层公共受体与TF，再连接，避免没有上下游完整链的孤立节点。
rt <- dplyr::semi_join(rt, lr, by = c("sender", "receptor"))
tt <- dplyr::semi_join(tt, rt, by = c("sender", "tf"))
rt <- dplyr::semi_join(rt, tt, by = c("sender", "tf"))
lr <- dplyr::semi_join(lr, rt, by = c("sender", "receptor"))
paths <- dplyr::inner_join(lr, rt, by = c("sender", "receptor")) %>%
  dplyr::inner_join(tt, by = c("sender", "tf")) %>%
  dplyr::distinct()
if (!nrow(paths)) stop("存在局部边，但没有可连接的四层完整路径；不生成虚构 Figure 5E。")
module_map <- mods[, c("gene_name", "module"), drop = FALSE]
paths <- paths %>%
  dplyr::left_join(module_map, by = c("target_gene" = "gene_name")) %>%
  dplyr::mutate(module = dplyr::coalesce(.data$module, "Not_in_hdWGCNA"),
                hdWGCNA_hub20 = .data$target_gene %in% hubs20,
                in_hdWGCNA_module = !.data$module %in% c("grey", "Not_in_hdWGCNA"))
write_csv(paths, "scMLnet_HCC_Complete_LR_TF_Target_Paths.csv")
module_paths <- paths %>% dplyr::filter(.data$in_hdWGCNA_module)
write_csv(module_paths, "scMLnet_Targets_Mapped_to_hdWGCNA.csv")
if (!nrow(module_paths)) {
  warning("没有四层路径靶基因落入 hdWGCNA 非 grey 模块；仅绘制全部 scMLnet 路径，不把图说成模块特异。")
}
summary_axis <- paths %>% dplyr::group_by(sender, module) %>%
  dplyr::summarise(n_paths = dplyr::n(), n_LR = dplyr::n_distinct(paste(ligand, receptor)),
                   n_TF = dplyr::n_distinct(tf), n_targets = dplyr::n_distinct(target_gene),
                   .groups = "drop")
write_csv(summary_axis, "scMLnet_Sender_by_hdWGCNA_Module.csv")

# 输出逐层唯一的边表用于 Cytoscape/Gephi，同时保留 sender 和 module。
unique_edges <- function(p) {
  dplyr::bind_rows(
    p %>% dplyr::transmute(sender, module, source = ligand, target = receptor,
                           source_layer = "Ligand", target_layer = "Receptor"),
    p %>% dplyr::transmute(sender, module, source = receptor, target = tf,
                           source_layer = "Receptor", target_layer = "TF"),
    p %>% dplyr::transmute(sender, module, source = tf, target = target_gene,
                           source_layer = "TF", target_layer = "Target gene")) %>%
    dplyr::distinct()
}
write_csv(unique_edges(paths), "scMLnet_Cytoscape_FourLayer_Edges.csv")
write_csv(unique_edges(module_paths), "scMLnet_Cytoscape_hdWGCNA_Edges.csv")

# ---------------------- 7. Fig 5E 风格投影：真实 HCC 节点和边 -------------------
# 这是 R/ggplot2 的 2.5D 静态可复现版本：不依赖旧版 pymnet/Python 3.7。
# 页面仅模仿 Figure 5E 分层视觉布局；生物结果全部使用上一步推断所得。
layer_num <- c("Target gene" = 0, "TF" = 1, "Receptor" = 2, "Ligand" = 3)
layer_colors <- c("Ligand" = "#EAB3CC", "Receptor" = "#9FD9DF",
                  "TF" = "#F1EAA0", "Target gene" = "#9BD0F0")
edge_colors <- c("Ligand" = "#795298", "Receptor" = "#329777", "TF" = "#AC9389")

fig5e_plot <- function(p, title, file, max_paths = 200L) {
  if (!nrow(p)) {message("未绘制 ", title, "（无完整路径）"); return(invisible(NULL))}
  # 优先模块 / hdWGCNA hub，但不额外增加不存在的基因或网络连线。
  p <- p %>% dplyr::arrange(dplyr::desc(hdWGCNA_hub20),
                            dplyr::desc(in_hdWGCNA_module), sender, ligand, receptor, tf, target_gene)
  p <- utils::head(p, max_paths)
  gene_sets <- list("Ligand" = unique(p$ligand),
                    "Receptor" = unique(p$receptor),
                    "TF" = unique(p$tf),
                    "Target gene" = unique(p$target_gene))
  points <- dplyr::bind_rows(lapply(names(gene_sets), function(layer) {
    g <- sort(gene_sets[[layer]])
    n <- length(g)
    if (!n) return(NULL)
    # 按每层基因真实数量均匀铺开：三角分布形成可读的四层网络。
    xy <- data.frame(gene = g, layer = layer,
                     xx = seq(-3.1, 3.1, length.out = n),
                     dd = (seq_len(n) %% 7L - 3L) / 3,
                     stringsAsFactors = FALSE)
    xy
  }))
  points$layer <- factor(points$layer, levels = names(layer_num))
  # 每层在 xy 投影中形成平行四边形；dd 表示平面内前后位置。
  points$px <- points$xx + 0.80 * points$dd
  points$py <- unname(layer_num[as.character(points$layer)]) * 1.75 +
    0.53 * points$dd + 0.065 * points$xx
  points$id <- paste(points$layer, points$gene, sep = "||")
  get_e <- function(a, b, l1, l2, group) {
    z <- unique(data.frame(from = paste(l1, a, sep = "||"),
                           to = paste(l2, b, sep = "||"), group = group))
    z
  }
  e <- dplyr::bind_rows(
    get_e(p$ligand, p$receptor, "Ligand", "Receptor", "Ligand"),
    get_e(p$receptor, p$tf, "Receptor", "TF", "Receptor"),
    get_e(p$tf, p$target_gene, "TF", "Target gene", "TF"))
  p1 <- points[, c("id", "px", "py")]; names(p1) <- c("from", "x", "y")
  p2 <- points[, c("id", "px", "py")]; names(p2) <- c("to", "xend", "yend")
  e <- e %>% dplyr::left_join(p1, by = "from") %>%
    dplyr::left_join(p2, by = "to") %>%
    dplyr::filter(is.finite(x), is.finite(y), is.finite(xend), is.finite(yend))
  poly <- dplyr::bind_rows(lapply(names(layer_num), function(layer) {
    z <- unname(layer_num[[layer]]) * 1.75
    x <- c(-3.8, 3.8, 3.8, -3.8)
    d <- c(-1.15, -1.15, 1.15, 1.15)
    data.frame(layer = layer, x = x + .8*d,
               y = z + .53*d + .065*x, corner = 1:4)
  }))
  # 仅标注各层连接度最高的节点，且注释必须是实际 scMLnet 结果。
  counts_n <- table(c(e$from, e$to))
  points$degree <- as.integer(counts_n[points$id])
  points$degree[is.na(points$degree)] <- 0L
  labels <- points %>% dplyr::group_by(layer) %>%
    dplyr::slice_max(degree, n = CFG$plot_label_per_layer, with_ties = FALSE) %>%
    dplyr::ungroup()
  graph <- ggplot() +
    geom_polygon(data = poly, aes(x = x, y = y, group = layer, fill = layer),
                 alpha = 0.51, color = NA) +
    scale_fill_manual(values = layer_colors) +
    geom_segment(data = e, aes(x = x, y = y, xend = xend, yend = yend, color = group),
                 alpha = 0.38, linewidth = 0.44) +
    scale_color_manual(values = edge_colors) +
    geom_point(data = points, aes(px, py, size = degree), color = "#506784", alpha = 0.92) +
    scale_size(range = c(0.9, 2.8), guide = "none") +
    geom_text(data = labels, aes(px, py + 0.13, label = gene),
              color = "#4B5261", size = 2.65, check_overlap = TRUE) +
    geom_text(data = data.frame(layer = names(layer_num),
                                y = unname(layer_num) * 1.75), aes(x = 5.12, y = y, label = layer),
              hjust = 0, size = 4, color = "#20232C") +
    coord_equal(xlim = c(-5.1, 6.7), ylim = c(-1.6, 7.3), expand = FALSE, clip = "off") +
    labs(title = title, subtitle = paste0("HCC | ", length(unique(p$sender)),
                                          " sender type(s) | ", nrow(p), " inferred complete LR–TF–target paths")) +
    theme_void(base_size = 11) +
    theme(plot.title = element_text(face = "bold", hjust = .5),
          plot.subtitle = element_text(hjust = .5),
          legend.position = "none", plot.margin = margin(15, 15, 15, 15))
  save_plot(graph, file, 14, 10)
  invisible(graph)
}

fig5e_plot(paths, "Inferred ligand–receptor–TF–target network in HCC",
           "Figure5E_HCC_scMLnet_AllPaths.pdf", CFG$plot_max_paths)
if (nrow(module_paths)) {
  fig5e_plot(module_paths, "HCC signaling network linked to hdWGCNA modules",
             "Figure5E_HCC_scMLnet_hdWGCNA.pdf", CFG$plot_max_paths)
}
if (!is.null(CFG$preferred_modules)) {
  focus <- paths %>% dplyr::filter(.data$module %in% CFG$preferred_modules)
  if (nrow(focus)) fig5e_plot(focus, "HCC: selected hdWGCNA modules",
                              "Figure5E_HCC_Selected_Modules.pdf", CFG$plot_max_paths)
}
# 所有发送细胞分别输出，避免将不同来源细胞的配体看作同一个 sender。
for (sender in unique(paths$sender)) {
  subset_paths <- paths %>% dplyr::filter(.data$sender == sender)
  fig5e_plot(subset_paths, paste(sender, "->", CFG$receiver),
             paste0("Figure5E_", sender_ids[[sender]], "_to_TumorEpi.pdf"),
             CFG$plot_max_paths)
}

#==================== 10. 保存结果与可复现信息 ===============================
writeLines(capture.output(sessionInfo()), file.path(CFG$out, "logs", "sessionInfo.txt"))
writeLines(capture.output(tools::md5sum(db)),
           file.path(CFG$out, "logs", "scMLnet_database_md5.txt"))
writeLines(capture.output(str(CFG)), file.path(CFG$out, "logs", "analysis_parameters.txt"))
message("\n分析完成。结果目录：", normalizePath(CFG$out))
message("四层路径：", nrow(paths), "；落入 hdWGCNA 模块：", nrow(module_paths))
message("注意：该网络是基于数据库与表达的推断，不等于实验验证的因果调控。")
# --------------------- 脚本结束：本文件从09部分直接运行 ---------------------




###############hdWGCNA xin end##################








#单细胞免疫细胞分析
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

# 统一预加载免疫参考集（Monaco精细免疫库，适配所有免疫亚型）
ref <- MonacoImmuneData()

# ======================
# 模块1：提取全部T/NK谱系细胞，精细分群+SingleR注释
# ======================
sub_TNK <- subset(combined, subset = cell_type_final %in% c(
  "CD4+T Cells",
  "NK Cells",
  "CD8+T Cells",
  "T Cells"
))
# 过滤低细胞数样本
keep_samples_TNK <- names(which(table(sub_TNK$orig.ident) >= 50))
sub_TNK <- sub_TNK[, sub_TNK$orig.ident %in% keep_samples_TNK]

# Harmony整合标准流程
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

# 配色与UMAP绘图
n_clusters_TNK <- length(unique(sub_TNK$seurat_clusters))
my_colors_TNK <- colorRampPalette(brewer.pal(12, "Paired"))(n_clusters_TNK)

p1 <- DimPlot(sub_TNK, reduction = "umap", group.by = "seurat_clusters", cols = my_colors_TNK, label = TRUE, repel = TRUE, label.size = 4.5) + ggtitle("T / NK Cell Subclusters") + NoLegend()
p2 <- DimPlot(sub_TNK, reduction = "umap", group.by = "dataset", label = F) + ggtitle("Dataset")
pdf("Cell_Subcluster_UMAP_T_NK.pdf", width=16, height=6)
print(p1 + p2)
dev.off()

# SingleR自动注释
assay_data_TNK <- GetAssayData(sub_TNK, layer = "data", assay = "RNA")
pred_TNK <- SingleR(test = assay_data_TNK, ref = ref, labels = ref$label.fine, clusters = sub_TNK$seurat_clusters)
sub_TNK$cell_type_immune <- pred_TNK$labels[match(sub_TNK$seurat_clusters, rownames(pred_TNK))]
table(sub_TNK$cell_type_immune)

DimPlot(sub_TNK, group.by = "cell_type_immune", label = TRUE, repel = TRUE, cols = my_colors_TNK) + ggtitle("T / NK Subtypes (SingleR Immune Annotation)")
ggsave("T_NK_SingleR_Annotation.pdf", width = 11, height = 7)

# T/NK经典Marker点图
markers_TNK <- c("CD3D", "CD3E","CD3G","CD4","IL7R","CD8A","CD8B","ZBTB16","KLRB1","NCAM1","KLRD1","NKG7","GNLY","TRDC","TRGC1","TRGC2")
DotPlot(sub_TNK, features = markers_TNK, group.by = "seurat_clusters") + scale_colour_gradient(low = "lightgray", high = "red") + RotatedAxis()
ggsave("T_NK_Marker_DotPlot.pdf", width = 14, height = 7)

# T细胞功能模块热图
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
# 模块2：提取全部B谱系细胞（B Cells + Plasma Cells），SingleR自动注释
# ======================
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

# B细胞标记小提琴图
markers_B <- c("MS4A1","IGHM","IGHD","BCL6","AICDA","CD27","BANK1","IGHG1","BLK","SDC1","XBP1")
VlnPlot(sub_B, features = markers_B, stack = T, flip = T, group.by = "seurat_clusters") + NoLegend()
ggsave("B_cells_Marker_Vln.pdf", width=12, height=6)

# SingleR注释B/浆细胞
assay_data_B <- GetAssayData(sub_B, layer = "data", assay = "RNA")
pred_B <- SingleR(test = assay_data_B, ref = ref, labels = ref$label.fine, clusters = sub_B$seurat_clusters)
sub_B$celltype_singleR <- pred_B$labels[match(sub_B$seurat_clusters, rownames(pred_B))]

DimPlot(sub_B, reduction = "umap", group.by = "celltype_singleR", label = T)
ggsave("B_cells_SingleR_Annotated_UMAP.pdf", width=9, height=6)
saveRDS(sub_B, file = "B_Plasma_sce.rds")

# ======================
# 模块3：提取全部髓系免疫细胞（巨噬/单核/中性粒/库普弗），SingleR自动注释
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

# 髓系标记点图
markers_M <- c("FCN1","S100A8","S100A9","IL1B","CCL4","CCL3","HLA-DPA1","HLA-DPB1","SELENOP","SPP1","MARCO","C1QC","CD1C","FCER1A","CD1A","BATF3","CLEC9A","TPSAB1","TPSB2")
DotPlot(sub_Myeloid, features = markers_M, group.by = "seurat_clusters") + RotatedAxis()
ggsave("Myeloid_Marker_DotPlot.pdf", width=16, height=8)

# SingleR髓系注释
assay_data_M <- GetAssayData(sub_Myeloid, layer = "data", assay = "RNA")
pred_M <- SingleR(test = assay_data_M, ref = ref, labels = ref$label.fine, clusters = sub_Myeloid$seurat_clusters)
sub_Myeloid$celltype_singleR <- pred_M$labels[match(sub_Myeloid$seurat_clusters, rownames(pred_M))]

DimPlot(sub_Myeloid, reduction = "umap", group.by = "celltype_singleR", label = T)
ggsave("Myeloid_SingleR_Annotated_UMAP.pdf", width=10, height=6)
saveRDS(sub_Myeloid, file = "Myeloid_Immune_sce.rds")

# ==============================================
# 全部免疫细胞（T/NK、B/浆、髓系）分析完成
# ==============================================





###细胞通讯分析#########
###细胞通讯分析#########
# 加载全部依赖包
library(Seurat)
library(CellChat)
library(tidyverse)
library(patchwork)
library(ComplexHeatmap)
library(NMF)
library(ggalluvial)
library(reticulate)

# ======================
# 1. 读取所有分群子对象与原始总对象
# ======================
combined <- readRDS("HCC_final_annotated.rds")
sub_TNK <- readRDS("HCC_Subset_Final_T_NK_Cells_Annotated.rds")
sub_B <- readRDS("B_Plasma_sce.rds")
sub_Myeloid <- readRDS("Myeloid_Immune_sce.rds")

meta_total <- combined@meta.data

# 分别读取正确列名
anno_TNK <- sub_TNK$SingleR_annot
anno_B <- sub_B$celltype_singleR
anno_Myeloid <- sub_Myeloid$celltype_singleR

# 提取细胞条形码
bc_TNK <- rownames(sub_TNK@meta.data)
bc_B <- rownames(sub_B@meta.data)
bc_Myeloid <- rownames(sub_Myeloid@meta.data)

# 初始化精细注释列
meta_total$fine_celltype <- as.character(meta_total$cell_type_final)

# 回填免疫精细分型
meta_total[bc_TNK, "fine_celltype"] <- anno_TNK
meta_total[bc_B, "fine_celltype"] <- anno_B
meta_total[bc_Myeloid, "fine_celltype"] <- anno_Myeloid

# ======================
# 临时列 major_celltype 做分类映射
# ======================
# 查看原始细胞类型分布
table(meta_total$fine_celltype)

# 批量匹配大类映射（原地赋值，无需提前创建major_celltype对象）
meta_total$major_celltype <- case_when(
  # 1. Hepatocyte：全部肝细胞相关亚型合并
  str_detect(meta_total$fine_celltype, "Hepatocytes|Malignant Hepatocytes|Metabolic Hepatocytes") ~ "Hepatocytes",
  
  # 11. Epithelial_cell：肿瘤上皮统一合并
  str_detect(meta_total$fine_celltype, "Tumor Epithelial Cells|Tumor") ~ "Tumor Epithelial_cells",
  
  # 2. Epithelial_cell：上皮、胆管、增殖未分化上皮统一合并
  str_detect(meta_total$fine_celltype, "Cholangiocytes|Cycling/Undifferentiated|Epithelial Cells") ~ "Epithelial_cells",
  
  # 3. Endothelial_cell：内皮细胞统一归类
  str_detect(meta_total$fine_celltype, "Endothelial|Endothelial Cells|Endothelial_cells") ~ "Endothelial_Cells",
  
  # 4. T_cell：合并所有CD4/CD8/γδT、记忆T、耗竭T全部T亚群
  str_detect(meta_total$fine_celltype, "T Cells|T_cells|CD4|CD8|gd T|Memory CD8|Non-Vd2 gd T|CD4+T Cells|CD8+T Cells") ~ "T_cells",
  
  # 5. NK_cell NK细胞
  str_detect(meta_total$fine_celltype, "NK_cell") ~ "NK_cells",
  
  # 6. B_cell：合并前体B、成熟B、记忆B、浆细胞、浆母细胞全部B谱系
  str_detect(meta_total$fine_celltype, "B Cells|Plasma|Plasmablast|Pre-B|Pro-B|Non-switched memory B|Exhausted B cells|B_cell|Switched memory B cells") ~ "B_Cells",
  
  # 7. Dendritic_cell：浆细胞样DC、髓系DC全部树突细胞合并
  str_detect(meta_total$fine_celltype, "dendritic cells|DC|Plasmacytoid dendritic|Myeloid dendritic|Myeloid dendritic cells") ~ "Dendritic_Cells",
  
  # 8. Macrophage 巨噬细胞
  str_detect(meta_total$fine_celltype, "Macrophage|Macrophage(TAM)|TAM M2|Macrophages (TAM)") ~ "Macrophages",
  
  # 9. Monocyte：经典/中间单核全部单核亚型合并
  str_detect(meta_total$fine_celltype, "Monocyte|Classical monocytes|Intermediate monocytes") ~ "Monocytes",
  
  # 10. Tissue_stem_cell 组织干细胞
  str_detect(meta_total$fine_celltype, "Tissue_stem_cells") ~ "Tissue_stem_cells",
  
  
  # 12. iPs_cell
  str_detect(meta_total$fine_celltype, "iPS_cells") ~ "iPs_cell",
  # 13. HSCs
  str_detect(meta_total$fine_celltype, "HSCs") ~ "HSCs",
  
  # 其余造血前体、红细胞、血小板、基质成纤维等无法归类11大类，保留原名
  TRUE ~ meta_total$fine_celltype
)

# 写回元数据
combined@meta.data <- meta_total

# 全部细胞保留，不删除；临时列结果赋值给最终分型列fine_celltype
combined$fine_celltype <- combined$major_celltype
# 删除临时列，整洁元数据
combined$major_celltype <- NULL

# 因子整理、设定分组（删除后半段重复冗余赋值代码）
all_cell_labels <- unique(combined$fine_celltype)
combined$fine_celltype <- factor(combined$fine_celltype, levels = all_cell_labels)
combined$fine_celltype <- droplevels(combined$fine_celltype)
Idents(combined) <- "fine_celltype"

# ======================
# 4. CellChat初始化核心修复段：只删NA，完整保留所有免疫/肿瘤/基质细胞
# ======================
# Seurat5标准化表达矩阵提取
data.input <- GetAssayData(combined, assay = "RNA", layer = "data")
# 严格对齐细胞barcode顺序
barcode_order <- colnames(data.input)
meta_cc <- combined@meta.data[barcode_order, c("orig.ident", "fine_celltype")]

# 仅过滤完全无注释NA细胞，其余全部保留
valid_cell_mask <- !is.na(meta_cc$fine_celltype)
data_filter <- data.input[, valid_cell_mask]
meta_filter <- meta_cc[valid_cell_mask, ]

# 构建匹配因子向量
group_vec <- as.character(meta_filter$fine_celltype)
unique_true_labels <- unique(group_vec)
group_fac <- factor(group_vec, levels = unique_true_labels)

# 创建CellChat对象
cellchat <- createCellChat(object = data_filter, meta = meta_filter, group.by = "fine_celltype")
# 强制兜底重写idents，杜绝levels与unique数量不一致
cellchat@idents <- group_fac

# 打印校验数值
cat("因子层级总数：", length(levels(cellchat@idents)), "\n")
cat("实际细胞亚型总数：", length(unique(cellchat@idents)), "\n")
cat("数量是否完全匹配：", length(levels(cellchat@idents)) == length(unique(cellchat@idents)), "\n")
groupSize <- as.numeric(table(cellchat@idents))

# ======================
# 5. CellChat配体受体数据库与标准运算流程
# ======================
# 人类分泌型信号数据库
CellChatDB <- CellChatDB.human
CellChatDB.use <- subsetDB(CellChatDB, search = "Secreted Signaling")
cellchat@DB <- CellChatDB.use

# 标准五步运算
cellchat <- subsetData(cellchat)
cellchat <- identifyOverExpressedGenes(cellchat)
cellchat <- identifyOverExpressedInteractions(cellchat)

# 互作概率计算
cellchat <- computeCommunProb(cellchat, type = "triMean")
# 过滤极小细胞群（低于10个细胞不参与计算）
cellchat <- filterCommunication(cellchat, min.cells = 10)
cellchat <- computeCommunProbPathway(cellchat)
cellchat <- aggregateNet(cellchat)

# ======================
# 统一输出根目录
# ======================
out_root <- "Total cell chat"
# 创建主文件夹，不存在则新建
if (!dir.exists(out_root)) {
  dir.create(out_root, recursive = TRUE)
}
# 批量通路图子文件夹（嵌套在主目录内）
sub_dir <- file.path(out_root, "Pathway_LR_Contribution_Plots")
if (!dir.exists(sub_dir)) {
  dir.create(sub_dir, recursive = TRUE)
}

# ======================
# 6. 全局互作环形图【绘图层过滤孤立无连线细胞，核心修改段】
# ======================
# 提取全局互作矩阵
total_net_count <- cellchat@net$count
total_net_weight <- cellchat@net$weight
# 计算每个细胞总发送+接收互作
row_sum <- rowSums(total_net_count)
col_sum <- colSums(total_net_count)
cell_total <- row_sum + col_sum
# 筛选存在互作的细胞名称
keep_cells <- names(cell_total)[cell_total > 0]

# 截取仅含互作细胞的子矩阵（绘图专用，不改动cellchat对象）
plot_count_mat <- total_net_count[keep_cells, keep_cells, drop = FALSE]
plot_weight_mat <- total_net_weight[keep_cells, keep_cells, drop = FALSE]
# 匹配对应细胞数量节点大小
gs_all <- groupSize
names(gs_all) <- levels(cellchat@idents)
plot_gs <- gs_all[keep_cells]

# 输出干净环形图，无孤立细胞
pdf(file.path(out_root, "01_Global_Net_Count_Strength.pdf"), width = 16, height = 8)
par(mfrow = c(1,2), xpd = TRUE)
netVisual_circle(plot_count_mat, vertex.weight = plot_gs, weight.scale = T, label.edge = F, vertex.label.cex = 1.05, title.name = "Total Number of L-R Interactions")
netVisual_circle(plot_weight_mat, vertex.weight = plot_gs, weight.scale = T, label.edge = F, vertex.label.cex = 1.05, title.name = "Total Interaction Strength")
dev.off()

# 单细胞群作为发送源独立网络（原图完整矩阵，不做过滤）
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
# 7. CXCL通路全套稳定绘图（全部使用原始完整cellchat，不过滤）
# ======================
path_cxcl <- "CXCL"
# 环形通路网络
pdf(file.path(out_root, "03_CXCL_Pathway_Circle.pdf"), width = 11, height = 9)
netVisual_aggregate(cellchat, signaling = path_cxcl, layout = "circle")
dev.off()
# 全局和弦互作图
pdf(file.path(out_root, "03_CXCL_Pathway_Chord_All.pdf"), width = 14, height = 10)
netVisual_aggregate(cellchat, signaling = path_cxcl, layout = "chord")
dev.off()
# 通路强度热图
pdf(file.path(out_root, "03_CXCL_Pathway_Heatmap.pdf"), width = 12, height = 9)
netVisual_heatmap(cellchat, signaling = path_cxcl, color.heatmap = "Reds")
dev.off()
# 提取通路内所有配体受体对
lr_cxcl <- extractEnrichedLR(cellchat, signaling = path_cxcl, geneLR.return = F)
lr_top1 <- lr_cxcl[1,]
pdf(file.path(out_root, "03_CXCL_TopLR_Single_Circle.pdf"), width = 11, height = 9)
netVisual_individual(cellchat, signaling = path_cxcl, pairLR.use = lr_top1, layout = "circle")
dev.off()

# ======================
# 新增：单个配体-受体对 Hierarchy 层级网络图（匹配示例左右Source-Target结构）
# ======================
pathways.show <- "CXCL"
# 提取CXCL通路全部显著配体受体互作对
pairLR.CXCL <- extractEnrichedLR(cellchat, signaling = pathways.show, geneLR.return = FALSE)
# 选取排名第一的L-R对做可视化（可修改下标[2]/[3]切换其他配对）
LR.show <- pairLR.CXCL[1, ]

# 设置右侧接收细胞前4个作为目标顶点，构建分层网络图
vertex.receiver = seq(1, 4)
# 导出PDF图
pdf(file.path(out_root, "03_CXCL_Top1_LR_Hierarchy_Plot.pdf"), width = 14, height = 9)
netVisual_individual(
  cellchat,
  signaling = pathways.show,
  pairLR.use = LR.show,
  vertex.receiver = vertex.receiver,
  layout = "hierarchy" # 关键：分层布局，对应你截图左右三栏结构
)
dev.off()

# 可选：同时输出该L-R对注释信息，控制台查看具体基因名
cat("可视化的配体-受体对：\n")
print(LR.show)



## 7.2 VEGF血管生成通路（肝癌核心基质-肿瘤通路）
path_vegf <- "VEGF"
pdf(file.path(out_root, "04_VEGF_Pathway_Circle.pdf"), width = 11, height = 9)
netVisual_aggregate(cellchat, signaling = path_vegf, layout = "circle")
dev.off()
pdf(file.path(out_root, "04_VEGF_Pathway_Chord_All.pdf"), width = 14, height = 10)
netVisual_aggregate(cellchat, signaling = path_vegf, layout = "chord")
dev.off()

# ======================
# 8. 配体-受体对气泡图 & 细分基因和弦图
# ======================
total_cell <- length(levels(cellchat@idents))
all_target <- 1:total_cell

# CXCL气泡图（全部细胞）
pdf(file.path(out_root, "05_CXCL_Bubble_AllTargets.pdf"), width = 15, height = 10)
netVisual_bubble(cellchat, targets.use = all_target, signaling = "CXCL", remove.isolate = F)
dev.off()
# CXCL基因级和弦图（不限发送细胞）
pdf(file.path(out_root, "05_CXCL_Gene_Chord_All.pdf"), width = 15, height = 11)
netVisual_chord_gene(cellchat, targets.use = all_target, signaling = "CXCL", lab.cex = 0.4, legend.pos.y = 32)
dev.off()


# ======================
# 9. 全局信号角色分析（发送者/接收者/中介/驱动细胞）
# ======================
cellchat <- netAnalysis_computeCentrality(cellchat, slot.name = "netP")

# 9.1 通路角色网络图（CXCL示例）
pdf(file.path(out_root, "06_CXCL_SignalingRole_Net.pdf"), width = 12, height = 5)
netAnalysis_signalingRole_network(cellchat, signaling = "CXCL", width = 9, height = 3, font.size = 11)
dev.off()

# 9.2 发送-接收信号散点图（全局 + CXCL/CCL通路）
gg_global_scatter <- netAnalysis_signalingRole_scatter(cellchat)
gg_cxcl_scatter <- netAnalysis_signalingRole_scatter(cellchat, signaling = c("CXCL","CCL"))
ggsave(file.path(out_root, "06_Global_Send_Receive_Scatter.pdf"), gg_global_scatter, width = 8, height = 7, dpi = 300)
ggsave(file.path(out_root, "06_CXCL_CCL_Send_Receive_Scatter.pdf"), gg_cxcl_scatter, width = 8, height = 7, dpi = 300)

# 9.3 出入信号强度热图
ht_out <- netAnalysis_signalingRole_heatmap(cellchat, pattern = "outgoing", width = 14, height = 10)
ht_in <- netAnalysis_signalingRole_heatmap(cellchat, pattern = "incoming", width = 14, height = 10)

# 保存传出热图
pdf(file.path(out_root, "06_Outgoing_Signal_Heatmap.pdf"), width = 14, height = 10)
ComplexHeatmap::draw(ht_out)
dev.off()
# 保存传入热图
pdf(file.path(out_root, "06_Incoming_Signal_Heatmap.pdf"), width = 14, height = 10)
ComplexHeatmap::draw(ht_in)
dev.off()

# ======================
# 10. 通路贡献度、全局通路对比分析
# ======================

# 若未安装 umap-learn，仅首次运行执行
if (!reticulate::py_module_available("umap")) {
  reticulate::py_install(packages = 'umap-learn')
}

# 单通路L-R对贡献柱状图（批量遍历所有富集通路）
all_pathways <- cellchat@netP$pathways
for(p in all_pathways){
  gg_contrib <- netAnalysis_contribution(cellchat, signaling = p)
  ggsave(file.path(sub_dir, paste0(p,"_LR_Contribution.pdf")), 
         gg_contrib, width = 7, height = 5, dpi = 300)
}

# 10.2 手动计算全局通路总通讯流量并绘图
pathway_names <- cellchat@netP$pathways
calc_flow <- function(pname){
  if(!pname %in% names(cellchat@netP$prob)){
    return(0)
  }
  sum(cellchat@netP$prob[[pname]])
}
path_total_strength <- sapply(pathway_names, calc_flow)
# 构建绘图数据框
flow_data <- data.frame(
  pathway = pathway_names,
  total_flow = path_total_strength
)
flow_data <- flow_data[order(flow_data$total_flow, decreasing = TRUE), ]

# 绘制柱状图
gg_path_flow <- ggplot(flow_data, aes(x = reorder(pathway, -total_flow), y = total_flow)) +
  geom_col(fill = "#2E86AB") +
  labs(x = "Signaling Pathway", y = "Total Interaction Strength") +
  theme_bw() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))
ggsave(file.path(out_root, "07_Global_Pathway_Total_Flow.pdf"), gg_path_flow, width = 13, height = 8, dpi = 300)

# ======================
# 后续细分信号角色、通信模式聚类（全部使用原始完整cellchat）
# ======================
# 指定分析通路
pathways.show <- c("CXCL")

# ========== 1. 计算网络中心性 ==========
cellchat <- netAnalysis_computeCentrality(cellchat, slot.name = "netP") 

# ========== 2. 信号角色网络图（CXCL通路） ==========
pdf(file.path(out_root, "08_SignalingRole_Network_CXCL.pdf"), width = 12, height = 4)
netAnalysis_signalingRole_network(cellchat, signaling = pathways.show, width = 8, height = 2.5, font.size = 10)
dev.off()

# ========== 3. 信号角色散点图 ==========
gg1 <- netAnalysis_signalingRole_scatter(cellchat)
gg2 <- netAnalysis_signalingRole_scatter(cellchat, signaling = c("CXCL", "CCL"))
pdf(file.path(out_root, "09_SignalingRole_Scatter.pdf"), width = 14, height = 7)
print(gg1 + gg2)
dev.off()

# ========== 4. 发送/接收信号热图 ==========
ht1 <- netAnalysis_signalingRole_heatmap(cellchat, pattern = "outgoing")
ht2 <- netAnalysis_signalingRole_heatmap(cellchat, pattern = "incoming")
pdf(file.path(out_root, "10_SignalingRole_Heatmap.pdf"), width = 16, height = 10)
print(ht1 + ht2)
dev.off()

# ========== 5. 通信模式聚类：传出模式 ==========
pdf(file.path(out_root, "11_SelectK_Outgoing.pdf"), width = 10, height = 6)
selectK(cellchat, pattern = "outgoing")
dev.off()
nPatterns = 3
cellchat <- identifyCommunicationPatterns(cellchat, pattern = "outgoing", k = nPatterns)
# 河流图
pdf(file.path(out_root, "12_RiverPlot_outgoing.pdf"), width = 14, height = 8)
netAnalysis_river(cellchat, pattern = "outgoing")
dev.off()

# 点图
pdf(file.path(out_root, "12_DotPlot_Outgoing.pdf"), width = 14, height = 8)
netAnalysis_dot(cellchat, pattern = "outgoing")
dev.off()

# ========== 6. 通信模式聚类：传入模式 ==========
pdf(file.path(out_root, "13_SelectK_Incoming.pdf"), width = 10, height = 6)
selectK(cellchat, pattern = "incoming")
dev.off()
nPatterns = 5
cellchat <- identifyCommunicationPatterns(cellchat, pattern = "incoming", k = nPatterns)
# 河流图
pdf(file.path(out_root, "14_RiverPlot_Incoming.pdf"), width = 14, height = 8)
netAnalysis_river(cellchat, pattern = "incoming")
dev.off()
# 点图
pdf(file.path(out_root, "14_DotPlot_Incoming.pdf"), width = 14, height = 8)
netAnalysis_dot(cellchat, pattern = "incoming")
dev.off()

# 保存最终完整CellChat对象（包含全部细胞，未做任何子集删减）
saveRDS(cellchat, file.path(out_root, "HCC_Full_Immune_Tumor_CellChat_Final.rds"))
message("所有细胞通信网络系统分析完成，全部文件已输出至【Total cell chat】文件夹！")
# ======================
# 【新增：四条核心通路批量绘图，复刻图中A-P四面板全套图】
# ======================
# 定义你要分析的四条目标通路
path_list <- c("MIF", "FN1", "APP", "PTN")
# 匹配四行PDF总画布，一页容纳全部16张子图
pdf(file.path(out_root, "08_Four_Core_Pathway_Full_Panel.pdf"), width = 22, height = 24)
par(mfrow = c(8, 4), mar = c(3,3,3,2)) # 8行4列排版，适配4通路×4子图

# 循环遍历每条通路批量绘图
for (curr_path in path_list) {
  message("===== 正在绘制通路：", curr_path, " =====")
  
  # ----------------------
  # 子图1：通路全局互作概率热图（对应A/E/I/M）
  # ----------------------
  netVisual_heatmap(cellchat, signaling = curr_path, color.heatmap = "Reds", title.name = paste0(curr_path, " pathway interaction heatmap"))
  
  # ----------------------
  # 子图2：通路层级Hierarchy网络图（对应B/F/J/N）
  # ----------------------
  netVisual_aggregate(cellchat, signaling = curr_path, layout = "hierarchy", title.name = paste0(curr_path, " pathway hierarchy network"))
  
  # ----------------------
  # 子图3：通路内部各L-R配对互作热图（对应C/G/K/O）
  # ----------------------
  netVisual_heatmap(cellchat, signaling = curr_path, mode = "L-R", color.heatmap = "Greens", title.name = paste0(curr_path, " L-R pair heatmap"))
  
  # ----------------------
  # 子图4：通路配体受体贡献度柱状图（对应D/H/L/P）
  # ----------------------
  gg_contrib <- netAnalysis_contribution(cellchat, signaling = curr_path)
  print(gg_contrib + ggtitle(paste0(curr_path, " L-R contribution")))
}
dev.off()

# 单独批量导出每条通路独立PDF（方便排版投稿）
for (curr_path in path_list) {
  pdf_name <- paste0("08_Pathway_", curr_path, "_Four_Subplot_Panel.pdf")
  pdf(file.path(out_root, pdf_name), width = 18, height = 10)
  par(mfrow = c(2,2), mar = c(3,3,3,2))
  
  # 1 通路总互作热图
  netVisual_heatmap(cellchat, signaling = curr_path, color.heatmap = "Reds", title.name = paste0(curr_path, " total interaction heatmap"))
  # 2 层级网络图
  netVisual_aggregate(cellchat, signaling = curr_path, layout = "hierarchy", title.name = paste0(curr_path, " hierarchy network"))
  # 3 L-R对细分热图
  netVisual_heatmap(cellchat, signaling = curr_path, mode = "L-R", color.heatmap = "Greens", title.name = paste0(curr_path, " L-R pair heatmap"))
  # 4 贡献度柱状图
  gg_contrib <- netAnalysis_contribution(cellchat, signaling = curr_path)
  print(gg_contrib)
  
  dev.off()
}
message("✅ 四条核心通路全套四面板图绘制完成，已保存至结果文件夹")




####################################xinCellchat##################################1
rm(list=ls())
options(stringsAsFactors=FALSE)
suppressPackageStartupMessages({
  library(Seurat);library(CellChat);library(tidyverse);library(patchwork)
  library(ComplexHeatmap);library(NMF);library(ggalluvial);library(reticulate);library(grid)
})

combined<-readRDS("HCC_final_annotated.rds")
sub_TNK<-readRDS("HCC_Subset_Final_T_NK_Cells_Annotated.rds")
sub_B<-readRDS("B_Plasma_sce.rds")
sub_Myeloid<-readRDS("Myeloid_Immune_sce.rds")
DefaultAssay(combined)<-"RNA"
meta_total<-combined@meta.data

anno_TNK<-as.character(sub_TNK$SingleR_annot)
anno_B<-as.character(sub_B$celltype_singleR)
anno_Myeloid<-as.character(sub_Myeloid$celltype_singleR)
bc_TNK<-rownames(sub_TNK@meta.data)
bc_B<-rownames(sub_B@meta.data)
bc_Myeloid<-rownames(sub_Myeloid@meta.data)

meta_total$fine_celltype<-as.character(meta_total$cell_type_final)
x<-intersect(bc_TNK,rownames(meta_total));meta_total[x,"fine_celltype"]<-anno_TNK[match(x,bc_TNK)]
x<-intersect(bc_B,rownames(meta_total));meta_total[x,"fine_celltype"]<-anno_B[match(x,bc_B)]
x<-intersect(bc_Myeloid,rownames(meta_total));meta_total[x,"fine_celltype"]<-anno_Myeloid[match(x,bc_Myeloid)]

meta_total$major_celltype<-dplyr::case_when(
  str_detect(meta_total$fine_celltype,"Hepatocytes|Malignant Hepatocytes|Metabolic Hepatocytes")~"Hepatocytes",
  str_detect(meta_total$fine_celltype,"Tumor Epithelial Cells|Tumor")~"Tumor Epithelial_cells",
  str_detect(meta_total$fine_celltype,"Cholangiocytes|Cycling/Undifferentiated|Epithelial Cells")~"Epithelial_cells",
  str_detect(meta_total$fine_celltype,"Endothelial|Endothelial Cells|Endothelial_cells")~"Endothelial_Cells",
  str_detect(meta_total$fine_celltype,"T Cells|T_cells|CD4|CD8|gd T|Memory CD8|Non-Vd2 gd T|CD4\\+T Cells|CD8\\+T Cells")~"T_cells",
  str_detect(meta_total$fine_celltype,"NK_cell|NK Cells|NK_cells")~"NK_cells",
  str_detect(meta_total$fine_celltype,"B Cells|Plasma|Plasmablast|Pre-B|Pro-B|Non-switched memory B|Exhausted B cells|B_cell|Switched memory B cells")~"B_Cells",
  str_detect(meta_total$fine_celltype,"dendritic cells|DC|Plasmacytoid dendritic|Myeloid dendritic")~"Dendritic_Cells",
  str_detect(meta_total$fine_celltype,"Macrophage|Macrophage\\(TAM\\)|TAM M2|Macrophages \\(TAM\\)")~"Macrophages",
  str_detect(meta_total$fine_celltype,"Monocyte|Classical monocytes|Intermediate monocytes")~"Monocytes",
  str_detect(meta_total$fine_celltype,"Tissue_stem_cells")~"Tissue_stem_cells",
  str_detect(meta_total$fine_celltype,"iPS_cells|iPs_cell")~"iPs_cell",
  str_detect(meta_total$fine_celltype,"HSCs")~"HSCs",
  TRUE~meta_total$fine_celltype
)

combined@meta.data<-meta_total
combined$fine_celltype<-trimws(as.character(combined$major_celltype))
combined$major_celltype<-NULL

exclude<-c("ips_cell","ips_cells","bm","gmp","platelet","platelets","plateletes","mep")
remove_flag<-is.na(combined$fine_celltype)|combined$fine_celltype==""|tolower(combined$fine_celltype)%in%exclude
combined<-subset(combined,cells=colnames(combined)[!remove_flag])
combined$fine_celltype<-droplevels(factor(as.character(combined$fine_celltype)))
Idents(combined)<-"fine_celltype"

cat("最终细胞类型：\n")
print(sort(table(combined$fine_celltype),decreasing=TRUE))
if(length(intersect(exclude,tolower(levels(combined$fine_celltype))))>0) stop("仍存在需删除的细胞类型")

data.input<-GetAssayData(combined,assay="RNA",layer="data")
meta_cc<-combined@meta.data[colnames(data.input),c("orig.ident","fine_celltype"),drop=FALSE]
valid<-!is.na(meta_cc$fine_celltype)&meta_cc$fine_celltype!=""
data.input<-data.input[,valid,drop=FALSE]
meta_cc<-meta_cc[valid,,drop=FALSE]
meta_cc$fine_celltype<-droplevels(factor(meta_cc$fine_celltype))

cellchat<-createCellChat(object=data.input,meta=meta_cc,group.by="fine_celltype")
cellchat@DB<-subsetDB(CellChatDB.human,search="Secreted Signaling")
cellchat<-subsetData(cellchat)
cellchat<-identifyOverExpressedGenes(cellchat)
cellchat<-identifyOverExpressedInteractions(cellchat)
cellchat<-computeCommunProb(cellchat,type="triMean")
cellchat<-filterCommunication(cellchat,min.cells=10)
cellchat<-computeCommunProbPathway(cellchat)
cellchat<-aggregateNet(cellchat)
cellchat<-netAnalysis_computeCentrality(cellchat,slot.name="netP")

groupSize<-as.numeric(table(cellchat@idents))
names(groupSize)<-names(table(cellchat@idents))
out_root<-"Total cell chat1007"
sub_dir<-file.path(out_root,"Pathway_LR_Contribution_Plots")
dir.create(sub_dir,recursive=TRUE,showWarnings=FALSE)

total_net_count<-cellchat@net$count
total_net_weight<-cellchat@net$weight
cell_total<-rowSums(total_net_count)+colSums(total_net_count)
keep_cells<-names(cell_total)[cell_total>0]
plot_count_mat<-total_net_count[keep_cells,keep_cells,drop=FALSE]
plot_weight_mat<-total_net_weight[keep_cells,keep_cells,drop=FALSE]
plot_gs<-groupSize[keep_cells]

pdf(file.path(out_root,"01_Global_Net_Count_Strength.pdf"),width=16,height=8)
par(mfrow=c(1,2),xpd=TRUE)
netVisual_circle(plot_count_mat,vertex.weight=plot_gs,weight.scale=TRUE,label.edge=FALSE,vertex.label.cex=0.9,title.name="Total number of L-R interactions")
netVisual_circle(plot_weight_mat,vertex.weight=plot_gs,weight.scale=TRUE,label.edge=FALSE,vertex.label.cex=0.9,title.name="Total interaction strength")
dev.off()

mat_weight<-cellchat@net$weight
n<-nrow(mat_weight);nc<-ceiling(sqrt(n));nr<-ceiling(n/nc)
pdf(file.path(out_root,"02_SingleGroup_Sender_Circle.pdf"),width=4*nc,height=4*nr)
par(mfrow=c(nr,nc),xpd=TRUE)
for(i in seq_len(n)){
  mat_tmp<-matrix(0,nrow=n,ncol=n,dimnames=dimnames(mat_weight))
  mat_tmp[i,]<-mat_weight[i,]
  netVisual_circle(mat_tmp,vertex.weight=groupSize[rownames(mat_weight)],weight.scale=TRUE,edge.weight.max=max(mat_weight,na.rm=TRUE),label.edge=FALSE,vertex.label.cex=0.7,title.name=rownames(mat_weight)[i])
}
dev.off()

if("CXCL"%in%cellchat@netP$pathways){
  pdf(file.path(out_root,"03_CXCL_Pathway_Circle.pdf"),width=11,height=9)
  netVisual_aggregate(cellchat,signaling="CXCL",layout="circle")
  dev.off()
  
  pdf(file.path(out_root,"03_CXCL_Pathway_Chord_All.pdf"),width=14,height=10)
  netVisual_aggregate(cellchat,signaling="CXCL",layout="chord")
  dev.off()
  
  pdf(file.path(out_root,"03_CXCL_Pathway_Heatmap.pdf"),width=12,height=9)
  ComplexHeatmap::draw(netVisual_heatmap(cellchat,signaling="CXCL",color.heatmap="Reds"))
  dev.off()
  
  lr_cxcl<-extractEnrichedLR(cellchat,signaling="CXCL",geneLR.return=FALSE)
  if(nrow(lr_cxcl)>0){
    lr_top1<-lr_cxcl[1,,drop=FALSE]
    pdf(file.path(out_root,"03_CXCL_TopLR_Single_Circle.pdf"),width=11,height=9)
    netVisual_individual(cellchat,signaling="CXCL",pairLR.use=lr_top1,layout="circle")
    dev.off()
    
    pdf(file.path(out_root,"03_CXCL_Top1_LR_Hierarchy_Plot.pdf"),width=14,height=9)
    netVisual_individual(cellchat,signaling="CXCL",pairLR.use=lr_top1,vertex.receiver=seq_len(min(4,length(levels(cellchat@idents)))),layout="hierarchy")
    dev.off()
  }
}

if("VEGF"%in%cellchat@netP$pathways){
  pdf(file.path(out_root,"04_VEGF_Pathway_Circle.pdf"),width=11,height=9)
  netVisual_aggregate(cellchat,signaling="VEGF",layout="circle")
  dev.off()
  
  pdf(file.path(out_root,"04_VEGF_Pathway_Chord_All.pdf"),width=14,height=10)
  netVisual_aggregate(cellchat,signaling="VEGF",layout="chord")
  dev.off()
}

all_target<-seq_along(levels(cellchat@idents))
if("CXCL"%in%cellchat@netP$pathways){
  pdf(file.path(out_root,"05_CXCL_Bubble_AllTargets.pdf"),width=15,height=10)
  print(netVisual_bubble(cellchat,targets.use=all_target,signaling="CXCL",remove.isolate=TRUE))
  dev.off()
  
  pdf(file.path(out_root,"05_CXCL_Gene_Chord_All.pdf"),width=15,height=11)
  netVisual_chord_gene(cellchat,targets.use=all_target,signaling="CXCL",lab.cex=0.5,legend.pos.y=32)
  dev.off()
}

gg1<-netAnalysis_signalingRole_scatter(cellchat)
ggsave(file.path(out_root,"06_Global_Send_Receive_Scatter.pdf"),gg1,width=8,height=7)

show_paths<-intersect(c("CXCL","CCL"),cellchat@netP$pathways)
if(length(show_paths)>0){
  gg2<-netAnalysis_signalingRole_scatter(cellchat,signaling=show_paths)
  ggsave(file.path(out_root,"06_CXCL_CCL_Send_Receive_Scatter.pdf"),gg2,width=8,height=7)
}

ht_out<-netAnalysis_signalingRole_heatmap(cellchat,pattern="outgoing")
ht_in<-netAnalysis_signalingRole_heatmap(cellchat,pattern="incoming")
pdf(file.path(out_root,"06_Outgoing_Incoming_Signal_Heatmap.pdf"),width=18,height=10)
ComplexHeatmap::draw(ht_out+ht_in,heatmap_legend_side="right")
dev.off()

for(p in cellchat@netP$pathways){
  try({
    gg<-netAnalysis_contribution(cellchat,signaling=p)
    ggsave(file.path(sub_dir,paste0(p,"_LR_Contribution.pdf")),gg,width=7,height=5)
  },silent=TRUE)
}

prob_array<-cellchat@netP$prob
pathway_names<-dimnames(prob_array)[[3]]
if(is.null(pathway_names)) pathway_names<-cellchat@netP$pathways
path_total_strength<-apply(prob_array,3,sum,na.rm=TRUE)
flow_data<-data.frame(pathway=pathway_names,total_flow=as.numeric(path_total_strength))%>%arrange(desc(total_flow))
write.csv(flow_data,file.path(out_root,"07_Global_Pathway_Total_Flow.csv"),row.names=FALSE)

gg_flow<-ggplot(flow_data,aes(x=reorder(pathway,total_flow),y=total_flow))+
  geom_col(fill="#4C78A8",width=0.72)+coord_flip()+
  labs(x=NULL,y="Total interaction strength")+theme_classic(base_size=10)+
  theme(axis.text.y=element_text(size=7),axis.ticks.y=element_blank())
ggsave(file.path(out_root,"07_Global_Pathway_Total_Flow.pdf"),gg_flow,width=8,height=max(7,nrow(flow_data)*0.18))

pdf(file.path(out_root,"11_SelectK_Outgoing.pdf"),width=10,height=6)
selectK(cellchat,pattern="outgoing")
dev.off()
cellchat<-identifyCommunicationPatterns(cellchat,pattern="outgoing",k=3)

pdf(file.path(out_root,"12_RiverPlot_Outgoing.pdf"),width=14,height=8)
netAnalysis_river(cellchat,pattern="outgoing")
dev.off()

pdf(file.path(out_root,"12_DotPlot_Outgoing.pdf"),width=14,height=8)
netAnalysis_dot(cellchat,pattern="outgoing")
dev.off()

pdf(file.path(out_root,"13_SelectK_Incoming.pdf"),width=10,height=6)
selectK(cellchat,pattern="incoming")
dev.off()
cellchat<-identifyCommunicationPatterns(cellchat,pattern="incoming",k=5)

pdf(file.path(out_root,"14_RiverPlot_Incoming.pdf"),width=14,height=8)
netAnalysis_river(cellchat,pattern="incoming")
dev.off()

pdf(file.path(out_root,"14_DotPlot_Incoming.pdf"),width=14,height=8)
netAnalysis_dot(cellchat,pattern="incoming")
dev.off()

core_paths<-intersect(c("MIF","FN1","APP","PTN"),cellchat@netP$pathways)
for(p in core_paths){
  pdf(file.path(out_root,paste0("08_",p,"_Interaction_Heatmap.pdf")),width=10,height=8)
  ComplexHeatmap::draw(netVisual_heatmap(cellchat,signaling=p,color.heatmap="Reds"))
  dev.off()
  
  pdf(file.path(out_root,paste0("08_",p,"_Hierarchy.pdf")),width=12,height=8)
  netVisual_aggregate(cellchat,signaling=p,layout="hierarchy",vertex.receiver=seq_len(min(4,length(levels(cellchat@idents)))))
  dev.off()
  
  pdf(file.path(out_root,paste0("08_",p,"_Circle.pdf")),width=10,height=8)
  netVisual_aggregate(cellchat,signaling=p,layout="circle")
  dev.off()
  
  gg<-netAnalysis_contribution(cellchat,signaling=p)
  ggsave(file.path(out_root,paste0("08_",p,"_LR_Contribution.pdf")),gg,width=7,height=5)
}

saveRDS(cellchat,file.path(out_root,"HCC_CellChat_Filtered_Final.rds"))

cat("\n分析完成\n")
cat("最终细胞类型：\n")
print(levels(cellchat@idents))
cat("禁止类型残留：\n")
print(intersect(exclude,tolower(levels(cellchat@idents))))

# ====================== CellChat × 16 HCC pathways ======================
# ====================== CellChat × HCC16整合：真实Incoming版 ======================
integration_dir<-file.path(out_root,"CellChat_HCC16_Integration")
dir.create(integration_dir,recursive=TRUE,showWarnings=FALSE)

# 1. 提取CellChat真实通讯
comm_df<-subsetCommunication(cellchat)
write.csv(comm_df,file.path(integration_dir,"00_All_CellChat_LR_Communication.csv"),row.names=FALSE)

pathway_col<-intersect(c("pathway_name","pathway","signaling"),colnames(comm_df))
if(length(pathway_col)==0)stop("CellChat通讯表中不存在pathway_name/pathway/signaling列。")
pathway_col<-pathway_col[1]
comm_df$CellChatPathway<-as.character(comm_df[[pathway_col]])

# 2. 自动识别Tumor epithelial receiver
tumor_candidates<-unique(as.character(comm_df$target)[
  grepl("Tumor.*Epithelial|Tumor_Epithelial|Tumor Epithelial",as.character(comm_df$target),ignore.case=TRUE)
])

if(length(tumor_candidates)==0)stop("未找到Tumor epithelial receiver。")

target_cell<-tumor_candidates[1]
cat("使用Tumor epithelial receiver：",target_cell,"\n")

tumor_incoming<-comm_df%>%
  dplyr::filter(target==target_cell)

cat("Tumor epithelial incoming pathways：\n")
print(
  tumor_incoming%>%
    dplyr::count(CellChatPathway,sort=TRUE)
)

write.csv(
  tumor_incoming,
  file.path(integration_dir,"01_TumorEpithelial_All_Incoming_LR.csv"),
  row.names=FALSE
)

# 3. 根据真实incoming signals建立HCC16映射
signal_map<-data.frame(
  CellChatPathway=c(
    "MK","MK","MK",
    "VISFATIN","VISFATIN",
    "ANGPTL","ANGPTL","ANGPTL",
    "PTN","PTN","PTN"
  ),
  HCCPathway=c(
    "HALLMARK_PI3K_AKT_MTOR_SIGNALING",
    "HALLMARK_MTORC1_SIGNALING",
    "HALLMARK_EPITHELIAL_MESENCHYMAL_TRANSITION",
    
    "HALLMARK_INFLAMMATORY_RESPONSE",
    "HALLMARK_PI3K_AKT_MTOR_SIGNALING",
    
    "HALLMARK_ANGIOGENESIS",
    "HALLMARK_FATTY_ACID_METABOLISM",
    "HALLMARK_ADIPOGENESIS",
    
    "HALLMARK_PI3K_AKT_MTOR_SIGNALING",
    "HALLMARK_EPITHELIAL_MESENCHYMAL_TRANSITION",
    "HALLMARK_ANGIOGENESIS"
  ),
  stringsAsFactors=FALSE
)

# 只保留数据实际存在的incoming pathway
signal_map_use<-signal_map%>%
  dplyr::filter(CellChatPathway%in%unique(tumor_incoming$CellChatPathway))

write.csv(
  signal_map_use,
  file.path(integration_dir,"02_CellChat_to_HCC16_Pathway_Mapping.csv"),
  row.names=FALSE
)

cat("真实可用于HCC16整合的incoming signals：\n")
print(unique(signal_map_use$CellChatPathway))

# 4. 提取实际mapped communications
tumor_comm<-tumor_incoming%>%
  dplyr::filter(CellChatPathway%in%signal_map_use$CellChatPathway)

if(nrow(tumor_comm)==0)stop("真实incoming pathways与signal_map仍无交集。")

cat("用于HCC16整合的L-R通讯数量：",nrow(tumor_comm),"\n")

# 5. 映射到HCC16
integration_df<-tumor_comm%>%
  dplyr::left_join(signal_map_use,by="CellChatPathway")

# 同一CellChat pathway映射多个Hallmark，权重平均分配，避免重复放大
id_cols<-intersect(
  c("source","target","CellChatPathway","interaction_name"),
  colnames(integration_df)
)

integration_df<-integration_df%>%
  dplyr::group_by(across(all_of(id_cols)))%>%
  dplyr::mutate(
    NTargetPathway=dplyr::n(),
    IntegratedWeight=prob/NTargetPathway
  )%>%
  dplyr::ungroup()

write.csv(
  integration_df,
  file.path(integration_dir,"03_CellChat_HCC16_Integrated_Links.csv"),
  row.names=FALSE
)

# 6. HCC pathway总体上游通讯强度
hcc_strength<-integration_df%>%
  dplyr::group_by(HCCPathway)%>%
  dplyr::summarise(
    CommunicationStrength=sum(IntegratedWeight,na.rm=TRUE),
    LRpairs=dplyr::n_distinct(interaction_name),
    SourceCells=dplyr::n_distinct(source),
    .groups="drop"
  )%>%
  dplyr::arrange(dplyr::desc(CommunicationStrength))

write.csv(
  hcc_strength,
  file.path(integration_dir,"04_HCC16_Upstream_Communication_Strength.csv"),
  row.names=FALSE
)

print(hcc_strength)

# 7. Source cell × HCC pathway矩阵
source_hcc_df<-integration_df%>%
  dplyr::group_by(source,HCCPathway)%>%
  dplyr::summarise(
    Strength=sum(IntegratedWeight,na.rm=TRUE),
    .groups="drop"
  )

write.csv(
  source_hcc_df,
  file.path(integration_dir,"05_SourceCell_HCC16_Strength.csv"),
  row.names=FALSE
)

source_hcc_mat<-source_hcc_df%>%
  tidyr::pivot_wider(
    names_from=HCCPathway,
    values_from=Strength,
    values_fill=0
  )

rn<-source_hcc_mat$source
source_hcc_matrix<-as.matrix(source_hcc_mat[,-1,drop=FALSE])
rownames(source_hcc_matrix)<-rn
colnames(source_hcc_matrix)<-gsub("^HALLMARK_","",colnames(source_hcc_matrix))
colnames(source_hcc_matrix)<-gsub("_"," ",colnames(source_hcc_matrix))

max_val<-max(source_hcc_matrix,na.rm=TRUE)

pdf(file.path(integration_dir,"06_SourceCell_HCC16_Heatmap.pdf"),width=12,height=7)
ComplexHeatmap::Heatmap(
  source_hcc_matrix,
  name="Strength",
  cluster_rows=TRUE,
  cluster_columns=TRUE,
  col=circlize::colorRamp2(
    c(0,max_val/2,max_val),
    c("#F7FBFF","#6BAED6","#08306B")
  ),
  row_names_gp=grid::gpar(fontsize=9),
  column_names_gp=grid::gpar(fontsize=8),
  column_names_rot=45,
  column_title="HCC-associated intracellular pathways",
  row_title="Upstream cell types"
)
dev.off()

# 8. Sankey聚合
sankey_df<-integration_df%>%
  dplyr::group_by(source,CellChatPathway,HCCPathway)%>%
  dplyr::summarise(
    IntegratedWeight=sum(IntegratedWeight,na.rm=TRUE),
    .groups="drop"
  )

# 数据不多时全部显示
if(nrow(sankey_df)>20){
  cutoff<-quantile(sankey_df$IntegratedWeight,0.40,na.rm=TRUE)
}else{
  cutoff<-0
}

sankey_plot_df<-sankey_df%>%
  dplyr::filter(IntegratedWeight>=cutoff)%>%
  dplyr::mutate(
    HCCPathway=gsub("^HALLMARK_","",HCCPathway),
    HCCPathway=gsub("_"," ",HCCPathway)
  )

p_sankey<-ggplot(
  sankey_plot_df,
  aes(
    axis1=source,
    axis2=CellChatPathway,
    axis3=HCCPathway,
    y=IntegratedWeight
  )
)+
  ggalluvial::geom_alluvium(
    aes(fill=source),
    width=0.10,
    alpha=0.65
  )+
  ggalluvial::geom_stratum(
    width=0.14,
    fill="white",
    color="grey65",
    linewidth=0.4
  )+
  ggplot2::geom_text(
    stat="stratum",
    aes(label=after_stat(stratum)),
    size=3
  )+
  scale_x_discrete(
    limits=c("Source cell","CellChat signal","HCC pathway"),
    expand=c(0.08,0.08)
  )+
  labs(x=NULL,y=NULL)+
  theme_void(base_size=11)+
  theme(
    legend.position="none",
    axis.text.x=element_text(size=11,face="bold",color="black"),
    plot.margin=margin(20,120,20,120)
  )

ggsave(
  file.path(integration_dir,"07_CellChat_to_HCC16_Sankey.pdf"),
  p_sankey,
  width=16,
  height=9
)

# 9. 提取具体Top L-R轴
top_lr<-integration_df%>%
  dplyr::group_by(
    HCCPathway,
    source,
    CellChatPathway,
    ligand,
    receptor,
    interaction_name
  )%>%
  dplyr::summarise(
    Strength=sum(IntegratedWeight,na.rm=TRUE),
    .groups="drop"
  )%>%
  dplyr::group_by(HCCPathway)%>%
  dplyr::slice_max(
    Strength,
    n=5,
    with_ties=FALSE
  )%>%
  dplyr::ungroup()%>%
  dplyr::arrange(HCCPathway,dplyr::desc(Strength))

write.csv(
  top_lr,
  file.path(integration_dir,"08_Top_LR_HCC16_Axes.csv"),
  row.names=FALSE
)

cat("\n====================================\n")
cat("CellChat × HCC16整合完成\n")
cat("Receiver:",target_cell,"\n")
cat("Incoming signals:",paste(unique(tumor_comm$CellChatPathway),collapse=", "),"\n")
cat("Integrated L-R links:",nrow(integration_df),"\n")
cat("Mapped HCC pathways:",dplyr::n_distinct(integration_df$HCCPathway),"\n")
cat("====================================\n")

# ====================== 04 HCC pathway上游通讯强度 ======================
if(nrow(hcc_strength)>0){
  p04<-hcc_strength%>%
    dplyr::mutate(Pathway=gsub("_"," ",gsub("^HALLMARK_","",HCCPathway)))%>%
    ggplot(aes(x=reorder(Pathway,CommunicationStrength),y=CommunicationStrength))+
    geom_col(width=0.68,fill="#4C78A8")+
    coord_flip()+
    labs(x=NULL,y="Upstream communication strength",title="Upstream communication associated with HCC pathways")+
    theme_classic(base_size=11)+
    theme(axis.text.y=element_text(size=9,color="black"),axis.text.x=element_text(size=9,color="black"),axis.title.x=element_text(size=10,face="bold"),plot.title=element_text(size=12,face="bold",hjust=0.5))
  ggsave(file.path(integration_dir,"04_HCC16_Upstream_Communication_Strength.pdf"),p04,width=9,height=6)
  ggsave(file.path(integration_dir,"04_HCC16_Upstream_Communication_Strength.png"),p04,width=9,height=6,dpi=600,bg="white")
}

# ====================== 05 Source cell × HCC pathway气泡图 ======================
if(nrow(source_hcc_df)>0){
  source_hcc_plot<-source_hcc_df%>%
    dplyr::mutate(
      Pathway=gsub("_"," ",gsub("^HALLMARK_","",HCCPathway)),
      SourceCell=source
    )
  
  p05<-ggplot(source_hcc_plot,aes(x=Pathway,y=SourceCell))+
    geom_point(aes(size=Strength,color=Strength))+
    scale_color_gradient(low="#DCEAF4",high="#08519C")+
    scale_size(range=c(2,10))+
    labs(x=NULL,y=NULL,color="Strength",size="Strength",title="Upstream cell communication associated with HCC pathways")+
    theme_classic(base_size=11)+
    theme(
      axis.text.x=element_text(angle=45,hjust=1,vjust=1,size=8,color="black"),
      axis.text.y=element_text(size=9,color="black"),
      axis.ticks=element_blank(),
      plot.title=element_text(size=12,face="bold",hjust=0.5),
      legend.position="right"
    )
  
  ggsave(file.path(integration_dir,"05_SourceCell_HCC16_Bubble.pdf"),p05,width=12,height=6.5)
  ggsave(file.path(integration_dir,"05_SourceCell_HCC16_Bubble.png"),p05,width=12,height=6.5,dpi=600,bg="white")
}

# ====================== 06 Source cell × HCC pathway热图 ======================
if(nrow(source_hcc_df)>0){
  source_hcc_mat<-source_hcc_df%>%
    tidyr::pivot_wider(names_from=HCCPathway,values_from=Strength,values_fill=0)
  
  rn<-source_hcc_mat$source
  source_hcc_matrix<-as.matrix(source_hcc_mat[,-1,drop=FALSE])
  rownames(source_hcc_matrix)<-rn
  colnames(source_hcc_matrix)<-gsub("_"," ",gsub("^HALLMARK_","",colnames(source_hcc_matrix)))
  
  max_val<-max(source_hcc_matrix,na.rm=TRUE)
  
  if(max_val>0){
    col_fun<-circlize::colorRamp2(c(0,max_val/2,max_val),c("#F7FBFF","#6BAED6","#08306B"))
    
    pdf(file.path(integration_dir,"06_SourceCell_HCC16_Heatmap.pdf"),width=12,height=max(5,0.45*nrow(source_hcc_matrix)+3))
    
    ht<-ComplexHeatmap::Heatmap(
      source_hcc_matrix,
      name="Strength",
      col=col_fun,
      cluster_rows=nrow(source_hcc_matrix)>1,
      cluster_columns=ncol(source_hcc_matrix)>1,
      border=TRUE,
      rect_gp=grid::gpar(col="white",lwd=0.8),
      row_names_gp=grid::gpar(fontsize=9),
      column_names_gp=grid::gpar(fontsize=8),
      column_names_rot=45,
      column_title="HCC-associated intracellular pathways",
      row_title="Upstream cell types",
      heatmap_legend_param=list(title="Communication\nstrength")
    )
    
    ComplexHeatmap::draw(ht)
    dev.off()
  }
}
###########################xin cellchat end######################


#空间转录组分析
# 2026-09-10 修复版：可从本节单独运行，无需重新运行前面的单细胞/CellChat流程。
# Visium spot 是混合捕获单位；标签转移结果不是细胞比例或病理学恶性判定。
# API: https://satijalab.org/seurat/reference/gettissuecoordinates
#      https://satijalab.org/seurat/reference/transferdata

# ===================== 1. 配置：统一修改此处 =====================
spatial_cfg <- list(
  root = "E:/LJR肝细胞癌GEO单细胞数据/GSE238264",
  # 所有空间转录组输出统一写入该总文件夹；各分析阶段继续使用独立子目录，
  # 避免图片、表格和Seurat对象之间发生同名覆盖。
  output_root_name = "空间结果输出0918",
  reference = "E:/LJR肝细胞癌GEO单细胞数据/HCC_final_annotated_group.rds",
  label_column = "cell_type_final",
  tumor_label = "Tumor Epithelial Cells",
  seed = 123L,
  max_cells_per_type = 500L,
  min_features = 200,
  max_features = 6000,
  max_mt = 25,
  min_spots = 35L,
  max_pcs = 30L,
  resolution = 0.4,
  confidence = 0.6,
  lesion_min_pts = 5L,
  # 距离统一除以全切片spot最近邻距离中位数；eps不再使用不明单位的8。
  # 1.5代表约1.5个spot中心间距，是待结合组织图审查的起始参数。
  lesion_eps_spacing = 1.5,
  neighbor_k = 15L,
  # 保留原kNN统计，同时限制跨组织空洞的远距离邻居。
  neighbor_radius_spacing = 3
)

spatial_require <- function() {
  packages <- c("Seurat", "ggplot2", "patchwork", "hdf5r", "FNN", "dbscan")
  missing <- packages[!vapply(packages, requireNamespace, logical(1), quietly = TRUE)]
  if (length(missing)) stop("请在选定R环境中先安装依赖：", paste(missing, collapse = ", "))
  suppressPackageStartupMessages(library(Seurat))
}

# 使用公开接口兼容VisiumV1/V2；以barcode严格重排，禁止静默inner_join丢spot。
spatial_coordinates <- function(obj) {
  images <- Images(obj)
  if (length(images) != 1L) stop("独立切片对象必须且只能包含一张组织图像")
  xy <- GetTissueCoordinates(obj[[images[[1]]]], scale = NULL)
  barcodes <- if ("cell" %in% colnames(xy)) as.character(xy$cell) else rownames(xy)
  coordinate_columns <- if (all(c("x", "y") %in% colnames(xy))) c("x", "y") else
    if (all(c("imagecol", "imagerow") %in% colnames(xy))) c("imagecol", "imagerow") else
      stop("无法识别坐标列：", paste(colnames(xy), collapse = ", "))
  if (is.null(barcodes) || anyNA(barcodes) || anyDuplicated(barcodes)) stop("坐标barcode缺失或重复")
  idx <- match(colnames(obj), barcodes)
  if (anyNA(idx)) stop("部分spot缺少组织坐标")
  coords <- as.matrix(xy[idx, coordinate_columns, drop = FALSE])
  storage.mode(coords) <- "double"
  if (any(!is.finite(coords)) || anyDuplicated(as.data.frame(coords))) stop("坐标含非有限值或重复位置")
  colnames(coords) <- c("x", "y")
  rownames(coords) <- colnames(obj)
  coords
}

spatial_geometry <- function(coords, cfg) {
  if (nrow(coords) < 2L) stop("至少需要两个有效spot")
  spacing <- stats::median(FNN::get.knn(coords, k = 1L)$nn.dist[, 1])
  if (!is.finite(spacing) || spacing <= 0) stop("无法估计spot间距")
  # 平移避免大像素坐标导致不必要的数值误差；所有spot使用相同尺度。
  scaled <- sweep(coords, 2, coords[1, ], "-") / spacing
  list(coords = scaled, spacing = spacing)
}

spatial_neighborhood <- function(coords, labels, centers, cfg) {
  empty <- data.frame(Epithelial_Barcode = character(), Neighbor_Count = integer(),
                      Ratio_Tumor_Epi = double(), Ratio_Other_Cells = double(),
                      Ratio_Uncertain = double())
  if (!length(centers)) return(empty)
  k <- min(cfg$neighbor_k, nrow(coords) - 1L)
  near <- FNN::get.knnx(coords, coords[centers, , drop = FALSE], k = k + 1L)
  rows <- lapply(seq_along(centers), function(i) {
    indices <- near$nn.index[i, ]
    keep <- indices != centers[i] & near$nn.dist[i, ] <= cfg$neighbor_radius_spacing
    indices <- head(indices[keep], k)
    types <- labels[indices]
    n <- length(types)
    data.frame(Epithelial_Barcode = rownames(coords)[centers[i]], Neighbor_Count = n,
               Ratio_Tumor_Epi = if (n) mean(types == cfg$tumor_label) else NA_real_,
               Ratio_Other_Cells = if (n) mean(types != cfg$tumor_label & types != "Uncertain") else NA_real_,
               Ratio_Uncertain = if (n) mean(types == "Uncertain") else NA_real_)
  })
  do.call(rbind, rows)
}

spatial_sct <- function(obj, assay, cfg) {
  obj <- SCTransform(obj, assay = assay, vst.flavor = "v1", seed.use = cfg$seed, verbose = FALSE)
  pcs <- min(cfg$max_pcs, ncol(obj) - 1L, length(VariableFeatures(obj)) - 1L)
  if (pcs < 2L) stop("SCT后可用细胞或变异基因不足")
  RunPCA(obj, npcs = pcs, seed.use = cfg$seed, verbose = FALSE)
}

# 在单个样本目录内递归寻找可读取的10x Visium输入。
# GEO样本包通常会形成两层目录，例如：
#   Visium_Unzip_All/GSM7661255_HCC1R/HCC1R/filtered_feature_bc_matrix.h5
# 因此不能假定H5文件一定直接位于GSM样本目录的第一层。
# 此函数优先选择H5；如果H5缺失，则回退到标准10x MEX三件套。
spatial_find_input <- function(folder) {
  if (!dir.exists(folder)) stop("样本目录不存在：", folder)

  # 允许标准文件名以及前面带GSM/样本前缀的文件名；忽略大小写差异。
  h5_candidates <- list.files(
    folder,
    pattern = "filtered_feature_bc_matrix[.]h5$",
    recursive = TRUE,
    full.names = TRUE,
    ignore.case = TRUE
  )
  h5_candidates <- normalizePath(h5_candidates, winslash = "/", mustWork = FALSE)

  # 只有表达矩阵同级存在spatial目录，才把它视为完整的Visium输入。
  h5_valid <- h5_candidates[
    vapply(h5_candidates, function(x) dir.exists(file.path(dirname(x), "spatial")), logical(1))
  ]
  if (length(h5_valid) > 1L) {
    # 同一个GEO压缩包被重复解压时，常见结构是外层和HCC内层各有一套完整文件：
    #   GSM7661255_HCC1R/filtered_feature_bc_matrix.h5
    #   GSM7661255_HCC1R/HCC1R/filtered_feature_bc_matrix.h5
    # 两者属于同一样本。优先读取层级最浅的候选，避免重复载入同一张切片。
    # 如果最浅层仍有多个候选，则继续停止并要求人工检查，以免混入不同矩阵。
    h5_depth <- vapply(
      dirname(h5_valid),
      function(x) length(strsplit(normalizePath(x, winslash = "/", mustWork = FALSE), "/", fixed = TRUE)[[1]]),
      integer(1)
    )
    shallowest <- h5_valid[h5_depth == min(h5_depth)]
    if (length(shallowest) > 1L) {
      stop(
        "同一样本目录的最浅层仍有多个可用H5矩阵，无法安全选择：\n",
        paste(shallowest, collapse = "\n")
      )
    }
    message(
      "检测到重复解压的H5矩阵；自动选择层级最浅的文件：", shallowest[[1]],
      "\n其余重复路径将忽略：\n", paste(setdiff(h5_valid, shallowest), collapse = "\n")
    )
    h5_valid <- shallowest
  }
  if (length(h5_valid) == 1L) {
    return(list(
      format = "h5",
      data_dir = dirname(h5_valid[[1]]),
      filename = basename(h5_valid[[1]]),
      matrix_dir = NA_character_,
      spatial_dir = file.path(dirname(h5_valid[[1]]), "spatial")
    ))
  }

  # H5不可用时寻找10x MEX目录。标准MEX目录应同时包含matrix、features/genes和barcodes。
  candidate_dirs <- unique(c(folder, list.dirs(folder, recursive = TRUE, full.names = TRUE)))
  is_mex_dir <- vapply(candidate_dirs, function(x) {
    has_matrix <- any(file.exists(file.path(x, c("matrix.mtx", "matrix.mtx.gz"))))
    has_feature <- any(file.exists(file.path(x, c("features.tsv", "features.tsv.gz", "genes.tsv", "genes.tsv.gz"))))
    has_barcode <- any(file.exists(file.path(x, c("barcodes.tsv", "barcodes.tsv.gz"))))
    has_matrix && has_feature && has_barcode && dir.exists(file.path(dirname(x), "spatial"))
  }, logical(1))
  mex_valid <- normalizePath(candidate_dirs[is_mex_dir], winslash = "/", mustWork = FALSE)

  if (length(mex_valid) > 1L) {
    # MEX也可能因重复解压而同时出现在外层和HCC内层；处理原则与H5一致。
    mex_depth <- vapply(
      mex_valid,
      function(x) length(strsplit(normalizePath(x, winslash = "/", mustWork = FALSE), "/", fixed = TRUE)[[1]]),
      integer(1)
    )
    shallowest <- mex_valid[mex_depth == min(mex_depth)]
    if (length(shallowest) > 1L) {
      stop(
        "同一样本目录的最浅层仍有多个可用MEX矩阵，无法安全选择：\n",
        paste(shallowest, collapse = "\n")
      )
    }
    message(
      "检测到重复解压的MEX矩阵；自动选择层级最浅的目录：", shallowest[[1]],
      "\n其余重复路径将忽略：\n", paste(setdiff(mex_valid, shallowest), collapse = "\n")
    )
    mex_valid <- shallowest
  }
  if (length(mex_valid) == 1L) {
    return(list(
      format = "mex",
      data_dir = dirname(mex_valid[[1]]),
      filename = NA_character_,
      matrix_dir = mex_valid[[1]],
      spatial_dir = file.path(dirname(mex_valid[[1]]), "spatial")
    ))
  }

  # 报错时列出实际发现的关键文件，便于判断是未解压完整还是目录选错。
  visible_files <- list.files(folder, recursive = TRUE, full.names = FALSE)
  visible_files <- visible_files[grepl(
    "(filtered_feature_bc_matrix|matrix[.]mtx|features[.]tsv|barcodes[.]tsv|tissue_positions|scalefactors)",
    visible_files,
    ignore.case = TRUE
  )]
  if (!length(visible_files)) visible_files <- "<没有发现10x矩阵或空间坐标文件>"
  stop(
    "未在样本目录中找到完整的Visium输入：", folder,
    "\n需要H5+spatial，或MEX三件套+spatial。当前发现：\n",
    paste(head(visible_files, 30L), collapse = "\n")
  )
}

# 按上一步识别出的格式读取Visium数据。
# H5路径交给Load10X_Spatial；MEX则用Read10X读取计数，再手动挂载组织图像。
# 这两个分支最终都返回assay名为Spatial、带组织坐标和组织图像的Seurat对象。
spatial_load_input <- function(input_info, slice_id) {
  if (!is.list(input_info) || is.null(input_info$format)) stop(slice_id, "：输入描述无效")

  if (identical(input_info$format, "h5")) {
    return(Seurat::Load10X_Spatial(
      data.dir = input_info$data_dir,
      filename = input_info$filename,
      assay = "Spatial",
      slice = slice_id,
      filter.matrix = TRUE
    ))
  }

  if (identical(input_info$format, "mex")) {
    counts <- Seurat::Read10X(data.dir = input_info$matrix_dir, unique.features = TRUE)

    # 某些10x矩阵含有Gene Expression、Antibody Capture等多个数据类型。
    # 空间转录组主分析只读取Gene Expression；若名称缺失，则仅在唯一矩阵时继续。
    if (is.list(counts)) {
      if ("Gene Expression" %in% names(counts)) {
        counts <- counts[["Gene Expression"]]
      } else if (length(counts) == 1L) {
        counts <- counts[[1L]]
      } else {
        stop(slice_id, "：MEX包含多个数据类型但没有Gene Expression，无法安全选择")
      }
    }

    image <- Seurat::Read10X_Image(
      image.dir = input_info$spatial_dir,
      assay = "Spatial",
      slice = slice_id,
      filter.matrix = TRUE
    )
    object <- Seurat::CreateSeuratObject(
      counts = counts,
      assay = "Spatial",
      project = slice_id,
      min.cells = 0,
      min.features = 0
    )

    # 按表达矩阵barcode顺序重排图像坐标；缺失barcode会由Seurat明确报错。
    image <- image[SeuratObject::Cells(object)]
    object[[slice_id]] <- image
    return(object)
  }

  stop(slice_id, "：不支持的输入格式：", input_info$format)
}

run_hcc_spatial <- function(cfg = spatial_cfg) {
  spatial_require()
  set.seed(cfg$seed)
  # 本流程按R 4.4系列语法编写；记录版本方便复现。用户当前环境R 4.4.1可直接运行。
  message("当前R版本：", as.character(getRversion()))
  if (!dir.exists(cfg$root)) stop("空间数据目录不存在：", cfg$root)
  if (!file.exists(cfg$reference)) stop("单细胞参考不存在，请修改spatial_cfg$reference：", cfg$reference)
  old_options <- options(future.globals.maxSize = 15 * 1024^3)
  on.exit(options(old_options), add = TRUE)
  raw_dir <- file.path(cfg$root, "Visium_Unzip_All")
  # 本次修复保留原数据路径；输出独立目录，避免覆盖旧分析结果。
  out <- file.path(cfg$root, cfg$output_root_name, "Spatial_Analysis_Fixed")
  dirs <- setNames(file.path(out, c("tables", "plots", "objects")), c("tables", "plots", "objects"))
  for (d in c(raw_dir, dirs)) dir.create(d, recursive = TRUE, showWarnings = FALSE)
  saveRDS(cfg, file.path(out, "analysis_config.rds"))
  writeLines(capture.output(sessionInfo()), file.path(out, "sessionInfo.txt"))
  archives <- list.files(cfg$root, pattern = "^GSM.*[.]tar[.]gz$", full.names = TRUE)
  for (archive in archives) {
    destination <- file.path(raw_dir, sub("[.]tar[.]gz$", "", basename(archive)))
    existing <- if (dir.exists(destination)) tryCatch(spatial_find_input(destination), error = function(e) NULL) else NULL
    if (!is.null(existing)) next
    entries <- utils::untar(archive, list = TRUE)
    if (!length(entries)) stop("空压缩包：", archive)
    if (any(grepl("(^[/\\\\])|(^[A-Za-z]:)|(^|[/\\\\])[.][.]([/\\\\]|$)", entries))) stop("压缩包含越界路径：", archive)
    dir.create(destination, recursive = TRUE, showWarnings = FALSE)
    status <- utils::untar(archive, exdir = destination)
    if (status != 0L) stop("解压失败：", archive)
  }
  folders <- list.dirs(raw_dir, recursive = FALSE, full.names = TRUE)
  if (!length(folders)) stop("没有找到切片；请提供GSM*.tar.gz或Visium_Unzip_All下的已解压数据")

  # 不再因为Visium_Unzip_All里存在空目录或辅助目录而让全部样本中止。
  # 每个一级目录分别诊断；只保留真正含有完整Visium输入的目录。
  input_attempts <- lapply(folders, function(folder) {
    tryCatch(
      list(ok = TRUE, input = spatial_find_input(folder), error = NULL),
      error = function(e) list(ok = FALSE, input = NULL, error = conditionMessage(e))
    )
  })
  valid_input <- vapply(input_attempts, `[[`, logical(1), "ok")
  if (any(!valid_input)) {
    for (i in which(!valid_input)) {
      message("跳过无效目录 ", basename(folders[[i]]), "：", input_attempts[[i]]$error)
    }
  }
  if (!any(valid_input)) {
    stop("Visium_Unzip_All中没有发现可读取的样本；请检查上方逐目录诊断信息")
  }
  inputs <- lapply(input_attempts[valid_input], `[[`, "input")
  names(inputs) <- basename(folders[valid_input])
  message("已识别", length(inputs), "个Visium样本：", paste(names(inputs), collapse = ", "))
  message(
    "读取格式：",
    paste(names(inputs), vapply(inputs, `[[`, character(1), "format"), sep = "=", collapse = "; ")
  )

  reference <- readRDS(cfg$reference)
  if (!inherits(reference, "Seurat") || !"RNA" %in% Assays(reference)) stop("参考必须是含RNA assay的Seurat对象")
  if (!cfg$label_column %in% colnames(reference[[]])) stop("参考缺少注释列：", cfg$label_column)
  label <- as.character(reference[[]][[cfg$label_column]])
  valid <- !is.na(label) & nzchar(trimws(label))
  if (!any(valid)) stop("参考没有有效细胞类型注释")
  if (!cfg$tumor_label %in% label[valid]) stop("参考注释不含目标肿瘤标签，请核对tumor_label")
  groups <- split(colnames(reference)[valid], label[valid])
  keep <- unlist(lapply(groups, function(x) x[sample.int(length(x), min(length(x), cfg$max_cells_per_type))]), use.names = FALSE)
  reference <- subset(reference, cells = keep)
  DefaultAssay(reference) <- "RNA"
  if (inherits(reference[["RNA"]], "Assay5")) reference <- JoinLayers(reference, assay = "RNA")
  # 从合并后的RNA原始counts重建单一SCT参考，避免沿用多个SCT模型或其它assay。
  counts <- GetAssayData(reference, assay = "RNA", layer = "counts")
  ref <- CreateSeuratObject(counts = counts, meta.data = reference[[]], min.cells = 0, min.features = 0)
  rm(reference, counts)
  ref <- spatial_sct(ref, "RNA", cfg)
  ref_labels <- setNames(as.character(ref[[]][[cfg$label_column]]), colnames(ref))
  write.csv(as.data.frame(table(ref_labels)), file.path(dirs[["tables"]], "Reference_Cell_Counts.csv"), row.names = FALSE)
  annotated <- list()
  summary_rows <- list()
  detail_rows <- list()
  save_plot <- function(p, filename, width = 9, height = 7) {
    ggplot2::ggsave(file.path(dirs[["plots"]], filename), plot = p, width = width, height = height)
  }
  for (slice_id in names(inputs)) {
    message("处理切片：", slice_id)
    sp <- spatial_load_input(inputs[[slice_id]], slice_id = slice_id)
    sp$slice_id <- slice_id
    mt <- grep("^MT-", rownames(sp), value = TRUE)
    if (!length(mt)) stop(slice_id, "：无MT-基因；请确认是否使用人类gene symbol，禁止静默跳过线粒体质控")
    sp$percent.mt <- PercentageFeatureSet(sp, features = mt, assay = "Spatial")
    n_before <- ncol(sp)
    metadata <- sp[[]]
    good <- with(metadata, is.finite(percent.mt) & nFeature_Spatial > cfg$min_features &
                   nFeature_Spatial < cfg$max_features & percent.mt < cfg$max_mt)
    metadata$QC_Pass <- good
    write.csv(data.frame(barcode = rownames(metadata), metadata), file.path(dirs[["tables"]], paste0(slice_id, "_QC.csv")), row.names = FALSE)
    if (sum(good) < cfg$min_spots) stop(slice_id, "：QC后spot不足", cfg$min_spots, "，请检查QC表及阈值")
    sp <- subset(sp, cells = colnames(sp)[good])
    sp <- spatial_sct(sp, "Spatial", cfg)
    dims <- seq_len(ncol(Embeddings(sp, "pca")))
    sp <- FindNeighbors(sp, dims = dims, k.param = min(20L, ncol(sp) - 1L), verbose = FALSE)
    sp <- FindClusters(sp, resolution = cfg$resolution, random.seed = cfg$seed, verbose = FALSE)
    sp <- RunUMAP(sp, dims = dims, n.neighbors = min(30L, ncol(sp) - 1L), seed.use = cfg$seed, verbose = FALSE)
    save_plot(SpatialDimPlot(sp, group.by = "seurat_clusters", label = TRUE), paste0(slice_id, "_Spatial_Cluster.pdf"))
    save_plot(SpatialFeaturePlot(sp, features = c("nCount_Spatial", "nFeature_Spatial", "percent.mt")), paste0(slice_id, "_QC.pdf"), 15, 6)
    dims <- seq_len(min(length(dims), ncol(Embeddings(ref, "pca"))))
    common <- intersect(VariableFeatures(ref), rownames(sp[["SCT"]]))
    if (length(common) <= length(dims)) stop(slice_id, "：参考与切片共有特征不足，请检查gene symbol")
    anchors <- FindTransferAnchors(reference = ref, query = sp, reference.assay = "SCT", query.assay = "SCT",
                                   normalization.method = "SCT", reference.reduction = "pca", reduction = "pcaproject",
                                   features = common, dims = dims, k.anchor = min(15L, ncol(ref) - 1L, ncol(sp) - 1L),
                                   k.score = min(30L, ncol(ref) - 1L, ncol(sp) - 1L), verbose = FALSE)
    # AnchorSet公开的anchors槽仅用于防止锚点数少于k.weight。
    n_anchors <- nrow(slot(anchors, "anchors"))
    if (n_anchors < 2L) stop(slice_id, "：有效映射锚点不足")
    prediction <- TransferData(anchorset = anchors, refdata = ref_labels, dims = dims,
                               weight.reduction = "pcaproject", k.weight = min(10L, n_anchors - 1L), verbose = FALSE)
    if (!all(colnames(sp) %in% rownames(prediction))) stop("预测结果缺少spot")
    sp <- AddMetaData(sp, prediction[colnames(sp), , drop = FALSE])
    sp$Cell_Type_All <- as.character(sp$predicted.id)
    confident <- !is.na(sp$predicted.id) & is.finite(sp$prediction.score.max) & sp$prediction.score.max > cfg$confidence
    sp$Cell_Type_Confident <- ifelse(confident, as.character(sp$predicted.id), "Uncertain")
    coords <- spatial_coordinates(sp)
    geometry <- spatial_geometry(coords, cfg)
    labels <- sp$Cell_Type_Confident
    tumor <- which(labels == cfg$tumor_label)
    region <- ifelse(labels == "Uncertain", "Uncertain", "Other_Predicted_Type")
    region[tumor] <- "Tumor_Unclustered"
    if (length(tumor) >= cfg$lesion_min_pts) {
      cluster <- dbscan::dbscan(geometry$coords[tumor, , drop = FALSE], eps = cfg$lesion_eps_spacing, minPts = cfg$lesion_min_pts)$cluster
      region[tumor] <- ifelse(cluster == 0L, "Tumor_Noise", paste0("Lesion_", cluster))
    }
    # 元数据赋值按对象列顺序，避免对无names的$向量作字符下标赋值。
    sp$Lesion_Region <- region
    detail <- spatial_neighborhood(geometry$coords, labels, tumor, cfg)
    detail$Slice <- rep(slice_id, nrow(detail))
    detail_rows[[slice_id]] <- detail
    mean_safe <- function(x) if (any(is.finite(x))) mean(x[is.finite(x)]) else NA_real_
    summary_rows[[slice_id]] <- data.frame(Slice = slice_id, Spots_Before_QC = n_before, Spots_After_QC = ncol(sp),
      Tumor_Spot_Count = length(tumor), Spots_With_Neighbors = sum(detail$Neighbor_Count > 0L),
      Spot_Spacing_Pixels = geometry$spacing, Mean_NonTumor_Neighbor = mean_safe(detail$Ratio_Other_Cells),
      Mean_Tumor_Neighbor = mean_safe(detail$Ratio_Tumor_Epi), Mean_Uncertain_Neighbor = mean_safe(detail$Ratio_Uncertain),
      Status = if (!length(tumor)) "No_Confident_Tumor" else if (!any(detail$Neighbor_Count > 0L)) "No_Local_Neighbors" else "OK")
    save_plot(SpatialDimPlot(sp, group.by = "Cell_Type_All"), paste0(slice_id, "_AllCellType_Spatial.pdf"), 11)
    save_plot(SpatialDimPlot(sp, group.by = "Cell_Type_Confident"), paste0(slice_id, "_ConfidentCellType_Spatial.pdf"), 11)
    save_plot(SpatialFeaturePlot(sp, features = "prediction.score.max"), paste0(slice_id, "_Prediction_Confidence.pdf"))
    save_plot(SpatialDimPlot(sp, group.by = "Lesion_Region"), paste0(slice_id, "_Tumor_Lesion.pdf"))
    if (any(is.finite(detail$Ratio_Other_Cells))) {
      p <- ggplot2::ggplot(detail, ggplot2::aes(x = Slice, y = Ratio_Other_Cells)) +
        ggplot2::geom_boxplot(fill = "#457b9d", na.rm = TRUE) + ggplot2::theme_bw() +
        ggplot2::labs(x = NULL, y = "Confident other-type neighbor spot fraction")
      save_plot(p, paste0(slice_id, "_CoLocal_Box.pdf"), 6, 5)
    }
    write.csv(data.frame(barcode = colnames(sp), coords, sp[[]]), file.path(dirs[["tables"]], paste0(slice_id, "_Spot_Metadata.csv")), row.names = FALSE)
    # 所有病灶/置信度字段写入后再保存；单片文件允许中断后检查已完成结果。
    saveRDS(sp, file.path(dirs[["objects"]], paste0(slice_id, "_Spatial_Annotated_Final.rds")))
    annotated[[slice_id]] <- sp
  }
  write.csv(do.call(rbind, detail_rows), file.path(dirs[["tables"]], "Tumor_Epi_Neighborhood_PerSpot.csv"), row.names = FALSE)
  write.csv(do.call(rbind, summary_rows), file.path(dirs[["tables"]], "Tumor_Epi_Spatial_CoLocalization_Stat_FullType.csv"), row.names = FALSE)
  saveRDS(annotated, file.path(dirs[["objects"]], "All_Spatial_Annotated_FullCellType.rds"))
  message("空间分析完成，共", length(annotated), "张切片。结果：", out)
  invisible(annotated)
}

# 正常运行本节；语法/函数测试时可 options(hcc.spatial.define_only = TRUE) 跳过数据读取。
if (!isTRUE(getOption("hcc.spatial.define_only")) && !isTRUE(getOption("hcc.spatial.skip_preprocessing"))) {
  sp_annotated_list <- run_hcc_spatial(spatial_cfg)
}

#空间转录组扩展分析
# 2026-09-10：逐切片区域DE、图Moran I、GMT模块评分、类型邻接置换检验。
# 已有修复版对象时，运行空间节前设置 options(hcc.spatial.skip_preprocessing = TRUE)，
# 可跳过预处理并从Spatial_Analysis_Fixed/objects读取，不需要单细胞参考或dbscan。
spatial_ext_cfg <- list(
  output_name = "Spatial_Analysis_Extended",
  # 通路评分改为直接调用msigdbr中的标准MSigDB集合，不再读取自定义GMT。
  # Hippo在Hallmark H集合中没有独立条目，因此使用MSigDB C2:CP:REACTOME
  # 的REACTOME_SIGNALING_BY_HIPPO，并在结果名称中明确标记其来源。
  gene_set_source = "MSigDB Hallmark H + C2 Reactome Hippo",
  seed = 123L,
  graph_k = 6L, graph_radius_spacing = 1.5,
  min_group_spots = 10L, de_min_pct = 0.1, de_logfc = 0.25,
  svg_features = 1000L, svg_permutations = 999L, svg_chunk = 50L,
  min_gene_spots = 10L, min_set_genes = 5L, min_set_coverage = 0.2,
  interaction_permutations = 999L, min_type_spots = 10L,
  top_plot = 6L
)

# 简单无向图：先kNN+距离限制，再取并集；每条边只保存一次，没有自环。
spatial_graph <- function(coords, cfg) {
  n <- nrow(coords)
  if (n < 2L || any(!is.finite(coords))) stop("空间图至少需要两个有限坐标")
  knn <- FNN::get.knn(coords, k = min(cfg$graph_k, n - 1L))
  from <- rep(seq_len(n), times = ncol(knn$nn.index))
  to <- as.vector(knn$nn.index)
  keep <- from != to & as.vector(knn$nn.dist) <= cfg$graph_radius_spacing
  edges <- unique(data.frame(i = pmin(from[keep], to[keep]), j = pmax(from[keep], to[keep])))
  w <- Matrix::sparseMatrix(i = c(edges$i, edges$j), j = c(edges$j, edges$i),
                            x = rep(1, 2L * nrow(edges)), dims = c(n, n))
  # 连通分量：只在同一片连续组织内置换，保留不相连组织块的组成。
  adjacency <- split(c(edges$j, edges$i), factor(c(edges$i, edges$j), levels = seq_len(n)))
  component <- integer(n)
  cid <- 0L
  for (start in seq_len(n)) {
    if (component[start] != 0L) next
    cid <- cid + 1L
    queue <- integer(n); queue[1] <- start; front <- 1L; tail <- 1L
    component[start] <- cid
    while (front <= tail) {
      node <- queue[front]; front <- front + 1L
      fresh <- adjacency[[node]][component[adjacency[[node]]] == 0L]
      if (length(fresh)) {
        component[fresh] <- cid
        queue[seq.int(tail + 1L, tail + length(fresh))] <- fresh
        tail <- tail + length(fresh)
      }
    }
  }
  list(edges = edges, w = w, component = component, degree = as.numeric(Matrix::rowSums(w)))
}

spatial_permute <- function(strata) {
  idx <- seq_along(strata)
  for (cells in split(idx, strata)) idx[cells] <- cells[sample.int(length(cells))]
  idx
}

# 二元对称权重Moran I：n/S0 * sum_ij(w_ij*z_i*z_j)/sum_i(z_i^2)。
# 使用连通分量内表达置换的单侧上尾检验；不使用独立spot的正态近似p值。
spatial_moran <- function(expr, graph, cfg) {
  result <- data.frame(gene = rownames(expr), Moran_I = rep(NA_real_, nrow(expr)), p_permutation = rep(NA_real_, nrow(expr)),
                       q_BH = rep(NA_real_, nrow(expr)), Tested_Spots = rep(sum(graph$degree > 0), nrow(expr)), Status = rep("No_Edges", nrow(expr)))
  active <- which(graph$degree > 0)
  if (length(active) < 3L || !nrow(expr)) return(result)
  w <- graph$w[active, active, drop = FALSE]
  scale_factor <- length(active) / sum(w)
  strata <- graph$component[active]
  set.seed(cfg$seed)
  # 置换索引供所有基因复用，避免每基因重新构造空间图。
  permutations <- replicate(cfg$svg_permutations, spatial_permute(strata))
  chunks <- split(seq_len(nrow(expr)), ceiling(seq_len(nrow(expr)) / cfg$svg_chunk))
  for (ids in chunks) {
    x <- t(as.matrix(expr[ids, active, drop = FALSE]))
    z <- sweep(x, 2, colMeans(x), "-")
    denom <- colSums(z^2)
    valid <- is.finite(denom) & denom > 1e-12
    result$Status[ids] <- "Constant_Expression"
    if (!any(valid)) next
    z <- z[, valid, drop = FALSE]; denom <- denom[valid]; target <- ids[valid]
    statistic <- function(v) scale_factor * colSums(v * as.matrix(w %*% v)) / denom
    observed <- statistic(z)
    exceed <- integer(length(target))
    for (b in seq_len(cfg$svg_permutations)) {
      exceed <- exceed + (statistic(z[permutations[, b], , drop = FALSE]) >= observed - 1e-12)
    }
    result$Moran_I[target] <- observed
    result$p_permutation[target] <- (1 + exceed) / (1 + cfg$svg_permutations)
    result$Status[target] <- "OK"
  }
  result$q_BH <- p.adjust(result$p_permutation, method = "BH")
  result[order(result$p_permutation, -result$Moran_I, na.last = TRUE), , drop = FALSE]
}

spatial_read_gmt <- function(path) {
  if (!file.exists(path)) stop("GMT不存在，请修改spatial_ext_cfg$gmt：", path)
  lines <- readLines(path, encoding = "UTF-8", warn = FALSE)
  lines <- lines[nzchar(trimws(lines))]
  fields <- strsplit(lines, "\t", fixed = TRUE)
  if (!length(fields) || any(lengths(fields) < 3L)) stop("GMT应为名称、描述、基因的制表符分隔格式")
  names_gs <- vapply(fields, function(x) trimws(x[1]), character(1))
  if (any(!nzchar(names_gs)) || anyDuplicated(names_gs)) stop("GMT名称缺失或重复")
  sets <- lapply(fields, function(x) unique(trimws(x[-c(1, 2)])))
  sets <- lapply(sets, function(x) x[nzchar(x)])
  setNames(sets, names_gs)
}

# 读取论文主线所需的标准MSigDB通路。
# WNT、PI3K/AKT/mTOR、TGF-beta和EMT使用Hallmark原始集合；Hallmark没有
# 独立MAPK/ERK条目，因此用KRAS_SIGNALING_UP作为Ras-MAPK输出代理；Hippo
# 使用同属MSigDB的C2 Reactome集合，避免把自定义marker误称为Hallmark。
spatial_msigdb_standard_pathways <- function() {
  if (!requireNamespace("msigdbr", quietly = TRUE)) {
    stop("标准MSigDB通路分析需要先安装msigdbr包")
  }

  hallmark_table <- msigdbr::msigdbr(
    species = "Homo sapiens", collection = "H"
  )
  hallmark_map <- c(
    Hallmark_WNT_Beta_Catenin = "HALLMARK_WNT_BETA_CATENIN_SIGNALING",
    Hallmark_PI3K_AKT_mTOR = "HALLMARK_PI3K_AKT_MTOR_SIGNALING",
    Hallmark_KRAS_MAPK_Proxy = "HALLMARK_KRAS_SIGNALING_UP",
    Hallmark_TGF_Beta = "HALLMARK_TGF_BETA_SIGNALING",
    Hallmark_EMT = "HALLMARK_EPITHELIAL_MESENCHYMAL_TRANSITION"
  )
  hallmark_sets <- lapply(hallmark_map, function(msigdb_name) {
    unique(as.character(
      hallmark_table$gene_symbol[hallmark_table$gs_name == msigdb_name]
    ))
  })

  reactome_table <- msigdbr::msigdbr(
    species = "Homo sapiens", collection = "C2",
    subcollection = "CP:REACTOME"
  )
  hippo_genes <- unique(as.character(
    reactome_table$gene_symbol[
      reactome_table$gs_name == "REACTOME_SIGNALING_BY_HIPPO"
    ]
  ))
  pathway_sets <- c(hallmark_sets, list(Reactome_Hippo = hippo_genes))

  # 任一标准集合未成功读取时立即停止，避免用空基因集继续产生看似正常的图。
  empty_sets <- names(pathway_sets)[lengths(pathway_sets) == 0L]
  if (length(empty_sets)) {
    stop("以下MSigDB标准集合未读取到基因：", paste(empty_sets, collapse = ", "))
  }

  source_table <- data.frame(
    Signature = names(pathway_sets),
    MSigDB_Name = c(unname(hallmark_map), "REACTOME_SIGNALING_BY_HIPPO"),
    Collection = c(rep("H: Hallmark", length(hallmark_map)),
                   "C2:CP:REACTOME"),
    Requested_Genes = lengths(pathway_sets),
    stringsAsFactors = FALSE
  )
  list(sets = pathway_sets, sources = source_table)
}

spatial_pathway_scores <- function(obj, sets, cfg) {
  expr <- GetAssayData(obj, assay = "Spatial", layer = "data")
  pool <- rownames(expr)[Matrix::rowSums(expr > 0) > 0]
  matched <- lapply(sets, intersect, y = pool)
  coverage <- data.frame(Pathway = names(sets), Total_Genes = lengths(sets),
    Matched_Genes = lengths(matched), Coverage = lengths(matched) / pmax(1L, lengths(sets)))
  coverage$Status <- ifelse(coverage$Matched_Genes >= cfg$min_set_genes & coverage$Coverage >= cfg$min_set_coverage,
                            "OK", "Insufficient_Coverage")
  coverage$Score_Column <- paste0("PathwayScore", seq_along(sets))
  coverage$Matched_Symbols <- vapply(matched, paste, character(1), collapse = ";")
  coverage$Missing_Symbols <- vapply(seq_along(sets), function(i) paste(setdiff(sets[[i]], matched[[i]]), collapse = ";"), character(1))
  nbin <- min(24L, max(1L, floor(length(pool) / 50L)))
  ctrl <- min(20L, max(1L, floor(length(pool) / nbin / 2L)))
  for (i in seq_along(sets)) {
    column <- coverage$Score_Column[i]
    obj[[column]] <- rep(NA_real_, ncol(obj))
    if (coverage$Status[i] != "OK") next
    # 使用Spatial的log-normalized表达，与SCT参考模型无关；无需联网转换基因名。
    tmp_name <- "SpatialModuleTemporary"
    obj <- AddModuleScore(obj, features = list(matched[[i]]), assay = "Spatial", pool = pool,
                          nbin = nbin, ctrl = ctrl, seed = cfg$seed, name = tmp_name, search = FALSE)
    obj[[column]] <- obj[[paste0(tmp_name, "1")]][, 1]
    obj[[paste0(tmp_name, "1")]] <- NULL
  }
  list(object = obj, coverage = coverage)
}

# 固定空间边，仅置换有效预测类型；Uncertain及稀有类型节点固定且不计边。
# 无向边只计一次，A-B与B-A是同一假设；两个单侧p合并为双侧p，再按类型对BH校正。
spatial_type_interactions <- function(labels, graph, cfg) {
  empty <- data.frame(Type_A = character(), Type_B = character(), Observed_Edges = integer(),
    Expected_Edges = double(), Z = double(), Log2_Enrichment = double(),
    p_enrichment = double(), p_depletion = double(), p_two_sided = double(), q_BH = double(), Status = character())
  count <- table(labels[!is.na(labels) & labels != "Uncertain"])
  types <- sort(names(count)[count >= cfg$min_type_spots])
  if (!length(types)) return(empty)
  code <- match(labels, types)
  valid <- which(!is.na(code))
  edges <- graph$edges
  edges <- edges[!is.na(code[edges$i]) & !is.na(code[edges$j]), , drop = FALSE]
  pairs <- which(upper.tri(matrix(0, length(types), length(types)), diag = TRUE), arr.ind = TRUE)
  pair_key <- (pairs[, 1] - 1L) * length(types) + pairs[, 2]
  edge_counts <- function(v) {
    a <- v[edges$i]; b <- v[edges$j]
    bins <- (pmin(a,b) - 1L) * length(types) + pmax(a,b)
    tabulate(bins, nbins = length(types)^2)[pair_key]
  }
  observed <- edge_counts(code)
  set.seed(cfg$seed)
  sums <- sums2 <- high <- low <- numeric(length(observed))
  for (b in seq_len(cfg$interaction_permutations)) {
    shuffled <- code
    shuffled[valid] <- code[valid[spatial_permute(graph$component[valid])]]
    null <- edge_counts(shuffled)
    sums <- sums + null; sums2 <- sums2 + null^2
    high <- high + (null >= observed); low <- low + (null <= observed)
  }
  expected <- sums / cfg$interaction_permutations
  variance <- pmax(0, (sums2 - sums^2 / cfg$interaction_permutations) / (cfg$interaction_permutations - 1L))
  z <- rep(NA_real_, length(observed))
  z[variance > 0] <- (observed[variance > 0] - expected[variance > 0]) / sqrt(variance[variance > 0])
  p_high <- (high + 1) / (cfg$interaction_permutations + 1)
  p_low <- (low + 1) / (cfg$interaction_permutations + 1)
  p_two <- pmin(1, 2 * pmin(p_high, p_low))
  data.frame(Type_A = types[pairs[, 1]], Type_B = types[pairs[, 2]], Observed_Edges = observed,
    Expected_Edges = expected, Z = z, Log2_Enrichment = log2((observed + 0.5) / (expected + 0.5)),
    p_enrichment = p_high, p_depletion = p_low, p_two_sided = p_two, q_BH = p.adjust(p_two, "BH"),
    Status = if (!nrow(edges)) "No_Eligible_Edges" else ifelse(variance <= 0, "Degenerate_Null", "OK"))
}

spatial_region_de <- function(obj, cfg, tumor_label) {
  tables <- list(); statuses <- list(); index <- 0L
  add_comparison <- function(group, target, ids1, ids2) {
    index <<- index + 1L
    status <- "Insufficient_Spots"
    if (length(ids1) >= cfg$min_group_spots && length(ids2) >= cfg$min_group_spots) {
      de <- FindMarkers(obj, assay = "Spatial", slot = "data", ident.1 = ids1, ident.2 = ids2,
                         test.use = "wilcox", min.pct = cfg$de_min_pct, logfc.threshold = cfg$de_logfc,
                         min.cells.group = cfg$min_group_spots, only.pos = FALSE, verbose = FALSE)
      if (nrow(de)) {
        tables[[length(tables) + 1L]] <<- data.frame(Comparison = paste(group, target, "vs_rest", sep = ":"),
          gene = rownames(de), de, row.names = NULL)
        status <- "OK_Exploratory_Spot_Level"
      } else status <- "No_Genes_Pass_Filter"
    }
    statuses[[index]] <<- data.frame(Group = group, Target = target, N_Target = length(ids1),
                                    N_Other = length(ids2), Status = status)
  }
  for (field in c("seurat_clusters", "Lesion_Region")) {
    value <- as.character(obj[[]][[field]])
    targets <- sort(unique(value[!is.na(value)]))
    if (field == "Lesion_Region") targets <- targets[grepl("^Lesion_", targets)]
    for (target in targets) {
      # 病灶比较仅在高置信肿瘤spot之间，避免肿瘤/免疫组成差异淹没病灶差异。
      eligible <- !is.na(value)
      if (field == "Lesion_Region") eligible <- eligible & obj$Cell_Type_Confident == tumor_label
      add_comparison(field, target, colnames(obj)[eligible & value == target], colnames(obj)[eligible & value != target])
    }
  }
  value <- obj$Cell_Type_Confident
  add_comparison("Predicted_Type", tumor_label, colnames(obj)[value == tumor_label],
                 colnames(obj)[value != tumor_label & value != "Uncertain"])
  empty <- data.frame(Comparison = character(), gene = character(), p_val = double(), avg_log2FC = double(),
                       pct.1 = double(), pct.2 = double(), p_val_adj = double())
  list(table = if (length(tables)) do.call(rbind, tables) else empty, status = do.call(rbind, statuses))
}

run_hcc_spatial_extensions <- function(objects = NULL, base_cfg = spatial_cfg, cfg = spatial_ext_cfg) {
  packages <- c("Seurat", "Matrix", "FNN", "ggplot2", "patchwork", "msigdbr")
  missing <- packages[!vapply(packages, requireNamespace, logical(1), quietly = TRUE)]
  if (length(missing)) stop("扩展模块缺少依赖：", paste(missing, collapse = ", "))
  suppressPackageStartupMessages(library(Seurat))
  positive_integer <- c("graph_k", "min_group_spots", "svg_features", "svg_permutations", "svg_chunk",
                        "min_gene_spots", "min_set_genes", "interaction_permutations", "min_type_spots", "top_plot")
  if (any(!vapply(cfg[positive_integer], function(x) length(x) == 1L && is.finite(x) && x >= 1 && x == floor(x), logical(1))) ||
      cfg$interaction_permutations < 2L || !is.finite(cfg$graph_radius_spacing) || cfg$graph_radius_spacing <= 0 ||
      cfg$min_set_coverage < 0 || cfg$min_set_coverage > 1) stop("扩展配置阈值非法")
  msigdb_result <- spatial_msigdb_standard_pathways()
  sets <- msigdb_result$sets
  if (is.null(objects)) {
    files <- list.files(file.path(base_cfg$root, base_cfg$output_root_name,
                                  "Spatial_Analysis_Fixed", "objects"),
                        pattern = "_Spatial_Annotated_Final[.]rds$", full.names = TRUE)
    if (!length(files)) stop("没有修复版单片对象，请先运行预处理")
    objects <- setNames(lapply(files, readRDS), sub("_Spatial_Annotated_Final[.]rds$", "", basename(files)))
  }
  if (!length(objects) || is.null(names(objects)) || any(!nzchar(names(objects))) || anyDuplicated(names(objects))) stop("对象列表必须有唯一切片名")
  out <- file.path(base_cfg$root, base_cfg$output_root_name, cfg$output_name)
  dir.create(out, recursive = TRUE, showWarnings = FALSE)
  saveRDS(
    list(base = base_cfg, extension = cfg, gene_sets = sets,
         gene_set_sources = msigdb_result$sources),
    file.path(out, "extension_config.rds")
  )
  utils::write.csv(
    msigdb_result$sources,
    file.path(out, "MSigDB_Standard_Pathway_Sources.csv"),
    row.names = FALSE
  )
  writeLines(capture.output(sessionInfo()), file.path(out, "sessionInfo.txt"))
  summaries <- list(); interaction_all <- list(); pathway_all <- list()
  for (sid in names(objects)) {
    if (grepl("[/\\\\]", sid) || sid %in% c(".", "..")) stop("切片名不能包含路径：", sid)
    message("空间扩展：", sid)
    obj <- objects[[sid]]
    required <- c("Cell_Type_Confident", "Lesion_Region", "seurat_clusters")
    if (!inherits(obj, "Seurat") || !all(required %in% colnames(obj[[]])) || !"Spatial" %in% Assays(obj)) stop(sid, "：缺少修复版元数据或Spatial assay")
    if (anyNA(obj$Cell_Type_Confident)) stop(sid, "：置信标签含NA，请先修复为Uncertain")
    DefaultAssay(obj) <- "Spatial"
    if (inherits(obj[["Spatial"]], "Assay5")) obj <- JoinLayers(obj, assay = "Spatial")
    obj <- NormalizeData(obj, assay = "Spatial", normalization.method = "LogNormalize", scale.factor = 10000, verbose = FALSE)
    coords <- spatial_coordinates(obj)
    geometry <- spatial_geometry(coords, base_cfg)
    graph <- spatial_graph(geometry$coords, cfg)
    slice_out <- file.path(out, sid)
    for (d in c("tables", "plots", "objects")) dir.create(file.path(slice_out, d), recursive = TRUE, showWarnings = FALSE)
    table_file <- function(name) file.path(slice_out, "tables", paste0(name, ".csv"))
    plot_save <- function(plot, name, width = 11, height = 7) {
      ggplot2::ggsave(file.path(slice_out, "plots", paste0(name, ".pdf")), plot = plot, width = width, height = height)
    }
    write.csv(data.frame(barcode = colnames(obj), coords, component = graph$component, degree = graph$degree), table_file("Spatial_Graph_Nodes"), row.names = FALSE)
    write.csv(data.frame(Barcode_A = colnames(obj)[graph$edges$i], Barcode_B = colnames(obj)[graph$edges$j]), table_file("Spatial_Graph_Edges"), row.names = FALSE)
    de <- spatial_region_de(obj, cfg, base_cfg$tumor_label)
    write.csv(de$table, table_file("Region_DE_Exploratory"), row.names = FALSE)
    write.csv(de$status, table_file("Region_DE_Status"), row.names = FALSE)
    if (nrow(de$table)) {
      top <- head(unique(de$table$gene[order(de$table$p_val_adj, -abs(de$table$avg_log2FC))]), cfg$top_plot)
      plot_save(SpatialFeaturePlot(obj, features = top, ncol = 3), "Region_DE_Top_Genes", 15, 9)
    }
    obj <- FindVariableFeatures(obj, assay = "Spatial", nfeatures = cfg$svg_features, verbose = FALSE)
    expression <- GetAssayData(obj, assay = "Spatial", layer = "data")
    detected <- Matrix::rowSums(expression > 0) >= cfg$min_gene_spots
    features <- intersect(VariableFeatures(obj), rownames(expression)[detected])
    moran <- spatial_moran(expression[features, , drop = FALSE], graph, cfg)
    write.csv(moran, table_file("Spatial_Variable_Genes_Moran"), row.names = FALSE)
    top <- head(moran$gene[moran$Status == "OK" & !is.na(moran$Moran_I) & moran$Moran_I > 0], cfg$top_plot)
    if (length(top)) plot_save(SpatialFeaturePlot(obj, features = top, ncol = 3), "Moran_Top_Ranked_Genes", 15, 9)
    scored <- spatial_pathway_scores(obj, sets, cfg)
    obj <- scored$object
    write.csv(scored$coverage, table_file("Pathway_Gene_Coverage"), row.names = FALSE)
    columns <- scored$coverage$Score_Column
    write.csv(data.frame(barcode = colnames(obj), obj[[]][, c(required, columns), drop = FALSE]), table_file("Pathway_Scores_PerSpot"), row.names = FALSE)
    pathway_summary <- list()
    for (i in which(scored$coverage$Status == "OK")) {
      column <- columns[i]; pathway <- scored$coverage$Pathway[i]
      plot_save(SpatialFeaturePlot(obj, features = column) + ggplot2::ggtitle(pathway), paste0("Pathway_", i), 9, 7)
      score <- obj[[]][[column]]
      for (field in c("Cell_Type_Confident", "Lesion_Region")) {
        for (group in sort(unique(as.character(obj[[]][[field]])))) {
          values <- score[as.character(obj[[]][[field]]) == group]
          pathway_summary[[length(pathway_summary) + 1L]] <- data.frame(Slice = sid, Pathway = pathway,
            Group_Field = field, Group = group, N = length(values), Mean = mean(values), Median = median(values))
        }
      }
    }
    ps <- if (length(pathway_summary)) do.call(rbind, pathway_summary) else
      data.frame(Slice = character(), Pathway = character(), Group_Field = character(), Group = character(), N = integer(), Mean = double(), Median = double())
    write.csv(ps, table_file("Pathway_Group_Summary"), row.names = FALSE)
    pathway_all[[sid]] <- ps
    if (nrow(ps)) {
      p <- ggplot2::ggplot(ps[ps$Group_Field == "Cell_Type_Confident", ], ggplot2::aes(x = Group, y = Pathway, fill = Mean)) +
        ggplot2::geom_tile() + ggplot2::scale_fill_gradient2(low = "#2166ac", mid = "white", high = "#b2182b") +
        ggplot2::theme_bw() + ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 45, hjust = 1))
      plot_save(p, "Pathway_Mean_Score_By_Type", 12, max(6, length(sets) * 0.25))
    }
    interaction <- spatial_type_interactions(as.character(obj$Cell_Type_Confident), graph, cfg)
    interaction$Slice <- rep(sid, nrow(interaction))
    # 邻接富集不是相关系数，因此不应用|R|门槛；但原始P必须<0.05，星号再按照
    # BH校正FDR分为*、**和***。未满足P<0.05的结果不能进入显著结果解释。
    interaction$Significance <- ifelse(
      interaction$Status == "OK" & is.finite(interaction$p_two_sided) &
        interaction$p_two_sided < 0.05 & is.finite(interaction$q_BH) &
        interaction$q_BH < 0.001, "***",
      ifelse(
        interaction$Status == "OK" & is.finite(interaction$p_two_sided) &
          interaction$p_two_sided < 0.05 & is.finite(interaction$q_BH) &
          interaction$q_BH < 0.01, "**",
        ifelse(
          interaction$Status == "OK" & is.finite(interaction$p_two_sided) &
            interaction$p_two_sided < 0.05 & is.finite(interaction$q_BH) &
            interaction$q_BH < 0.05, "*", ""
        )
      )
    )
    write.csv(interaction, table_file("CellType_Adjacency_Enrichment"), row.names = FALSE)
    write.csv(as.data.frame(table(obj$Cell_Type_Confident)), table_file("CellType_Counts"), row.names = FALSE)
    interaction_all[[sid]] <- interaction
    if (nrow(interaction)) {
      mirrored <- interaction[interaction$Type_A != interaction$Type_B, , drop = FALSE]
      swap <- mirrored$Type_A; mirrored$Type_A <- mirrored$Type_B; mirrored$Type_B <- swap
      heat <- rbind(interaction, mirrored)
      p <- ggplot2::ggplot(heat, ggplot2::aes(x = Type_A, y = Type_B, fill = Z)) + ggplot2::geom_tile() +
        ggplot2::geom_text(ggplot2::aes(label = Significance)) +
        ggplot2::scale_fill_gradient2(low = "#2166ac", mid = "white", high = "#b2182b", na.value = "grey85") +
        ggplot2::theme_bw() + ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 45, hjust = 1)) +
        ggplot2::labs(x = NULL, y = NULL, title = "Spatial adjacency (not ligand-receptor communication)")
      plot_save(p, "CellType_Adjacency_Zscore", 12, 10)
    }
    saveRDS(obj, file.path(slice_out, "objects", paste0(sid, "_Spatial_Extended.rds")))
    objects[[sid]] <- obj
    summaries[[sid]] <- data.frame(Slice = sid, Spots = ncol(obj), Edges = nrow(graph$edges),
      Isolated_Spots = sum(graph$degree == 0), Components = length(unique(graph$component)),
      DE_Rows = nrow(de$table), SVG_Tested = sum(moran$Status == "OK"),
      Pathways_Scored = sum(scored$coverage$Status == "OK"), Interaction_Pairs = nrow(interaction))
  }
  write.csv(do.call(rbind, summaries), file.path(out, "Analysis_Status.csv"), row.names = FALSE)
  write.csv(do.call(rbind, pathway_all), file.path(out, "All_Slices_Pathway_Summary.csv"), row.names = FALSE)
  combined <- do.call(rbind, interaction_all)
  combined$q_BH_all_slices <- p.adjust(combined$p_two_sided, "BH")
  write.csv(combined, file.path(out, "All_Slices_Adjacency_Enrichment.csv"), row.names = FALSE)
  message("空间扩展分析完成：", out)
  invisible(objects)
}

if (!isTRUE(getOption("hcc.spatial.define_only"))) {
  # 跳过预处理时强制从磁盘读取，避免误用R会话中上次遗留的同名列表。
  sp_extended_list <- run_hcc_spatial_extensions(
    objects = if (isTRUE(getOption("hcc.spatial.skip_preprocessing"))) NULL else sp_annotated_list
  )
}


# ============================================================================
# 论文 Fig. 1B/C 风格空间图：H&E + 单细胞参考映射的空间细胞类型
# ============================================================================
# 目的：
#   1. 沿用前面由单细胞对象 ref_full 的 cell_type_final 传递得到的空间标签；
#   2. 每个样本上排展示 H&E 组织图，下排展示同一切片上的预测优势细胞类型；
#   3. 按 Responder 和 Non-responder 分组，复现论文 Fig. 1B/C 的信息结构；
#   4. 同时导出细胞类型 spot 比例和 Tumor/Immune/CAF/Other 汇总结果。
#
# 重要解释：
#   Visium 的一个 spot 通常包含多个细胞。这里绘制的是 TransferData 为每个 spot
#   预测的“优势细胞类型”，不是单细胞分辨率，也不是细胞比例解卷积结果。
#   论文原图使用空间表达聚类并结合 marker 与病理复核；本代码按照你的要求，
#   改用前面已经完成的单细胞参考映射结果。
#
# 论文与 GEO 样本对应关系：
#   GSM7661255 = HCC1-R，GSM7661256 = HCC2-R，GSM7661257 = HCC3-R，
#   GSM7661258 = HCC4-R，GSM7661259 = HCC5-NR，GSM7661260 = HCC6-NR，
#   GSM7661261 = HCC7-NR。

# ===================== 1. 参数设置 =====================
spatial_paper_cfg <- list(
  # 使用高置信标签。prediction.score.max <= spatial_cfg$confidence 的 spot
  # 已在前面的流程中标记为 Uncertain，并在图中显示为浅灰色。
  label_column = "Cell_Type_Confident",

  # 空间标签图上的 spot 大小与组织图透明度。
  # 如果真实切片上的 spot 太大或太小，只需修改这两个参数。
  spot_size_factor = 1.35,
  histology_alpha_under_spots = 0.28,

  # 输出目录位于空间数据根目录下，不覆盖前面的预处理和扩展结果。
  output_name = "Spatial_Paper_Style_Figure",

  # 正文双栏宽图：183 mm；高度根据两组样本自动计算。
  figure_width_mm = 183,
  figure_height_mm = 178,
  dpi = 600,

  # 若某个预期样本没有匹配到对象，TRUE 会立即停止并报告对象名称。
  # GSE238264 正常应包含7张切片，因此默认使用严格检查。
  require_all_seven_samples = TRUE
)


# ===================== 2. 固定样本信息表 =====================
# 此表是论文展示顺序和 GEO 样本编号之间的唯一映射来源。
# object_name 会在运行时根据对象名中的 GSM 编号、HCC编号或GEO标题自动填写。
spatial_paper_sample_table <- data.frame(
  gsm = paste0("GSM76612", 55:61),
  geo_title = c(
    "HCC-patient1-responder", "HCC-patient2-responder",
    "HCC-patient3-responder", "HCC-patient4-responder",
    "HCC-patient5-nonresponder", "HCC-patient6-nonresponder",
    "HCC-patient7-nonresponder"
  ),
  patient = c("HCC1-R", "HCC2-R", "HCC3-R", "HCC4-R",
              "HCC5-NR", "HCC6-NR", "HCC7-NR"),
  response = c(rep("Responders", 4), rep("Non-responders", 3)),
  display_order = seq_len(7),
  stringsAsFactors = FALSE
)


# ===================== 3. 辅助函数：匹配对象名与论文样本名 =====================
spatial_match_paper_samples <- function(objects, sample_table, strict = TRUE) {
  # 删除横线、下划线等符号并转成大写，使 HCC1-R、HCC1R、HCC_1_R 能统一匹配。
  normalize_name <- function(x) toupper(gsub("[^A-Za-z0-9]", "", x))

  object_names <- names(objects)
  if (is.null(object_names) || any(!nzchar(object_names)) || anyDuplicated(object_names)) {
    stop("空间对象列表必须使用唯一且非空的切片名称")
  }

  normalized_objects <- normalize_name(object_names)
  matched_names <- character(nrow(sample_table))

  for (i in seq_len(nrow(sample_table))) {
    # 优先使用唯一的 GSM 编号匹配；同时兼容 HCC1R 和 GEO 标题形式。
    candidate_keys <- normalize_name(c(
      sample_table$gsm[i],
      sample_table$patient[i],
      sample_table$geo_title[i]
    ))

    hit <- which(vapply(
      normalized_objects,
      function(object_name) any(vapply(
        candidate_keys,
        function(key) grepl(key, object_name, fixed = TRUE),
        logical(1)
      )),
      logical(1)
    ))

    if (length(hit) == 1L) {
      matched_names[i] <- object_names[hit]
    } else if (length(hit) > 1L) {
      stop(sample_table$patient[i], " 匹配到多个空间对象：",
           paste(object_names[hit], collapse = ", "))
    } else {
      matched_names[i] <- NA_character_
    }
  }

  sample_table$object_name <- matched_names

  if (strict && anyNA(sample_table$object_name)) {
    missing_patients <- sample_table$patient[is.na(sample_table$object_name)]
    stop(
      "以下论文样本未匹配到空间对象：", paste(missing_patients, collapse = ", "),
      "。当前对象名为：", paste(object_names, collapse = ", "),
      "。请检查解压后的文件夹名是否包含 GSM 编号或 HCC 样本编号。"
    )
  }

  # 非严格模式下只保留已匹配样本，但仍按论文顺序排列。
  sample_table <- sample_table[!is.na(sample_table$object_name), , drop = FALSE]
  sample_table[order(sample_table$display_order), , drop = FALSE]
}


# ===================== 4. 辅助函数：为细胞类型生成固定颜色 =====================
spatial_celltype_palette <- function(cell_types) {
  # 先给常见肝癌细胞类型指定固定颜色，保证所有切片颜色含义一致。
  preferred <- c(
    "Tumor Epithelial Cells" = "#0072B2",
    "Epithelial Cells" = "#56B4E9",
    "Hepatocytes" = "#E69F00",
    "Cholangiocytes" = "#CCB974",
    "HSCs" = "#009E73",
    "Fibroblasts" = "#55A868",
    "Endothelial Cells" = "#CC79A7",
    "Macrophages (TAM)" = "#D55E00",
    "B Cells" = "#F0C808",
    "T Cells" = "#8C564B",
    "CD4+T Cells" = "#9467BD",
    "CD8+T Cells" = "#C44E52",
    "NK Cells" = "#4C72B0",
    "Uncertain" = "#D3D3D3"
  )

  cell_types <- unique(as.character(cell_types))
  cell_types <- cell_types[!is.na(cell_types) & nzchar(cell_types)]

  # 未在 preferred 中列出的新细胞类型，用固定顺序的 HCL 色板自动补色。
  # 这样将来修改单细胞注释后，代码仍能运行，不会因颜色数量不足报错。
  unknown <- sort(setdiff(cell_types, names(preferred)))
  if (length(unknown)) {
    extra <- grDevices::hcl.colors(length(unknown), palette = "Dark 3")
    preferred <- c(preferred, stats::setNames(extra, unknown))
  }

  # 只返回真实出现的类别，并把 Uncertain 固定放在图例末尾。
  ordered <- c(intersect(names(preferred), setdiff(cell_types, "Uncertain")),
               intersect("Uncertain", cell_types))
  preferred[ordered]
}


# ===================== 5. 辅助函数：粗分 Tumor/Immune/CAF/Other =====================
spatial_broad_cell_class <- function(cell_type) {
  # 此粗分仅用于复现论文 Fig. 1D/E 的组成展示逻辑。
  # 如你的最终单细胞命名发生变化，应在这里补充或调整规则。
  result <- rep("Other", length(cell_type))

  result[grepl("T Cells|NK Cells|B Cells|Macrophage|Monocyte|Myeloid|Dendritic",
               cell_type, ignore.case = TRUE)] <- "Immune"
  result[grepl("HSC|Fibroblast|CAF", cell_type, ignore.case = TRUE)] <- "CAF"
  result[grepl("Tumor Epithelial|Epithelial Cells|Hepatocyte|Cholangiocyte",
               cell_type, ignore.case = TRUE)] <- "Tumor"
  result[is.na(cell_type) | cell_type == "Uncertain"] <- "Uncertain"

  factor(result, levels = c("Tumor", "Immune", "CAF", "Other", "Uncertain"))
}


# ===================== 6. 辅助函数：构建单个样本的 H&E 和空间标签图 =====================
spatial_make_sample_panels <- function(obj, patient_label, label_column,
                                       celltype_colors, cfg) {
  if (!label_column %in% colnames(obj[[]])) {
    stop(patient_label, " 缺少空间标签列：", label_column)
  }
  if (length(Images(obj)) != 1L) {
    stop(patient_label, " 必须且只能包含一张组织图像")
  }

  # 将所有切片的因子水平统一，使同一细胞类型在不同样本中保持相同颜色。
  obj[[label_column]] <- factor(
    as.character(obj[[]][[label_column]]),
    levels = names(celltype_colors)
  )

  # H&E 图：将空间点完全透明，仅保留组织图像。
  # pt.size.factor 使用接近0的正数，兼容不同 Seurat 版本的绘图检查。
  p_histology <- SpatialDimPlot(
    object = obj,
    group.by = label_column,
    pt.size.factor = 1e-06,
    alpha = c(0, 0),
    image.alpha = 1,
    crop = TRUE,
    combine = FALSE
  )[[1]] +
    NoLegend() +
    ggplot2::ggtitle(patient_label) +
    ggplot2::theme(
      plot.title = ggplot2::element_text(
        hjust = 0.5, size = 8, face = "plain", margin = ggplot2::margin(b = 1)
      ),
      plot.margin = ggplot2::margin(1, 1, 1, 1)
    )

  # 空间标签图：在淡化的 H&E 背景上覆盖单细胞参考映射标签。
  p_celltype <- SpatialDimPlot(
    object = obj,
    group.by = label_column,
    cols = celltype_colors,
    pt.size.factor = cfg$spot_size_factor,
    alpha = c(1, 1),
    image.alpha = cfg$histology_alpha_under_spots,
    crop = TRUE,
    stroke = 0,
    combine = FALSE
  )[[1]] +
    NoLegend() +
    ggplot2::theme(plot.margin = ggplot2::margin(1, 1, 1, 1))

  list(histology = p_histology, celltype = p_celltype, object = obj)
}


# ===================== 7. 主函数：生成论文式多样本空间图 =====================
run_hcc_spatial_paper_figure <- function(objects = NULL,
                                         base_cfg = spatial_cfg,
                                         cfg = spatial_paper_cfg,
                                         sample_table = spatial_paper_sample_table) {
  # 检查绘图和导出所需包。缺包时明确停止，不在分析过程中自动安装。
  packages <- c("Seurat", "ggplot2", "patchwork", "svglite", "ragg")
  missing_packages <- packages[
    !vapply(packages, requireNamespace, logical(1), quietly = TRUE)
  ]
  if (length(missing_packages)) {
    stop("论文式空间图缺少R包：", paste(missing_packages, collapse = ", "))
  }
  suppressPackageStartupMessages(library(Seurat))

  # 如果没有直接传入对象，则优先读取扩展分析对象；扩展对象不存在时读取修复版对象。
  # 两者都保留了前面单细胞参考映射得到的 Cell_Type_Confident 标签。
  if (is.null(objects)) {
    extended_pattern <- "_Spatial_Extended[.]rds$"
    extended_files <- list.files(
      file.path(base_cfg$root, base_cfg$output_root_name,
                "Spatial_Analysis_Extended"),
      pattern = extended_pattern,
      recursive = TRUE,
      full.names = TRUE
    )

    if (length(extended_files)) {
      object_names <- sub(extended_pattern, "", basename(extended_files))
      objects <- stats::setNames(lapply(extended_files, readRDS), object_names)
    } else {
      fixed_pattern <- "_Spatial_Annotated_Final[.]rds$"
      fixed_files <- list.files(
        file.path(base_cfg$root, base_cfg$output_root_name,
                  "Spatial_Analysis_Fixed", "objects"),
        pattern = fixed_pattern,
        full.names = TRUE
      )
      if (!length(fixed_files)) {
        stop("没有找到空间注释对象，请先运行前面的单细胞到空间标签映射流程")
      }
      object_names <- sub(fixed_pattern, "", basename(fixed_files))
      objects <- stats::setNames(lapply(fixed_files, readRDS), object_names)
    }
  }

  # 根据 GSM 编号/HCC编号自动恢复论文中的样本分组和排列顺序。
  matched_samples <- spatial_match_paper_samples(
    objects = objects,
    sample_table = sample_table,
    strict = cfg$require_all_seven_samples
  )
  if (!nrow(matched_samples)) stop("没有任何空间对象与论文样本表匹配")

  # 汇总所有切片真实出现的标签，以便创建全局一致的颜色和图例。
  all_cell_types <- unique(unlist(lapply(
    matched_samples$object_name,
    function(object_name) as.character(objects[[object_name]][[]][[cfg$label_column]])
  )))
  celltype_colors <- spatial_celltype_palette(all_cell_types)

  # 创建结构化输出目录。tables 存放可复核数据，plots 存放最终图。
  output_root <- file.path(base_cfg$root, base_cfg$output_root_name,
                           cfg$output_name)
  table_dir <- file.path(output_root, "tables")
  plot_dir <- file.path(output_root, "plots")
  dir.create(table_dir, recursive = TRUE, showWarnings = FALSE)
  dir.create(plot_dir, recursive = TRUE, showWarnings = FALSE)

  # 保存本次实际使用的样本映射和颜色，保证图形可追溯。
  utils::write.csv(matched_samples,
                   file.path(table_dir, "Sample_Group_Mapping.csv"), row.names = FALSE)
  utils::write.csv(
    data.frame(Cell_Type = names(celltype_colors), Color = unname(celltype_colors)),
    file.path(table_dir, "CellType_Color_Mapping.csv"), row.names = FALSE
  )

  sample_panels <- vector("list", nrow(matched_samples))
  names(sample_panels) <- matched_samples$patient
  fine_composition <- list()

  for (i in seq_len(nrow(matched_samples))) {
    patient <- matched_samples$patient[i]
    object_name <- matched_samples$object_name[i]
    obj <- objects[[object_name]]

    panels <- spatial_make_sample_panels(
      obj = obj,
      patient_label = patient,
      label_column = cfg$label_column,
      celltype_colors = celltype_colors,
      cfg = cfg
    )
    sample_panels[[patient]] <- panels

    # 每个 spot 计数一次，输出细胞类型的 spot 数和样本内比例。
    # 这里的 proportion 是“优势预测标签 spot 比例”，不是估计细胞比例。
    labels <- as.character(panels$object[[]][[cfg$label_column]])
    type_count <- as.data.frame(table(labels), stringsAsFactors = FALSE)
    colnames(type_count) <- c("Cell_Type", "Spot_Count")
    type_count$Patient <- patient
    type_count$Response <- matched_samples$response[i]
    type_count$Spot_Proportion <- type_count$Spot_Count / sum(type_count$Spot_Count)
    fine_composition[[patient]] <- type_count
  }

  fine_composition <- do.call(rbind, fine_composition)
  rownames(fine_composition) <- NULL
  fine_composition$Patient <- factor(
    fine_composition$Patient,
    levels = matched_samples$patient
  )
  utils::write.csv(fine_composition,
                   file.path(table_dir, "Fine_CellType_Spot_Composition.csv"),
                   row.names = FALSE)

  # 创建自定义共享图例。图例包含整个队列出现的所有类型，不受单个样本缺失类型影响。
  # 这里直接绘制图例点和文字，不提取 ggplot guide grob，以提高矢量PDF中文字的兼容性。
  legend_data <- data.frame(
    Cell_Type = factor(names(celltype_colors), levels = names(celltype_colors)),
    x = 0,
    y = rev(seq_along(celltype_colors))
  )
  shared_legend <- ggplot2::ggplot(
    legend_data,
    ggplot2::aes(x = x, y = y)
  ) +
    ggplot2::geom_point(
      ggplot2::aes(colour = Cell_Type), size = 2.2, show.legend = FALSE
    ) +
    ggplot2::geom_text(
      ggplot2::aes(label = Cell_Type),
      x = 0.18, hjust = 0, size = 2.1, family = "Arial"
    ) +
    ggplot2::scale_colour_manual(values = celltype_colors, drop = FALSE) +
    ggplot2::coord_cartesian(
      xlim = c(-0.08, 2.8),
      ylim = c(0.5, length(celltype_colors) + 0.5),
      clip = "off"
    ) +
    ggplot2::theme_void(base_size = 7) +
    ggplot2::theme(plot.margin = ggplot2::margin(4, 1, 4, 1))

  # 按论文顺序生成一个分组面板：第一行H&E，第二行细胞类型空间图。
  make_response_block <- function(response_name) {
    patients <- matched_samples$patient[matched_samples$response == response_name]
    if (!length(patients)) return(NULL)

    histology_row <- lapply(patients, function(x) sample_panels[[x]]$histology)
    celltype_row <- lapply(patients, function(x) sample_panels[[x]]$celltype)

    # 先创建严格的2行样本矩阵。H&E 与空间标签图使用完全相同的列顺序。
    panel_grid <- patchwork::wrap_plots(
      plotlist = c(histology_row, celltype_row),
      ncol = length(patients),
      nrow = 2,
      byrow = TRUE
    )

    # 使用一个独立标题条，避免嵌套 patchwork 时 plot_annotation 标题被外层布局丢弃。
    title_strip <- ggplot2::ggplot() +
      ggplot2::annotate(
        "text", x = 0.5, y = 0.5, label = toupper(response_name),
        size = 3.0, fontface = "bold", family = "Arial"
      ) +
      ggplot2::xlim(0, 1) +
      ggplot2::ylim(0, 1) +
      ggplot2::theme_void() +
      ggplot2::theme(
        plot.background = ggplot2::element_rect(
          fill = "#F4F4F4", colour = "#9A9A9A", linewidth = 0.5
        ),
        plot.margin = ggplot2::margin(1, 2, 1, 2)
      )

    # wrap_elements 保留标题条和样本矩阵在外层拼图中的相对布局。
    block <- title_strip / panel_grid +
      patchwork::plot_layout(heights = c(0.07, 1))

    list(
      block = patchwork::wrap_elements(full = block),
      panel_grid = panel_grid
    )
  }

  responder_result <- make_response_block("Responders")
  nonresponder_result <- make_response_block("Non-responders")
  available_blocks <- Filter(
    Negate(is.null),
    lapply(list(responder_result, nonresponder_result), function(x) {
      if (is.null(x)) NULL else x$block
    })
  )
  figure_body <- patchwork::wrap_plots(available_blocks, ncol = 1)

  # 将共享图例放在右侧；主图保留绝大多数宽度。
  final_figure <- figure_body |
    shared_legend +
    patchwork::plot_layout(widths = c(1, 0.24))

  width_in <- cfg$figure_width_mm / 25.4
  height_in <- cfg$figure_height_mm / 25.4
  figure_stem <- file.path(plot_dir, "HCC_Response_HE_and_scRNA_Mapped_CellTypes")

  # PDF/SVG 保留矢量文字与点；TIFF 使用600 dpi，适合投稿或排版。
  grDevices::cairo_pdf(
    paste0(figure_stem, ".pdf"),
    width = width_in,
    height = height_in,
    family = "Arial"
  )
  print(final_figure)
  grDevices::dev.off()

  svglite::svglite(
    paste0(figure_stem, ".svg"),
    width = width_in,
    height = height_in
  )
  print(final_figure)
  grDevices::dev.off()

  ragg::agg_tiff(
    paste0(figure_stem, ".tiff"),
    width = width_in,
    height = height_in,
    units = "in",
    res = cfg$dpi,
    compression = "lzw"
  )
  print(final_figure)
  grDevices::dev.off()

  # ===================== 8. 生成粗分类组成图和表 =====================
  broad_rows <- lapply(seq_len(nrow(fine_composition)), function(i) {
    data.frame(
      Patient = fine_composition$Patient[i],
      Response = fine_composition$Response[i],
      Broad_Class = spatial_broad_cell_class(fine_composition$Cell_Type[i]),
      Spot_Count = fine_composition$Spot_Count[i]
    )
  })
  broad_composition <- do.call(rbind, broad_rows)
  broad_composition <- stats::aggregate(
    Spot_Count ~ Patient + Response + Broad_Class,
    data = broad_composition,
    FUN = sum,
    drop = FALSE
  )
  # aggregate(drop = FALSE) 可能为未出现的因子组合生成 NA 行；明确删除这些空组合。
  broad_composition <- broad_composition[
    !is.na(broad_composition$Spot_Count) & broad_composition$Spot_Count > 0,
    , drop = FALSE
  ]
  broad_composition$Spot_Proportion <- ave(
    broad_composition$Spot_Count,
    broad_composition$Patient,
    FUN = function(x) x / sum(x)
  )
  utils::write.csv(broad_composition,
                   file.path(table_dir, "Broad_CellClass_Spot_Composition.csv"),
                   row.names = FALSE)

  broad_colors <- c(
    "Tumor" = "#4C78A8", "Immune" = "#59A14F", "CAF" = "#F28E2B",
    "Other" = "#B07AA1", "Uncertain" = "#D3D3D3"
  )
  p_composition <- ggplot2::ggplot(
    broad_composition,
    ggplot2::aes(x = Patient, y = Spot_Proportion, fill = Broad_Class)
  ) +
    ggplot2::geom_col(width = 0.78, colour = "white", linewidth = 0.15) +
    ggplot2::facet_grid(. ~ Response, scales = "free_x", space = "free_x") +
    ggplot2::scale_fill_manual(values = broad_colors, drop = FALSE) +
    ggplot2::scale_y_continuous(
      limits = c(0, 1),
      breaks = seq(0, 1, 0.25),
      labels = function(x) paste0(round(100 * x), "%"),
      expand = c(0, 0)
    ) +
    ggplot2::labs(
      x = NULL,
      y = "Dominant-label spot proportion",
      fill = NULL
    ) +
    ggplot2::theme_classic(base_size = 7, base_family = "Arial") +
    ggplot2::theme(
      strip.background = ggplot2::element_blank(),
      strip.text = ggplot2::element_text(face = "bold", size = 8),
      axis.text.x = ggplot2::element_text(angle = 45, hjust = 1),
      legend.position = "right"
    )

  composition_stem <- file.path(plot_dir, "HCC_Response_Broad_CellClass_Composition")
  ggplot2::ggsave(
    paste0(composition_stem, ".pdf"),
    plot = p_composition,
    width = 160 / 25.4,
    height = 75 / 25.4,
    device = grDevices::cairo_pdf
  )
  ragg::agg_tiff(
    paste0(composition_stem, ".tiff"),
    width = 160 / 25.4,
    height = 75 / 25.4,
    units = "in",
    res = cfg$dpi,
    compression = "lzw"
  )
  print(p_composition)
  grDevices::dev.off()

  message("论文式 H&E + 单细胞映射空间图已输出至：", plot_dir)
  invisible(list(
    figure = final_figure,
    responder_block = if (is.null(responder_result)) NULL else responder_result$block,
    nonresponder_block = if (is.null(nonresponder_result)) NULL else nonresponder_result$block,
    responder_grid = if (is.null(responder_result)) NULL else responder_result$panel_grid,
    nonresponder_grid = if (is.null(nonresponder_result)) NULL else nonresponder_result$panel_grid,
    sample_panels = sample_panels,
    composition_plot = p_composition,
    sample_mapping = matched_samples,
    fine_composition = fine_composition,
    broad_composition = broad_composition,
    colors = celltype_colors
  ))
}


# ===================== 9. 自动运行 =====================
# 正常执行空间分析段时，在前面的映射/扩展流程完成后自动生成论文式图片。
# 在语法或函数单元测试中设置 options(hcc.spatial.define_only = TRUE) 可只定义函数。
if (!isTRUE(getOption("hcc.spatial.define_only"))) {
  spatial_paper_figure_result <- run_hcc_spatial_paper_figure(
    objects = if (exists("sp_extended_list")) sp_extended_list else NULL,
    base_cfg = spatial_cfg,
    cfg = spatial_paper_cfg,
    sample_table = spatial_paper_sample_table
  )
}

# ============================================================================
# 精简版：用于HCC通路串扰论文A-F大图的必要空间转录组分析
# 精简日期：2026-09-16
# ============================================================================
# 保留结果：
# A/B 由前一节 run_hcc_spatial_paper_figure() 生成；本节生成图C-F所需结果：
# C  7位患者的通路程序 Moran's I 热图；
# D  HCC1-R、HCC6-NR 的全部CellChat细胞类型marker空间图；
# E  全部7张切片的TP53/CTNNB1/GPC3/MYC/FOXM1/TOP2A空间表达；
# F  全部7张切片的MSigDB标准WNT、PI3K/AKT/mTOR、KRAS/MAPK代理、
#    TGF-beta、EMT及Reactome Hippo通路空间分布，并采用跨切片共享色标。
#
# 统计边界：Moran's I衡量同一程序在空间邻近spot中的自相关，不是两个变量的
# Pearson/Spearman相关系数，因此不套用|R|>0.30门槛。星号仅在原始置换P<0.05
# 且BH-FDR<0.05时显示：* FDR<0.05，** FDR<0.01，*** FDR<0.001。
# 所有切片使用共享色标，但颜色差异仍是描述性比较；正式R/NR结论必须使用
# 4例应答者和3例无应答者的患者层统计，不能把spot当作独立生物学重复。

spatial_manuscript_cfg <- list(
  output_name = "Spatial_Manuscript_Integration",
  label_column = "Cell_Type_Confident",
  tumor_label = "Tumor Epithelial Cells",
  seed = 123L,
  min_signature_genes = 4L,
  spatial_permutations = 999L,
  figure_width_mm = 183,
  dpi = 600,
  # 同一基因或通路在7张切片中共用一个色标。使用全队列1%和99%分位作为
  # 下、上限，既保证跨切片可比，也避免极少数异常spot压缩主体颜色范围。
  shared_scale_quantiles = c(0.01, 0.99),
  marker_roi = list(
    enabled = TRUE,
    cellchat_object_relative_path = file.path(
      "Total cell chat", "HCC_Full_Immune_Tumor_CellChat_Final.rds"
    ),
    cellchat_label_column = "fine_celltype",
    tumor_reference_label = "Tumor Epithelial_cells",
    hepatocyte_reference_label = "Hepatocytes",
    min_reference_cells_per_type = 10L,
    min_pct = 0.20,
    min_log2fc = 0.25,
    min_pct_difference = 0.10,
    max_markers_per_class = 50L,
    min_marker_genes_in_spatial = 5L,
    min_detected_fraction = 0.10,
    minimum_top_score = 0,
    minimum_score_margin = 0.25,
    core_quantile = 0.75,
    strong_quantile = 0.90,
    graph_k = 6L,
    graph_radius_spacing = 1.5,

    # 图D专用的参考论文marker补充规则。
    # Zhang et al. (Genome Medicine, 2023; GSE238264)先对Visium数据进行
    # Harmony-Leiden聚类，再根据cluster marker和病理区域将空间簇归为肿瘤、
    # CAF和免疫等大类。论文没有提供单细胞分辨率的真实细胞身份，因此这里
    # 只用论文报道的marker支持“自己的marker最优类别”，不单独强行定类。
    paper_marker_rescue = list(
      enabled = TRUE,
      # 肿瘤/肝样空间簇marker来自论文Fig. 1B/C及正文举例；CAF和免疫marker
      # 来自正文对COL1A1/COL3A1/VIM及B细胞marker的描述。
      broad_markers = list(
        Tumor_Hepatic = c(
          "PRSS1", "SAA1", "CYP2E1", "MALAT1", "MT-ND2", "APOA1",
          "AFP", "HP", "HBA2", "MMP7", "H19", "TF", "IGF2", "WNK4"
        ),
        CAF_Stromal = c("COL1A1", "COL3A1", "VIM"),
        Immune = c(
          "IGLC2", "IGHG3", "CD79A", "MS4A1", "CD74", "HLA-DRA",
          "PAX5", "CIITA"
        )
      ),
      min_genes_per_broad_class = 2L,
      # 原自有marker高置信阈值仍为0.25。只有原本Uncertain的spot可使用较低的
      # 0.05 margin，并且必须同时得到论文大类marker的一致支持。
      minimum_own_score_margin = 0.05,
      minimum_paper_score = 0,
      minimum_paper_margin = 0.10
    )
  ),
  hub_genes = c("TP53", "CTNNB1", "GPC3", "MYC", "FOXM1", "TOP2A"),
  # 通路基因由spatial_msigdb_standard_pathways()从msigdbr读取。
  # 此处只保留论文六个hub基因的自定义集合，不再手工编写通路marker。
  signatures = list(
    Crosstalk_Core_Hubs = c("TP53", "CTNNB1", "GPC3", "MYC", "FOXM1", "TOP2A")
  ),
  hdwgcna_modules = c("TumorEpi_MOD1", "TumorEpi_MOD5"),
  hdwgcna_top_genes = 50L
)


# 统一绘图主题；Arial和小字号适合双栏论文图，后续拼图时保持视觉一致。
spatial_manuscript_theme <- function(base_size = 7) {
  ggplot2::theme_classic(base_size = base_size, base_family = "Arial") +
    ggplot2::theme(
      strip.background = ggplot2::element_blank(),
      strip.text = ggplot2::element_text(face = "bold"),
      plot.title = ggplot2::element_text(size = base_size + 1, face = "bold"),
      panel.grid = ggplot2::element_blank()
    )
}


# 同时导出PDF、SVG和600 dpi TIFF。PDF/SVG用于排版，TIFF用于期刊投稿。
spatial_manuscript_save_plot <- function(plot, stem, width_mm = 183,
                                         height_mm = 110, dpi = 600, ...) {
  width_in <- width_mm / 25.4
  height_in <- height_mm / 25.4
  grDevices::cairo_pdf(paste0(stem, ".pdf"), width = width_in, height = height_in,
                       family = "Arial")
  print(plot)
  grDevices::dev.off()
  svglite::svglite(paste0(stem, ".svg"), width = width_in, height = height_in)
  print(plot)
  grDevices::dev.off()
  ragg::agg_tiff(paste0(stem, ".tiff"), width = width_in, height = height_in,
                 units = "in", res = dpi, compression = "lzw")
  print(plot)
  grDevices::dev.off()
}


# 提取基因表达或metadata评分。基因从Spatial assay的data layer读取，通路
# 评分直接从metadata读取；返回值顺序始终与spot barcode一致。
spatial_manuscript_feature_values <- function(obj, feature) {
  if (feature %in% colnames(obj[[]])) {
    return(as.numeric(obj[[]][[feature]]))
  }
  expression <- Seurat::GetAssayData(obj, assay = "Spatial", layer = "data")
  if (!feature %in% rownames(expression)) return(numeric())
  as.numeric(expression[feature, , drop = TRUE])
}


# 汇总全部7张切片后，为每个特征单独计算一个全局色标。同一特征在不同切片
# 使用完全相同的Min/Max；不同基因之间允许不同范围，避免低表达基因被高表达
# 基因的范围压缩。输出表同时作为论文作图的色标审计记录。
spatial_manuscript_shared_limits <- function(objects, features,
                                             probs = c(0.01, 0.99)) {
  rows <- lapply(features, function(feature) {
    values <- unlist(lapply(objects, spatial_manuscript_feature_values,
                            feature = feature), use.names = FALSE)
    values <- values[is.finite(values)]
    if (!length(values)) {
      return(data.frame(Feature = feature, Shared_Min = NA_real_,
                        Shared_Max = NA_real_))
    }
    limits <- as.numeric(stats::quantile(values, probs = probs, na.rm = TRUE,
                                         names = FALSE, type = 7))
    if (limits[1] == limits[2]) limits <- range(values, na.rm = TRUE)
    if (limits[1] == limits[2]) limits <- limits + c(-0.01, 0.01)
    data.frame(Feature = feature, Shared_Min = limits[1], Shared_Max = limits[2])
  })
  do.call(rbind, rows)
}


# 按全队列共享范围绘制单张切片的多特征空间图。每个特征逐一绘制后再拼接，
# 这样相同基因/通路跨切片共享色标，而同一张图内不同特征不会被错误地强制
# 使用同一个数值范围。
spatial_manuscript_shared_scale_plot <- function(obj, features, limits,
                                                 ncol = 3L) {
  plot_list <- lapply(features, function(feature) {
    one_limit <- limits[limits$Feature == feature, , drop = FALSE]
    if (!nrow(one_limit) || !all(is.finite(unlist(one_limit[1, c(
      "Shared_Min", "Shared_Max"
    )])))) return(NULL)
    Seurat::SpatialFeaturePlot(
      obj, features = feature,
      min.cutoff = one_limit$Shared_Min[1],
      max.cutoff = one_limit$Shared_Max[1],
      combine = TRUE
    ) +
      ggplot2::ggtitle(sub("^ManuscriptScore_", "", feature))
  })
  plot_list <- Filter(Negate(is.null), plot_list)
  if (!length(plot_list)) return(NULL)
  patchwork::wrap_plots(plot_list, ncol = ncol)
}


# 用户指定：原始P必须<0.05；星号级别由BH-FDR决定。
spatial_manuscript_significance_stars <- function(fdr, p_value) {
  eligible <- is.finite(fdr) & is.finite(p_value) & p_value < 0.05
  stars <- rep("", length(fdr))
  stars[eligible & fdr < 0.05] <- "*"
  stars[eligible & fdr < 0.01] <- "**"
  stars[eligible & fdr < 0.001] <- "***"
  stars
}

spatial_manuscript_gene_sets <- function(cfg, base_cfg) {
  # 六个hub基因仍来自本论文；通路部分全部从MSigDB标准集合实时读取，
  # 避免手工marker列表与数据库定义不一致。
  msigdb_result <- spatial_msigdb_standard_pathways()
  sets <- c(cfg$signatures, msigdb_result$sets)
  source_rows <- list(data.frame(
    Signature = names(cfg$signatures),
    Source = "Manuscript_defined_six_hub_genes",
    Requested_Genes = lengths(cfg$signatures),
    MSigDB_Name = NA_character_,
    Collection = "Manuscript-defined",
    stringsAsFactors = FALSE
  ))
  msigdb_sources <- msigdb_result$sources
  msigdb_sources$Source <- "MSigDB_standard_gene_set"
  source_rows[[2L]] <- msigdb_sources[
    , c("Signature", "Source", "Requested_Genes", "MSigDB_Name", "Collection")
  ]

  # 单细胞代码把 hdWGCNA 结果保存到单细胞根目录的 hdWGCNA/tables 下。
  single_cell_root <- dirname(base_cfg$reference)
  module_file <- file.path(single_cell_root, "hdWGCNA", "tables",
                           "Gene_Module_Assignment.csv")

  if (file.exists(module_file)) {
    module_table <- utils::read.csv(module_file, check.names = FALSE,
                                    stringsAsFactors = FALSE)
    gene_column <- intersect(c("gene_name", "gene", "Gene"), colnames(module_table))
    module_column <- intersect(c("module", "Module"), colnames(module_table))

    if (length(gene_column) && length(module_column)) {
      gene_column <- gene_column[[1]]
      module_column <- module_column[[1]]

      for (module_name in cfg$hdwgcna_modules) {
        module_subset <- module_table[
          as.character(module_table[[module_column]]) == module_name,
          , drop = FALSE
        ]
        if (!nrow(module_subset)) next

        # 优先按照对应模块的 kME 从高到低选择枢纽基因；无 kME 列时保留表中顺序。
        kme_column <- paste0("kME_", module_name)
        if (kme_column %in% colnames(module_subset)) {
          module_subset <- module_subset[
            order(module_subset[[kme_column]], decreasing = TRUE, na.last = TRUE),
            , drop = FALSE
          ]
        }
        genes <- unique(as.character(module_subset[[gene_column]]))
        genes <- genes[!is.na(genes) & nzchar(genes)]
        genes <- head(genes, cfg$hdwgcna_top_genes)
        if (!length(genes)) next

        signature_name <- paste0("hdWGCNA_", module_name)
        sets[[signature_name]] <- genes
        source_rows[[length(source_rows) + 1L]] <- data.frame(
          Signature = signature_name,
          Source = "Single_cell_hdWGCNA_top_kME",
          Requested_Genes = length(genes),
          MSigDB_Name = NA_character_,
          Collection = "Single-cell hdWGCNA",
          stringsAsFactors = FALSE
        )
      }
    } else {
      warning("hdWGCNA模块表缺少 gene_name/module 列，跳过模块空间投射", call. = FALSE)
    }
  } else {
    message("未找到 hdWGCNA 模块分配表；本次继续分析论文预定义通路签名")
  }

  list(sets = sets, sources = do.call(rbind, source_rows), module_file = module_file)
}

spatial_manuscript_score_signatures <- function(obj, sets, cfg) {
  DefaultAssay(obj) <- "Spatial"
  if (inherits(obj[["Spatial"]], "Assay5")) {
    # JoinLayers实际由SeuratObject导出；显式命名空间可兼容未重新导出该函数的Seurat版本。
    obj <- SeuratObject::JoinLayers(obj, assay = "Spatial")
  }

  # 使用同一 LogNormalize 参数处理所有样本；得分是签名内基因的平均 log-normalized 表达。
  obj <- NormalizeData(obj, assay = "Spatial", normalization.method = "LogNormalize",
                       scale.factor = 10000, verbose = FALSE)
  expression <- GetAssayData(obj, assay = "Spatial", layer = "data")
  score_columns <- paste0("ManuscriptScore_", make.names(names(sets), unique = TRUE))
  coverage <- vector("list", length(sets))

  for (i in seq_along(sets)) {
    matched <- intersect(unique(sets[[i]]), rownames(expression))
    status <- if (length(matched) >= cfg$min_signature_genes) "OK" else
      "Insufficient_Gene_Coverage"

    score <- rep(NA_real_, ncol(obj))
    if (status == "OK") {
      score <- Matrix::colMeans(expression[matched, , drop = FALSE])
    }
    obj[[score_columns[[i]]]] <- score

    coverage[[i]] <- data.frame(
      Signature = names(sets)[[i]],
      Score_Column = score_columns[[i]],
      Requested_Genes = length(unique(sets[[i]])),
      Matched_Genes = length(matched),
      Coverage = length(matched) / max(1L, length(unique(sets[[i]]))),
      Matched_Symbols = paste(matched, collapse = ";"),
      Missing_Symbols = paste(setdiff(unique(sets[[i]]), matched), collapse = ";"),
      Status = status,
      stringsAsFactors = FALSE
    )
  }

  list(object = obj, coverage = do.call(rbind, coverage))
}

spatial_manuscript_moran <- function(obj, graph, coverage, cfg) {
  # 目的：判断论文定义的枢纽和通路程序是否形成空间聚集区域，而不是在切片上
  # 随机散布。每次置换只打乱同一张切片内的得分，因此不会把不同患者的 spot
  # 混成生物学重复。
  edges <- graph$edges
  if (is.null(edges) || !nrow(edges)) return(data.frame())

  moran_one <- function(values) {
    valid <- is.finite(values)
    edge_valid <- valid[edges$i] & valid[edges$j]
    if (sum(valid) < 10L || !any(edge_valid)) return(NA_real_)
    centered <- values - mean(values[valid])
    denominator <- sum(centered[valid]^2)
    if (!is.finite(denominator) || denominator <= 0) return(NA_real_)

    # graph$edges 每条无向边只保存一次。Moran's I 公式通常把两个方向都计入，
    # 因此分子和总权重同时乘2；两者抵消，但在此显式写出以便审计。
    numerator <- 2 * sum(centered[edges$i[edge_valid]] *
                           centered[edges$j[edge_valid]])
    total_weight <- 2 * sum(edge_valid)
    sum(valid) / total_weight * numerator / denominator
  }

  results <- lapply(seq_len(nrow(coverage)), function(i) {
    score_column <- coverage$Score_Column[i]
    values <- as.numeric(obj[[]][[score_column]])
    observed <- moran_one(values)
    if (coverage$Status[i] != "OK" || !is.finite(observed)) {
      return(data.frame(
        Signature = coverage$Signature[i], N_Spots = sum(is.finite(values)),
        Moran_I = observed, Expected_I = NA_real_, P_Spatial_Clustering = NA_real_,
        Status = "Score_or_Graph_Not_Informative", stringsAsFactors = FALSE
      ))
    }

    # 置换零模型保留该切片的得分分布和空间图结构，仅打破“哪个 spot 取哪个值”。
    # P值检验正向空间聚集；加1校正避免有限置换得到0。
    null_i <- replicate(cfg$spatial_permutations, moran_one(sample(values)))
    null_i <- null_i[is.finite(null_i)]
    data.frame(
      Signature = coverage$Signature[i], N_Spots = sum(is.finite(values)),
      Moran_I = observed,
      Expected_I = if (length(null_i)) mean(null_i) else NA_real_,
      P_Spatial_Clustering = if (length(null_i)) {
        (1 + sum(null_i >= observed - 1e-12)) / (1 + length(null_i))
      } else NA_real_,
      Status = if (length(null_i)) "OK" else "No_Valid_Permutations",
      stringsAsFactors = FALSE
    )
  })
  result <- do.call(rbind, results)
  result$Q_BH_Within_Sample <- p.adjust(result$P_Spatial_Clustering, method = "BH")
  result
}


# ===================== 10B. 六个枢纽与其他通路的非重叠空间耦合 =====================

spatial_manuscript_recurrence_summary <- function(
    data, feature_column, value_column, expected_patients = 7L) {
  # 每张切片先产生一个效应值，再在患者层面统计方向是否一致。
  # 精确二项检验的原假设为正、负方向各占50%；它回答“该空间关系是否在多数患者
  # 中同向出现”，不会因为某张切片 spot 特别多而获得更大权重。
  empty_result <- data.frame(
    Feature = character(), N_Patients = integer(), N_Positive = integer(),
    N_Negative = integer(), Median_Effect = numeric(),
    Exact_Sign_P_TwoSided = numeric(), Status = character(), Q_BH = numeric(),
    stringsAsFactors = FALSE
  )
  if (!is.data.frame(data) || !nrow(data) ||
      !all(c(feature_column, value_column) %in% colnames(data))) {
    return(empty_result)
  }
  features <- unique(as.character(data[[feature_column]]))
  rows <- lapply(features, function(feature) {
    values <- as.numeric(data[data[[feature_column]] == feature, value_column])
    values <- values[is.finite(values) & values != 0]
    n_positive <- sum(values > 0)
    n_negative <- sum(values < 0)
    n_used <- length(values)
    p_two_sided <- if (n_used == expected_patients) {
      stats::binom.test(n_positive, n_used, p = 0.5,
                        alternative = "two.sided")$p.value
    } else NA_real_
    data.frame(
      Feature = feature, N_Patients = n_used, N_Positive = n_positive,
      N_Negative = n_negative,
      Median_Effect = if (n_used) stats::median(values) else NA_real_,
      Exact_Sign_P_TwoSided = p_two_sided,
      Status = if (n_used == expected_patients) "OK_All_7_Patients" else
        "Insufficient_Patients",
      stringsAsFactors = FALSE
    )
  })
  result <- do.call(rbind, rows)
  result$Q_BH <- p.adjust(result$Exact_Sign_P_TwoSided, method = "BH")
  result
}


# ===================== 10D. 枢纽高表达上皮生态位的空间邻接 =====================

# ===================== 14. 用前面单细胞 marker 精炼空间肿瘤区域 =====================
# 分析目的：
#   当前 Cell_Type_Confident 是每个 Visium spot 的“最高分细胞类型”，而一个 spot
#   往往包含多个细胞。直接把最高分为 Tumor Epithelial Cells 的 spot 当作全部肿瘤区，
#   会遗漏混合肿瘤 spot，也可能受参考细胞数量和标签竞争影响。本模块直接读取前面
#   CellChat 最终对象中的全部 fine_celltype，为每一种细胞类型重新计算特异 marker，
#   并让全部类别在每个 spot 上竞争。只有肿瘤上皮分数胜过所有非肿瘤类别且具有局部
#   空间连续性时，才定义为高置信核心肿瘤区。
#
# 统计与生物学边界：
#   1. 这是“单细胞 marker 支持的转录学肿瘤区域”，不能写成病理医师确认的肿瘤边界。
#   2. 用于论文串扰检验的六个枢纽及通路基因会从区域 marker 中排除，避免先用这些
#      基因定义肿瘤区、再证明同一批基因在肿瘤区富集的循环论证。
#   3. Core_Tumor 用于肿瘤子集统计；Boundary_Mixed 只表示混合或边缘 spot，不纳入
#      高置信肿瘤 pseudobulk。原始 Cell_Type_Confident 始终保留供审计。

spatial_marker_reference_markers <- function(reference_file, cfg, table_dir) {
  # 输入：前面单细胞分析保存的 Seurat 对象和 CellChat 最终对象。
  # 输出：所有 CellChat 细胞类型的 marker、完整差异表和筛选参数审计表。
  # FindMarkers 会遵循当前 future 并行计划。若 RStudio 会话使用 multisession，
  # Seurat 会尝试把数百MB表达矩阵复制到每个 worker，触发默认500 MiB限制并造成
  # 额外内存占用。因此本函数强制顺序执行，并把临时上限提高到15 GiB；函数结束
  # 或中途报错时，on.exit 会恢复用户进入本函数前的 future 计划和全局选项。
  previous_future_max_size <- getOption("future.globals.maxSize")
  options(future.globals.maxSize = 15 * 1024^3)
  on.exit(
    options(future.globals.maxSize = previous_future_max_size),
    add = TRUE
  )
  if (requireNamespace("future", quietly = TRUE)) {
    previous_future_plan <- future::plan()
    future::plan("sequential")
    on.exit(future::plan(previous_future_plan), add = TRUE)
  }

  if (!file.exists(reference_file)) {
    stop("marker 肿瘤区域定义找不到单细胞参考对象：", reference_file)
  }
  reference <- readRDS(reference_file)
  if (!inherits(reference, "Seurat") || !"RNA" %in% Seurat::Assays(reference)) {
    stop("单细胞参考必须是包含 RNA assay 的 Seurat 对象")
  }

  marker_cfg <- cfg$marker_roi

  # CellChat 最终对象保存了真正用于通讯计算的 fine_celltype。通过细胞 barcode
  # 把该分组严格回填到单细胞参考对象，保证空间 marker 字典与 CellChat 的发送者、
  # 接收者类别逐字一致。若对象或字段缺失则停止，不能静默退回较粗的 cell_type_final。
  cellchat_file <- file.path(dirname(reference_file),
                             marker_cfg$cellchat_object_relative_path)
  if (!file.exists(cellchat_file)) {
    stop(
      "找不到前面 CellChat 分析保存的最终对象：", cellchat_file,
      "\n请先运行 CellChat 部分并生成 HCC_Full_Immune_Tumor_CellChat_Final.rds"
    )
  }
  if (!requireNamespace("CellChat", quietly = TRUE)) {
    stop("读取 CellChat 最终对象需要安装 CellChat R 包")
  }
  cellchat_object <- readRDS(cellchat_file)
  cellchat_meta <- cellchat_object@meta
  label_column <- marker_cfg$cellchat_label_column
  if (!label_column %in% colnames(cellchat_meta)) {
    stop("CellChat 最终对象的 meta 缺少分组列：", label_column)
  }
  if (is.null(rownames(cellchat_meta)) || anyDuplicated(rownames(cellchat_meta))) {
    stop("CellChat meta 的细胞 barcode 缺失或重复，无法安全回填到单细胞参考")
  }
  matched_index <- match(colnames(reference), rownames(cellchat_meta))
  labels <- as.character(cellchat_meta[[label_column]][matched_index])
  names(labels) <- colnames(reference)
  matched_fraction <- mean(!is.na(labels) & nzchar(trimws(labels)))
  if (!is.finite(matched_fraction) || matched_fraction < 0.90) {
    stop("单细胞参考与 CellChat 对象的 barcode 匹配率不足90%：",
         round(100 * matched_fraction, 2), "%")
  }
  reference$CellChat_Marker_Type <- labels
  valid_cells <- colnames(reference)[!is.na(labels) & nzchar(trimws(labels))]
  reference <- subset(reference, cells = valid_cells)

  # CellChat 的 filterCommunication 使用 min.cells=10；空间 marker 字典沿用相同
  # 下限。低于该数量的类别不具有稳定的细胞类型 marker，单独写入审计表而不强行评分。
  cell_type_counts <- table(as.character(reference$CellChat_Marker_Type))
  cell_types <- names(cell_type_counts)[
    cell_type_counts >= marker_cfg$min_reference_cells_per_type
  ]
  excluded_cell_types <- names(cell_type_counts)[
    cell_type_counts < marker_cfg$min_reference_cells_per_type
  ]
  required_labels <- c(marker_cfg$tumor_reference_label,
                       marker_cfg$hepatocyte_reference_label)
  missing_labels <- setdiff(required_labels, cell_types)
  if (length(missing_labels)) {
    stop("CellChat 可评分类别中缺少：", paste(missing_labels, collapse = ", "))
  }

  # Seurat v5 的 RNA assay 可能含多个样本 layer；先合并 layer，再统一 LogNormalize，
  # 保证 FindMarkers 读取的是一个明确且可复现的 data layer。
  Seurat::DefaultAssay(reference) <- "RNA"
  if (inherits(reference[["RNA"]], "Assay5")) {
    # JoinLayers 由 SeuratObject 导出；部分 Seurat 版本不重新导出该函数，
    # 因此显式使用 SeuratObject，避免出现 namespace:Seurat 导出错误。
    reference <- SeuratObject::JoinLayers(reference, assay = "RNA")
  }
  reference <- Seurat::NormalizeData(
    reference, assay = "RNA", normalization.method = "LogNormalize",
    scale.factor = 10000, verbose = FALSE
  )

  find_one_class <- function(target_label) {
    # ident.2 = NULL 表示目标细胞类型与其余全部细胞比较；only.pos = TRUE 只保留
    # 在目标细胞类型中上调的 marker，避免把负向 marker 误当成阳性区域依据。
    result <- Seurat::FindMarkers(
      object = reference,
      group.by = "CellChat_Marker_Type",
      ident.1 = target_label,
      ident.2 = NULL,
      assay = "RNA",
      test.use = "wilcox",
      only.pos = TRUE,
      min.pct = marker_cfg$min_pct,
      logfc.threshold = marker_cfg$min_log2fc,
      verbose = FALSE
    )
    result$gene <- rownames(result)
    result$target_cell_type <- target_label
    rownames(result) <- NULL
    result
  }

  # 对 CellChat 中每一种达到最小细胞数的类别分别执行 one-versus-rest marker 分析。
  # 因此最终空间映射不再是“肿瘤 versus 肝细胞”二分类，而是 CellChat 全类别竞争。
  all_de_list <- stats::setNames(lapply(cell_types, find_one_class), cell_types)
  all_de <- do.call(rbind, all_de_list)
  rownames(all_de) <- NULL

  # 兼容不同 Seurat 版本的 fold-change 列名。R 4.4.1 配合 Seurat 4/5 时，
  # 常见列名分别为 avg_log2FC 或 avg_logFC。
  fold_change_column <- intersect(c("avg_log2FC", "avg_logFC"), colnames(all_de))
  if (!length(fold_change_column)) stop("FindMarkers 结果缺少 avg_log2FC/avg_logFC 列")
  fold_change_column <- fold_change_column[[1L]]

  # 排除后续要验证的枢纽和通路基因，防止区域定义与论文主检验使用同一信号。
  tested_genes <- unique(c(cfg$hub_genes, unlist(cfg$signatures, use.names = FALSE)))
  technical_pattern <- "^(MT-|RPL|RPS|HBA|HBB)|^(MALAT1|XIST)$"

  select_markers <- function(de_table, fallback_genes = character()) {
    pct_difference <- de_table$pct.1 - de_table$pct.2
    keep <- is.finite(de_table[[fold_change_column]]) &
      de_table[[fold_change_column]] >= marker_cfg$min_log2fc &
      is.finite(de_table$p_val_adj) & de_table$p_val_adj < 0.05 &
      is.finite(pct_difference) & pct_difference >= marker_cfg$min_pct_difference &
      !de_table$gene %in% tested_genes &
      !grepl(technical_pattern, de_table$gene, ignore.case = TRUE)
    selected <- de_table[keep, , drop = FALSE]

    # 稀有 CellChat 类型可能在 pct.1-pct.2 条件下留下的 marker 少于空间评分下限。
    # 此时仅放宽表达比例差条件，仍严格要求 p_val_adj<0.05、正向FC并排除待检验基因。
    if (nrow(selected) < marker_cfg$min_marker_genes_in_spatial) {
      relaxed_keep <- is.finite(de_table[[fold_change_column]]) &
        de_table[[fold_change_column]] >= marker_cfg$min_log2fc &
        is.finite(de_table$p_val_adj) & de_table$p_val_adj < 0.05 &
        !de_table$gene %in% tested_genes &
        !grepl(technical_pattern, de_table$gene, ignore.case = TRUE)
      selected <- de_table[relaxed_keep, , drop = FALSE]
    }
    selected <- selected[order(-selected[[fold_change_column]], selected$p_val_adj), , drop = FALSE]
    genes <- head(unique(selected$gene), marker_cfg$max_markers_per_class)

    # 若严格筛选后 marker 太少，用前面人工注释已经使用过的 marker 补足。
    # 补充基因仍需存在于单细胞参考中，且仍排除论文待检验的枢纽/通路基因。
    fallback_genes <- intersect(fallback_genes, rownames(reference))
    fallback_genes <- setdiff(fallback_genes, tested_genes)
    unique(c(genes, fallback_genes))
  }

  # 这些补充 marker 均来自前面人工注释代码，只在数据驱动 marker 数不足时使用。
  # 其他精细 CellChat 类别完全使用其 one-versus-rest 结果，不人为编造 marker。
  fallback_markers <- list(
    "Tumor Epithelial_cells" = c("EPCAM", "KRT19", "PROM1", "CD24",
                                  "KRT7", "KRT8", "KRT18", "KRT17"),
    "Hepatocytes" = c("APOC3", "APOC1", "FBP1", "ALDH1A1", "ASGR1",
                       "CYP2C19", "CYP3A4", "ALB", "FABP1", "TTR"),
    "Epithelial_cells" = c("KRT7", "KRT8", "KRT18", "KRT19", "CFTR"),
    "Endothelial_Cells" = c("PECAM1", "VWF", "PTPRB", "STAB2", "KDR"),
    "T_cells" = c("CD3D", "CD3E", "CD2", "CD247", "TRAC"),
    "NK_cells" = c("NKG7", "GNLY", "KLRD1", "FGFBP2", "PRF1"),
    "B_Cells" = c("CD79A", "MS4A1", "IGHM", "CD37", "CD74"),
    "Dendritic_Cells" = c("FCER1A", "CD1C", "CLEC10A", "GZMB"),
    "Macrophages" = c("CD68", "CD163", "MARCO", "C1QA", "C1QB"),
    "Monocytes" = c("LYZ", "S100A8", "S100A9", "CTSS", "FCN1"),
    "HSCs" = c("COL1A1", "COL3A1", "DCN", "LUM", "ACTA2")
  )
  selected_markers <- stats::setNames(lapply(cell_types, function(cell_type) {
    fallback <- fallback_markers[[cell_type]]
    if (is.null(fallback)) fallback <- character()
    select_markers(all_de_list[[cell_type]], fallback)
  }), cell_types)

  dir.create(table_dir, recursive = TRUE, showWarnings = FALSE)
  utils::write.csv(all_de, file.path(table_dir, "MarkerROI_SingleCell_FindMarkers_Full.csv"),
                   row.names = FALSE)
  selected_table <- do.call(rbind, lapply(names(selected_markers), function(cell_type) {
    genes <- selected_markers[[cell_type]]
    # 无可用 marker 的 CellChat 类型仍保留一行 NA 审计记录，不能在输出表中消失。
    if (!length(genes)) genes <- NA_character_
    data.frame(
      CellChat_Cell_Type = cell_type,
      Gene = genes,
      Reference_Cells = as.integer(cell_type_counts[[cell_type]]),
      Selected_Genes = length(selected_markers[[cell_type]]),
      Scoreable = length(selected_markers[[cell_type]]) >=
        marker_cfg$min_marker_genes_in_spatial,
      stringsAsFactors = FALSE
    )
  }))
  rownames(selected_table) <- NULL
  utils::write.csv(selected_table,
                   file.path(table_dir, "MarkerROI_Selected_CellChatType_Markers.csv"),
                   row.names = FALSE)
  utils::write.csv(
    data.frame(
      Parameter = c("min_pct", "min_log2fc", "min_pct_difference",
                    "max_markers_per_class", "p_val_adj_threshold",
                    "excluded_tested_genes", "cellchat_object",
                    "cellchat_barcode_match_fraction"),
      Value = c(marker_cfg$min_pct, marker_cfg$min_log2fc,
                marker_cfg$min_pct_difference, marker_cfg$max_markers_per_class,
                0.05, paste(sort(tested_genes), collapse = ";"),
                cellchat_file, matched_fraction),
      stringsAsFactors = FALSE
    ),
    file.path(table_dir, "MarkerROI_Marker_Selection_Parameters.csv"),
    row.names = FALSE
  )

  cell_type_audit <- data.frame(
    CellChat_Cell_Type = names(cell_type_counts),
    Reference_Cells = as.integer(cell_type_counts),
    Included_In_Marker_Mapping = names(cell_type_counts) %in% cell_types,
    Exclusion_Reason = ifelse(
      names(cell_type_counts) %in% excluded_cell_types,
      paste0("Fewer_than_", marker_cfg$min_reference_cells_per_type, "_cells"),
      "Included"
    ),
    stringsAsFactors = FALSE
  )
  utils::write.csv(cell_type_audit,
                   file.path(table_dir, "MarkerROI_CellChat_CellType_Audit.csv"),
                   row.names = FALSE)

  list(
    markers = selected_markers,
    tumor = selected_markers[[marker_cfg$tumor_reference_label]],
    hepatocyte = selected_markers[[marker_cfg$hepatocyte_reference_label]],
    cell_type_counts = cell_type_counts,
    cellchat_file = cellchat_file,
    full_de = all_de,
    selected = selected_table
  )
}


spatial_marker_robust_z <- function(values) {
  # 用中位数和 MAD 标准化可降低极高表达 spot 对阈值的影响；当 MAD 为0时退回
  # 均值/标准差，仍无变异时返回0，避免产生 Inf 或 NA 干扰区域判断。
  values <- as.numeric(values)
  center <- stats::median(values, na.rm = TRUE)
  spread <- stats::mad(values, center = center, constant = 1.4826, na.rm = TRUE)
  if (!is.finite(spread) || spread <= 0) spread <- stats::sd(values, na.rm = TRUE)
  if (!is.finite(spread) || spread <= 0) return(rep(0, length(values)))
  (values - center) / spread
}


spatial_marker_define_one_slice <- function(obj, markers, base_cfg, cfg,
                                            object_name, table_dir, plot_dir) {
  # 输入对象必须保留 Spatial 原始 counts；本函数只增加 metadata，不改写原始表达。
  if (!inherits(obj, "Seurat") || !"Spatial" %in% Seurat::Assays(obj)) {
    stop(object_name, "：不是包含 Spatial assay 的 Seurat 对象")
  }
  Seurat::DefaultAssay(obj) <- "Spatial"
  # 仅 Assay5 需要合并 layer；使用实际导出该函数的 SeuratObject 命名空间。
  if (inherits(obj[["Spatial"]], "Assay5")) {
    obj <- SeuratObject::JoinLayers(obj, assay = "Spatial")
  }
  obj <- Seurat::NormalizeData(
    obj, assay = "Spatial", normalization.method = "LogNormalize",
    scale.factor = 10000, verbose = FALSE
  )
  expression <- Seurat::GetAssayData(obj, assay = "Spatial", layer = "data")

  # 对 CellChat 的每一种细胞类型匹配其单细胞 marker。只有在当前空间矩阵中覆盖
  # 至少 min_marker_genes_in_spatial 个 marker 的类型才进入 spot 分类；未覆盖类型
  # 保留在审计表中，不能把缺少测量信息误写成该细胞类型不存在。
  matched_markers <- lapply(markers$markers, intersect, y = rownames(expression))
  minimum_genes <- cfg$marker_roi$min_marker_genes_in_spatial
  scoreable <- lengths(matched_markers) >= minimum_genes
  scoreable_markers <- matched_markers[scoreable]
  if (length(scoreable_markers) < 2L) {
    stop(object_name, "：可评分的 CellChat 细胞类型少于2类；请检查 marker 覆盖率")
  }
  tumor_cell_type <- cfg$marker_roi$tumor_reference_label
  hepatocyte_cell_type <- cfg$marker_roi$hepatocyte_reference_label
  if (!all(c(tumor_cell_type, hepatocyte_cell_type) %in% names(scoreable_markers))) {
    stop(object_name, "：肿瘤上皮或正常肝细胞 marker 在空间矩阵中的覆盖不足")
  }
  tumor_genes <- scoreable_markers[[tumor_cell_type]]
  hepatocyte_genes <- scoreable_markers[[hepatocyte_cell_type]]

  # score_matrix 的每一行对应一种 CellChat 细胞类型，每一列对应一个 Visium spot。
  # 平均表达和检测比例同时计算，避免一个异常高表达基因单独决定 spot 类型。
  score_matrix <- do.call(rbind, lapply(scoreable_markers, function(genes) {
    Matrix::colMeans(expression[genes, , drop = FALSE])
  }))
  detected_matrix <- do.call(rbind, lapply(scoreable_markers, function(genes) {
    Matrix::colMeans(expression[genes, , drop = FALSE] > 0)
  }))
  rownames(score_matrix) <- names(scoreable_markers)
  rownames(detected_matrix) <- names(scoreable_markers)
  colnames(score_matrix) <- colnames(obj)
  colnames(detected_matrix) <- colnames(obj)

  # 每个细胞类型在同一张切片内进行稳健标准化，使不同大小的 marker 集可以在
  # spot 层面竞争。该分数表示相对富集，不是细胞比例或绝对细胞数量。
  standardized_matrix <- t(apply(score_matrix, 1, spatial_marker_robust_z))
  rownames(standardized_matrix) <- rownames(score_matrix)
  colnames(standardized_matrix) <- colnames(score_matrix)

  # 用前面已验证的坐标和空间图函数进行局部平滑。只在真实组织邻接边上平均，
  # 每个 spot 同时保留自身权重，避免跨越组织裂隙把两个不相连区域错误连在一起。
  coordinates <- spatial_coordinates(obj)
  geometry <- spatial_geometry(coordinates, base_cfg)
  graph_cfg <- spatial_ext_cfg
  graph_cfg$graph_k <- cfg$marker_roi$graph_k
  graph_cfg$graph_radius_spacing <- cfg$marker_roi$graph_radius_spacing
  graph <- spatial_graph(geometry$coords, graph_cfg)
  edges <- graph$edges
  adjacency <- Matrix::sparseMatrix(
    i = c(edges$i, edges$j), j = c(edges$j, edges$i), x = 1,
    dims = c(ncol(obj), ncol(obj))
  )
  degree <- Matrix::rowSums(adjacency)
  # 对每一种 CellChat 类型分别作相同的邻域平滑，再比较每个 spot 的最高分类型。
  # 这样肿瘤上皮必须胜过肝细胞、T/NK、髓系、HSC、内皮等全部竞争类别。
  smoothed_matrix <- t(apply(standardized_matrix, 1, function(values) {
    as.numeric((values + adjacency %*% values) / (1 + degree))
  }))
  rownames(smoothed_matrix) <- rownames(standardized_matrix)
  colnames(smoothed_matrix) <- colnames(standardized_matrix)

  best_index <- apply(smoothed_matrix, 2, which.max)
  best_score <- smoothed_matrix[cbind(best_index, seq_len(ncol(smoothed_matrix)))]
  second_score <- apply(smoothed_matrix, 2, function(values) {
    # CellChat 类型通常只有十余类，完整排序开销很小，并可避开不同 R 版本中
    # partial 与 decreasing 同时使用时的实现差异。
    sort(values, decreasing = TRUE)[2L]
  })
  best_label <- rownames(smoothed_matrix)[best_index]
  best_detected_fraction <- detected_matrix[
    cbind(best_index, seq_len(ncol(detected_matrix)))
  ]
  score_margin <- best_score - second_score
  confident_type <- is.finite(best_score) &
    best_score > cfg$marker_roi$minimum_top_score &
    is.finite(score_margin) &
    score_margin >= cfg$marker_roi$minimum_score_margin &
    best_detected_fraction >= cfg$marker_roi$min_detected_fraction
  cellchat_marker_label <- ifelse(confident_type, best_label, "Uncertain")

  tumor_score <- score_matrix[tumor_cell_type, ]
  hepatocyte_score <- score_matrix[hepatocyte_cell_type, ]
  tumor_detected <- detected_matrix[tumor_cell_type, ]
  hepatocyte_detected <- detected_matrix[hepatocyte_cell_type, ]
  tumor_smoothed <- smoothed_matrix[tumor_cell_type, ]
  non_tumor_rows <- setdiff(rownames(smoothed_matrix), tumor_cell_type)
  best_non_tumor_score <- apply(smoothed_matrix[non_tumor_rows, , drop = FALSE],
                                2, max)
  marker_contrast <- as.numeric(tumor_smoothed - best_non_tumor_score)
  smoothed_contrast <- marker_contrast

  # 候选肿瘤 spot 必须由全 CellChat 类型竞争判为肿瘤上皮、检测到足够比例的
  # 肿瘤 marker，且肿瘤分数高于所有非肿瘤类别。若没有候选 spot，不会为了
  # 凑出肿瘤区而强制选择固定比例。
  candidate <- tumor_detected >= cfg$marker_roi$min_detected_fraction &
    cellchat_marker_label == tumor_cell_type &
    is.finite(smoothed_contrast) & smoothed_contrast > 0
  core_threshold <- if (any(candidate)) {
    as.numeric(stats::quantile(smoothed_contrast[candidate],
                               probs = cfg$marker_roi$core_quantile,
                               names = FALSE, na.rm = TRUE))
  } else Inf
  strong_threshold <- if (any(candidate)) {
    as.numeric(stats::quantile(smoothed_contrast[candidate],
                               probs = cfg$marker_roi$strong_quantile,
                               names = FALSE, na.rm = TRUE))
  } else Inf
  initial_core <- candidate & smoothed_contrast >= core_threshold

  # 核心区还需得到至少两个核心邻居的空间支持；极强阳性 spot 可保留，以免小病灶
  # 被完全删除。该规则用于去除孤立单点，但不能替代组织病理边界审阅。
  core_neighbor_count <- as.numeric(adjacency %*% as.numeric(initial_core))
  core_tumor <- initial_core &
    (core_neighbor_count >= 2L | smoothed_contrast >= strong_threshold)
  final_core_neighbor_count <- as.numeric(adjacency %*% as.numeric(core_tumor))
  boundary <- !core_tumor &
    ((candidate & smoothed_contrast > 0) |
       (final_core_neighbor_count >= 1L & smoothed_contrast > -0.25))
  non_tumor <- !core_tumor & !boundary & confident_type &
    cellchat_marker_label != tumor_cell_type

  region <- rep("Uncertain", ncol(obj))
  region[non_tumor] <- "NonTumor_CellChatDefined"
  region[boundary] <- "Boundary_Mixed"
  region[core_tumor] <- "Core_Tumor"
  region <- factor(region,
                   levels = c("Core_Tumor", "Boundary_Mixed",
                              "NonTumor_CellChatDefined", "Uncertain"))

  # Cell_Type_MarkerRefined 完全来自 CellChat 全类别 marker 竞争。肿瘤上皮只有
  # 达到 Core_Tumor 才保留为论文肿瘤区；肿瘤边界或低置信分类均设为 Uncertain。
  # 原 TransferData 标签另存为 Cell_Type_Original，便于逐 spot 对照而不参与新定义。
  original_labels <- as.character(obj[[]][["Cell_Type_Confident"]])
  refined_labels <- cellchat_marker_label
  refined_labels[refined_labels == tumor_cell_type] <- "Uncertain"
  refined_labels[core_tumor] <- cfg$tumor_label

  # -------------------- 图D专用：参考论文marker支持的补充注释 --------------------
  # 分析用Cell_Type_MarkerRefined保持不变，确保肿瘤区域、通路评分和Moran's I
  # 与原结果完全一致。下面只建立Cell_Type_FigureD_Hybrid供图D显示使用。
  figure_d_labels <- refined_labels
  figure_d_source <- ifelse(
    figure_d_labels == "Uncertain", "Uncertain",
    "Own_single_cell_marker_high_confidence"
  )
  paper_best_class <- rep(NA_character_, ncol(obj))
  paper_best_score <- rep(NA_real_, ncol(obj))
  paper_score_margin <- rep(NA_real_, ncol(obj))
  paper_rescued <- rep(FALSE, ncol(obj))

  if (isTRUE(cfg$marker_roi$paper_marker_rescue$enabled)) {
    paper_cfg <- cfg$marker_roi$paper_marker_rescue
    paper_marker_sets <- lapply(
      paper_cfg$broad_markers, intersect, y = rownames(expression)
    )
    paper_marker_sets <- paper_marker_sets[
      lengths(paper_marker_sets) >= paper_cfg$min_genes_per_broad_class
    ]

    # 至少需要两个论文大类能够评分，才能比较“最支持的大类”和第二名；
    # 覆盖不足时保留Uncertain，不通过降低标准人为填满整张切片。
    if (length(paper_marker_sets) >= 2L) {
      paper_raw_scores <- do.call(rbind, lapply(paper_marker_sets, function(genes) {
        Matrix::colMeans(expression[genes, , drop = FALSE])
      }))
      rownames(paper_raw_scores) <- names(paper_marker_sets)
      colnames(paper_raw_scores) <- colnames(obj)

      # 每个论文大类先在切片内稳健标准化，再沿真实组织邻接边平滑；处理方式
      # 与自己的CellChat marker分数一致，避免两套证据因尺度不同而无法比较。
      paper_z_scores <- t(apply(paper_raw_scores, 1, spatial_marker_robust_z))
      paper_smoothed_scores <- t(apply(paper_z_scores, 1, function(values) {
        as.numeric((values + adjacency %*% values) / (1 + degree))
      }))
      rownames(paper_smoothed_scores) <- rownames(paper_raw_scores)
      colnames(paper_smoothed_scores) <- colnames(obj)

      paper_best_index <- apply(paper_smoothed_scores, 2, which.max)
      paper_best_class <- rownames(paper_smoothed_scores)[paper_best_index]
      paper_best_score <- paper_smoothed_scores[
        cbind(paper_best_index, seq_len(ncol(paper_smoothed_scores)))
      ]
      paper_second_score <- apply(paper_smoothed_scores, 2, function(values) {
        sort(values, decreasing = TRUE)[2L]
      })
      paper_score_margin <- paper_best_score - paper_second_score

      # 把自己的细分类别映射到参考论文可支持的三个大类。最终细胞名称仍由
      # 自己的marker最佳类别决定，论文marker只回答该最佳类别的大方向是否合理。
      own_best_broad_class <- rep(NA_character_, length(best_label))
      own_best_broad_class[
        grepl("Tumor|Epithelial|Hepatocyte", best_label, ignore.case = TRUE)
      ] <- "Tumor_Hepatic"
      own_best_broad_class[
        grepl("HSC|Fibroblast|CAF", best_label, ignore.case = TRUE)
      ] <- "CAF_Stromal"
      own_best_broad_class[
        grepl("B.Cells|T.Cells|NK|Dendritic|Mono|Macrophage|CMP",
              best_label, ignore.case = TRUE)
      ] <- "Immune"

      # 补充注释必须同时满足：原标签为Uncertain；自己的最佳marker类别有基本
      # 表达与检测支持；自己的第一/第二名有最小差距；参考论文大类与其一致；
      # 且论文marker大类本身也达到最低分数和margin。内皮等论文未明确支持的
      # 类别不会通过本规则被强行补充。
      paper_rescued <- figure_d_labels == "Uncertain" &
        is.finite(best_score) & best_score > cfg$marker_roi$minimum_top_score &
        is.finite(best_detected_fraction) &
        best_detected_fraction >= cfg$marker_roi$min_detected_fraction &
        is.finite(score_margin) &
        score_margin >= paper_cfg$minimum_own_score_margin &
        !is.na(own_best_broad_class) &
        own_best_broad_class == paper_best_class &
        is.finite(paper_best_score) &
        paper_best_score > paper_cfg$minimum_paper_score &
        is.finite(paper_score_margin) &
        paper_score_margin >= paper_cfg$minimum_paper_margin

      rescued_labels <- best_label
      rescued_labels[best_label == tumor_cell_type] <- cfg$tumor_label
      figure_d_labels[paper_rescued] <- rescued_labels[paper_rescued]
      figure_d_source[paper_rescued] <-
        "Paper_broad_marker_supported_own_marker_rescue"

      # 保存三个论文大类的平滑分数，便于在服务器运行后追溯每个补充spot。
      for (paper_class in rownames(paper_smoothed_scores)) {
        column_name <- paste0("PaperMarkerScore_", make.names(paper_class))
        obj[[column_name]] <- as.numeric(paper_smoothed_scores[paper_class, ])
      }
    }
  }

  obj$Marker_Tumor_Score <- as.numeric(tumor_score)
  obj$Marker_Hepatocyte_Score <- as.numeric(hepatocyte_score)
  obj$Marker_Tumor_Detected_Fraction <- as.numeric(tumor_detected)
  obj$Marker_Hepatocyte_Detected_Fraction <- as.numeric(hepatocyte_detected)
  obj$Marker_Tumor_vs_AllNonTumor_Contrast <- as.numeric(marker_contrast)
  # 保留旧列名是为了兼容已经写好的读取代码；其当前含义已升级为“肿瘤上皮
  # 对所有非肿瘤 CellChat 类型的最佳竞争分数”，不再只是与肝细胞比较。
  obj$Marker_Tumor_vs_Hepatocyte_Contrast <- as.numeric(marker_contrast)
  obj$Marker_Tumor_Contrast_Smoothed <- smoothed_contrast
  obj$CellChat_Marker_Best_Label <- best_label
  obj$CellChat_Marker_Best_Score <- as.numeric(best_score)
  obj$CellChat_Marker_Second_Score <- as.numeric(second_score)
  obj$CellChat_Marker_Score_Margin <- as.numeric(score_margin)
  obj$CellChat_Marker_Confident <- confident_type
  obj$Marker_Tumor_Region <- region
  obj$Cell_Type_MarkerRefined <- refined_labels
  obj$Cell_Type_FigureD_Hybrid <- figure_d_labels
  obj$FigureD_Label_Source <- figure_d_source
  obj$FigureD_Paper_Best_Class <- paper_best_class
  obj$FigureD_Paper_Best_Score <- paper_best_score
  obj$FigureD_Paper_Score_Margin <- paper_score_margin
  obj$FigureD_Paper_Rescued <- paper_rescued

  # 把每一种 CellChat 类型的平滑 marker 分数写入 metadata，便于直接用
  # SpatialFeaturePlot 检查其空间分布。make.names 防止空格、加号或斜杠破坏列名。
  score_columns <- paste0(
    "CellChatMarkerScore_",
    make.names(rownames(smoothed_matrix), unique = TRUE)
  )
  names(score_columns) <- rownames(smoothed_matrix)
  for (cell_type in rownames(smoothed_matrix)) {
    obj[[score_columns[[cell_type]]]] <- as.numeric(smoothed_matrix[cell_type, ])
  }

  # 长表保存所有 spot × CellChat类型的原始分数、平滑分数和 marker 检测比例，
  # 后续可用于组成热图、阈值复核或替换为专业解卷积方法时作一致性比较。
  all_type_scores <- do.call(rbind, lapply(seq_len(nrow(score_matrix)), function(i) {
    data.frame(
      Barcode = colnames(obj),
      CellChat_Cell_Type = rownames(score_matrix)[i],
      Raw_Marker_Score = as.numeric(score_matrix[i, ]),
      Standardized_Marker_Score = as.numeric(standardized_matrix[i, ]),
      Smoothed_Marker_Score = as.numeric(smoothed_matrix[i, ]),
      Detected_Marker_Fraction = as.numeric(detected_matrix[i, ]),
      stringsAsFactors = FALSE
    )
  }))
  utils::write.csv(
    all_type_scores,
    file.path(table_dir, paste0(object_name, "_All_CellChatType_Marker_Scores.csv")),
    row.names = FALSE
  )

  per_spot <- data.frame(
    Barcode = colnames(obj), coordinates,
    Marker_Tumor_Score = tumor_score,
    Marker_Hepatocyte_Score = hepatocyte_score,
    Marker_Tumor_Detected_Fraction = tumor_detected,
    Marker_Hepatocyte_Detected_Fraction = hepatocyte_detected,
    Marker_Tumor_vs_AllNonTumor_Contrast = marker_contrast,
    Marker_Tumor_vs_Hepatocyte_Contrast = marker_contrast,
    Marker_Tumor_Contrast_Smoothed = smoothed_contrast,
    CellChat_Marker_Best_Label = best_label,
    CellChat_Marker_Best_Score = best_score,
    CellChat_Marker_Second_Score = second_score,
    CellChat_Marker_Score_Margin = score_margin,
    CellChat_Marker_Confident = confident_type,
    Marker_Tumor_Region = as.character(region),
    Cell_Type_Original = original_labels,
    Cell_Type_MarkerRefined = refined_labels,
    Cell_Type_FigureD_Hybrid = figure_d_labels,
    FigureD_Label_Source = figure_d_source,
    FigureD_Paper_Best_Class = paper_best_class,
    FigureD_Paper_Best_Score = paper_best_score,
    FigureD_Paper_Score_Margin = paper_score_margin,
    FigureD_Paper_Rescued = paper_rescued,
    stringsAsFactors = FALSE
  )
  utils::write.csv(per_spot,
                   file.path(table_dir, paste0(object_name, "_MarkerROI_PerSpot.csv")),
                   row.names = FALSE)

  # 细胞类型图延后到7张切片全部完成后统一绘制。批量入口会先收集所有出现的
  # 类别，再生成一套全局固定颜色，避免同一细胞类型在不同切片中颜色不同。

  summary <- data.frame(
    Object = object_name,
    Total_Spots = ncol(obj),
    CellChat_Types_Total = length(markers$markers),
    CellChat_Types_Scoreable = length(scoreable_markers),
    Tumor_Markers_Matched = length(tumor_genes),
    Hepatocyte_Markers_Matched = length(hepatocyte_genes),
    Candidate_Spots = sum(candidate),
    Core_Tumor_Spots = sum(core_tumor),
    Boundary_Mixed_Spots = sum(boundary),
    NonTumor_CellChatDefined_Spots = sum(non_tumor),
    Uncertain_Spots = sum(region == "Uncertain"),
    FigureD_Paper_Rescued_Spots = sum(paper_rescued),
    FigureD_Remaining_Uncertain_Spots = sum(figure_d_labels == "Uncertain"),
    Core_Threshold = core_threshold,
    Strong_Threshold = strong_threshold,
    stringsAsFactors = FALSE
  )
  list(object = obj, summary = summary)
}


run_spatial_marker_roi_refinement <- function(objects = NULL,
                                              base_cfg = spatial_cfg,
                                              cfg = spatial_manuscript_cfg) {
  # 输入优先使用本次会话中的空间扩展对象；单独运行本节时从磁盘读取。
  if (is.null(objects)) {
    files <- list.files(
      file.path(base_cfg$root, base_cfg$output_root_name,
                "Spatial_Analysis_Extended"),
      pattern = "_Spatial_Extended[.]rds$", recursive = TRUE, full.names = TRUE
    )
    if (!length(files)) stop("没有找到空间扩展对象，请先运行空间预处理和扩展分析")
    object_names <- sub("_Spatial_Extended[.]rds$", "", basename(files))
    objects <- stats::setNames(lapply(files, readRDS), object_names)
  }

  output_root <- file.path(base_cfg$root, base_cfg$output_root_name,
                           cfg$output_name)
  table_dir <- file.path(output_root, "tables")
  plot_dir <- file.path(output_root, "plots", "Marker_Defined_Tumor_ROI")
  object_dir <- file.path(output_root, "objects", "Marker_Defined_Tumor_ROI")
  for (directory in c(table_dir, plot_dir, object_dir)) {
    dir.create(directory, recursive = TRUE, showWarnings = FALSE)
  }

  markers <- spatial_marker_reference_markers(
    reference_file = base_cfg$reference, cfg = cfg, table_dir = table_dir
  )
  refined_objects <- list()
  summaries <- list()
  for (object_name in names(objects)) {
    message("单细胞/CellChat marker空间映射：", object_name)
    result <- spatial_marker_define_one_slice(
      obj = objects[[object_name]], markers = markers, base_cfg = base_cfg,
      cfg = cfg, object_name = object_name, table_dir = table_dir,
      plot_dir = plot_dir
    )
    refined_objects[[object_name]] <- result$object
    summaries[[object_name]] <- result$summary
    saveRDS(result$object,
            file.path(object_dir, paste0(object_name, "_MarkerROI.rds")))
  }

  # 图E：7张切片使用完全相同的类别颜色。类别型数据没有连续数值标尺，
  # “统一标尺”在这里表现为同一细胞类型始终对应同一种颜色。
  all_displayed_types <- sort(unique(unlist(lapply(refined_objects, function(obj) {
    as.character(obj$Cell_Type_FigureD_Hybrid)
  }))))
  celltype_colours <- spatial_celltype_palette(all_displayed_types)
  utils::write.csv(
    data.frame(Cell_Type = names(celltype_colours),
               Colour = unname(celltype_colours)),
    file.path(table_dir, "FigureE_Shared_CellType_Colours.csv"),
    row.names = FALSE
  )
  for (object_name in names(refined_objects)) {
    cell_type_plot <- Seurat::SpatialDimPlot(
      refined_objects[[object_name]],
      group.by = "Cell_Type_FigureD_Hybrid",
      label = FALSE,
      cols = celltype_colours
    )
    spatial_manuscript_save_plot(
      cell_type_plot,
      file.path(plot_dir, paste0(object_name,
                                 "_CellChat_AllType_Spatial_Map")),
      width_mm = 120, height_mm = 95, dpi = cfg$dpi
    )
  }
  summary_table <- do.call(rbind, summaries)
  rownames(summary_table) <- NULL
  utils::write.csv(summary_table,
                   file.path(table_dir, "MarkerROI_AllSamples_Summary.csv"),
                   row.names = FALSE)
  saveRDS(refined_objects,
          file.path(object_dir, "All_Spatial_MarkerROI_Refined.rds"))
  list(objects = refined_objects, markers = markers, summary = summary_table)
}

# ===================== 主函数：只生成当前论文A-F大图需要的C-F结果 =====================
run_hcc_spatial_manuscript_integration <- function(
    objects = NULL, base_cfg = spatial_cfg, cfg = spatial_manuscript_cfg,
    sample_table = spatial_paper_sample_table) {
  required_packages <- c("Seurat", "SeuratObject", "Matrix", "FNN", "ggplot2",
                         "scales", "ragg", "svglite", "msigdbr")
  missing_packages <- required_packages[
    !vapply(required_packages, requireNamespace, logical(1), quietly = TRUE)
  ]
  if (length(missing_packages)) {
    stop("空间论文模块缺少依赖：", paste(missing_packages, collapse = ", "))
  }
  set.seed(cfg$seed)

  # 单独运行本节时读取扩展对象；完整运行原脚本时直接复用内存对象，避免重复读取。
  if (is.null(objects)) {
    files <- list.files(
      file.path(base_cfg$root, base_cfg$output_root_name,
                "Spatial_Analysis_Extended"),
      pattern = "_Spatial_Extended[.]rds$", recursive = TRUE, full.names = TRUE
    )
    if (!length(files)) stop("未找到空间扩展对象，请先运行前面的空间预处理")
    object_names <- sub("_Spatial_Extended[.]rds$", "", basename(files))
    objects <- stats::setNames(lapply(files, readRDS), object_names)
  }
  matched_samples <- spatial_match_paper_samples(objects, sample_table, strict = TRUE)

  output_root <- file.path(base_cfg$root, base_cfg$output_root_name,
                           cfg$output_name)
  table_dir <- file.path(output_root, "tables")
  plot_dir <- file.path(output_root, "plots")
  object_dir <- file.path(output_root, "objects")
  for (directory in c(table_dir, plot_dir, object_dir)) {
    dir.create(directory, recursive = TRUE, showWarnings = FALSE)
  }

  gene_set_result <- spatial_manuscript_gene_sets(cfg, base_cfg)
  gene_sets <- gene_set_result$sets
  utils::write.csv(gene_set_result$sources,
                   file.path(table_dir, "Signature_Sources.csv"), row.names = FALSE)

  scored_objects <- list()
  coverage_all <- list()
  moran_all <- list()
  for (i in seq_len(nrow(matched_samples))) {
    object_name <- matched_samples$object_name[i]
    patient <- matched_samples$patient[i]
    response <- matched_samples$response[i]
    message("论文必要空间分析：", patient, " / ", response)
    obj <- objects[[object_name]]
    if (!inherits(obj, "Seurat") || !"Spatial" %in% Seurat::Assays(obj)) {
      stop(patient, "：对象不是含Spatial assay的Seurat对象")
    }

    scored <- spatial_manuscript_score_signatures(obj, gene_sets, cfg)
    obj <- scored$object
    coverage <- scored$coverage
    coverage$Patient <- patient
    coverage$Response <- response
    coverage_all[[patient]] <- coverage

    # 使用前面统一的坐标、尺度和kNN图函数，保证7张切片按同一规则计算Moran's I。
    coords <- spatial_coordinates(obj)
    geometry <- spatial_geometry(coords, base_cfg)
    graph_cfg <- spatial_ext_cfg
    graph_cfg$graph_k <- 6L
    graph_cfg$graph_radius_spacing <- 1.5
    graph <- spatial_graph(geometry$coords, graph_cfg)
    moran_result <- spatial_manuscript_moran(obj, graph, coverage, cfg)
    moran_result$Significance <- spatial_manuscript_significance_stars(
      moran_result$Q_BH_Within_Sample, moran_result$P_Spatial_Clustering
    )
    moran_result$Patient <- patient
    moran_result$Response <- response
    moran_all[[patient]] <- moran_result
    utils::write.csv(
      moran_result,
      file.path(table_dir, paste0(patient, "_Program_Spatial_Moran.csv")),
      row.names = FALSE
    )

    # 先保存全部7张切片的评分对象，绘图延后到所有切片评分完成之后。只有这样
    # 才能用全队列数值计算共享色标，避免逐切片自动缩放造成错误视觉比较。
    saveRDS(obj, file.path(object_dir,
                           paste0(object_name, "_Spatial_Manuscript_Scored.rds")))
    scored_objects[[object_name]] <- obj
  }

  coverage_table <- do.call(rbind, coverage_all)
  moran_table <- do.call(rbind, moran_all)
  rownames(coverage_table) <- rownames(moran_table) <- NULL

  # -------------------- 图D：全部切片hub基因共享跨切片色标 --------------------
  hub_features <- cfg$hub_genes[
    vapply(cfg$hub_genes, function(gene) {
      any(vapply(scored_objects, function(obj) gene %in% rownames(obj), logical(1)))
    }, logical(1))
  ]
  # 六个hub基因的全部表达值先在7张切片中合并，再计算唯一的全局色标。
  # 随后把同一Min/Max复制给六个基因，因此每张HubGenes_Spatial图内部的
  # TP53、CTNNB1、GPC3、MYC、FOXM1和TOP2A可以直接比较，同时不同切片
  # 之间也使用完全相同的颜色含义。
  hub_all_values <- unlist(lapply(scored_objects, function(obj) {
    unlist(lapply(hub_features, function(gene) {
      spatial_manuscript_feature_values(obj, gene)
    }), use.names = FALSE)
  }), use.names = FALSE)
  hub_all_values <- hub_all_values[is.finite(hub_all_values)]
  hub_shared_range <- as.numeric(stats::quantile(
    hub_all_values, probs = cfg$shared_scale_quantiles,
    na.rm = TRUE, names = FALSE, type = 7
  ))
  if (hub_shared_range[1] == hub_shared_range[2]) {
    hub_shared_range <- range(hub_all_values, na.rm = TRUE)
  }
  if (hub_shared_range[1] == hub_shared_range[2]) {
    hub_shared_range <- hub_shared_range + c(-0.01, 0.01)
  }
  hub_limits <- data.frame(
    Feature = hub_features,
    Shared_Min = hub_shared_range[1],
    Shared_Max = hub_shared_range[2],
    Scale_Group = "Six_Hub_Genes_All_Seven_Sections",
    stringsAsFactors = FALSE
  )
  utils::write.csv(hub_limits,
                   file.path(table_dir, "FigureD_HubGenes_Shared_Scales.csv"),
                   row.names = FALSE)

  # -------------------- 图F：标准MSigDB通路共享跨切片色标 --------------------
  key_signatures <- c(
    "Hallmark_WNT_Beta_Catenin",
    "Hallmark_PI3K_AKT_mTOR",
    "Hallmark_KRAS_MAPK_Proxy",
    "Hallmark_TGF_Beta",
    "Hallmark_EMT",
    "Reactome_Hippo"
  )
  pathway_map <- unique(coverage_table[
    coverage_table$Signature %in% key_signatures & coverage_table$Status == "OK",
    c("Signature", "Score_Column"), drop = FALSE
  ])
  pathway_map <- pathway_map[match(key_signatures, pathway_map$Signature,
                                   nomatch = 0L), , drop = FALSE]
  pathway_columns <- pathway_map$Score_Column
  pathway_limits <- spatial_manuscript_shared_limits(
    scored_objects, pathway_columns, probs = cfg$shared_scale_quantiles
  )
  pathway_limits$Signature <- pathway_map$Signature[
    match(pathway_limits$Feature, pathway_map$Score_Column)
  ]
  utils::write.csv(pathway_limits,
                   file.path(table_dir, "FigureF_MSigDB_Pathways_Shared_Scales.csv"),
                   row.names = FALSE)

  # 为全部7张切片输出同规格图片。相同特征的色标上下限直接来自上面的全队列表，
  # 因此后续把不同患者并排拼图时，颜色深浅可以进行直接比较。
  for (i in seq_len(nrow(matched_samples))) {
    object_name <- matched_samples$object_name[i]
    patient <- matched_samples$patient[i]
    obj <- scored_objects[[object_name]]

    hub_plot <- spatial_manuscript_shared_scale_plot(
      obj, hub_features, hub_limits, ncol = 3L
    )
    if (!is.null(hub_plot)) {
      spatial_manuscript_save_plot(
        hub_plot, file.path(plot_dir, paste0(patient, "_HubGenes_Spatial")),
        width_mm = 254, height_mm = 165.1, dpi = cfg$dpi
      )
    }

    pathway_plot <- spatial_manuscript_shared_scale_plot(
      obj, pathway_columns, pathway_limits, ncol = 2L
    )
    if (!is.null(pathway_plot)) {
      spatial_manuscript_save_plot(
        pathway_plot,
        file.path(plot_dir, paste0(patient, "_KeyPrograms_Spatial")),
        width_mm = 228.6, height_mm = 240, dpi = cfg$dpi
      )
    }
  }

  moran_recurrence <- spatial_manuscript_recurrence_summary(
    moran_table[moran_table$Status == "OK", , drop = FALSE],
    feature_column = "Signature", value_column = "Moran_I"
  )
  utils::write.csv(coverage_table,
                   file.path(table_dir, "Signature_Gene_Coverage_All_Samples.csv"),
                   row.names = FALSE)
  utils::write.csv(moran_table,
                   file.path(table_dir, "Program_Spatial_Autocorrelation_All_Samples.csv"),
                   row.names = FALSE)
  utils::write.csv(moran_recurrence,
                   file.path(table_dir, "Program_Spatial_Autocorrelation_Recurrence.csv"),
                   row.names = FALSE)

  # 图C：颜色为Moran's I；星号必须同时通过单切片置换P和样本内BH-FDR。
  moran_table$Patient <- factor(moran_table$Patient,
                                levels = matched_samples$patient)
  moran_table$Signature <- factor(
    moran_table$Signature, levels = rev(unique(moran_table$Signature))
  )
  moran_plot <- ggplot2::ggplot(
    moran_table, ggplot2::aes(x = Patient, y = Signature, fill = Moran_I)
  ) +
    ggplot2::geom_tile(colour = "white", linewidth = 0.25) +
    ggplot2::geom_text(ggplot2::aes(label = Significance), size = 2.2) +
    ggplot2::facet_grid(. ~ Response, scales = "free_x", space = "free_x") +
    ggplot2::scale_fill_gradient(low = "#F7F4F9", high = "#54278F",
                                 na.value = "grey90") +
    ggplot2::labs(
      x = NULL, y = NULL, fill = "Moran's I",
      title = "Recurrent spatial organization of manuscript-defined programs"
    ) +
    spatial_manuscript_theme(7) +
    ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 45, hjust = 1))
  spatial_manuscript_save_plot(
    moran_plot, file.path(plot_dir, "03_Program_Spatial_Autocorrelation"),
    width_mm = cfg$figure_width_mm,
    height_mm = max(100, 7 * length(unique(moran_table$Signature))),
    dpi = cfg$dpi
  )

  # 仅返回当前论文需要的对象和统计；删除旧版未进入大图的多套分析结果。
  invisible(list(
    objects = scored_objects,
    gene_coverage = coverage_table,
    spatial_autocorrelation = moran_table,
    spatial_autocorrelation_recurrence = moran_recurrence,
    output_root = output_root
  ))
}


# ===================== 自动运行：marker映射后生成C-F =====================
if (!isTRUE(getOption("hcc.spatial.define_only"))) {
  manuscript_input_objects <- if (exists("sp_extended_list")) {
    sp_extended_list
  } else if (exists("sp_annotated_list")) {
    sp_annotated_list
  } else {
    NULL
  }
  if (isTRUE(spatial_manuscript_cfg$marker_roi$enabled)) {
    spatial_marker_roi_result <- run_spatial_marker_roi_refinement(
      objects = manuscript_input_objects,
      base_cfg = spatial_cfg,
      cfg = spatial_manuscript_cfg
    )
    manuscript_input_objects <- spatial_marker_roi_result$objects
    spatial_manuscript_cfg$label_column <- "Cell_Type_MarkerRefined"
  }
  spatial_manuscript_result <- run_hcc_spatial_manuscript_integration(
    objects = manuscript_input_objects,
    base_cfg = spatial_cfg,
    cfg = spatial_manuscript_cfg,
    sample_table = spatial_paper_sample_table
  )
}
