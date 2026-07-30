setwd("C:/Users/LOGIN/Desktop/shujulaiyuan/TCGA")

library(limma)
library(ggplot2)
library(pheatmap)
library(dplyr)
library(tibble)
library(clusterProfiler)
library(org.Hs.eg.db)
library(ggrepel)
library(stringr)
library(scales)
library(viridis)


out_dir <- "out"
if (!dir.exists(out_dir)) dir.create(out_dir)


df <- read.delim("TCGA-LIHC.star_tpm.tsv", sep = "\t", row.names = 1, check.names = F)

ensg_ids <- sub("\\..*", "", rownames(df))
symbol_map <- mapIds(org.Hs.eg.db, keys = ensg_ids, keytype = "ENSEMBL", column = "SYMBOL", multiVals = "first")
keep <- !is.na(symbol_map)
df <- df[keep, ]
df$Gene_Symbol <- symbol_map[keep]

exprSet_gene <- df %>%
  group_by(Gene_Symbol) %>%
  summarise(across(everything(), mean, na.rm = TRUE)) %>%
  ungroup() %>%
  column_to_rownames("Gene_Symbol")

exprSet_final <- na.omit(exprSet_gene)


write.csv(exprSet_final, file.path(out_dir, "TCGA-LIHC_Original_ExpMatrix.csv"), row.names = T)


sample_type <- substr(colnames(exprSet_final), 14, 15)
group <- ifelse(sample_type %in% c("01","02","03","04","05","06","07","08","09"), "Tumor", "Normal")
group <- factor(group, levels = c("Normal", "Tumor"))

pdata_filtered <- data.frame(group = group)
common_samples <- colnames(exprSet_final)
exprSet_filtered <- exprSet_final[, common_samples]


write.csv(pdata_filtered, file.path(out_dir, "TCGA-LIHC_SampleGroup.csv"), row.names = T)


design <- model.matrix(~ 0 + group)
colnames(design) <- levels(group)
contrast_matrix <- makeContrasts(Tumor - Normal, levels = design)

fit <- lmFit(exprSet_filtered, design)
fit2 <- contrasts.fit(fit, contrast_matrix)
fit2 <- eBayes(fit2)

deg_all <- topTable(fit2, coef = 1, number = Inf, adjust = "fdr") %>%
  rownames_to_column("Gene_Symbol")


deg_all <- deg_all %>% filter(AveExpr > 1)

deg_all <- deg_all %>%
  mutate(change = case_when(
    adj.P.Val < 0.05 & logFC >= 1 ~ "Up",
    adj.P.Val < 0.05 & logFC <= -1 ~ "Down",
    TRUE ~ "Stable"
  ))

deg_significant <- deg_all %>% filter(change != "Stable")


write.csv(deg_all, file.path(out_dir, "TCGA-LIHC_all_genes.csv"), row.names = F)
write.csv(deg_significant, file.path(out_dir, "TCGA-LIHC_DEG.csv"), row.names = F)

volcano_plot <- ggplot(deg_all, aes(x = logFC, y = -log10(adj.P.Val), color = change)) +
  geom_point(alpha = 0.6, size = 1.5) +
  scale_color_manual(values = c("Up" = "red","Down" = "blue","Stable" = "gray")) +
  geom_vline(xintercept = c(-1,1), lty="dashed") +
  geom_hline(yintercept = -log10(0.05), lty="dashed") +
  geom_text_repel(data=deg_significant %>% slice_min(adj.P.Val,n=30),
                  aes(label=Gene_Symbol), size=2.5, max.overlaps=20) +
  labs(title="TCGA-LIHC Volcano",x="logFC(Tumor vs Normal)",y="-log10(FDR)") +
  theme_bw()

ggsave(file.path(out_dir, "TCGA-LIHC_volcano.pdf"), volcano_plot, width=10, height=8)

# ===================== 8. TOP50 heatmap =====================
if (nrow(deg_significant) >= 10) {
  top50 <- deg_significant %>% slice_max(abs(logFC), n=50)
  expr_heat <- exprSet_filtered[top50$Gene_Symbol,]
  expr_heat <- t(scale(t(expr_heat)))
  
  group_annot <- data.frame(Group = pdata_filtered$group)
  rownames(group_annot) <- colnames(expr_heat)
  
  pheatmap(
    expr_heat,
    annotation_col = group_annot,
    show_colnames = F,
    show_rownames = T,
    color = colorRampPalette(c("blue","white","red"))(100),
    main = "TCGA-LIHC Top50 DEGs",
    filename = file.path(out_dir, "TCGA-LIHC_heatmap.pdf"),
    width = 14, height = 10,
    border = FALSE,
    fontsize_row = 8
  )
}

# ===================== 9. GO & KEGG  =====================
if(nrow(deg_significant)>5){
  topN <- 20
  wrapWidth <- 35

  go <- enrichGO(
    gene=deg_significant$Gene_Symbol,
    OrgDb=org.Hs.eg.db,
    keyType="SYMBOL",
    ont="BP",
    pAdjustMethod = "fdr",
    qvalueCutoff = 0.05
  )
  
  if(!is.null(go) && nrow(go@result)>0){
    go_df <- as.data.frame(go)
    write.csv(go_df, file.path(out_dir, "TCGA-LIHC_GO_all.csv"), row.names = F)

    go_rt <- go_df %>%
      mutate(
        logFDR = -log10(p.adjust),
        Term_wrap = str_wrap(Description, width = wrapWidth),
        Ratio_chr = as.character(GeneRatio),
        GeneRatio = ifelse(
          grepl("/", Ratio_chr),
          as.numeric(sub("/.*", "", Ratio_chr)) / as.numeric(sub(".*/", "", Ratio_chr)),
          as.numeric(Ratio_chr)
        )
      ) %>%
      arrange(p.adjust) %>%
      slice_head(n = topN) %>%
      mutate(Term_wrap = factor(Term_wrap, levels = rev(Term_wrap)))
    
    p_go_bar <- ggplot(go_rt, aes(x = Term_wrap, y = Count, fill = logFDR)) +
      geom_col(width = 0.78, color = "grey25", linewidth = 0.25) +
      coord_flip() +
      geom_text(aes(label = paste0("Count=", Count, "\nFDR=", signif(p.adjust, 3))), 
                hjust = -0.05, size = 3.2, lineheight = 0.95) +
      scale_fill_viridis(option = "D", name = expression(-log[10](FDR))) +
      scale_y_continuous(expand = expansion(mult = c(0, 0.18))) +
      labs(x = NULL, y = "Gene count", title = paste0("GO-BP Enrichment (Top ", nrow(go_rt), ")")) +
      theme_minimal(base_size = 11) +
      theme(plot.title = element_text(face = "bold"), panel.grid.major.y = element_blank())
    ggsave(file.path(out_dir, "TCGA-LIHC_GO_barplot.pdf"), p_go_bar, width = 9, height = 6, device = cairo_pdf)
    

    p_go_lolli <- ggplot(go_rt, aes(x = Term_wrap, y = Count, color = logFDR)) +
      geom_segment(aes(x = Term_wrap, xend = Term_wrap, y = 0, yend = Count), 
                   linewidth = 1.2, lineend = "round") +
      geom_point(size = 4) +
      coord_flip() +
      geom_text(aes(label = Count), hjust = -0.8, size = 3.2) +
      scale_color_viridis(option = "D", name = expression(-log[10](FDR))) +
      scale_y_continuous(expand = expansion(mult = c(0, 0.18))) +
      labs(x = NULL, y = "Gene count", title = paste0("GO-BP Lollipop (Top ", nrow(go_rt), ")")) +
      theme_minimal(base_size = 11) +
      theme(plot.title = element_text(face = "bold"), panel.grid.major.y = element_blank())
    ggsave(file.path(out_dir, "TCGA-LIHC_GO_lollipop.pdf"), p_go_lolli, width = 9, height = 6, device = cairo_pdf)
    

    xmax <- max(go_rt$GeneRatio, na.rm = TRUE)
    p_go_dot <- ggplot(go_rt, aes(x = GeneRatio, y = Term_wrap)) +
      geom_point(aes(size = Count, color = logFDR), alpha = 0.95) +
      scale_color_viridis(option = "D", name = expression(-log[10](FDR))) +
      scale_size_continuous(name = "Count") +
      scale_x_continuous(limits = c(0, xmax * 1.05), expand = expansion(mult = c(0, 0.02)),
                         labels = scales::percent_format(accuracy = 1)) +
      labs(x = "GeneRatio", y = NULL, title = paste0("GO-BP Dotplot (Top ", nrow(go_rt), ")")) +
      theme_minimal(base_size = 11) +
      theme(plot.title = element_text(face = "bold"), panel.grid.major.y = element_blank())
    ggsave(file.path(out_dir, "TCGA-LIHC_GO_dotplot.pdf"), p_go_dot, width = 9, height = 6, device = cairo_pdf)
  }
  
#KEGG
  entrez <- mapIds(org.Hs.eg.db, deg_significant$Gene_Symbol,"ENTREZID","SYMBOL")
  entrez <- entrez[!is.na(entrez)]
  if(length(entrez)>0){
    kegg <- enrichKEGG(gene=entrez,organism="hsa",pvalueCutoff=0.05)
    if(!is.null(kegg) && nrow(kegg@result)>0){
      kegg_df <- as.data.frame(kegg)
      write.csv(kegg_df, file.path(out_dir, "TCGA-LIHC_KEGG_all.csv"), row.names = F)
      
      kegg_rt <- kegg %>%
        as.data.frame() %>%
        mutate(
          logFDR = -log10(p.adjust),
          Term_wrap = str_wrap(Description, width = wrapWidth),
          Ratio_chr = as.character(GeneRatio),
          GeneRatio = ifelse(
            grepl("/", Ratio_chr),
            as.numeric(sub("/.*", "", Ratio_chr)) / as.numeric(sub(".*/", "", Ratio_chr)),
            as.numeric(Ratio_chr)
          )
        ) %>%
        arrange(p.adjust) %>%
        slice_head(n = topN) %>%
        mutate(Term_wrap = factor(Term_wrap, levels = rev(Term_wrap)))
      
      p_kegg_bar <- ggplot(kegg_rt, aes(x = Term_wrap, y = Count, fill = logFDR)) +
        geom_col(width = 0.78, color = "grey25", linewidth = 0.25) +
        coord_flip() +
        geom_text(aes(label = paste0("Count=", Count, "\nFDR=", signif(p.adjust, 3))), 
                  hjust = -0.05, size = 3.2, lineheight = 0.95) +
        scale_fill_viridis(option = "D", name = expression(-log[10](FDR))) +
        scale_y_continuous(expand = expansion(mult = c(0, 0.18))) +
        labs(x = NULL, y = "Gene count", title = paste0("KEGG Enrichment (Top ", nrow(kegg_rt), ")")) +
        theme_minimal(base_size = 11) +
        theme(plot.title = element_text(face = "bold"), panel.grid.major.y = element_blank())
      ggsave(file.path(out_dir, "TCGA-LIHC_KEGG_barplot.pdf"), p_kegg_bar, width = 9, height = 6, device = cairo_pdf)
      
        p_kegg_lolli <- ggplot(kegg_rt, aes(x = Term_wrap, y = Count, color = logFDR)) +
        geom_segment(aes(x = Term_wrap, xend = Term_wrap, y = 0, yend = Count), 
                     linewidth = 1.2, lineend = "round") +
        geom_point(size = 4) +
        coord_flip() +
        geom_text(aes(label = Count), hjust = -0.8, size = 3.2) +
        scale_color_viridis(option = "D", name = expression(-log[10](FDR))) +
        scale_y_continuous(expand = expansion(mult = c(0, 0.18))) +
        labs(x = NULL, y = "Gene count", title = paste0("KEGG Lollipop (Top ", nrow(kegg_rt), ")")) +
        theme_minimal(base_size = 11) +
        theme(plot.title = element_text(face = "bold"), panel.grid.major.y = element_blank())
      ggsave(file.path(out_dir, "TCGA-LIHC_KEGG_lollipop.pdf"), p_kegg_lolli, width = 9, height = 6, device = cairo_pdf)
      

      xmax <- max(kegg_rt$GeneRatio, na.rm = TRUE)
      p_kegg_dot <- ggplot(kegg_rt, aes(x = GeneRatio, y = Term_wrap)) +
        geom_point(aes(size = Count, color = logFDR), alpha = 0.95) +
        scale_color_viridis(option = "D", name = expression(-log[10](FDR))) +
        scale_size_continuous(name = "Count") +
        scale_x_continuous(limits = c(0, xmax * 1.05), expand = expansion(mult = c(0, 0.02)),
                           labels = scales::percent_format(accuracy = 1)) +
        labs(x = "GeneRatio", y = NULL, title = paste0("KEGG Dotplot (Top ", nrow(kegg_rt), ")")) +
        theme_minimal(base_size = 11) +
        theme(plot.title = element_text(face = "bold"), panel.grid.major.y = element_blank())
      ggsave(file.path(out_dir, "TCGA-LIHC_KEGG_dotplot.pdf"), p_kegg_dot, width = 9, height = 6, device = cairo_pdf)
    }
  }
}



# ==========================================================================

library(ggplot2)
library(reshape2)
library(circlize)
library(ComplexHeatmap)
library(grid)
library(viridisLite)
library(pheatmap)
library(igraph)
library(RColorBrewer)

# ===================== 读取数据 =====================
exp_file <- file.path(out_dir, "TCGA-LIHC_Filtered_ExpMatrix.csv")
rt <- read.csv(exp_file, row.names = 1, check.names = FALSE)

deg_file <- file.path(out_dir, "TCGA-LIHC_DEG.csv")
deg_df <- read.csv(deg_file, row.names = NULL, check.names = FALSE)

deg_genes <- unique(deg_df$Gene_Symbol)


final_genes <- intersect(rownames(rt), deg_genes)


if(length(final_genes) > 50){
  var_tmp <- apply(rt[final_genes, ], 1, var)
  final_genes <- names(sort(var_tmp, decreasing = TRUE)[1:50])
}


rt_sub <- rt[final_genes, ]
rt_t <- t(rt_sub)
cor_mat_all <- cor(rt_t)

# -------------------------- 1：ggplot --------------------------
cor_df <- melt(cor_mat_all)
p1 <- ggplot(cor_df, aes(Var1, Var2, fill=value)) +
  geom_tile() +
  scale_fill_gradient2(low="#3B4CC0", mid="white", high="#B40426", midpoint=0) +
  theme_minimal() +
  theme(axis.text.x = element_text(angle=45, hjust=1, size=6),
        axis.text.y = element_text(size=6),
        panel.grid = element_blank()) +
  labs(fill="Correlation", title="TCGA-LIHC Expression Correlation")
ggsave(file.path(out_dir, "01_TCGA_Cor_ggplot.pdf"), p1, width=9, height=8)


# -------------------------- 2： --------------------------
cor1 <- cor_mat_all
diag(cor1) <- 0
col_fun <- colorRamp2(c(-1, 0, 1), c("#00AFBB", "white", "#FC4E07"))

pdf(file.path(out_dir, "02_TCGA_Chord1.pdf"), width=9, height=9)
par(mar = c(2,2,2,7))
circos.clear()
circos.par(start.degree=180, gap.degree=3)

chordDiagram(
  cor1,
  col=col_fun(cor1),
  grid.col=structure(rainbow(ncol(cor1)), names=colnames(cor1)),
  transparency=0.3,
  annotationTrack="grid"
)

circos.trackPlotRegion(track.index=1, panel.fun=function(x,y){
  circos.text(CELL_META$xcenter, CELL_META$ylim[2]-mm_y(1.5),
              CELL_META$sector.index, facing="bending", niceFacing=T, cex=0.7)
}, bg.border=NA)

lgd <- Legend(col_fun=col_fun, title="Correlation", at=c(-1,0,1))
draw(lgd, x=unit(0.95,"npc"), y=unit(0.5,"npc"))
dev.off()
cat("✅ 图2 完成\n")
# -------------------------- 3：Viridis --------------------------
cor_mat <- cor_mat_all
diag(cor_mat) <- 0
n_genes <- ncol(rt_t)
grid_colors <- viridis(n_genes, option="D")
names(grid_colors) <- colnames(rt_t)

edge_col <- cor_mat
edge_col[] <- ifelse(edge_col >=0,
                     rgb(0.9,0.2,0.2,abs(edge_col)),
                     rgb(0.2,0.4,0.8,abs(edge_col)))

pdf(file.path(out_dir, "03_TCGA_Chord2.pdf"), width=12, height=9)
circos.clear()
circos.par(gap.degree=3, start.degree=90, track.margin=c(0.01,0.01))

chordDiagram(
  cor_mat,
  grid.col=grid_colors,
  col=edge_col,
  transparency=0.3,
  symmetric=T,
  annotationTrack="grid",
  preAllocateTracks=list(track.height=0.08)
)

circos.track(track.index=1, panel.fun=function(x,y){
  circos.text(CELL_META$xcenter, CELL_META$ylim[1],
              CELL_META$sector.index, facing="clockwise", niceFacing=T,
              adj=c(0,0.5), cex=0.7, font=2)
}, bg.border=NA)

par(xpd=T)
legend_x <- 1.05
legend_y <- seq(-0.3,0.3,length.out=100)
legend_col <- colorRampPalette(c(rgb(0.2,0.4,0.8),"white",rgb(0.9,0.2,0.2)))(100)
rect(legend_x, -0.3, legend_x+0.08, 0.3, col=NA, border="black", lwd=0.5)
for(i in 1:99){
  rect(legend_x, legend_y[i], legend_x+0.08, legend_y[i+1], col=legend_col[i], border=NA)
}
text(legend_x+0.12, c(0.3,0.15,0,-0.15,-0.3), c("1.0","0.5","0","-0.5","-1.0"), cex=0.8)
text(legend_x+0.04, 0.38, "Correlation", cex=0.9, font=2)
circos.clear()
dev.off()


# -------------------------- pheatmap --------------------------
color_palette <- colorRampPalette(
  c("#2166AC", "#4393C3", "#92C5DE", "#D1E5F0",
    "#F7F7F7",
    "#FDDBC7", "#F4A582", "#D6604D", "#B2182B")
)(100)

pdf(file.path(out_dir, "04_TCGA_pheatmap.pdf"), width = 20, height = 15)
pheatmap(cor_mat_all,
         color = color_palette,
         clustering_method = "ward.D2",
         treeheight_row = 30,
         treeheight_col = 30,
         display_numbers = TRUE,
         number_color = "black",
         fontsize_number = 5,
         fontsize = 8,
         border_color = NA,
         main = "TCGA Gene Correlation",
         angle_col = "45",    # 已修复：加引号
         cellwidth = 20,
         cellheight = 20,
         breaks = seq(-1, 1, length.out = 101),
         legend_breaks = c(-1, -0.5, 0, 0.5, 1),
         legend_labels = c("-1", "-0.5", "0", "0.5", "1"))
dev.off()


# -------------------------- 5：ggplot --------------------------
cor_df <- melt(cor_mat_all)
colnames(cor_df) <- c("Gene1", "Gene2", "Correlation")
hc <- hclust(as.dist(1 - cor_mat_all), method = "ward.D2")
gene_order <- rownames(cor_mat_all)[hc$order]
cor_df$Gene1 <- factor(cor_df$Gene1, levels = gene_order)
cor_df$Gene2 <- factor(cor_df$Gene2, levels = rev(gene_order))

pdf(file.path(out_dir, "05_TCGA_GGplot_Cor.pdf"), width = 20, height = 15)
ggplot(cor_df, aes(x = Gene1, y = Gene2, fill = Correlation)) +
  geom_tile(color = "white", linewidth = 0.2) +
  scale_fill_gradientn(
    colors = c("#2166AC", "#4393C3", "#92C5DE", "#D1E5F0",
               "#F7F7F7", "#FDDBC7", "#F4A582", "#D6604D", "#B2182B"),
    limits = c(-1,1), breaks=c(-1,-0.5,0,0.5,1), labels=c("-1","-0.5","0","0.5","1")
  ) +
  geom_text(aes(label=sprintf("%.2f", Correlation)), size=2.2,
            color=ifelse(abs(cor_df$Correlation)>0.5, "white", "black")) +
  theme_minimal() +
  theme(axis.text.x = element_text(angle=45, hjust=1, face="bold", size=9),
        axis.text.y = element_text(face="bold", size=9),
        axis.title=element_blank(), panel.grid=element_blank(),
        plot.title=element_text(hjust=0.5, size=16, face="bold")) +
  labs(title="Gene Correlation Matrix", subtitle="Ward.D2 Clustering") +
  coord_fixed()
dev.off()
