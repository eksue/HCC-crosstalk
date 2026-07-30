rm(list = ls())
gc()
setwd("C:/Users/LOGIN/Desktop/shujulaiyuan/GEO/5GEO")

library(limma)
library(ggplot2)
library(pheatmap)
library(GEOquery)
library(dplyr)
library(tibble)
library(clusterProfiler)
library(org.Hs.eg.db)
library(ggrepel)

out_dir <- "out"
if (!dir.exists(out_dir)) dir.create(out_dir)

# ===================== GSE14520 =====================
gse <- "GSE14520"


eSet <- getGEO(gse, destdir = ".", getGPL = T)
exprSet <- exprs(eSet[[1]])
fdata  <- fData(eSet[[1]])
pdata  <- pData(eSet[[1]])


colnames(fdata)[grep("Gene.Symbol", colnames(fdata))] <- "Gene_Symbol"

genes <- fdata[, c("ID", "Gene_Symbol")] %>%
  filter(Gene_Symbol != "", Gene_Symbol != "---", !is.na(Gene_Symbol)) %>%
  distinct(ID, .keep_all = TRUE)

exprSet_df <- as.data.frame(exprSet) %>% rownames_to_column("ID")
exprSet_merged <- merge(exprSet_df, genes, by="ID") %>% dplyr::select(-ID)

exprSet_nogene <- exprSet_merged %>% dplyr::select(-Gene_Symbol)
exprSet_nogene <- exprSet_nogene %>% mutate(across(everything(), as.numeric))
exprSet_nogene$Gene_Symbol <- exprSet_merged$Gene_Symbol

exprSet_gene <- exprSet_nogene %>%
  group_by(Gene_Symbol) %>%
  summarise(across(everything(), mean, na.rm=TRUE)) %>%
  ungroup() %>%
  column_to_rownames("Gene_Symbol")

exprSet_final <- na.omit(exprSet_gene)


keep <- rowMeans(exprSet_final) > 1
exprSet_final <- exprSet_final[keep, ]

pdata$group <- case_when(
  grepl("Normal|Non-Tumor|control", pdata$title, ignore.case=T) ~ "Normal",
  grepl("Tumor|HCC|cancer", pdata$title, ignore.case=T) ~ "Tumor",
  TRUE ~ NA_character_
)
pdata_filtered <- pdata[!is.na(pdata$group), ]
common_samples <- intersect(colnames(exprSet_final), rownames(pdata_filtered))
exprSet_filtered <- exprSet_final[, common_samples]
pdata_filtered <- pdata_filtered[common_samples, ]


group <- factor(pdata_filtered$group, levels=c("Normal","Tumor"))
design <- model.matrix(~0+group)
colnames(design) <- levels(group)
contrast_matrix <- makeContrasts(Tumor - Normal, levels=design)

fit <- lmFit(exprSet_filtered, design)
fit2 <- contrasts.fit(fit, contrast_matrix)
fit2 <- eBayes(fit2)

deg_all <- topTable(fit2, coef=1, number=Inf, adjust="fdr") %>%
  rownames_to_column("Gene_Symbol")

deg_all <- deg_all %>% filter(AveExpr > 1)
deg_all <- deg_all %>%
  mutate(change = case_when(
    adj.P.Val < 0.05 & logFC >= 1 ~ "Up",
    adj.P.Val < 0.05 & logFC <= -1 ~ "Down",
    TRUE ~ "Stable"
  ))
deg_significant <- deg_all %>% filter(change != "Stable")

write.csv(deg_all, file.path(out_dir, paste0(gse,"_all_genes.csv")), row.names=F)
write.csv(deg_significant, file.path(out_dir, paste0(gse,"_DEG.csv")), row.names=F)
write.csv(exprSet_filtered, file.path(out_dir,paste0(gse,"_EXPR.csv")),row.names = T)

volcano_plot <- ggplot(deg_all, aes(x=logFC, y=-log10(adj.P.Val), color=change)) +
  geom_point(alpha=0.6, size=1.5) +
  scale_color_manual(values=c("Up"="red","Down"="blue","Stable"="gray")) +
  geom_vline(xintercept = c(-1,1), lty="dashed") +
  geom_hline(yintercept = -log10(0.05), lty="dashed") +
  labs(title=paste0(gse," volcano"),x="logFC",y="-log10(FDR)") +
  theme_bw()
ggsave(file.path(out_dir, paste0(gse,"_volcano.pdf")), volcano_plot, width=10, height=8)

top50 <- deg_significant %>% slice_max(abs(logFC), n=50)
expr_heat <- exprSet_filtered[top50$Gene_Symbol,]
expr_heat <- t(scale(t(expr_heat)))

group_annot <- data.frame(Group=pdata_filtered$group)
rownames(group_annot) <- colnames(expr_heat)

pheatmap(
  expr_heat, 
  annotation_col = group_annot, 
  show_colnames = F,
  show_rownames = T,
  color = colorRampPalette(c("blue","white","red"))(100),
  filename = file.path(out_dir, paste0(gse,"_heatmap.pdf")),
  width = 16, height = 10
)



# ==========================================================================
# ===================== ✅ GO & KEGG =====================
# ==========================================================================
library(stringr)
library(scales)
library(viridis)

if(nrow(deg_significant) > 5){
  topN <- 20
  wrapWidth <- 35
  
  ########## 一、GO-BP##########
  go <- enrichGO(
    gene = deg_significant$Gene_Symbol,
    OrgDb = org.Hs.eg.db,
    keyType = "SYMBOL",
    ont = "BP",
    pAdjustMethod = "fdr",
    qvalueCutoff = 0.05
  )
  
  if(!is.null(go) && nrow(go@result) > 0){
    go_df <- as.data.frame(go)
    write.csv(go_df, file.path(out_dir, paste0(gse, "_GO_all.csv")), row.names = F)
    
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
    
    # 1. GO 
    p_go_bar <- ggplot(go_rt, aes(x = Term_wrap, y = Count, fill = logFDR)) +
      geom_col(width = 0.78, color = "grey25", linewidth = 0.25) +
      coord_flip() +
      geom_text(aes(label = paste0("Count=", Count, "\nFDR=", signif(p.adjust, 3))), 
                hjust = -0.05, size = 3.2, lineheight = 0.95) +
      scale_fill_viridis(option = "D", name = expression(-log[10](FDR))) +
      scale_y_continuous(expand = expansion(mult = c(0, 0.18))) +
      labs(x = NULL, y = "Gene count", title = paste0(gse, " GO-BP Enrichment bar")) +
      theme_minimal(base_size = 11) +
      theme(plot.title = element_text(face = "bold"), panel.grid.major.y = element_blank())
    ggsave(file.path(out_dir, paste0(gse, "_GO_barplot.pdf")), p_go_bar, width = 9, height = 6, device = cairo_pdf)
    
    # 2. GO 
    p_go_lolli <- ggplot(go_rt, aes(x = Term_wrap, y = Count, color = logFDR)) +
      geom_segment(aes(x = Term_wrap, xend = Term_wrap, y = 0, yend = Count), 
                   linewidth = 1.2, lineend = "round") +
      geom_point(size = 4) +
      coord_flip() +
      geom_text(aes(label = Count), hjust = -0.8, size = 3.2) +
      scale_color_viridis(option = "D", name = expression(-log[10](FDR))) +
      scale_y_continuous(expand = expansion(mult = c(0, 0.18))) +
      labs(x = NULL, y = "Gene count", title = paste0(gse, " GO-BP Lollipop")) +
      theme_minimal(base_size = 11) +
      theme(plot.title = element_text(face = "bold"), panel.grid.major.y = element_blank())
    ggsave(file.path(out_dir, paste0(gse, "_GO_lollipop.pdf")), p_go_lolli, width = 9, height = 6, device = cairo_pdf)
    
    # 3. GO 
    xmax <- max(go_rt$GeneRatio, na.rm = TRUE)
    p_go_dot <- ggplot(go_rt, aes(x = GeneRatio, y = Term_wrap)) +
      geom_point(aes(size = Count, color = logFDR), alpha = 0.95) +
      scale_color_viridis(option = "D", name = expression(-log[10](FDR))) +
      scale_size_continuous(name = "Count") +
      scale_x_continuous(limits = c(0, xmax * 1.05), expand = expansion(mult = c(0, 0.02)),
                         labels = scales::percent_format(accuracy = 1)) +
      labs(x = "GeneRatio", y = NULL, title = paste0(gse, " GO-BP Bubble")) +
      theme_minimal(base_size = 11) +
      theme(plot.title = element_text(face = "bold"), panel.grid.major.y = element_blank())
    ggsave(file.path(out_dir, paste0(gse, "_GO_dotplot.pdf")), p_go_dot, width = 9, height = 6, device = cairo_pdf)
  }
  
  ########## 2. KEGG  ##########
  entrez_ids <- mapIds(org.Hs.eg.db, keys = deg_significant$Gene_Symbol, 
                       keytype = "SYMBOL", column = "ENTREZID")
  entrez_ids <- entrez_ids[!is.na(entrez_ids)]
  
  if(length(entrez_ids) > 0){
    kegg <- enrichKEGG(
      gene = entrez_ids,
      organism = "hsa",
      pvalueCutoff = 0.05
    )
    
    if(!is.null(kegg) && nrow(kegg@result) > 0){
      kegg_df <- as.data.frame(kegg)
      write.csv(kegg_df, file.path(out_dir, paste0(gse, "_KEGG_all.csv")), row.names = F)
      
      kegg_rt <- kegg_df %>%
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
      
      # 1. KEGG 
      p_kegg_bar <- ggplot(kegg_rt, aes(x = Term_wrap, y = Count, fill = logFDR)) +
        geom_col(width = 0.78, color = "grey25", linewidth = 0.25) +
        coord_flip() +
        geom_text(aes(label = paste0("Count=", Count, "\nFDR=", signif(p.adjust, 3))), 
                  hjust = -0.05, size = 3.2, lineheight = 0.95) +
        scale_fill_viridis(option = "D", name = expression(-log[10](FDR))) +
        scale_y_continuous(expand = expansion(mult = c(0, 0.18))) +
        labs(x = NULL, y = "Gene count", title = paste0(gse, " KEGG Enrichment bar")) +
        theme_minimal(base_size = 11) +
        theme(plot.title = element_text(face = "bold"), panel.grid.major.y = element_blank())
      ggsave(file.path(out_dir, paste0(gse, "_KEGG_barplot.pdf")), p_kegg_bar, width = 9, height = 6, device = cairo_pdf)
      
      # 2. KEGG 
      p_kegg_lolli <- ggplot(kegg_rt, aes(x = Term_wrap, y = Count, color = logFDR)) +
        geom_segment(aes(x = Term_wrap, xend = Term_wrap, y = 0, yend = Count), 
                     linewidth = 1.2, lineend = "round") +
        geom_point(size = 4) +
        coord_flip() +
        geom_text(aes(label = Count), hjust = -0.8, size = 3.2) +
        scale_color_viridis(option = "D", name = expression(-log[10](FDR))) +
        scale_y_continuous(expand = expansion(mult = c(0, 0.18))) +
        labs(x = NULL, y = "Gene count", title = paste0(gse, " KEGG Lollipop")) +
        theme_minimal(base_size = 11) +
        theme(plot.title = element_text(face = "bold"), panel.grid.major.y = element_blank())
      ggsave(file.path(out_dir, paste0(gse, "_KEGG_lollipop.pdf")), p_kegg_lolli, width = 9, height = 6, device = cairo_pdf)
      
      # 3. KEGG 
      xmax <- max(kegg_rt$GeneRatio, na.rm = TRUE)
      p_kegg_dot <- ggplot(kegg_rt, aes(x = GeneRatio, y = Term_wrap)) +
        geom_point(aes(size = Count, color = logFDR), alpha = 0.95) +
        scale_color_viridis(option = "D", name = expression(-log[10](FDR))) +
        scale_size_continuous(name = "Count") +
        scale_x_continuous(limits = c(0, xmax * 1.05), expand = expansion(mult = c(0, 0.02)),
                           labels = scales::percent_format(accuracy = 1)) +
        labs(x = "GeneRatio", y = NULL, title = paste0(gse, " KEGG Bubble")) +
        theme_minimal(base_size = 11) +
        theme(plot.title = element_text(face = "bold"), panel.grid.major.y = element_blank())
      ggsave(file.path(out_dir, paste0(gse, "_KEGG_dotplot.pdf")), p_kegg_dot, width = 9, height = 6, device = cairo_pdf)
    }
  }
}

cat("\n✅ ", gse, " GO + KEGG \n")

