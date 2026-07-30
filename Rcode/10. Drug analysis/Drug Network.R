rm(list = ls())
gc()

library(readxl)
library(dplyr)
library(tidyr)
library(ggplot2)
library(ggpubr)
library(stringr)
library(tidygraph)
library(ggraph)
library(igraph)
library(tibble)
library(ggalluvial)
library(clusterProfiler)
library(org.Hs.eg.db)

setwd("C:/Users/LOGIN/Desktop/LIHCDRUG/GDSC")

# ====================== 1.  ======================
expr_raw <- read.delim("Cell_line_RMA_proc_basalExp.txt", 
                       header = TRUE, sep = "\t", check.names = FALSE)

expr <- expr_raw %>%
  mutate(GeneSymbol = make.unique(as.character(expr_raw[,1]))) %>%
  column_to_rownames("GeneSymbol") %>%
  dplyr::select(-1)

# ====================== 2.  ======================
cell_anno <- read_excel("Cell_Lines_Details.xlsx")

cell_map <- cell_anno %>%
  dplyr::select(`COSMIC identifier`, `Sample Name`) %>%
  mutate(
    expr_colname = paste0("DATA.", `COSMIC identifier`),
    CELL_LINE_NAME = str_squish(toupper(`Sample Name`))
  )

colnames(expr) <- cell_map$CELL_LINE_NAME[match(colnames(expr), cell_map$expr_colname)]
expr <- expr[, !is.na(colnames(expr))]

# ====================== 3.  ======================
target_genes <- read.table("./gene.txt", header = F, sep = "\t", stringsAsFactors = F)$V1
target_genes <- unique(target_genes)
target_genes <- target_genes[target_genes %in% rownames(expr)]

expr_sub <- expr[target_genes, , drop=FALSE] %>%
  t() %>%
  as.data.frame() %>%
  rownames_to_column("CellLine") %>%
  mutate(CellLine = str_squish(toupper(CellLine)))

# ====================== 4.  ======================
ic50 <- read_excel("GDSC2_fitted_dose_response_27Oct23.xlsx")

colnames(ic50)

keep_cols <- c("CELL_LINE_NAME", "DRUG_NAME", "LN_IC50", "AUC", "RMSE", "Z_SCORE")
ic50_clean <- ic50[, keep_cols]


colnames(ic50_clean)[colnames(ic50_clean)=="CELL_LINE_NAME"] <- "CellLine"
colnames(ic50_clean)[colnames(ic50_clean)=="DRUG_NAME"] <- "Drug"
colnames(ic50_clean)[colnames(ic50_clean)=="LN_IC50"] <- "logIC50"


ic50_clean$CellLine <- str_squish(toupper(ic50_clean$CellLine))
ic50_clean <- ic50_clean[!is.na(ic50_clean$logIC50), ]
head(ic50_clean)


merged <- inner_join(ic50_clean, expr_sub, by="CellLine") %>%
  filter(RMSE < 0.3, AUC > 0.5) 

merged <- merged %>%
  mutate(across(all_of(target_genes), as.numeric), logIC50 = as.numeric(logIC50))


cor_results <- list()

for (g in target_genes) {
  res <- merged %>%
    group_by(Drug) %>%
    filter(n() >= 5) %>%
    summarise(
      Gene = g,
      Cor = cor(.data[[g]], logIC50, use = "complete.obs"),
      P = cor.test(.data[[g]], logIC50)$p.value,
      .groups = "drop"
    )
  cor_results[[g]] <- res
}

all_cor <- bind_rows(cor_results)

# FDR
all_cor <- all_cor %>%
  mutate(FDR = p.adjust(P, method = "fdr")) %>%
  filter(!is.na(Cor), !is.na(FDR))


sig_cor <- all_cor %>%
  filter(
    FDR < 0.05,          
    abs(Cor) >= 0.3      
  ) %>%
  group_by(Gene) %>%
  slice_max(abs(Cor), n = 20) %>%  
  ungroup()

write.csv(sig_cor, "Gene_All_Drug_Strict_FDR0.05.csv", row.names = F)
network_data_filtered <- sig_cor

# ====================== 7.======================
edges <- network_data_filtered %>%
  mutate(
    from = Gene,
    to = Drug,
    Correlation = Cor,
    Pvalue = P
  ) %>%
  mutate(
    type = ifelse(Correlation < 0, "Negative (Sensitive)", "Positive (Resistant)"),
    strength = abs(Correlation)
  )

all_nodes <- unique(c(edges$from, edges$to))
nodes <- data.frame(
  name = as.character(all_nodes),
  type = ifelse(all_nodes %in% target_genes, "Gene", "Drug"),
  stringsAsFactors = FALSE
)

g <- tbl_graph(nodes = nodes, edges = edges, directed = FALSE)


p_net <- ggraph(g, layout = "fr") +

  geom_edge_arc(
    aes(color = type, alpha = strength),  
    strength = 0.3,
    width = 1.2  
  ) +
  geom_node_point(aes(fill = type), shape = 21, size = 7, stroke = 1.5, color = "white") +
  geom_node_text(aes(label = name), repel = TRUE, size = 3.5, max.overlaps = 100) +
  
  
  scale_edge_color_manual(
    values = c("Negative (Sensitive)" = "#00A08A", "Positive (Resistant)" = "#F98400"),
    name = "Correlation Type"
  ) +
  
  scale_alpha_continuous(range = c(0.4, 1), name = "Strength (|R|)") +
  scale_fill_manual(values = c("Gene" = "#E53935", "Drug" = "#2196F3"), name = "Node Type") +
  
  labs(
    title = "Gene-Drug Sensitivity Network",
    subtitle = "All genes | FDR<0.05, |R|>0.3 "
  ) +
  theme_void() +
  theme(
    plot.title = element_text(hjust = 0.5, size = 15, face = "bold"),
    plot.subtitle = element_text(hjust = 0.5),
    legend.position = "bottom",
    legend.box = "vertical"
  )

print(p_net)
ggsave("01_AllGene_StrictDrug_Network.pdf", p_net, width = 14, height = 10, dpi = 300)

# ====================== 8. ==================
gene_drug_table <- sig_cor %>%
  mutate(
    Relationship = ifelse(Cor > 0, "Resistant", "Sensitive"),
    Cor = round(Cor, 3),
    FDR = round(FDR, 4)
  ) %>%
  dplyr::select(Gene, Drug, Cor, P, FDR, Relationship) %>%
  arrange(Gene, desc(abs(Cor)))

write.csv(gene_drug_table, "02_AllGene_Drug_Classify.csv", row.names=F)

# ====================== 9. ======================
p_count <- gene_drug_table %>%
  count(Gene, Relationship) %>%
  ggplot(aes(x=Gene, y=n, fill=Relationship)) +
  geom_col(position="dodge", width=0.6) +
  geom_text(aes(label=n), position=position_dodge(0.6), vjust=-0.3, size=4) +
  scale_fill_manual(values=c("Sensitive"="#00A08A", "Resistant"="#F98400")) +
  labs(title="Significant Drug Count per Gene") +
  theme_bw() + theme(plot.title=element_text(hjust=0.5))

print(p_count)
ggsave("03_Gene_Drug_Count.pdf", p_count, width=8, height=5, dpi=300)

# ====================== 10.  ======================
drug_indication_dict <- list(
  LIHC = c("Sorafenib","Lenvatinib","Regorafenib","Cabozantinib","Sunitinib","Nintedanib"),
  LUAD = c("Erlotinib","Gefitinib","Osimertinib","Crizotinib","Ceritinib"),
  BRCA = c("Tamoxifen","Fulvestrant","Palbociclib","Ribociclib"),
  COAD = c("Cetuximab","Irinotecan","Oxaliplatin"),
  LAML = c("Venetoclax","Ibrutinib","Bortezomib","Rituximab"),
  Pancancer = c("Doxorubicin","Paclitaxel","Docetaxel","Cisplatin","Carboplatin")
)

get_ind <- function(d){
  for(ca in names(drug_indication_dict)){
    if(any(str_detect(d, fixed(drug_indication_dict[[ca]], T)))) return(ca)
  }
  return("Others")
}

gene_drug_clinical <- gene_drug_table %>% mutate(Indication = sapply(Drug, get_ind))
write.csv(gene_drug_clinical, "04_Gene_Drug_Indication_Info.csv", row.names=F)

# ====================== 11. ======================
ind_count <- gene_drug_clinical %>% count(Indication, name="n")
p_ind <- ggplot(ind_count, aes(x=Indication, y=n, fill=Indication)) +
  geom_col() + coord_flip() + geom_text(aes(label=n), hjust=-0.1) +
  labs(title="Distribution of Drug Indications") + theme_bw() +
  theme(plot.title=element_text(hjust=0.5), legend.position="none")

print(p_ind)
ggsave("05_Drug_Indication_Dist.pdf", p_ind, width=10, height=6, dpi=300)

# ====================== 12.  ======================
p_gene_ind <- gene_drug_clinical %>%
  count(Gene, Indication) %>%
  ggplot(aes(x=Gene, y=Indication, size=n, color=Gene)) +
  geom_point() + scale_size_continuous(range=c(3,12)) +
  labs(title="Gene and Drug Indication Association") + theme_bw() +
  theme(plot.title=element_text(hjust=0.5))

print(p_gene_ind)
ggsave("06_Gene_Indication_Relation.pdf", p_gene_ind, width=10, height=6, dpi=300)



hallmark <- read_excel("./hallmark.xlsx") %>%
  dplyr::select(GENE_SYMBOL, HALLMARK) %>%
  dplyr::distinct() %>%
  dplyr::filter(!is.na(GENE_SYMBOL), !is.na(HALLMARK))


drugbank <- read.delim("drug_targets.txt", header = TRUE, sep = "\t", stringsAsFactors = FALSE)
db_clean <- drugbank %>%
  dplyr::select(Drug = drug_name, Target = gene_name) %>%
  dplyr::distinct() %>%
  dplyr::filter(!is.na(Drug), !is.na(Target))


gene_drug_target <- gene_drug_clinical %>%
  dplyr::left_join(db_clean, by = "Drug") %>%
  dplyr::filter(!is.na(Target))

gene_drug_target_pathway <- gene_drug_target %>%
  dplyr::left_join(hallmark, by = c("Target" = "GENE_SYMBOL")) %>%
  dplyr::filter(!is.na(HALLMARK)) %>%
  dplyr::rename(Pathway = HALLMARK)


write.csv(gene_drug_target_pathway, "07_Gene_Drug_Target_Pathway_Full.csv", row.names = FALSE)

# ------------------------------------------------------



# ================= 1. ================

if (!requireNamespace("devtools", quietly = TRUE)) {
  install.packages("devtools")
}

# ggsankey
if (!requireNamespace("ggsankey", quietly = TRUE)) {
  devtools::install_github("davidsjoberg/ggsankey")
}


library(ggsankey)
library(tidyverse)
library(RColorBrewer)

# ================= 2.  ==================

sankey_dtp <- gene_drug_target_pathway %>%
  dplyr::group_by(Gene) %>%
  dplyr::slice_max(abs(Cor), n = 10) %>%
  dplyr::ungroup() %>%
  dplyr::select(Drug, Target, Pathway) %>%
  dplyr::distinct()


set.seed(123)


sankey_data <- sankey_dtp %>%
  make_long(Drug, Target, Pathway)


sankey_data$x <- factor(
  sankey_data$x,
  levels = c("Drug", "Target", "Pathway"),
  labels = c("Drug", "Target Gene", "Cancer Hallmark Pathway")
)



all_nodes <- unique(sankey_data$node)
drug_nodes <- unique(sankey_dtp$Drug)
target_nodes <- unique(sankey_dtp$Target)
pathway_nodes <- unique(sankey_dtp$Pathway)


drug_pal <- colorRampPalette(c("#E6F0FF", "#2166AC"))(length(drug_nodes))

target_pal <- colorRampPalette(c("#FFE8E8", "#B2182B"))(length(target_nodes))

path_pal <- colorRampPalette(c("#E8F5E9", "#1A9850"))(length(pathway_nodes))


names(drug_pal) <- drug_nodes
names(target_pal) <- target_nodes
names(path_pal) <- pathway_nodes
all_colors <- c(drug_pal, target_pal, path_pal)


sankey_plot <- ggplot(
  data = sankey_data,
  aes(
    x = x,
    next_x = next_x,
    node = node,
    next_node = next_node,
    fill = factor(node)
  )
) +

  geom_sankey(
    width = 0.18,      
    smooth = 5,         
    space = 12,         
    na.rm = TRUE,
    flow.alpha = 0.7    
  ) +

  geom_sankey_text(
    aes(label = node),
    width = 0.2,
    space = 12,
    size = 3.2,
    color = "black",
    hjust = 0.1
  ) +

  theme_sankey(base_size = 12) +

  scale_fill_manual(values = all_colors) +

  theme(
    plot.title = element_text(hjust = 0.5, size = 15, face = "bold"),
    plot.margin = unit(c(0.6, 0.6, 0.6, 0.6), "cm"),
    axis.text.x = element_text(color = "black", size = 12, face = "bold"),
    panel.background = element_rect(fill = "white", colour = NA),
    plot.background = element_rect(fill = "white", colour = NA),
    legend.position = "none"  
  ) +
  labs(title = "Drug-Target-Cancer Hallmark Pathway Sankey Diagram")



ggsave(
  filename = "08_Sankey_Drug_Target_Pathway.pdf",
  plot = sankey_plot,
  height = 8,
  width = 16,
  device = cairo_pdf,
  dpi = 300
)


# ------------------------------------------------------
if (!requireNamespace("devtools", quietly = TRUE)) install.packages("devtools")
if (!requireNamespace("ggsankey", quietly = TRUE)) devtools::install_github("davidsjoberg/ggsankey")
library(ggsankey)
library(tidyverse)
library(RColorBrewer)

add_genes <- c("GPC3","FBP1","TP53","CTNNB1")


sankey_dtp_original <- gene_drug_target_pathway %>%
  group_by(Gene) %>%
  slice_max(abs(Cor), n = 10) %>%
  ungroup() %>%
  dplyr::select(Gene, Drug, Target, Pathway)

sankey_dtp_extra <- gene_drug_target_pathway %>%
  filter(Gene %in% add_genes) %>%
  group_by(Gene) %>%
  slice_max(abs(Cor), n = 10) %>%
  ungroup() %>%
  dplyr::select(Gene, Drug, Target, Pathway)

sankey_dtp <- bind_rows(sankey_dtp_original, sankey_dtp_extra) %>% distinct()

set.seed(123)

sankey_data <- sankey_dtp %>% make_long(Gene, Drug, Target, Pathway)


sankey_data$x <- factor(
  sankey_data$x,
  levels = c("Gene","Drug","Target","Pathway"),
  labels = c("Key Gene","Drug","Target Gene","Cancer Hallmark Pathway")
)


all_nodes <- unique(sankey_data$node)
gene_nodes <- unique(sankey_dtp$Gene)
drug_nodes <- unique(sankey_dtp$Drug)
target_nodes <- unique(sankey_dtp$Target)
path_nodes <- unique(sankey_dtp$Pathway)


gene_pal <-colorRampPalette(c("#FFFFE0", "#E67E22"))(length(gene_nodes))
names(gene_pal) <- gene_nodes

drug_pal <- colorRampPalette(c("#E6F0FF", "#2166AC"))(length(drug_nodes))
names(drug_pal) <- drug_nodes

target_pal <- colorRampPalette(c("#FFE8E8", "#B2182B"))(length(target_nodes))
names(target_pal) <- target_nodes

path_pal <- colorRampPalette(c("#E8F5E9", "#1A9850"))(length(path_nodes))
names(path_pal) <- path_nodes

all_colors <- c(gene_pal, drug_pal, target_pal, path_pal)


sankey_plot <- ggplot(sankey_data,
                      aes(x = x, next_x = next_x, node = node, next_node = next_node, fill = factor(node))) +
  geom_sankey(
    width = 0.16,
    smooth = 5,
    space = 26,
    na.rm = TRUE,
    flow.alpha = 0.4
  ) +
  geom_sankey_text(aes(label = node), width = 0.2, space = 26, size = 3, hjust = 0.1) +
  theme_sankey(base_size = 12) +
  scale_fill_manual(values = all_colors) +
  theme(
    plot.title = element_text(hjust = 0.5, size = 15, face = "bold"),
    plot.margin = unit(c(0.8, 0.8, 0.8, 0.8), "cm"),
    axis.text.x = element_text(size = 12, face = "bold"),
    panel.background = element_rect(fill = "white", colour = NA),
    plot.background = element_rect(fill = "white", colour = NA),
    legend.position = "none"
  ) +
  labs(title = "Gene-Drug-Target-Cancer Hallmark Pathway Sankey Diagram")

print(sankey_plot)
ggsave("08_4layer_Sankey_Gene_Highlight.pdf", sankey_plot, width = 22, height = 10, dpi = 300, device = cairo_pdf)







edges_dt <- gene_drug_target_pathway %>%
  dplyr::select(from = Drug, to = Target) %>%
  dplyr::distinct() %>%
  mutate(type = "Drug-Target")

edges_tp <- gene_drug_target_pathway %>%
  dplyr::select(from = Target, to = Pathway) %>%
  dplyr::distinct() %>%
  mutate(type = "Target-Pathway")

edges_all <- bind_rows(edges_dt, edges_tp)

all_nodes <- unique(c(edges_all$from, edges_all$to))
nodes_all <- data.frame(
  name = as.character(all_nodes),
  stringsAsFactors = FALSE
)


nodes_all$type <- ifelse(
  nodes_all$name %in% gene_drug_table$Drug, "Drug",
  ifelse(
    nodes_all$name %in% db_clean$Target, "Target",
    "CancerhallmarkPathway"
  )
)

g_full <- tbl_graph(nodes = nodes_all, edges = edges_all, directed = FALSE)


p_fullnet <- ggraph(g_full, layout = "fr") +
  
  geom_edge_link(aes(color = type), alpha = 0.75, width = 1.3) +
  
  geom_node_point(aes(fill = type), size = 7, stroke = 2, shape = 21, color = "white") +
  
  geom_node_text(aes(label = name), repel = TRUE, size = 3.3, max.overlaps = 100, fontface = "bold") +
  
  scale_edge_color_manual(
    values = c("Drug-Target" = "#d62728", "Target-Pathway" = "#1f77b4"),
    name = "Edge Connection"
  ) +
  scale_fill_manual(
    values = c("Drug" = "#ff7f0e", "Target" = "#2ca02c", "CancerhallmarkPathway" = "#9467bd"),
    name = "Node Category"
  ) +
  theme_void() +
  labs(title = "Drug-Target-Cancerhallmark Pathway Interaction Network") +
  theme(
    plot.title = element_text(hjust = 0.5, size = 16, face = "bold"),
    legend.position = "bottom",
    legend.box = "vertical",
    legend.key.size = unit(1, "cm"),
    legend.text = element_text(size = 11),
    legend.title = element_text(size = 12, face = "bold")
  )

print(p_fullnet)
ggsave("09_Drug_Target_Pathway_Network.pdf", p_fullnet, width = 15, height = 11, dpi = 300)




library(ggpubr)
library(dplyr)
library(ggplot2)

# ====================== gene======================
target_gene <- "TP53"
# target_gene <- "TP53" / target_gene <- "MYC" / target_gene <- "BHLHE41"
# ======================================================================

## 1. 
target_cor <- all_cor %>%
  filter(Gene == target_gene, abs(Cor) > 0.25)
select_drugs <- unique(target_cor$Drug)

if(length(select_drugs) == 0){
  stop(paste("", target_gene, "|Cor|>0.25"))
}
cat("gene：", target_gene, "\n")
cat("drug：", length(select_drugs), "\n")
cat("list：", select_drugs, "\n")

## 2. 
expr_target <- expr_sub %>%
  dplyr::select(CellLine, all_of(target_gene)) %>%
  set_names(c("CellLine", "gene_exp")) %>%
  drop_na(gene_exp)

expr_median <- median(expr_target$gene_exp)
expr_target <- expr_target %>%
  mutate(
    group = case_when(
      gene_exp <= expr_median ~ "low",
      gene_exp > expr_median ~ "high"
    ),
    group = factor(group, levels = c("low", "high"))
  ) %>%
  dplyr::select(CellLine, group)

## 3. 
ic50_plot_df <- merged %>%
  filter(Drug %in% select_drugs) %>%
  dplyr::select(CellLine, Drug, logIC50) %>%
  inner_join(expr_target, by = "CellLine")

# ====================== 1.  ======================
group_p_raw <- ic50_plot_df %>%
  group_by(Drug) %>%
  summarise(
    P_raw = wilcox.test(logIC50 ~ group)$p.value,
    .groups = "drop"
  )

## BH
group_stat_result <- group_p_raw %>%
  mutate(
    FDR_group = p.adjust(P_raw, method = "fdr"),
    sig_star = case_when(
      FDR_group < 0.001 ~ "***",
      FDR_group < 0.01  ~ "**",
      FDR_group < 0.05  ~ "*",
      TRUE ~ "ns"
    ),
    # FDR
    fdr_label = ifelse(
      FDR_group < 0.0001,
      paste0("FDR = ", sprintf("%.2e", FDR_group), " ", sig_star),
      paste0("FDR = ", sprintf("%.4f", FDR_group), " ", sig_star)
    )
  ) %>%
  dplyr::select(Drug, P_raw, FDR_group, sig_star, fdr_label)

# 



csv_name <- paste0(target_gene, "_Group_Compare_P_FDR_Result.csv")
write.csv(group_stat_result, csv_name, row.names = FALSE)
cat("\n✅ ", csv_name, "\n")

# ====================== 2. =====================
star_pos <- ic50_plot_df %>%
  group_by(Drug) %>%
  summarise(
    y_top = max(logIC50, na.rm = TRUE) * 1.09,
    .groups = "drop"
  ) %>%
  left_join(group_stat_result[, c("Drug", "fdr_label")], by = "Drug")


p_gene_ic50 <- ggplot(ic50_plot_df, aes(x = group, y = logIC50, fill = group)) +
  geom_violin(scale = "width", trim = TRUE, linewidth = 0.4) +
  geom_boxplot(
    width = 0.12,
    aes(fill = group),
    alpha = 0.8,
    outlier.shape = NA,
    color = "black"
  ) +
  geom_text(
    data = star_pos,
    aes(x = 1.5, y = y_top, label = fdr_label),
    inherit.aes = FALSE,
    size = 4.2
  ) +
  facet_wrap(~Drug, scales = "free_y", ncol = 2) +
  scale_fill_manual(values = c("low" = "#2255BB", "high" = "#CC2222")) +
  labs(
    y = "Predicted ln(IC50)",
    x = paste0(target_gene, " expression group"),
    title = paste0("IC50 difference between ", target_gene, " low/high expression groups"),
    subtitle = "Filter: |Correlation| > 0.25\n* FDR < 0.05; ** FDR < 0.01; *** FDR < 0.001\n(FDR derived from low vs high group Wilcox comparison)"
  ) +
  theme_bw(base_size = 12) +
  theme(
    plot.title = element_text(hjust = 0.5, size = 14, face = "bold", margin = margin(b = 8)),
    plot.subtitle = element_text(hjust = 0.5, size = 11),
    legend.position = "none",
    strip.background = element_rect(fill = "white", linewidth = 0.7),
    strip.text = element_text(size = 13, face = "bold"),
    panel.grid = element_blank(),
    axis.text = element_text(size = 10),
    panel.border = element_rect(linewidth = 0.8)
  )


total_n <- length(select_drugs)
row_n <- ceiling(total_n / 2)
plot_height <- row_n * 3.3

pdf_name <- paste0("10_", target_gene, "_IC50_Violin_GroupCompare_FDR.pdf")
png_name <- paste0("10_", target_gene, "_IC50_Violin_GroupCompare_FDR.png")

ggsave(
  pdf_name,
  p_gene_ic50,
  width = 10,
  height = plot_height,
  dpi = 300
)
ggsave(
  png_name,
  p_gene_ic50,
  width = 10,
  height = plot_height,
  dpi = 300,
  bg = "white"
)
