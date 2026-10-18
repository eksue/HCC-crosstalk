# 基于已完成的完整链路表，快速重绘紧凑四层桑基图，不重复上游统计。
suppressPackageStartupMessages({
  library(tidyverse)
  library(ggsankey)
  library(ragg)
})

project_root <- "D:/codexworkplace/Project_02_肝细胞癌通路串扰相关分析"
input_dir <- file.path(project_root, "output", "2.6_药物敏感性分析", "final_4_results")
out_dir <- input_dir
link_file <- file.path(input_dir, "supporting_tables", "03_GENE_Drug_Target_16Hallmark_Links.csv")
sankey_links <- read.csv(link_file, check.names = FALSE)

# 依次筛选信息最丰富的 14 个关键基因、10 个药物和 18 个靶点。
top_genes <- sankey_links %>%
  group_by(Gene) %>%
  summarise(Link_n = n(), Drug_n = n_distinct(Drug), Max_abs_R = max(abs(Cor)), .groups = "drop") %>%
  arrange(desc(Drug_n), desc(Link_n), desc(Max_abs_R)) %>%
  slice_head(n = 14) %>% pull(Gene)
top_drugs <- sankey_links %>% filter(Gene %in% top_genes) %>%
  count(Drug, sort = TRUE) %>% slice_head(n = 10) %>% pull(Drug)
top_targets <- sankey_links %>%
  filter(Gene %in% top_genes, Drug %in% top_drugs) %>%
  count(Target, sort = TRUE) %>% slice_head(n = 18) %>% pull(Target)

sankey_draw <- sankey_links %>%
  filter(Gene %in% top_genes, Drug %in% top_drugs, Target %in% top_targets) %>%
  arrange(Gene, desc(abs(Cor))) %>%
  distinct(Gene, Drug, Target, Pathway, .keep_all = TRUE) %>%
  mutate(Pathway = recode(Pathway,
    HALLMARK_WNT_BETA_CATENIN_SIGNALING = "WNT/\u03B2-CATENIN",
    HALLMARK_TGF_BETA_SIGNALING = "TGF-\u03B2",
    HALLMARK_PI3K_AKT_MTOR_SIGNALING = "PI3K-AKT-mTOR",
    HALLMARK_INTERFERON_GAMMA_RESPONSE = "IFN-GAMMA RESPONSE",
    HALLMARK_INFLAMMATORY_RESPONSE = "INFLAMMATORY RESPONSE",
    HALLMARK_IL2_STAT5_SIGNALING = "IL2-STAT5",
    HALLMARK_G2M_CHECKPOINT = "G2M CHECKPOINT",
    HALLMARK_EPITHELIAL_MESENCHYMAL_TRANSITION = "EMT",
    HALLMARK_DNA_REPAIR = "DNA REPAIR",
    HALLMARK_APOPTOSIS = "APOPTOSIS",
    HALLMARK_ANGIOGENESIS = "ANGIOGENESIS",
    HALLMARK_P53_PATHWAY = "P53 PATHWAY",
    .default = str_remove(Pathway, "^HALLMARK_")
  ))
sankey_long <- make_long(sankey_draw, Gene, Drug, Target, Pathway)
sankey_long$x <- factor(
  sankey_long$x,
  levels = c("Gene", "Drug", "Target", "Pathway"),
  labels = c("Key gene", "Drug", "Target gene", "Cancer hallmark")
)

p <- ggplot(
  sankey_long,
  aes(x = x, next_x = next_x, node = node, next_node = next_node, fill = x)
) +
  geom_sankey(width = 0.24, smooth = 6, space = 8, flow.alpha = 0.32, na.rm = TRUE) +
  geom_sankey_text(aes(label = node), width = 0.24, space = 8,
                   size = 2.8, hjust = 0.02, na.rm = TRUE) +
  scale_fill_manual(values = c(
    "Key gene" = "#F39C12", "Drug" = "#1479B8",
    "Target gene" = "#C62828", "Cancer hallmark" = "#79BE35"
  )) +
  scale_x_discrete(position = "top") +
  theme_sankey(base_size = 10) +
  theme(
    axis.text.x = element_text(face = "bold", size = 12, color = "black"),
    axis.title.x = element_blank(),
    legend.position = "none",
    plot.margin = margin(10, 18, 10, 12)
  )

ggsave(file.path(out_dir, "08_4layer_Sankey_Gene_Highlight.pdf"), p,
       width = 14, height = 9, device = cairo_pdf, limitsize = FALSE)
ggsave(file.path(out_dir, "08_4layer_Sankey_Gene_Highlight.tiff"), p,
       width = 14, height = 9, device = ragg::agg_tiff,
       dpi = 600, compression = "lzw", limitsize = FALSE)
cat("紧凑桑基图完成：", nrow(sankey_draw), "条展示链路。\n")
