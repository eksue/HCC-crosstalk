setwd("C:/Users/LOGIN/Desktop/GSCADrug")


library(readxl)
library(tidyverse)
library(ggtext)

df <- read_xlsx("GdscIC50AndExprTable (1).xlsx")


df_all <- df %>% 
  mutate(
    sig = case_when(
      fdr < 0.0001 ~ "***",
      fdr < 0.01 ~ "**",
      fdr < 0.05 ~ "*",
      TRUE ~ ""
    ),
    gene_drug = paste0(symbol, "_", drug)
  )


df_filter_step1 <- df_all %>%
  filter(!symbol %in% c("CDKN2A", "SOCS3","E2F1"),
         !drug %in% c("Dasatinib"))               


sig_pairs_all <- df_filter_step1 %>% filter(abs(cor) > 0.3)

drug_sig_count <- sig_pairs_all %>%
  count(drug, name = "sig_num") %>%
  filter(sig_num >= 2)
keep_drugs <- unique(drug_sig_count$drug)


gene_sig_count <- sig_pairs_all %>%
  count(symbol, name = "sig_num") %>%
  filter(sig_num >= 2)
keep_genes <- unique(gene_sig_count$symbol)

plot_df <- df_filter_step1 %>%
  filter(symbol %in% keep_genes & drug %in% keep_drugs)

sig_plot <- plot_df %>% filter(abs(cor) > 0.3)


drug_order <- df_filter_step1 %>%  
  group_by(drug) %>%
  summarise(
    max_abs_cor = max(abs(cor)),
    mean_cor = mean(cor),
    .groups = "drop"
  ) %>%
  mutate(group = ifelse(mean_cor < 0, "neg", "pos")) %>%
  arrange(group, -max_abs_cor) %>%
  pull(drug)


gene_order <- df_filter_step1 %>%  
  group_by(symbol) %>%
  summarise(
    max_abs_cor = max(abs(cor)),
    mean_cor = mean(cor),
    .groups = "drop"
  ) %>%
  mutate(group = ifelse(mean_cor < 0, "neg", "pos")) %>%
  arrange(group, -max_abs_cor) %>%
  pull(symbol)
# ==========================================================================================


plot_df <- plot_df %>%
  mutate(
    symbol = factor(symbol, levels = gene_order) %>% droplevels(),
    drug = factor(drug, levels = drug_order) %>% droplevels()
  )
sig_plot <- sig_plot %>%
  mutate(
    symbol = factor(symbol, levels = gene_order) %>% droplevels(),
    drug = factor(drug, levels = drug_order) %>% droplevels()
  )


# ====================== 

p_heat <- ggplot(plot_df, aes(x = drug, y = symbol)) +
  geom_tile(aes(fill = cor), color = "white", linewidth = 0.03) +
  geom_text(
    data = sig_plot,
    aes(label = sig, size = sig),
    fontface = "bold",
    color = "black",
    alpha = 0.85
  ) +
  scale_size_manual(
    values = c("*" = 1.8, "**" = 2.3, "***" = 2.8),
    guide = "none"
  ) +
  scale_fill_gradient2(
    low = "#0051a2", mid = "#f7f7f7", high = "#c41e3a",
    midpoint = 0, limits = c(-0.5, 0.5),
    name = "Pearson Correlation",
    breaks = c(-0.5, -0.25, 0, 0.25, 0.5)
  ) +
  labs(
    x = "Compound Drug (≥2 significant correlation pairs)",
    y = "Gene Symbol (≥2 significant correlation pairs)",
    title = "Gene-Drug Correlation Matrix in LIHC",
    subtitle = "Only genes & compounds with ≥2 |cor| > 0.3 significant pairs\n* FDR < 0.05; ** FDR < 0.01; *** FDR < 0.001"
  ) +
  scale_x_discrete(expand = c(0, 0)) +
  scale_y_discrete(expand = c(0, 0)) +
  theme_bw() +
  theme(
    plot.margin = margin(t = 18, r = 22, b = 22, l = 12),
    plot.title = element_text(hjust = 0.5, size = 16, face = "bold", margin = margin(b = 6)),
    plot.subtitle = element_text(hjust = 0.5, size = 11, lineheight = 1.3, margin = margin(b = 12)),
    axis.title.x = element_text(size = 13, face = "bold", margin = margin(t = 10)),
    axis.title.y = element_text(size = 13, face = "bold", margin = margin(r = 10)),
    axis.text.x = element_text(angle = 60, hjust = 1, size = 7.8, color = "#222222"),
    axis.text.y = element_text(size = 8.5, color = "#222222"),
    legend.position = "right",
    legend.title = element_text(size = 11, face = "bold"),
    legend.text = element_text(size = 9),
    legend.key.width = unit(1.8, "cm"),
    legend.key.height = unit(0.35, "cm"),
    legend.margin = margin(l = 10),
    panel.grid = element_blank(),
    panel.border = element_rect(linewidth = 0.4)
  )


ggsave("GDSC_heatmap_filter2sig.png", p_heat, width = 20, height = 12, dpi = 300)
ggsave("GDSC_heatmap_filter2sig.pdf", p_heat, width = 20, height = 12, dpi = 300)
print(p_heat)
