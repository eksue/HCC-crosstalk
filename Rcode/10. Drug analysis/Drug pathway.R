rm(list = ls())
gc()
setwd("C:/Users/LOGIN/Desktop/LIHCDRUG/GDSC")
library(tidyverse)
library(ggpubr)
library(GSVA)
library(limma)
library(data.table)
library(GSEABase)
library(dplyr)
library(tidyverse)
library(rstatix) 
out_dir <- "Output"
if (!dir.exists(out_dir)) dir.create(out_dir)

hub90 <- read.table("geneBrowser90.txt", header=F)[,1]


exp_raw <- fread("TCGA-LIHC_Filtered_ExpMatrix.csv", header=T)

exp_mat <- exp_raw %>% column_to_rownames(colnames(.)[1])

hub_keep <- intersect(hub90, rownames(exp_mat))
hub_exp <- exp_mat[hub_keep,]


ic50_df <- read.csv("TCGADrugPredictions.csv", row.names=1)

target_drugs <- colnames(ic50_df)
ic50_filter <- ic50_df[,target_drugs] %>% rownames_to_column("sample_id")


gmt <- GSEABase::getGmt( "my_hallmark_FINAL.gmt" )

all_path_names <- names(gmt)


gsva_param <- gsvaParam(
  exprData = as.matrix(exp_mat),
  geneSets = gmt,
  kcdf = "Gaussian" 
)

# 3. GSVA
gsva_result <- gsva(gsva_param)

gsva_all <- as.data.frame(t(gsva_result)) %>%
  rownames_to_column("sample_id")


all_path_names <- setdiff(colnames(gsva_all), "sample_id")





# ========== 1. 90gene
sample_hub_mean <- colMeans(hub_exp, na.rm=T)
meta <- data.frame(
  sample_id = names(sample_hub_mean),
  hub_mean = sample_hub_mean
)
meta$hub_group <- ifelse(meta$hub_mean > median(meta$hub_mean), "Hub-high", "Hub-low")

# 2. IC50
ic50_filter <- ic50_df %>%
  select(all_of(target_drugs)) %>%
  rownames_to_column("sample_id")
ic50_meta <- left_join(ic50_filter, meta, by="sample_id")


ic50_long <- ic50_meta %>%
  pivot_longer(
    cols = all_of(target_drugs),
    names_to = "Drug",
    values_to = "IC50"
  ) %>%
  mutate(Drug = factor(Drug, levels = target_drugs))

drug_mean_ic50 <- ic50_long %>%
  group_by(Drug) %>%
  summarise(mean_IC50 = mean(IC50, na.rm = TRUE), .groups = "drop")


keep_drug <- drug_mean_ic50 %>%
  filter(mean_IC50 <= 50) %>%
  pull(Drug)


ic50_long <- ic50_long %>%
  filter(Drug %in% keep_drug)

message(paste0(" length(keep_drug), "))

# ========== IC50 ==========

hub_ic50_all_p <- ic50_long %>%
  
  group_by(Drug) %>%
  summarise(
    n_high = sum(hub_group=="Hub-high"),
    n_low  = sum(hub_group=="Hub-low"),
    median_high =
      median(
        IC50[hub_group=="Hub-high"],
        na.rm=T
      ),
    median_low =
      median(
        IC50[hub_group=="Hub-low"],
        na.rm=T
      ),
    effect_size =median_high - median_low,
    p =
      ifelse(
        n_high>=3 & n_low>=3,
        wilcox.test(
          IC50 ~ hub_group,
          exact=FALSE
        )$p.value,
        NA
      ),
    .groups="drop"
  ) %>%
  filter(!is.na(p)) %>%

  mutate(
    FDR =
      p.adjust(
        p,
        method="BH"
      ),
    direction =
      case_when(
        effect_size>0 ~
          "Higher IC50 in Hub-high",
        effect_size<0 ~
          "Lower IC50 in Hub-high",
        TRUE~
          "No difference"
      ),
    p.signif =
      case_when(
        FDR<0.001 ~ "***",
        FDR<0.01  ~ "**",
        FDR<0.05  ~ "*",
        TRUE ~ "ns"
      )
  )
write.csv(
  hub_ic50_all_p,
  "Hub_AllDrug_IC50_Wilcox_BH_FDR.csv",
  row.names=FALSE
)



# ============================================================

sig_drug_list <-
  hub_ic50_all_p %>%
  filter(
    FDR <0.05
  ) %>%
  pull(Drug)



if(length(sig_drug_list)>0){
  
  
  ic50_sig_long <-
    ic50_long %>%
    filter(
      Drug %in% sig_drug_list
    ) %>%
    left_join(
      hub_ic50_all_p,
      by="Drug"
    )
  
  
  

  batch_size <- 10
  
  
  drug_batches <-
    split(
      sig_drug_list,
      ceiling(seq_along(sig_drug_list)/batch_size)
    )
  
  
  for(i in seq_along(drug_batches)){
    
    
    batch_drugs <- drug_batches[[i]]
    
    
    plot_df <-
      ic50_sig_long %>%
      filter(
        Drug %in% batch_drugs
      )
    
    
    
    p1 <-
      ggplot(
        plot_df,
        aes(
          x=hub_group,
          y=IC50,
          fill=hub_group
        )
      )+
      geom_violin(
        alpha=0.7
      )+
      geom_boxplot(
        width=0.15,
        fill="white"
      )+
      
      
      geom_text(
        data=
          plot_df %>%
          distinct(
            Drug,
            FDR,
            p.signif
          ),
        
        aes(
          x=1.5,
          y=Inf,
          label=
            paste0(
              "FDR=",
              sprintf("%.2e",FDR),
              " ",
              p.signif
            )
        ),
        
        inherit.aes=FALSE,
        vjust=1.5,
        size=3
      )+
      
      
      facet_wrap(
        ~Drug,
        scales="free_y",
        ncol=5
      )+
      
      
      scale_fill_manual(
        values=
          c(
            "Hub-high"="#d62828",
            "Hub-low"="#0077b6"
          )
      )+
      
      
      theme_bw()+
      theme(
        legend.position="top",
        strip.text=
          element_text(
            face="bold"
          )
      )+
      labs(
        x="Hub Gene Group",
        y="Predicted IC50"
      )
    ggsave(
      paste0(
        out_dir,
        "/IC50_sigDrug_batch",
        i,
        ".pdf"
      ),
      p1,
      width=18,
      height=8,
      dpi=300
    )
  }

}




# ========== GSVA ==========
all_path_p <- NULL
drug_name <- "Sorafenib_1085"


drug_sub <- ic50_meta %>%
  select(sample_id, IC50 = all_of(drug_name))


q25 <- quantile(drug_sub$IC50, probs = 0.25, na.rm = TRUE)
q75 <- quantile(drug_sub$IC50, probs = 0.75, na.rm = TRUE)


drug_sub <- drug_sub %>%
  mutate(
    drug_group = case_when(
      IC50 >= q75 ~ "Drug-resistant",   
      IC50 <= q25 ~ "Drug-sensitive",    
      TRUE ~ NA_character_               
    )
  ) %>%
  filter(!is.na(drug_group))  

# GSVA
gsva_plot_df <- left_join(gsva_all, drug_sub, by = "sample_id") %>%
  drop_na(drug_group) %>%  
  pivot_longer(
    cols = any_of(all_path_names),
    names_to = "Pathway",
    values_to = "GSVA_score"
  ) %>%
  mutate(Pathway = factor(Pathway, levels = all_path_names))

# Wilcox+FDR
path_stat <- gsva_plot_df %>%
  group_by(Pathway) %>%
  rstatix::wilcox_test(
    GSVA_score ~ drug_group,
    exact = FALSE
  ) %>%
  ungroup() %>%
  mutate(
    FDR = p.adjust(p, method = "BH"),
    p.signif = case_when(
      FDR < 0.001 ~ "***",
      FDR < 0.01  ~ "**",
      FDR < 0.05  ~ "*",
      TRUE        ~ "ns"
    ),
    Drug = drug_name,
    Drug_clean = sub("_\\d+$", "", drug_name),
    label_text = paste0(
      "FDR = ",
      formatC(FDR, format = "e", digits = 2),
      "  ",
      p.signif
    )
  )

all_path_p <- bind_rows(all_path_p, path_stat)


sig_path <- path_stat %>% filter(FDR < 0.05) %>% pull(Pathway)
gsva_sig <- gsva_plot_df %>% filter(Pathway %in% sig_path)
anno_text_df <- path_stat %>% filter(Pathway %in% sig_path)


if (length(sig_path) > 12) {
  drug_clean <- sub("_\\d+$", "", drug_name)
  plot_path <- ggplot() +
    geom_violin(data = gsva_sig, aes(x = drug_group, y = GSVA_score, fill = drug_group), alpha = 0.7) +
    geom_boxplot(data = gsva_sig, aes(x = drug_group, y = GSVA_score, fill = drug_group), width = 0.12, fill = "white") +
    geom_text(
      data = anno_text_df,
      aes(x = 1.5, y = Inf, label = label_text),
      inherit.aes = FALSE,
      vjust = 1.2,
      size = 3,
      fontface = "bold"
    ) +
    scale_fill_manual(values = c("Drug-resistant" = "#d62828", "Drug-sensitive" = "#0096c7")) +
    facet_wrap(~Pathway, ncol = 2, scales = "free_y") +
    labs(x = paste0(drug_clean, " Response Subgroup"), y = "GSVA Enrichment Score", fill = "Group") +
    theme_bw() +
    theme(strip.text = element_text(face = "bold", size = 10))
  
  ggsave(paste0(out_dir,"2_", drug_clean, "_SigPath_FDR_GSVA.pdf"), plot_path, width = 8, height = 15, dpi = 300)
  
}

write.csv(all_path_p, "Sorafenib_AllPathway_GSVA_Wilcox_FDR.csv", row.names = F)