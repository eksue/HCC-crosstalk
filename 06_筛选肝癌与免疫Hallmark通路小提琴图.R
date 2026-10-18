# ==================== 07_04 C1/C2 12条Hallmark通路小提琴图 ====================
rm(list=ls())
options(stringsAsFactors=FALSE)
suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(ragg)
  library(svglite)
})
project_dir<-"D:/codexworkplace/Project_02_肝细胞癌通路串扰相关分析"
out_dir<-file.path(project_dir,"output","2.4_分子分型分析","source_code_full_run_23gene","out")
qa_dir<-file.path(project_dir,"output","2.4_分子分型分析","qa")
dir.create(out_dir,recursive=TRUE,showWarnings=FALSE)
dir.create(qa_dir,recursive=TRUE,showWarnings=FALSE)
score_file<-file.path(out_dir,"ssGSEA_AllSample_ScoreWithCluster.csv")
fdr_file<-file.path(out_dir,"C1C2_LIHCexp_ssGSEA_FDR.csv")
stopifnot(file.exists(score_file),file.exists(fdr_file))

# ==================== 1. Hallmark通路 ====================
selection<-data.frame(
  Pathway=c(
    "HALLMARK_TNFA_SIGNALING_VIA_NFKB",
    "HALLMARK_ANGIOGENESIS",
    "HALLMARK_APOPTOSIS",
    "HALLMARK_E2F_TARGETS",
    "HALLMARK_DNA_REPAIR",
    "HALLMARK_EPITHELIAL_MESENCHYMAL_TRANSITION",
    "HALLMARK_G2M_CHECKPOINT",
    "HALLMARK_INFLAMMATORY_RESPONSE",
    "HALLMARK_P53_PATHWAY",
    "HALLMARK_PI3K_AKT_MTOR_SIGNALING",
    "HALLMARK_WNT_BETA_CATENIN_SIGNALING",
    "HALLMARK_TGF_BETA_SIGNALING"
  ),
  Category=c(
    "Immune/inflammation",
    "Tumor microenvironment",
    "Cell fate",
    "Proliferation",
    "Genome maintenance",
    "Invasion/fibrosis",
    "Proliferation",
    "Immune/inflammation",
    "Tumor suppressor",
    "Growth signaling",
    "Developmental signaling",
    "Invasion/fibrosis"
  ),
  Rationale=c(
    "TNF-alpha/NF-kappaB inflammatory signaling",
    "Tumor vascularization",
    "Programmed cell death",
    "E2F-mediated cell-cycle regulation",
    "Genome maintenance and DNA repair",
    "Epithelial-mesenchymal transition and invasion",
    "G2M cell-cycle checkpoint",
    "Inflammatory signaling activity",
    "P53-associated stress and tumor suppression",
    "PI3K-AKT-mTOR growth and survival signaling",
    "Canonical WNT/beta-catenin signaling",
    "TGF-beta-associated signaling and fibrosis"
  ),
  stringsAsFactors=FALSE
)
stopifnot(nrow(selection)==12L)

# ==================== 2. 读取数据 ====================
scores<-read.csv(score_file,check.names=FALSE)
stats<-read.csv(fdr_file,check.names=FALSE)
pathway_levels<-selection$Pathway
missing_pathways<-setdiff(pathway_levels,names(scores))
if(length(missing_pathways)>0)stop("得分表缺少通路：",paste(missing_pathways,collapse=", "))
if(!"Cluster"%in%names(scores))stop("缺少Cluster列")
if(!all(c("Pathway","P_raw","FDR")%in%names(stats)))stop("FDR文件缺少Pathway、P_raw或FDR列")
if(anyDuplicated(stats$Pathway))stop("FDR文件存在重复Pathway")
scores<-scores%>%
  dplyr::filter(Cluster%in%c("C1","C2"))%>%
  dplyr::mutate(Cluster=factor(Cluster,levels=c("C1","C2")))
if(any(table(scores$Cluster)==0))stop("C1或C2没有样本")
stats<-stats%>%
  dplyr::filter(Pathway%in%pathway_levels)%>%
  dplyr::mutate(FDR=as.numeric(FDR),P_raw=as.numeric(P_raw))
if(!setequal(stats$Pathway,pathway_levels))stop("FDR文件缺少部分目标通路")
if(any(!is.finite(stats$FDR)))stop("目标通路FDR存在缺失或无效值")

# ==================== 3. 长格式转换 ====================
long<-scores%>%
  tidyr::pivot_longer(
    cols=dplyr::all_of(pathway_levels),
    names_to="Pathway",
    values_to="ssGSEA_Score"
  )%>%
  dplyr::mutate(
    Pathway=factor(Pathway,levels=pathway_levels),
    ssGSEA_Score=as.numeric(ssGSEA_Score)
  )%>%
  dplyr::filter(is.finite(ssGSEA_Score))

# ==================== 4. 统计结果 ====================
summary_table<-long%>%
  dplyr::group_by(Pathway,Cluster)%>%
  dplyr::summarise(
    Mean=mean(ssGSEA_Score),
    Median=median(ssGSEA_Score),
    SD=sd(ssGSEA_Score),
    N=dplyr::n(),
    .groups="drop"
  )%>%
  tidyr::pivot_wider(
    names_from=Cluster,
    values_from=c(Mean,Median,SD,N)
  )%>%
  dplyr::mutate(Delta_C2_minus_C1=Mean_C2-Mean_C1)%>%
  dplyr::left_join(stats%>%dplyr::select(Pathway,P_raw,FDR),by="Pathway")%>%
  dplyr::left_join(selection,by="Pathway")%>%
  dplyr::arrange(match(Pathway,pathway_levels))
write.csv(
  summary_table,
  file.path(out_dir,"07_04_HCC_Hallmark_12Pathways_Statistics.csv"),
  row.names=FALSE
)

# ==================== 5. FDR显著性 ====================
stats_plot<-stats%>%
  dplyr::mutate(
    Pathway=factor(Pathway,levels=pathway_levels),
    Signif=dplyr::case_when(
      FDR<0.001~"***",
      FDR<0.01~"**",
      FDR<0.05~"*",
      TRUE~"ns"
    )
  )%>%
  dplyr::left_join(
    long%>%
      dplyr::group_by(Pathway)%>%
      dplyr::summarise(
        y_min=min(ssGSEA_Score),
        y_max=max(ssGSEA_Score),
        y_span=pmax(y_max-y_min,0.05),
        y_tick=y_max+y_span*0.04,
        y_bracket=y_max+y_span*0.10,
        y_label=y_max+y_span*0.16,
        .groups="drop"
      ),
    by="Pathway"
  )
label_map<-setNames(
  gsub("_"," ",sub("^HALLMARK_","",pathway_levels)),
  pathway_levels
)

# ==================== 6. 12通路小提琴图 ====================
p<-ggplot(long,aes(x=Cluster,y=ssGSEA_Score,fill=Cluster))+
  geom_violin(
    alpha=0.75,
    width=0.72,
    trim=TRUE,
    colour="#666666",
    linewidth=0.35
  )+
  geom_boxplot(
    width=0.15,
    fill="white",
    colour="#444444",
    outlier.shape=NA,
    linewidth=0.35
  )+
  geom_segment(
    data=stats_plot,
    aes(x=1,xend=2,y=y_bracket,yend=y_bracket),
    inherit.aes=FALSE,
    linewidth=0.4
  )+
  geom_segment(
    data=stats_plot,
    aes(x=1,xend=1,y=y_tick,yend=y_bracket),
    inherit.aes=FALSE,
    linewidth=0.4
  )+
  geom_segment(
    data=stats_plot,
    aes(x=2,xend=2,y=y_tick,yend=y_bracket),
    inherit.aes=FALSE,
    linewidth=0.4
  )+
  geom_text(
    data=stats_plot,
    aes(x=1.5,y=y_label,label=Signif),
    inherit.aes=FALSE,
    size=4,
    fontface="bold"
  )+
  facet_wrap(
    ~Pathway,
    scales="free_y",
    ncol=4,
    labeller=as_labeller(label_map,default=label_wrap_gen(25))
  )+
  scale_fill_manual(values=c(C1="#3498DB",C2="#E74C3C"))+
  scale_y_continuous(expand=expansion(mult=c(0.05,0.23)))+
  labs(
    title="Hallmark pathway activity across C1/C2 molecular subtypes",
    subtitle="12 selected HCC-associated signaling and functional programs",
    x="Molecular subtype",
    y="ssGSEA enrichment score",
    caption="Two-sided Wilcoxon rank-sum test; original BH-adjusted FDR values.\n* FDR < 0.05, ** FDR < 0.01, *** FDR < 0.001; ns, not significant."
  )+
  theme_bw(base_size=11,base_family="sans")+
  theme(
    legend.position="top",
    legend.title=element_blank(),
    legend.text=element_text(size=10),
    panel.grid=element_blank(),
    panel.border=element_rect(colour="#AAAAAA",linewidth=0.35),
    strip.background=element_rect(fill="#EDF1F5",colour="#BBBBBB",linewidth=0.3),
    strip.text=element_text(size=9,face="bold",colour="#263746"),
    strip.text.x=element_text(margin=margin(7,3,7,3)),
    panel.spacing=grid::unit(0.35,"in"),
    plot.title=element_text(face="bold",size=16,hjust=0.5,margin=margin(b=8)),
    plot.subtitle=element_text(size=10.5,colour="#555555",hjust=0.5,margin=margin(b=14)),
    plot.caption=element_text(hjust=0.5,size=8.5,colour="#666666",margin=margin(t=14)),
    axis.title=element_text(face="bold",size=10),
    axis.text=element_text(colour="black",size=9),
    plot.margin=margin(15,15,15,15)
  )

# ==================== 7. 保存PDF/TIFF ====================
pdf_file<-file.path(out_dir,"07_04_LIHCexp_ssGSEA_Violin_12Pathways.pdf")
tiff_file<-file.path(out_dir,"07_04_LIHCexp_ssGSEA_Violin_12Pathways.tiff")
grDevices::pdf(pdf_file,width=16,height=12,family="Helvetica")
print(p)
dev.off()
ragg::agg_tiff(
  tiff_file,
  width=16,
  height=12,
  units="in",
  res=600,
  compression="lzw",
  background="white"
)
print(p)
dev.off()

# ==================== 8. QA矢量文件 ====================
grDevices::cairo_pdf(
  file.path(qa_dir,"07_04_12Pathways_Cairo_QA.pdf"),
  width=16,height=12,family="Arial"
)
print(p)
dev.off()
svglite::svglite(
  file.path(qa_dir,"07_04_12Pathways_QA.svg"),
  width=16,height=12,
  system_fonts=list(sans="Arial")
)
print(p)
dev.off()

# ==================== 9. 完成 ====================
cat("Completed pathways:",nrow(selection),"\n")
cat("C1:",sum(scores$Cluster=="C1"),"\n")
cat("C2:",sum(scores$Cluster=="C2"),"\n")
cat("FDR<0.05:",sum(stats_plot$FDR<0.05),"/12\n")
cat("PDF:",pdf_file,"\n")
cat("TIFF:",tiff_file,"\n")