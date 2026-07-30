library(oncoPredict)
library(data.table)
library(gtools)
library(reshape2)
library(ggpubr)
library(TCGAbiolinks)
library(dplyr)
library(tidyverse)
library(GSVA)         
library(clusterProfiler) 
library(org.Hs.eg.db) 
library(corrplot)     
setwd("C:/Users/LOGIN/Desktop/LIHCDRUG/GDSC") 
dir='C:/Users/LOGIN/Desktop/LIHCDRUG/GDSC/Training Data'
dir(dir)

GDSC2_exp = readRDS(file=file.path(dir,'GDSC2_Expr (RMA Normalized and Log Transformed).rds'))
dim(GDSC2_exp)
GDSC2_exp[1:4,1:4]
GDSC2_drug = readRDS(file = file.path(dir,"GDSC2_Res.rds"))
GDSC2_drug <- exp(GDSC2_drug)  
dim(GDSC2_drug)
GDSC2_drug[1:4,1:4]
identical(rownames(GDSC2_drug),colnames(GDSC2_exp))
# 读取临床信息
phe = fread("TCGA-LIHC.clinical.tsv", header = T, sep = '\t',data.table = F)
# 读取表达数据
LIHC.fkpm = fread("TCGA-LIHC.star_tpm.tsv",header = T, sep = '\t',data.table = F)
# 读取探针信息
LIHC.pro = fread("gencode.v36.annotation.gtf.gene.probemap",header = T, sep = '\t',data.table = F)
# 提取前两列，进行转换
LIHC.pro = LIHC.pro[, c(1,2)]
LIHC.fkpm.pro = merge(x = LIHC.pro, y = LIHC.fkpm, by.y = "Ensembl_ID", by.x = "id" )
dim(LIHC.fkpm.pro)

Cell_list <- read.csv("Cell_listWed Mar 11 01_59_09 2026.csv", stringsAsFactors = FALSE) 
Drug_list <- read.csv("Drug_listWed Mar 11 01_57_26 2026.csv", stringsAsFactors = FALSE) 
Feature_list <- read.csv("Feature_listWed Mar 11 02_05_58 2026.csv", stringsAsFactors = FALSE) 

LIHC.fkpm.pro = distinct(LIHC.fkpm.pro,gene,.keep_all = T)
dim(LIHC.fkpm.pro)

LIHC.fkpm.pro <- column_to_rownames(LIHC.fkpm.pro, "gene")
LIHC.fkpm.pro = LIHC.fkpm.pro[,-1]

LIHC.fkpm.pro[1:4, 1:4]

calcPhenotype(trainingExprData = GDSC2_exp,
              trainingPtype = GDSC2_drug,
              testExprData = as.matrix(LIHC.fkpm.pro), # 需要matrix
              batchCorrect = 'eb',  
              powerTransformPhenotype = F,
              minNumSamples = 20,
              printOutput = T,
              removeLowVaryingGenes = 0.2,
              removeLowVaringGenesFrom = "homogenizeData"
)

result <- read.csv("C:/Users/LOGIN/Desktop/LIHCDRUG/GDSC/calcPhenotype_Output/TCGADrugPredictions.csv", header = T , stringsAsFactors = F ,check.names = F)