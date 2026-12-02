#### Fig.S6A ----
library(Seurat)
library(ggplot2)
library(dplyr)
library(tidyverse)
library(psych)
library(reshape2)
library(tidyverse)
library(SeuratDisk)
library(msigdbr)
library(AUCell)
library(pheatmap)
library(plyr)
library(devtools)
library(ggunchained)
library(ggpubr)

seurat_obj <- readRDS("~/02_work_data/HCM_NF/crossverification/adjust/seurat_obj_15_3000_final.rds")
seurat_obj <- subset(seurat_obj,subset = celltype %in% c("Cardiomyocyte"))

category <- "C5"
Dataset <- msigdbr(species = "Homo sapiens", category = category)
Dataset <- Dataset %>% filter(str_detect(Dataset$gs_name,"GOBP_"))
Dataset$gs_name <- Dataset$gs_name|>
  str_replace_all("GOBP_", "") |>
  str_replace_all("_", " ") |>
  str_to_sentence()
a <- as.data.frame(unique(Dataset$gs_name))
feature_list <- c(
  "Atp metabolic process",
  "Cellular respiration",
  "Triglyceride metabolic process",
  "Fatty acid beta oxidation"
  )

feature_list[!(feature_list %in% Dataset$gs_name)]

dataset <- Dataset %>% filter(Dataset$gs_name %in% feature_list)
expr <- AverageExpression(seurat_obj, group.by = "sex", assays = "RNA")[["RNA"]]
expr <- as.data.frame(expr)
expr$gene_symbol <- rownames(expr)
expr <- expr[expr$gene_symbol %in% dataset$gene_symbol,]

expr <- expr[,-3]
expr2 <- expr[!grepl("^MT-", rownames(expr)), , drop = FALSE]
expr2 <- as.matrix(expr2)
pheatmap(expr2,
         scale = "row",
         show_rownames = F,
         cluster_cols = FALSE,
         cluster_rows = FALSE) 


gene_n <- dataset[dataset$gene_symbol %in% rownames(expr2),]
unique(gene_n$gs_name)

gene <- gene_n[gene_n$gs_name == "Atp metabolic process",]
gene <- unique(gene$gene_symbol)
gene1 <- data.frame(gs_name = "Atp metabolic process",
                    gene_symbol = gene)

gene <- gene_n[gene_n$gs_name == "Cellular respiration",]
gene <- unique(gene$gene_symbol)
gene2 <- data.frame(gs_name = "Cellular respiration",
                    gene_symbol = gene)

gene <- gene_n[gene_n$gs_name == "Triglyceride metabolic process",]
gene <- unique(gene$gene_symbol)
gene3 <- data.frame(gs_name = "Triglyceride metabolic process",
                    gene_symbol = gene)


gene <- gene_n[gene_n$gs_name == "Fatty acid beta oxidation",]
gene <- unique(gene$gene_symbol)
gene4 <- data.frame(gs_name = "Fatty acid beta oxidation",
                    gene_symbol = gene)


gene_all <- rbind(gene1, gene2, gene3, gene4)
gene_all <- gene_all[!duplicated(gene_all$gene_symbol), ]
table(gene_all$gs_name)

# Atp metabolic process           Cellular respiration      Fatty acid beta oxidation Triglyceride metabolic process 
# 221                             73                             64                             80 


termtry <- c( 
  # Atp metabolic process
  "ATP1B1",
  "AK1",
  "COX5A",
  "ENO1",
  "GAPDH",
  "CHCHD2",
  
  
  # Cellular respiration
  "NDUFA1",
  "NDUFA3",
  "ACO2",
  "MDH1",
  "PDHA1",
  "COX7A2",
  
  
  # Fatty acid beta oxidation
  "ACADM",
  "ACAT1",
  "DECR1",
  "ECHS1",
  "ETFB",
  "HADHB",
  
  
  # Triglyceride metabolic process
  "GPX1",
  "MGLL",
  "APOA1",
  "CAT",
  "APOE",
  "ACSL1"
)

expr$gene <- rownames(expr)
mergec <- subset(expr,expr$gene %in% termtry)
gene_order <- match(termtry, mergec$gene)
mergec_ordered <- mergec[gene_order, ]
missing_genes <- setdiff(termtry, mergec$gene)
print(missing_genes)

rownames(mergec_ordered) <- mergec_ordered$gene
mergec = mergec_ordered[,-3]
haha2 <- mergec

library(pheatmap)

pathway1 <- haha2[1:6,]
p <- pheatmap(pathway1,
              scale = "none",
              show_rownames = T,
              display_numbers = TRUE,
              fontsize = 10, treeheight_row = 5, treeheight_col = 5,
              cluster_rows = FALSE,
              cluster_cols = FALSE,
              border_color = "grey90",
              legend = TRUE,
              color = c(colorRampPalette(c("white","#F4A582","#D6604D","#B2182B"))(100))
)
ggsave("~/03_figure/HCM/cross/AUCell/car_gene_heatmap_Atp_metabolic_process.pdf",plot = p,width = 2,height = 3)


pathway2 <- haha2[7:12,]
p <- pheatmap(pathway2,
              scale = "none",
              show_rownames = T,
              display_numbers = TRUE,
              #, cellwidth = 12, cellheight = 20,
              fontsize = 10, treeheight_row = 5, treeheight_col = 5,
              cluster_rows = FALSE,
              cluster_cols = FALSE,
              border_color = "grey90",
              legend = TRUE,
              color = c(colorRampPalette(c("white","#F4A582","#D6604D","#B2182B"))(100))
)
ggsave("~/03_figure/HCM/cross/AUCell/car_gene_heatmap_Cellular_respiration.pdf",plot = p,width = 2,height = 3)


pathway3 <- haha2[13:18,]
p <- pheatmap(pathway3,
              scale = "none",
              show_rownames = T,
              display_numbers = TRUE,
              #, cellwidth = 12, cellheight = 20,
              fontsize = 10, treeheight_row = 5, treeheight_col = 5,
              cluster_rows = FALSE,
              cluster_cols = FALSE,
              border_color = "grey90",
              legend = TRUE,
              color = c(colorRampPalette(c("white","#F4A582","#D6604D","#B2182B"))(100))
)
ggsave("~/03_figure/HCM/cross/AUCell/car_gene_heatmap_Fatty_acid_beta_oxidation.pdf",plot = p,width = 2,height = 3)


pathway4 <- haha2[19:24,]
p <- pheatmap(pathway4,
              scale = "none",
              show_rownames = T,
              display_numbers = TRUE,
              #, cellwidth = 12, cellheight = 20,
              fontsize = 10, treeheight_row = 5, treeheight_col = 5,
              cluster_rows = FALSE,
              cluster_cols = FALSE,
              border_color = "grey90",
              legend = TRUE,
              color = c(colorRampPalette(c("white","#F4A582","#D6604D","#B2182B"))(100))
)
ggsave("~/03_figure/HCM/cross/AUCell/car_gene_heatmap_Triglyceride_metabolic_process.pdf",plot = p,width = 2,height = 3)



#### Fig.S6B ----
seurat_obj <- readRDS("~/02_work_data/HCM_NF/crossverification/adjust/seurat_obj_15_3000_final.rds")
sub_seurat_obj <- subset(seurat_obj,subset = celltype %in% c("Macrophage"))

DefaultAssay(sub_seurat_obj) <- "RNA"
genes <- c(
  "CCL3",
  "CCL4",
  "CXCL8",
  "OSM",
  "CCL3L1",
  "CSF1R",
  "CCL4L2",
  "NLRP3",
  "KDM6B",
  "HLA-DRB1",
  "CD74",
  "IFI6",
  "CXCL13",
  "CCL8",
  "CD86",
  "ADGRE2",
  "CSF2RA",
  "HIF1A",
  "HLA-DPA1",
  "HLA-DPB1",
  "HLA-DQA1",
  "HLA-DRA",
  "HLA-DRB1",
  "ITGAX",
  "PLSCR1",
  "POU2F2",
  "CCL19",
  "BTK",
  "CLNK",
  "CX3CR1",
  "GAB2",
  "JAK3",
  "NR4A3",
  "MALT1",
  "RASGRP1",
  "TNFSF18",
  "TNFSF4")

genes <- unique(genes)
sub_seurat_obj <- subset(sub_seurat_obj, features = genes)
expr <- AverageExpression(sub_seurat_obj, group.by = "sex", assays = "RNA")[["RNA"]]
expr <- as.data.frame(expr)


annotation_col = data.frame(
  Group = factor(c("Female",
                   "Male"))
)
rownames(annotation_col) <- colnames(expr)
ann_colors = list(Group = c( "Male" = "#26428B",'Female'="#CE1D1E"))


p <- pheatmap(expr,
              scale = "none",
              show_rownames = T,
              display_numbers = TRUE,
              fontsize = 10, treeheight_row = 5, treeheight_col = 5,
              cluster_rows = FALSE,
              cluster_cols = FALSE,
              border_color = "grey90",
              legend = TRUE,
              annotation_colors = ann_colors,
              annotation_col = annotation_col,
              color = c(colorRampPalette(c("white","#FDDBC7","#F4A582","#D6604D","#B2182B"))(100))
)

ggsave("~/03_figure/HCM/cross/adjust/expr/mac_heatmap_sex.pdf",plot=p,width = 3,height = 6)
