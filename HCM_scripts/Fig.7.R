#### Fig.7A ----
library(Seurat)
library(tidyverse)
data_dir <- "~/04_data/GSE174691"
samples <- list.dirs(data_dir, full.names = FALSE, recursive = FALSE)

#### GSM5322568
counts <- Read10X(
  data.dir = "~/04_data/GSE174691/GSM5322568",
  gene.column = 2
)

seu_5322568 <- CreateSeuratObject(
  counts = counts,
  project = "HCM",
  min.cells = 3,
  min.features = 200
)

seu_5322568$sample <- "GSM5322568"
seu_5322568$sex <- "Male"
seu_5322568$age <- 44
seu_5322568$patient_id <- "2799"

#### GSM5322569
counts <- Read10X(
  data.dir = "~/04_data/GSE174691/GSM5322569",
  gene.column = 2
)

seu_5322569 <- CreateSeuratObject(
  counts = counts,
  project = "HCM",
  min.cells = 3,
  min.features = 200
)

seu_5322569$sample <- "GSM5322569"
seu_5322569$sex <- "Female"
seu_5322569$age <- 55
seu_5322569$patient_id <- "2804"


#### GSM5322570
counts <- Read10X(
  data.dir = "~/04_data/GSE174691/GSM5322570",
  gene.column = 2
)

seu_5322570 <- CreateSeuratObject(
  counts = counts,
  project = "HCM",
  min.cells = 3,
  min.features = 200
)

seu_5322570$sample <- "GSM5322570"
seu_5322570$sex <- "Female"
seu_5322570$age <- 63
seu_5322570$patient_id <- "2812"


#### GSM5322571
counts <- Read10X(
  data.dir = "~/04_data/GSE174691/GSM5322571",
  gene.column = 2
)

seu_5322571 <- CreateSeuratObject(
  counts = counts,
  project = "HCM",
  min.cells = 3,
  min.features = 200
)

seu_5322571$sample <- "GSM5322571"
seu_5322571$sex <- "Male"
seu_5322571$age <- 60
seu_5322571$patient_id <- "2843"


#### GSM5322572
counts <- Read10X(
  data.dir = "~/04_data/GSE174691/GSM5322572",
  gene.column = 2
)

seu_5322572 <- CreateSeuratObject(
  counts = counts,
  project = "HCM",
  min.cells = 3,
  min.features = 200
)

seu_5322572$sample <- "GSM5322572"
seu_5322572$sex <- "Male"
seu_5322572$age <- 63
seu_5322572$patient_id <- "2841"


#### GSM5322573
counts <- Read10X(
  data.dir = "~/04_data/GSE174691/GSM5322573",
  gene.column = 2
)

seu_5322573 <- CreateSeuratObject(
  counts = counts,
  project = "HCM",
  min.cells = 3,
  min.features = 200
)

seu_5322573$sample <- "GSM5322573"
seu_5322573$sex <- "Male"
seu_5322573$age <- 54
seu_5322573$patient_id <- "2839"


#### GSM5322574
counts <- Read10X(
  data.dir = "~/04_data/GSE174691/GSM5322574",
  gene.column = 2
)

seu_5322574 <- CreateSeuratObject(
  counts = counts,
  project = "HCM",
  min.cells = 3,
  min.features = 200
)

seu_5322574$sample <- "GSM5322574"
seu_5322574$sex <- "Male"
seu_5322574$age <- 58
seu_5322574$patient_id <- "2934"


#### GSM5322575
counts <- Read10X(
  data.dir = "~/04_data/GSE174691/GSM5322575",
  gene.column = 2
)

seu_5322575 <- CreateSeuratObject(
  counts = counts,
  project = "HCM",
  min.cells = 3,
  min.features = 200
)

seu_5322575$sample <- "GSM5322575"
seu_5322575$sex <- "Female"
seu_5322575$age <- 74
seu_5322575$patient_id <- "2829"


#### GSM5322576
counts <- Read10X(
  data.dir = "~/04_data/GSE174691/GSM5322576",
  gene.column = 2
)

seu_5322576 <- CreateSeuratObject(
  counts = counts,
  project = "HCM",
  min.cells = 3,
  min.features = 200
)

seu_5322576$sample <- "GSM5322576"
seu_5322576$sex <- "Male"
seu_5322576$age <- 54
seu_5322576$patient_id <- "2828"



seu <- merge(
  seu_5322568,
  y = list(
    seu_5322569,
    seu_5322570,
    seu_5322571,
    seu_5322572,
    seu_5322573,
    seu_5322574,
    seu_5322575,
    seu_5322576
  ),
  add.cell.ids = c("GSM5322568", "GSM5322569", "GSM5322570","GSM5322571",
                   "GSM5322572","GSM5322573","GSM5322574","GSM5322575","GSM5322576"),
  project = "HCM"
)

seu[["percent.mt"]] <- PercentageFeatureSet(seu, pattern = "^MT-")
saveRDS(seu,"~/02_work_data/HCM_NF/crossverification/rawdata.rds")

seu <- readRDS("~/02_work_data/HCM_NF/crossverification/rawdata.rds")
seu[["percent.mt"]] <- PercentageFeatureSet(seu, pattern = "^MT-")

pdf("~/03_figure/HCM/cross/adjust/mt_per_sample.pdf", width = 6, height = 4)
VlnPlot(
  seu,
  features = "percent.mt",
  group.by = "sample",
  pt.size = 0,         
) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))
dev.off()


seu <- subset(seu, subset = sample != "GSM5322568")
pdf("~/03_figure/HCM/cross/adjust/mt_per_sample_QC_10.pdf", width = 6, height = 4)
VlnPlot(
  seu,
  features = "percent.mt",
  group.by = "sample",
  pt.size = 0,         
) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))
dev.off()

VlnPlot(seu, 
        fill.by = "feature", # "feature", "ident"
        features = c("nFeature_RNA","nCount_RNA","percent.mt"),
        ncol = 4, 
        # pt.size = 0.1,
        pt.size = 0,
        raster = FALSE) +
  theme(plot.title = element_text(size=10))


seu_filtered <- subset(seu, 
                       subset = nFeature_RNA >= 200 & 
                         nFeature_RNA <= 2000 & 
                         percent.mt < 10)

VlnPlot(seu_filtered, 
        fill.by = "feature",
        features = c("nFeature_RNA","nCount_RNA","percent.mt"),
        ncol = 4, 
        pt.size = 0,
        raster = FALSE) +
  theme(plot.title = element_text(size=10))


VlnPlot(
  seu_filtered,
  features = "percent.mt",
  group.by = "sample",
  pt.size = 0,         
) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))


seu_filtered <- FindVariableFeatures(seu_filtered, selection.method = "vst", nfeatures = 3000)
seu_filtered <- ScaleData(seu_filtered, vars.to.regress = c("percent.mt"))
seu_filtered <- RunPCA(seu_filtered,features = VariableFeatures(object = seu_filtered))
ElbowPlot(seu_filtered, ndims = 50)
ggsave("~/03_figure/HCM/cross/adjust/elbow_3000.pdf",width = 5,height = 4)
dims <- "15"
seu_filtered <- FindNeighbors(seu_filtered,dims = 1:dims)
seu_filtered <- FindClusters(seu_filtered,resolution = 0.9)
table(seu_filtered@active.ident)

seu_filtered <- RunUMAP(seu_filtered, dims = 1:dims)
pdf("~/03_figure/HCM/cross/adjust/umap15_3000.pdf",width = 6,height = 4)
DimPlot(seu_filtered, reduction = "umap", label = T, raster = FALSE) + NoLegend()
dev.off()

pdf("~/03_figure/HCM/cross/adjust/umap15_3000_sample.pdf",width = 6,height = 4)
DimPlot(seu_filtered, reduction = "umap", group.by = "sample",label = T, raster = FALSE)
dev.off()

pdf("~/03_figure/HCM/cross/adjust/umap15_3000_sex.pdf",width = 6,height = 4)
DimPlot(seu_filtered, reduction = "umap", group.by = "sex",label = T, raster = FALSE)
dev.off()

saveRDS(seu_filtered,"~/02_work_data/HCM_NF/crossverification/adjust/seu15_3000.rds")



seu <- readRDS("~/02_work_data/HCM_NF/crossverification/adjust/seu15_3000.rds")
mk <- read.csv("~/02_work_data/HCM_NF/crossverification/adjust/marker15_3000.csv")

library(harmony)
seu <- RunHarmony(seu,group.by.vars = "sample")
dims <- 15
seu <- RunUMAP(seu, reduction = "harmony", dims = 1:dims)
pdf("~/03_figure/HCM/cross/adjust/umap15_3000_sample_be.pdf",width = 6,height = 4)
DimPlot(seu, group.by = "sample",label = T, raster = FALSE) 
dev.off()
pdf("~/03_figure/HCM/cross/adjust/umap15_3000_sex_be.pdf",width = 6,height = 4)
DimPlot(seu, group.by = "sex",label = T, raster = FALSE)
dev.off()

seu <- FindNeighbors(seu, reduction = "harmony", dims = 1:dims)
seu <- FindClusters(seu, resolution = 0.9)
pdf("~/03_figure/HCM/cross/adjust/umap15_3000_be.pdf",width = 6,height = 4)
DimPlot(seu, reduction = "umap", group.by = "seurat_clusters", label = T, raster = FALSE) + NoLegend()
dev.off()

# cardiomyocyte
cardiomyocyte <-c("MYBPC3","RYR2","SORBS2","NRAP")

# fibroblast
fibroblast <- c("MEG3","ABCA6","THBS4","SCN7A","FN1")

# endothelial
endothelial <- c("EGFL7","ID1","FABP5","EMCN")

# SMC
SMC <- c("PDGFRB","RGS5","HES4","ACTA2")

# neuro
neuro <- c("NRXN1","GPM6B","XKR4","PTPRZ1","CDH19")

# lymphocyte
lymphocyte <- c("PTPRC","GNLY","CLEC2D")

# macrophage
macrophage <- c("MS4A6A","ADAP2","DAB2","CD74")

markers <- c(cardiomyocyte,fibroblast,endothelial,SMC,neuro,lymphocyte,macrophage)

DotPlot(seu, features = unique(markers),group.by = "seurat_clusters")+RotatedAxis()+
  scale_x_discrete("")+scale_y_discrete("")
ggsave("~/03_figure/HCM/cross/adjust/celltype_marker_dot_15_3000.pdf",width = 14,height = 5)

# Cardiomyocyte: 0, 1, 4, 5, 9, 11, 13, 15
# Fibroblast: 2, 6, 10
# Endothelial: 3
# SMC: 7
# Neuronal: 14
# Lymphocyte: 12
# Macrophage: 8

new.cluster.ids <- c("Cardiomyocyte", "Cardiomyocyte", "Fibroblast",
                     "Endothelial", "Cardiomyocyte", "Cardiomyocyte",
                     "Fibroblast", "SMC", "Macrophage",
                     "Cardiomyocyte", "Fibroblast", "Cardiomyocyte",
                     "Lymphocyte","Cardiomyocyte","Neuronal",
                     "Cardiomyocyte")
seu@meta.data$celltype<- seu@meta.data$seurat_clusters
levels(seu@meta.data$celltype) <- new.cluster.ids

marker<-c("MYBPC3","RYR2","SORBS2", # cardiomyocyte
          "THBS4","SCN7A","FN1", # fibroblast
          "EGFL7","ID1","FABP5", # endothelial
          "PDGFRB","RGS5","HES4", # SMC
          "NRXN1","GPM6B", "CDH19", # neuronal
          "PTPRC","GNLY","CLEC2D", # lymphocyte
          "MS4A6A","ADAP2","CD74" # macrophage
)
DotPlot(seu, features = unique(marker),group.by = "celltype")+RotatedAxis()+
  scale_x_discrete("")+scale_y_discrete("")



desired_order <- c("Cardiomyocyte", "Fibroblast", "Endothelial",
                   "SMC", "Neuronal","Lymphocyte", "Macrophage")

p <- DotPlot(seu,
             features = unique(marker),
             group.by = "celltype")+
  theme( axis.text.x.bottom =element_text(angle =45,hjust =1,vjust =1))+
  scale_y_discrete(limits = desired_order)
p
ggsave("~/03_figure/HCM/cross/adjust/celltype_marker_dot_15_3000_final.pdf",width = 10,height = 3.8)


pdf("~/03_figure/HCM/cross/adjust/umap_15_3000_final.pdf",width = 6,height = 4)
DimPlot(seu, 
        reduction = "umap",
        group.by = "celltype", 
        repel = TRUE,
        label = T, 
        label.size = 3,
        raster = FALSE)
dev.off()

saveRDS(seu,"~/02_work_data/HCM_NF/crossverification/adjust/seurat_obj_15_3000_final.rds") 
# mito<10, resolution=0.9, 3000 genes, dims=15


# activated_fibroblast
seu <- readRDS("~/02_work_data/HCM_NF/crossverification/adjust/seurat_obj_15_3000_final.rds") 
seu_filtered <- subset(seu, subset=celltype=="Fibroblast")
nfeature <- 2000
seu_filtered <- FindVariableFeatures(seu_filtered, selection.method = "vst", nfeatures = nfeature)
seu_filtered <- ScaleData(seu_filtered, vars.to.regress = c("percent.mt"))
seu_filtered <- RunPCA(seu_filtered,features = VariableFeatures(object = seu_filtered))
ElbowPlot(seu_filtered, ndims = 50)
ggsave(paste0("~/03_figure/HCM/cross/adjust/15_3000/elbow_",nfeature,".pdf"),width = 5,height = 4)

dim <- 5
dims <- dim
seu_filtered <- FindNeighbors(seu_filtered,dims = 1:dims)
seu_filtered <- FindClusters(seu_filtered,resolution = 0.5)
table(seu_filtered@active.ident)
seu_filtered <- RunUMAP(seu_filtered, dims = 1:dims)
pdf(paste0("~/03_figure/HCM/cross/adjust/15_3000/umap_fibroblast_",dim,"_",nfeature,".pdf"),width = 6,height = 4)
DimPlot(seu_filtered, reduction = "umap", label = T, raster = FALSE) + NoLegend()
dev.off()

saveRDS(seu_filtered,paste0("~/02_work_data/HCM_NF/crossverification/adjust/15_3000/seu_fibroblast_",dim,"_",nfeature,".rds"))


dim <- 5
nfeature <- 2000
seu_filtered <- readRDS(paste0("~/02_work_data/HCM_NF/crossverification/adjust/15_3000/seu_fibroblast_",dim,"_",nfeature,".rds"))

p1 <- FeaturePlot(object = seu_filtered, features = "FN1")
p2 <- FeaturePlot(object = seu_filtered, features = "COL1A1")
p3 <- FeaturePlot(object = seu_filtered, features = "COL3A1")
p4 <- FeaturePlot(object = seu_filtered, features = "POSTN")
p5 <- FeaturePlot(object = seu_filtered, features = "THBS4")
p6 <- FeaturePlot(object = seu_filtered, features = "COL1A2")

pdf(paste0("~/03_figure/HCM/cross/adjust/15_3000/featureplot_",dim,"_",nfeature,"_.pdf"),width = 8,height = 4)
p1+p2|p3+p4|p5+p6
dev.off()


new.cluster.ids <- c("Fibroblast", "Fibroblast", "Fibroblast",
                     "Fibroblast", "Fibroblast", "Activated_fibroblast",
                     "Fibroblast")
seu_filtered@meta.data$sub_celltype<- seu_filtered@meta.data$seurat_clusters
levels(seu_filtered@meta.data$sub_celltype) <- new.cluster.ids

pdf(paste0("~/03_figure/HCM/cross/adjust/15_3000/umap_fibroblast_",dim,"_",nfeature,"_final.pdf"),width = 6,height = 4)
DimPlot(seu_filtered, 
        reduction = "umap",
        group.by = "sub_celltype", 
        repel = TRUE,
        label = T, 
        label.size = 3,
        raster = FALSE)
dev.off()

saveRDS(seu_filtered,paste0("~/02_work_data/HCM_NF/crossverification/adjust/15_3000/seu_fibroblast_",dim,"_",nfeature,"_final2.rds")) 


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

seurat_obj <- readRDS("~/02_work_data/HCM_NF/crossverification/adjust/15_3000/seu_fibroblast_5_2000_final2.rds")

seurat_obj <- subset(seurat_obj,subset = sub_celltype %in% "Activated_fibroblast")

cells_rankings <- AUCell_buildRankings(seurat_obj@assays$RNA@data) 
category <- "C5"
Dataset <- msigdbr(species = "Homo sapiens", category = category)
Dataset <- Dataset %>% filter(str_detect(Dataset$gs_name,"GOBP_"))
Dataset$gs_name <- Dataset$gs_name|>
  str_replace_all("GOBP_", "") |>
  str_replace_all("_", " ") |>
  str_to_sentence()
a <- as.data.frame(unique(Dataset$gs_name))

feature_list <- c(
  "Canonical wnt signaling pathway",
  "Collagen biosynthetic process",
  "Response to transforming growth factor beta",
  "Extracellular matrix assembly",
  "Cell matrix adhesion",
  "Cell junction assembly",
  "Cell substrate adhesion",
  "Platelet derived growth factor receptor signaling pathway",
  "Transforming growth factor beta receptor signaling pathway",
  "Collagen fibril organization")
feature_list[!(feature_list %in% Dataset$gs_name)]

dataset <- Dataset %>% filter(Dataset$gs_name %in% feature_list)
length(unique(dataset$gs_name))

geneSets <- lapply(unique(dataset$gs_name), 
                   function(x){dataset$gene_symbol[dataset$gs_name == x]})
names(geneSets) <- unique(dataset$gs_name)

cells_AUC <- AUCell_calcAUC(geneSets,
                            cells_rankings,
                            aucMaxRank=nrow(cells_rankings)*0.1)

AUCell_socre <- as.data.frame(t(cells_AUC@assays@data@listData[["AUC"]]))
colnames(AUCell_socre) <- colnames(AUCell_socre)|>
  str_replace_all("GOBP_", "") |>
  str_replace_all("_", " ") |>
  str_to_sentence()

sce <- seurat_obj
sce$ID <- rownames(sce@meta.data)

meta <- AUCell_socre
meta <- as.data.frame(meta)
meta$cell_type <- sce$celltype
meta$group <- sce$sex

object1 <- meta

summarySE <- function(data=NULL, measurevar, groupvars=NULL, na.rm=FALSE,
                      conf.interval=.95, .drop=TRUE) {
  library(plyr)
  length2 <- function (x, na.rm=FALSE) {
    if (na.rm) sum(!is.na(x))
    else       length(x)
  }
  
  datac <- ddply(data, groupvars, .drop=.drop,
                 .fun = function(xx, col) {
                   c(N    = length2(xx[[col]], na.rm=na.rm),
                     mean = mean   (xx[[col]], na.rm=na.rm),
                     sd   = sd     (xx[[col]], na.rm=na.rm)
                   )
                 },
                 measurevar
  )
  
  datac <- rename(datac, c("mean" = measurevar))
  
  datac$se <- datac$sd / sqrt(datac$N)
  ciMult <- qt(conf.interval/2 + .5, datac$N-1)
  datac$ci <- datac$se * ciMult
  
  return(datac)
}

data_melt <- melt(object1,
                  id.vars = c("cell_type","group"),
                  variable.name='Pathways',
                  value.name='Score')


colnames(data_melt)[1] <- "celltype"
data_melt <- as.data.frame(data_melt)

pathways <- feature_list

for (i in pathways) {
  data_melt1 <- subset(data_melt,subset = Pathways %in% i)
  
  data_melt2 <- subset(data_melt1,subset = (group %in% c("Female","Male")))
  data_melt2$Score <- as.numeric(data_melt2$Score)
  
  Data_summary <- summarySE(data_melt2, 
                            measurevar="Score", 
                            groupvars=c("celltype","group"))
  p <- ggplot(data_melt2, aes(x = group, y = Score, fill = group)) +
    geom_violin() + 
    theme_bw()+
    geom_point(data = Data_summary,aes(x= group, y= Score),pch=19,
               position=position_dodge(0.25),size= 1)+
    geom_errorbar(data = Data_summary,aes(ymin = Score-ci, ymax= Score+ci),
                  width= 0.05,
                  position= position_dodge(0.25),
                  color="black",
                  alpha = 0.8,
                  size= 0.5)+
    scale_fill_manual(values = c(
      "#f48521","#277fb8"
    ))+
    theme(axis.text.x = element_text(angle = 45,hjust = 1,vjust = 1),
          panel.grid = element_blank())+
    geom_signif(comparisons = list(c("Female","Male")),
                map_signif_level = TRUE,
                test = "t.test",
                tip_length = 0.01,
                textsize = 4)+
    labs(title = i,
         y = NULL,
         x = "Group")
  
  ggsave(p,filename= paste0("~/03_figure/HCM/cross/AUCell/fiba2_",i,"_H.pdf"), width = 4, height = 5)
}


#### Fig.7B ----
seurat_obj <- readRDS("~/02_work_data/HCM_NF/crossverification/adjust/seurat_obj_15_3000_final.rds")
seurat_obj <- subset(seurat_obj,subset = celltype %in% "Macrophage")

cells_rankings <- AUCell_buildRankings(seurat_obj@assays$RNA@data) 
category <- "C5"
Dataset <- msigdbr(species = "Homo sapiens", category = category)
Dataset <- Dataset %>% filter(str_detect(Dataset$gs_name,"GOBP_"))
Dataset$gs_name <- Dataset$gs_name|>
  str_replace_all("GOBP_", "") |>
  str_replace_all("_", " ") |>
  str_to_sentence()
a <- as.data.frame(unique(Dataset$gs_name))

feature_list <- c("Adaptive immune response",
                  "Cell activation involved in immune response",
                  "Lymphocyte activation involved in immune response",
                  "Mononuclear cell differentiation",
                  "T cell activation",
                  "Lymphocyte mediated immunity",
)

feature_list[!(feature_list %in% Dataset$gs_name)]

dataset <- Dataset %>% filter(Dataset$gs_name %in% feature_list)
length(unique(dataset$gs_name))

geneSets <- lapply(unique(dataset$gs_name), 
                   function(x){dataset$gene_symbol[dataset$gs_name == x]})
names(geneSets) <- unique(dataset$gs_name)

cells_AUC <- AUCell_calcAUC(geneSets,
                            cells_rankings,
                            aucMaxRank=nrow(cells_rankings)*0.1)

AUCell_socre <- as.data.frame(t(cells_AUC@assays@data@listData[["AUC"]]))
colnames(AUCell_socre) <- colnames(AUCell_socre)|>
  str_replace_all("GOBP_", "") |>
  str_replace_all("_", " ") |>
  str_to_sentence()

sce <- seurat_obj
sce$ID <- rownames(sce@meta.data)

meta <- AUCell_socre
meta <- as.data.frame(meta)
meta$cell_type <- sce$celltype
meta$group <- sce$sex

object1 <- meta

summarySE <- function(data=NULL, measurevar, groupvars=NULL, na.rm=FALSE,
                      conf.interval=.95, .drop=TRUE) {
  library(plyr)
  length2 <- function (x, na.rm=FALSE) {
    if (na.rm) sum(!is.na(x))
    else       length(x)
  }
  
  datac <- ddply(data, groupvars, .drop=.drop,
                 .fun = function(xx, col) {
                   c(N    = length2(xx[[col]], na.rm=na.rm),
                     mean = mean   (xx[[col]], na.rm=na.rm),
                     sd   = sd     (xx[[col]], na.rm=na.rm)
                   )
                 },
                 measurevar
  )
  
  datac <- rename(datac, c("mean" = measurevar))
  
  datac$se <- datac$sd / sqrt(datac$N)
  ciMult <- qt(conf.interval/2 + .5, datac$N-1)
  datac$ci <- datac$se * ciMult
  
  return(datac)
}

data_melt <- melt(object1,
                  id.vars = c("cell_type","group"),
                  variable.name='Pathways',
                  value.name='Score')


colnames(data_melt)[1] <- "celltype"
data_melt <- as.data.frame(data_melt)

pathways <- feature_list

for (i in pathways) {
  data_melt1 <- subset(data_melt,subset = Pathways %in% i)
  
  data_melt2 <- subset(data_melt1,subset = (group %in% c("Female","Male")))
  data_melt2$Score <- as.numeric(data_melt2$Score)
  Data_summary <- summarySE(data_melt2, 
                            measurevar="Score", 
                            groupvars=c("celltype","group"))
  p<-ggplot(data_melt2,aes(x=celltype,y=Score,fill=group))+
    geom_split_violin()+
    theme_bw()+
    geom_point(data = Data_summary,aes(x= celltype, y= Score),pch=19,
               position=position_dodge(0.25),size= 1)+ #绘制均值为点图
    geom_errorbar(data = Data_summary,aes(ymin = Score-ci, ymax= Score+ci),
                  width= 0.05,
                  position= position_dodge(0.25),
                  color="black",
                  alpha = 0.8,
                  size= 0.5) + theme(axis.text.x = element_text(size = 8)) +
    scale_fill_manual(values = c(
      "#f38989","#815e99"
    ))+
    
    theme(axis.text.x = element_text(angle = 45,hjust = 1,vjust = 1),
          panel.grid = element_blank(),
          legend.position = "none")+
    stat_compare_means(aes(group = group),
                       label = "p.signif",
                       method = "t.test",
                       label.y = max(data_melt2$Score),
                       hide.ns = T)+
    labs(title = i,
         x = NULL,
         y = NULL)
  p
  ggsave(p,filename= paste0("~/03_figure/HCM/cross/AUCell/mac_",i,"_H.pdf"), width = 3, height = 5)
}


#### Fig.7C ----
seurat_obj <- readRDS("~/02_work_data/HCM_NF/crossverification/adjust/seurat_obj_15_3000_final.rds")
sub_seurat_obj <- subset(seurat_obj,subset = celltype %in% "Cardiomyocyte")
DefaultAssay(sub_seurat_obj) <- "RNA"

expr <- AverageExpression(sub_seurat_obj, group.by = "sex", assays = "RNA")[["RNA"]]
expr <- as.data.frame(expr)

gene <- "ACSL1"
{
  expr_positive <- FetchData(sub_seurat_obj, vars = gene)
  cells_pos <- rownames(expr_positive)
  meta <- sub_seurat_obj@meta.data[cells_pos, , drop = FALSE]
  
  expr_positive <- expr_positive[expr_positive[[gene]] > 0, , drop = FALSE]
  cells_pos <- rownames(expr_positive)
  meta_positive <- sub_seurat_obj@meta.data[cells_pos, , drop = FALSE]
  
  plot_df <- data.frame(expression = expr_positive[[gene]], 
                        group = meta_positive$sex)
  plot_df <- plot_df[plot_df$group %in% c("Female","Male"),]
  
  plot_df$group <- factor(
    plot_df$group,
    levels = c("Female","Male")
  )
  
  library(ggplot2)
  library(ggpubr)
  ggplot(plot_df, aes(x = group, y = expression, fill = group)) +
    geom_violin(trim = FALSE,alpha=0.7) +
    geom_boxplot(width=0.1, alpha=1) +
    stat_compare_means(
      method = "wilcox.test",
      label = "p.signif",
      comparisons = list(
        c("Female","Male")
      )
    )+
    scale_fill_manual(
      values = c(
        Female = "#4dae47",
        Male = "#277fb8"
      )
    )+
    theme_classic() +
    labs(y = paste(gene, "expression"))
}
ggsave(paste0("~/03_figure/HCM/cross/adjust/expr/car_",gene,".pdf"),width = 4.5,height = 4)


gene <- "HK1"
{
  expr_positive <- FetchData(sub_seurat_obj, vars = gene)
  cells_pos <- rownames(expr_positive)
  meta <- sub_seurat_obj@meta.data[cells_pos, , drop = FALSE]
  
  expr_positive <- expr_positive[expr_positive[[gene]] > 0, , drop = FALSE]
  cells_pos <- rownames(expr_positive)
  meta_positive <- sub_seurat_obj@meta.data[cells_pos, , drop = FALSE]
  
  plot_df <- data.frame(expression = expr_positive[[gene]], 
                        group = meta_positive$sex)
  plot_df <- plot_df[plot_df$group %in% c("Female","Male"),]
  
  plot_df$group <- factor(
    plot_df$group,
    levels = c("Female","Male")
  )
  
  library(ggplot2)
  library(ggpubr)
  ggplot(plot_df, aes(x = group, y = expression, fill = group)) +
    geom_violin(trim = FALSE,alpha=0.7) +
    geom_boxplot(width=0.1, alpha=1) +
    stat_compare_means(
      method = "wilcox.test",
      label = "p.signif",
      comparisons = list(
        c("Female","Male")
      )
    )+
    scale_fill_manual(
      values = c(
        Female = "#4dae47",
        Male = "#277fb8"
      )
    )+
    theme_classic() +
    labs(y = paste(gene, "expression"))
}
ggsave(paste0("~/03_figure/HCM/cross/adjust/expr/car_",gene,".pdf"),width = 4.5,height = 4)



gene <- "ENO1"
{
  expr_positive <- FetchData(sub_seurat_obj, vars = gene)
  cells_pos <- rownames(expr_positive)
  meta <- sub_seurat_obj@meta.data[cells_pos, , drop = FALSE]
  
  expr_positive <- expr_positive[expr_positive[[gene]] > 0, , drop = FALSE]
  cells_pos <- rownames(expr_positive)
  meta_positive <- sub_seurat_obj@meta.data[cells_pos, , drop = FALSE]
  
  plot_df <- data.frame(expression = expr_positive[[gene]], 
                        group = meta_positive$sex)
  plot_df <- plot_df[plot_df$group %in% c("Female","Male"),]
  
  plot_df$group <- factor(
    plot_df$group,
    levels = c("Female","Male")
  )
  
  library(ggplot2)
  library(ggpubr)
  ggplot(plot_df, aes(x = group, y = expression, fill = group)) +
    geom_violin(trim = FALSE,alpha=0.7) +
    geom_boxplot(width=0.1, alpha=1) +
    stat_compare_means(
      method = "wilcox.test",
      label = "p.signif",
      comparisons = list(
        c("Female","Male")
      )
    )+
    scale_fill_manual(
      values = c(
        Female = "#4dae47",
        Male = "#277fb8"
      )
    )+
    theme_classic() +
    labs(y = paste(gene, "expression"))
}
ggsave(paste0("~/03_figure/HCM/cross/adjust/expr/car_",gene,".pdf"),width = 4.5,height = 4)



gene <- "CPT1A"
{
  expr_positive <- FetchData(sub_seurat_obj, vars = gene)
  cells_pos <- rownames(expr_positive)
  meta <- sub_seurat_obj@meta.data[cells_pos, , drop = FALSE]
  
  expr_positive <- expr_positive[expr_positive[[gene]] > 0, , drop = FALSE]
  cells_pos <- rownames(expr_positive)
  meta_positive <- sub_seurat_obj@meta.data[cells_pos, , drop = FALSE]
  
  plot_df <- data.frame(expression = expr_positive[[gene]], 
                        group = meta_positive$sex)
  plot_df <- plot_df[plot_df$group %in% c("Female","Male"),]
  
  plot_df$group <- factor(
    plot_df$group,
    levels = c("Female","Male")
  )
  
  library(ggplot2)
  library(ggpubr)
  ggplot(plot_df, aes(x = group, y = expression, fill = group)) +
    geom_violin(trim = FALSE,alpha=0.7) +
    geom_boxplot(width=0.1, alpha=1) +
    stat_compare_means(
      method = "wilcox.test",
      label = "p.signif",
      comparisons = list(
        c("Female","Male")
      )
    )+
    scale_fill_manual(
      values = c(
        Female = "#4dae47",
        Male = "#277fb8"
      )
    )+
    theme_classic() +
    labs(y = paste(gene, "expression"))
}
ggsave(paste0("~/03_figure/HCM/cross/adjust/expr/car_",gene,".pdf"),width = 4.5,height = 4)



#### Fig.7D ----
sub_seurat_obj <- subset(seurat_obj,subset = celltype %in% c("Fibroblast"))
DefaultAssay(seurat_obj) <- "RNA"

expr <- AverageExpression(sub_seurat_obj, group.by = "sex", assays = "RNA")[["RNA"]]
expr <- as.data.frame(expr)


gene <- "COL3A1"
{
  expr_positive <- FetchData(sub_seurat_obj, vars = gene)
  cells_pos <- rownames(expr_positive)
  meta <- sub_seurat_obj@meta.data[cells_pos, , drop = FALSE]
  
  expr_positive <- expr_positive[expr_positive[[gene]] > 0, , drop = FALSE]
  cells_pos <- rownames(expr_positive)
  meta_positive <- sub_seurat_obj@meta.data[cells_pos, , drop = FALSE]
  
  plot_df <- data.frame(expression = expr_positive[[gene]], 
                        group = meta_positive$sex)
  plot_df <- plot_df[plot_df$group %in% c("Female","Male"),]
  
  plot_df$group <- factor(
    plot_df$group,
    levels = c("Female","Male")
  )
  
  library(ggplot2)
  library(ggpubr)
  ggplot(plot_df, aes(x = group, y = expression, fill = group)) +
    geom_violin(trim = FALSE,alpha=0.7) +
    geom_boxplot(width=0.1, alpha=1) +
    stat_compare_means(
      method = "wilcox.test",
      label = "p.signif",
      comparisons = list(
        c("Female","Male")
      )
    )+
    scale_fill_manual(
      values = c(
        Female = "#4dae47",
        Male = "#277fb8"
      )
    )+
    theme_classic() +
    labs(y = paste(gene, "expression"))
}
ggsave(paste0("~/03_figure/HCM/cross/adjust/expr/fib_",gene,".pdf"),width = 4.5,height = 4)

############
expr[expr$Female>expr$Male,]
gene <- "ITGB1"
{
  expr_positive <- FetchData(sub_seurat_obj, vars = gene)
  cells_pos <- rownames(expr_positive)
  meta <- sub_seurat_obj@meta.data[cells_pos, , drop = FALSE]
  
  expr_positive <- expr_positive[expr_positive[[gene]] > 0, , drop = FALSE]
  cells_pos <- rownames(expr_positive)
  meta_positive <- sub_seurat_obj@meta.data[cells_pos, , drop = FALSE]
  
  plot_df <- data.frame(expression = expr_positive[[gene]], 
                        group = meta_positive$sex)
  plot_df <- plot_df[plot_df$group %in% c("Female","Male"),]
  
  plot_df$group <- factor(
    plot_df$group,
    levels = c("Female","Male")
  )
  
  library(ggplot2)
  library(ggpubr)
  ggplot(plot_df, aes(x = group, y = expression, fill = group)) +
    geom_violin(trim = FALSE,alpha=0.7) +
    geom_boxplot(width=0.1, alpha=1) +
    stat_compare_means(
      method = "wilcox.test",
      label = "p.signif",
      comparisons = list(
        c("Female","Male")
      )
    )+
    scale_fill_manual(
      values = c(
        Female = "#4dae47",
        Male = "#277fb8"
      )
    )+
    theme_classic() +
    labs(y = paste(gene, "expression"))
}
ggsave(paste0("~/03_figure/HCM/cross/adjust/expr/fib_",gene,".pdf"),width = 4.5,height = 4)


gene <- "PTN"
{
  expr_positive <- FetchData(sub_seurat_obj, vars = gene)
  cells_pos <- rownames(expr_positive)
  meta <- sub_seurat_obj@meta.data[cells_pos, , drop = FALSE]
  
  expr_positive <- expr_positive[expr_positive[[gene]] > 0, , drop = FALSE]
  cells_pos <- rownames(expr_positive)
  meta_positive <- sub_seurat_obj@meta.data[cells_pos, , drop = FALSE]
  
  plot_df <- data.frame(expression = expr_positive[[gene]], 
                        group = meta_positive$sex)
  plot_df <- plot_df[plot_df$group %in% c("Female","Male"),]
  
  plot_df$group <- factor(
    plot_df$group,
    levels = c("Female","Male")
  )
  
  library(ggplot2)
  library(ggpubr)
  ggplot(plot_df, aes(x = group, y = expression, fill = group)) +
    geom_violin(trim = FALSE,alpha=0.7) +
    geom_boxplot(width=0.1, alpha=1) +
    stat_compare_means(
      method = "wilcox.test",
      label = "p.signif",
      comparisons = list(
        c("Female","Male")
      )
    )+
    scale_fill_manual(
      values = c(
        Female = "#4dae47",
        Male = "#277fb8"
      )
    )+
    theme_classic() +
    labs(y = paste(gene, "expression"))
}
ggsave(paste0("~/03_figure/HCM/cross/adjust/expr/fib_",gene,".pdf"),width = 4.5,height = 4)


gene <- "COL1A2"
{
  expr_positive <- FetchData(sub_seurat_obj, vars = gene)
  cells_pos <- rownames(expr_positive)
  meta <- sub_seurat_obj@meta.data[cells_pos, , drop = FALSE]
  
  expr_positive <- expr_positive[expr_positive[[gene]] > 0, , drop = FALSE]
  cells_pos <- rownames(expr_positive)
  meta_positive <- sub_seurat_obj@meta.data[cells_pos, , drop = FALSE]
  
  plot_df <- data.frame(expression = expr_positive[[gene]], 
                        group = meta_positive$sex)
  plot_df <- plot_df[plot_df$group %in% c("Female","Male"),]
  
  plot_df$group <- factor(
    plot_df$group,
    levels = c("Female","Male")
  )
  
  library(ggplot2)
  library(ggpubr)
  ggplot(plot_df, aes(x = group, y = expression, fill = group)) +
    geom_violin(trim = FALSE,alpha=0.7) +
    geom_boxplot(width=0.1, alpha=1) +
    stat_compare_means(
      method = "wilcox.test",
      label = "p.signif",
      comparisons = list(
        c("Female","Male")
      )
    )+
    scale_fill_manual(
      values = c(
        Female = "#4dae47",
        Male = "#277fb8"
      )
    )+
    theme_classic() +
    labs(y = paste(gene, "expression"))
}
ggsave(paste0("~/03_figure/HCM/cross/adjust/expr/fib_",gene,".pdf"),width = 4.5,height = 4)


