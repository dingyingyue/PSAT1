setwd("C:/Users/lk_15/Desktop")
#install.packages("Seurat")

#install.packages("harmony")
library(Seurat)
library(dplyr)
library(R.utils)
library(data.table)
getwd()


###多样本数据加载####
#获取指定目录下的所有文件名
setwd("C:/Users/lk_15/Desktop")
path_10x = "C:/Users/86156/Desktop/GSE151658_"
dir = list.files(path_10x)
dir
#对samples每个文件构建seurat对象
seurat_list = list()
for  (i in 1:length(dir)){
  print(i)
  data.path = file.path(path_10x,dir[i])
  seurat_data = Read10X(data.dir = data.path)
  seurat = CreateSeuratObject(counts = seurat_data,
                              project = dir[i],
                              min.features = 300,
                              min.cell = 5)
  seurat_list = append(seurat_list,seurat)
}

#合并seurat对象
seurat_object = merge(seurat_list[[1]],
                      y = seurat_list[-1],
                      add.cell.ids = dir)
seurat_object = JoinLayers(seurat_object)
#去除样本间批次效应
library(harmony)
all.genes = row.names(seurat_object)
#归一化处理
scRNA_harmony <- NormalizeData(seurat_object)%>%FindVariableFeatures(nfeatures = 2000)%>%ScaleData()%>%RunPCA(verbose = FALSE)#对数据进行归一化处理
#去批次效应
scRNA_harmony <- RunHarmony(scRNA_harmony,group.by.vars = "orig.ident")
scRNA_pca <- DimPlot(scRNA_harmony,reduction = "pca",group.by = "orig.ident")


##聚类
ElbowPlot(scRNA_harmony,ndims = 50,reduction = "harmony")
scRNA_harmony <- FindNeighbors(scRNA_harmony,reduction = "harmony",dims = 1:11)%>%FindClusters(resolution = 0.1)#分辨率，值越高分群越细
#UMAP聚类
scRNA_harmony <-RunUMAP(scRNA_harmony,reduction = "harmony",dims = 1:11)
#UMAP_1 <- DimPlot(scRNA_harmony,reduction = "umap",group.by = "orig.ident")
UMAP_2 <- DimPlot(scRNA_harmony,reduction = "umap",label = TRUE)
#UMAP_intergret <- CombinePlots(list(UMAP_1,UMAP_2))
UMAP_2
install.packages("ggplot2")   # 仅需运行一次
library(ggplot2)
ggsave("umap",UMAP_intergret,wi=25,he=15)
###细胞注释####
saveRDS(scRNA_harmony,file = "scRNA_harmony.rds")

library(ggplot2)
p <- DotPlot(scRNA_harmony,features = gene_literature,assay = 'RNA',group.by = "seurat_clusters")+coord_flip()+ggtitle("")
gene_literature <- c("Slc5a2","Slc5a12","Slc22a6","Slco1a6","Slc17a3","Eci3","Slc22a7","Slc22a13",
                     "Slc12a1","Umod","Slc12a3","Trpv5","Calb1","Atp6v1g3","Aqp6","Avpr1a",
                     "Aqp2","Aqp3","Tagln","Angpt2","Cspg4","Rgs5","Eng","Pecam1","Kdr","Cd34","Cd68","Cd80",
                     "Cd14","Ly6c","Cd4","Cd8","Cd21","Cd11b","Ly6G")

p
##给metadata加上细胞类型
celltype = data.frame(ClusterID = 0:10,
                      celltype = 'unknow')
celltype[celltype$ClusterID %in% c(5),2] = 'Endo'
celltype[celltype$ClusterID %in% c(1),2] = 'S1'
celltype[celltype$ClusterID %in% c(0),2] = 'S3'
celltype[celltype$ClusterID %in% c(7),2] = 'S3T2'
celltype[celltype$ClusterID %in% c(3),2] = 'CD-IC'
celltype[celltype$ClusterID %in% c(2),2] = 'LOH'
celltype[celltype$ClusterID %in% c(9),2] = 'Peri/St cell'
celltype[celltype$ClusterID %in% c(4),2] = 'Macrophage cell'
celltype[celltype$ClusterID %in% c(8),2] = 'Mon cell'
celltype[celltype$ClusterID %in% c(6),2] = 'Lym/Neu cell'
celltype[celltype$ClusterID %in% c(10),2] = 'prolif cell'
#添加注释到seruat object
for(i in 1:nrow(celltype)){
  scRNA_harmony@meta.data[which(scRNA_harmony@meta.data$seurat_clusters == celltype$ClusterID[i]),'celltype'] <-celltype$celltype[i]
}

table(scRNA_harmony@meta.data[["celltype"]])
UMAP_celltype <- DimPlot(scRNA_harmony, reduction = "umap", group.by = "celltype", label = TRUE)
UMAP_celltype
ggsave("umap_celltype.pdf", UMAP_celltype, width = 25, height = 15, units = "cm")
ggsave("umap_celltype.png", UMAP_celltype, width = 25, height = 15, units = "cm", dpi = 600)
saveRDS(scRNA_harmony, file = "scRNA_harmony.rds")
setwd("C:/Users/86156/Desktop/")
# 定义细胞类型映射（请根据实际聚类数调整）
celltype <- data.frame(
  ClusterID = 0:10,
  celltype = c("S3", "S1", "LOH", "CD-IC", "Macrophage cell", "Endo",
               "Lym/Neu cell", "S3T2", "Mon cell", "Peri/St cell", "prolif cell")
)

# 添加 celltype 列
for(i in 1:nrow(celltype)){
  sc_obj@meta.data[which(sc_obj@meta.data$seurat_clusters == celltype$ClusterID[i]), 'celltype'] <- celltype$celltype[i]
}

# 验证
table(sc_obj$celltype)
saveRDS(sc_obj, file = "C:/Users/86156/Desktop/scRNA_harmony_annotated.rds")
