rm(list=ls())#清除R环境中所有已存在的变量
# 国内镜像设置----
options("repos"= c(CRAN="https://mirrors.westlake.edu.cn/CRAN/"))
options(BioC_mirror="https://mirrors.westlake.edu.cn/bioconductor/")
getwd()
setwd("/home/data/t120501/yangyangyang/DYY/GSE151658/")
# 虚拟敲除分析

library(Seurat)
library(scTenifoldKnk)
library(openxlsx)
library(dplyr)
library(parallel)
library(pheatmap)

# 1. 读取数据
# ----------------------------
sc_obj <- readRDS("scRNA_harmony_annotated.rds")
DefaultAssay(sc_obj) <- "RNA"

# 2. 提取 S1 细胞
# ----------------------------
Idents(sc_obj) <- "celltype"
sc_obj_sub <- subset(sc_obj, idents = "S1")
cat("S1 细胞数:", ncol(sc_obj_sub), "\n")

#3. 提取 count 矩阵 & 去掉全零基因（Seurat 5+ 用 LayerData）
# ----------------------------
sc_Matrix <- SeuratObject::LayerData(sc_obj_sub, assay = "RNA", layer = "counts")
sc_Matrix <- sc_Matrix[rowSums(sc_Matrix) > 0, ]
cat("过滤掉全零基因后的矩阵维度:", dim(sc_Matrix), "\n")

# 4. 读取基因集
# ----------------------------
gene_set_file <- "gene.xlsx"
if(file.exists(gene_set_file)){
  gene_df <- read.xlsx(gene_set_file)
  if(!"gene" %in% colnames(gene_df)) stop("Excel 文件需包含 'gene' 列")
  target_genes <- unique(gene_df$gene)
  cat("目标基因集共包含", length(target_genes), "个基因\n")
} else {
  cat("未找到 gene.xlsx 文件，跳过基因集读取\n")
  target_genes <- NULL
}

# 5. 设置敲除基因
knk_gene <- "Psat1"
if(!(knk_gene %in% rownames(sc_Matrix))){
  stop("敲除基因不在矩阵中")
} else {
  cat("敲除基因在矩阵中，继续运行...\n")
}

# 6. 执行虚拟敲除分析
# ----------------------------
set.seed(666)
knk_res <- scTenifoldKnk(
  countMatrix = sc_Matrix,
  gKO = knk_gene,
  qc = TRUE,
  qc_mtThreshold = 0.1,
  qc_minLSize = 1000,
  nc_lambda = 0,
  nc_nNet = 6,
  nc_nCells = 500,
  nc_nComp = 2,
  nc_scaleScores = TRUE,
  nc_symmetric = TRUE,
  nc_q = 0.8,
  td_K = 2,
  td_maxIter = 1000,
  td_maxError = 1e-05,
  td_nDecimal = 3,
  ma_nDim = 2,
  nCores = detectCores()
)

# 7. 按差异倍数排序
# ----------------------------
all_results <- knk_res$diffRegulation %>%
  dplyr::mutate(logFC = log2(FC)) %>%
  dplyr::filter(gene != knk_gene)

# 如果提供了基因集，则只保留这些基因
if(!is.null(target_genes)){
  all_results <- all_results %>%
    dplyr::filter(gene %in% target_genes)
  
  cat("基因集匹配到的基因数量:", nrow(all_results), "\n")
}

# 按 |logFC| 排序，取前50个
all_results <- all_results %>%
  dplyr::arrange(desc(abs(logFC)))
write.xlsx(all_results,
           file = paste0("S1_KO_", knk_gene, "_GeneSet_only.xlsx"))
# ----------------------------
# 8. 保存结果
# ----------------------------
write.xlsx(all_results, file = paste0("S1_Knockout_", knk_gene, "_all_diffRegulation_ranked.xlsx"))
write.xlsx(top50_results, file = paste0("S1_Knockout_", knk_gene, "_top50_diffRegulation.xlsx"))
cat("结果已保存至 Excel 文件\n")

# =============================
# 9. 可视化
library(ggplot2)
library(dplyr)

# 数据准备（按 logFC 排序）
# ----------------------------
library(ggplot2)
library(dplyr)

# 数据排序：
# ----------------------------
plot_data <- all_results %>%
  dplyr::arrange(desc(abs(logFC)), logFC)
# 设置基因顺序（保证绘图顺序一致）
plot_data$gene <- factor(plot_data$gene, levels = plot_data$gene)

# 绘图
# ----------------------------
ggplot(plot_data, aes(x = logFC, y = gene)) +
  geom_bar(stat = "identity", fill = "darkblue") +
  
  # 横轴固定范围（只显示下调）
  coord_cartesian(xlim = c(-40, 0)) +
  
  labs(
    x = "Log2 Fold Change (KO vs WT)",
    y = "Gene",
    title = paste0("Gene Set Response to KO: ", knk_gene)
  ) +
  
  theme_bw() +
  theme(
    axis.text.y = element_text(size = 8),
    axis.text.x = element_text(size = 10),
    plot.title = element_text(hjust = 0.5),
    legend.position = "none"
  )

