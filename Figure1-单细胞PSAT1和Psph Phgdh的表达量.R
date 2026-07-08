# ============================================================
# Figure 3
# scRNA-seq localization of PSAT1 and core serine biosynthesis program
# File:
# scRNA_harmony.rds
# ============================================================

rm(list = ls())

packages <- c(
  "Seurat",
  "tidyverse",
  "ggplot2",
  "patchwork"
)

for (pkg in packages) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    install.packages(pkg)
  }
}

library(Seurat)
library(tidyverse)
library(ggplot2)
library(patchwork)

dir.create("Figure1_bioinfo_results", showWarnings = FALSE)

# -------------------------------
# 1. 统一配色
# -------------------------------

heatmap_low  <- "#7E9BB7"
heatmap_mid  <- "white"
heatmap_high <- "#D6AFB9"

main_cols <- c(
  "#7E9BB7",
  "#A8B9CA",
  "#D8C6CC",
  "#D6AFB9"
)

theme_paper <- function(base_size = 12) {
  theme_classic(base_size = base_size) +
    theme(
      plot.title = element_text(
        hjust = 0.5,
        face = "bold",
        size = base_size + 3,
        color = "black"
      ),
      axis.text = element_text(color = "black"),
      axis.title = element_text(color = "black"),
      axis.line = element_line(color = "black", linewidth = 0.5),
      axis.ticks = element_line(color = "black", linewidth = 0.4),
      legend.title = element_text(color = "black"),
      legend.text = element_text(color = "black"),
      plot.background = element_rect(fill = "white", color = NA),
      panel.background = element_rect(fill = "white", color = NA)
    )
}

# -------------------------------
# 2. 核心丝氨酸合成/一碳代谢基因集
# -------------------------------

core_serine_genes <- c(
  "PHGDH", "PSAT1", "PSPH",
  "SHMT1", "SHMT2",
  "MTHFD1", "MTHFD2", "MTHFD1L"
)

# -------------------------------
# 3. 工具函数
# -------------------------------

find_sc_gene <- function(obj, gene) {
  hit <- rownames(obj)[toupper(rownames(obj)) == toupper(gene)]
  if (length(hit) == 0) {
    warning(paste0("Gene not found: ", gene))
    return(NA)
  }
  hit[1]
}

find_sc_genes <- function(obj, genes) {
  hits <- sapply(genes, function(g) find_sc_gene(obj, g))
  hits <- hits[!is.na(hits)]
  unique(hits)
}

get_celltype_col <- function(obj) {
  meta_cols <- colnames(obj@meta.data)
  
  candidates <- c(
    "celltype", "cell_type", "CellType", "cell.types",
    "annotation", "Annotation", "seurat_celltype",
    "predicted.celltype", "major_celltype", "major.cluster",
    "cell_type_major", "Cell_type"
  )
  
  hit <- intersect(candidates, meta_cols)[1]
  
  if (is.na(hit)) {
    warning("No cell type annotation column was found. Using seurat_clusters.")
    hit <- "seurat_clusters"
  }
  
  hit
}

get_time_col <- function(obj) {
  meta_cols <- colnames(obj@meta.data)
  
  candidates <- c(
    "time", "Time", "timepoint", "Timepoint",
    "group", "Group", "condition", "Condition",
    "orig.ident", "sample", "Sample"
  )
  
  hit <- intersect(candidates, meta_cols)[1]
  
  if (is.na(hit)) {
    warning("No time/group column was found.")
    return(NA)
  }
  
  hit
}

# -------------------------------
# 4. 读取单细胞对象
# -------------------------------

sc <- readRDS("scRNA_harmony.rds")

if ("RNA" %in% Assays(sc)) {
  DefaultAssay(sc) <- "RNA"
}

# 如果没有 data 层，则 NormalizeData
data_ok <- TRUE

tryCatch({
  tmp <- GetAssayData(sc, assay = DefaultAssay(sc), slot = "data")
  if (nrow(tmp) == 0 || ncol(tmp) == 0) data_ok <- FALSE
}, error = function(e) {
  data_ok <<- FALSE
})

if (!data_ok) {
  sc <- NormalizeData(sc)
}

# 如果没有 UMAP，则自动计算
if (!"umap" %in% Reductions(sc)) {
  
  if ("harmony" %in% Reductions(sc)) {
    sc <- RunUMAP(sc, reduction = "harmony", dims = 1:30)
  } else {
    sc <- FindVariableFeatures(sc, selection.method = "vst", nfeatures = 3000)
    sc <- ScaleData(sc)
    sc <- RunPCA(sc, npcs = 30)
    sc <- FindNeighbors(sc, dims = 1:30)
    sc <- FindClusters(sc, resolution = 0.5)
    sc <- RunUMAP(sc, dims = 1:30)
  }
}

CELLTYPE_COL <- get_celltype_col(sc)
TIME_COL <- get_time_col(sc)

cat("\nCell type column used:\n")
print(CELLTYPE_COL)

cat("\nTime/group column used:\n")
print(TIME_COL)

cat("\nCell type distribution:\n")
print(table(sc@meta.data[[CELLTYPE_COL]]))

# -------------------------------
# 5. 添加核心丝氨酸合成 module score
# -------------------------------

psat1_gene <- find_sc_gene(sc, "PSAT1")
core_serine_genes_use <- find_sc_genes(sc, core_serine_genes)

cat("\nMatched PSAT1 gene name:\n")
print(psat1_gene)

cat("\nMatched core serine genes:\n")
print(core_serine_genes_use)

if (length(core_serine_genes_use) < 2) {
  stop("Fewer than 2 core serine genes were found in scRNA object.")
}

sc <- AddModuleScore(
  object = sc,
  features = list(core_serine_genes_use),
  name = "Core_Serine_Score"
)

# -------------------------------
# 6. Plot A: UMAP cell type
# -------------------------------

p3a <- DimPlot(
  sc,
  reduction = "umap",
  group.by = CELLTYPE_COL,
  label = TRUE,
  repel = TRUE
) +
  ggtitle("Cell types in SA-AKI kidney") +
  theme_paper()

ggsave(
  "Figure1_bioinfo_results/Fig3_scRNA_celltype_UMAP.pdf",
  p3a,
  width = 6.5,
  height = 5.5,
  device = cairo_pdf
)

# -------------------------------
# 7. Plot B: PSAT1 FeaturePlot
# -------------------------------

p3b <- FeaturePlot(
  sc,
  features = psat1_gene,
  reduction = "umap",
  cols = c(heatmap_low, heatmap_mid, heatmap_high),
  pt.size = 0.25
) +
  ggtitle("PSAT1 expression") +
  theme_paper()

ggsave(
  "Figure1_bioinfo_results/Fig3_scRNA_PSAT1_FeaturePlot.pdf",
  p3b,
  width = 5.5,
  height = 5,
  device = cairo_pdf
)

# -------------------------------
# 8. Plot C: Core serine score FeaturePlot
# -------------------------------

p3c <- FeaturePlot(
  sc,
  features = "Core_Serine_Score1",
  reduction = "umap",
  cols = c(heatmap_low, heatmap_mid, heatmap_high),
  pt.size = 0.25
) +
  ggtitle("Core serine biosynthesis score") +
  theme_paper()

ggsave(
  "Figure1_bioinfo_results/Fig3_scRNA_serine_score_FeaturePlot.pdf",
  p3c,
  width = 5.5,
  height = 5,
  device = cairo_pdf
)

# -------------------------------
# 9. Plot D: DotPlot
# -------------------------------

dot_genes <- unique(c(psat1_gene, core_serine_genes_use))
dot_genes <- dot_genes[!is.na(dot_genes)]

p3d <- DotPlot(
  sc,
  features = dot_genes,
  group.by = CELLTYPE_COL
) +
  scale_color_gradient2(
    low = heatmap_low,
    mid = heatmap_mid,
    high = heatmap_high,
    midpoint = 0
  ) +
  RotatedAxis() +
  labs(
    title = "Core serine biosynthesis genes across kidney cell types",
    x = NULL,
    y = NULL
  ) +
  theme_paper() +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1)
  )

ggsave(
  "Figure1_bioinfo_results/Fig3_scRNA_core_serine_gene_DotPlot.pdf",
  p3d,
  width = 9.5,
  height = 5.8,
  device = cairo_pdf
)

# -------------------------------
# 10. Plot E: Serine score violin plot
# 不显示散点，避免视觉分散
# -------------------------------

p3e <- VlnPlot(
  sc,
  features = "Core_Serine_Score1",
  group.by = CELLTYPE_COL,
  pt.size = 0,
  cols = colorRampPalette(main_cols)(length(unique(sc@meta.data[[CELLTYPE_COL]])))
) +
  labs(
    title = "Core serine biosynthesis score across cell types",
    x = NULL,
    y = "Module score"
  ) +
  theme_paper() +
  theme(
    legend.position = "none",
    axis.text.x = element_text(angle = 45, hjust = 1)
  )

ggsave(
  "Figure1_bioinfo_results/Fig3_scRNA_serine_score_VlnPlot.pdf",
  p3e,
  width = 8.8,
  height = 4.8,
  device = cairo_pdf
)

# -------------------------------
# 11. 保存对象，供 Figure 4 使用
# -------------------------------

saveRDS(
  sc,
  "Figure1_bioinfo_results/sc_with_serine_score.rds"
)

print(p3a)
print(p3b)
print(p3c)
print(p3d)
print(p3e)