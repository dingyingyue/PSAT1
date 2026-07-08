
############################################################
## 25_deconvolution_scRNA_0h_bulk_Control_ONLY_PHGDH_PSAT1_PSPH.R
##
## 目的：
## 只使用 scRNA_harmony.rds 中 LPS_0h 的细胞作为 baseline reference，
## 只对 bulk RNA-seq 中 Control 样本进行 NNLS 反卷积。
##
## 重点比较：
## Phgdh / Psat1 / Psph
##
## 输出：
## scRNA_0h_bulk_Control_deconvolution_PHGDH_PSAT1_PSPH/
##
## 输入：
## 1. scRNA_harmony.rds
## 2. sva_ComBat_seq_output_remove_LPS24h_1/
##    ComBat_seq_workspace_remove_LPS24h_1.RData
##
## 说明：
## 这不是 CIBERSORTx high-resolution 反卷积。
## 这里估计的是：
## cell type proportion × scRNA reference expression
## 即 bulk Control 中三基因的“细胞类型贡献指数”。
############################################################


## =========================================================
## 0. 清空环境，加载包
## =========================================================

rm(list = ls())
options(stringsAsFactors = FALSE)

user_lib <- file.path(Sys.getenv("USERPROFILE"), "Documents", "R", "win-library", "4.4")
.libPaths(c(user_lib, .libPaths()))

cran_pkgs <- c("ggplot2", "nnls", "Matrix", "reshape2")

for (p in cran_pkgs) {
  if (!requireNamespace(p, quietly = TRUE)) {
    install.packages(p, lib = user_lib)
  }
}

library(Seurat)
library(ggplot2)
library(nnls)
library(Matrix)
library(reshape2)


## =========================================================
## 1. 用户参数区
## =========================================================

seurat_rds <- "scRNA_harmony.rds"

bulk_input_dir <- "sva_ComBat_seq_output_remove_LPS24h_1"

bulk_workspace_file <- file.path(
  bulk_input_dir,
  "ComBat_seq_workspace_remove_LPS24h_1.RData"
)

outdir <- "scRNA_0h_bulk_Control_deconvolution_PHGDH_PSAT1_PSPH"

if (!dir.exists(outdir)) {
  dir.create(outdir, recursive = TRUE)
}

## 单细胞 metadata 中的时间/样本列
sc_group_col <- "orig.ident"

## 单细胞 0h baseline 的关键词
baseline_0h_keywords <- c(
  "GSM4587730_LPS_0h",
  "LPS_0h"
)

## 细胞类型列名。
## 保持 NULL 时，代码会自动识别；
## 识别不到时使用 Idents(sc)。
celltype_col <- NULL

## bulk 中只保留这个组
bulk_group_use <- "Control"

## 三个目标基因
target_genes_input <- c("PHGDH", "PSAT1", "PSPH")

## 肾小管相关 cell type 标签关键词
tubule_keywords <- c(
  "S1",
  "S2",
  "S3",
  "S3T2",
  "PT",
  "PCT",
  "proximal",
  "LOH",
  "TAL",
  "DCT",
  "CD",
  "CD-IC",
  "IC",
  "PC",
  "collecting",
  "tubule",
  "tubular",
  "epithelial",
  "肾小管",
  "近端小管",
  "远端小管",
  "集合管"
)

## 每个 cell type 至少多少细胞才进入 reference
min_cells_per_celltype <- 30

## 用于 NNLS 的 signature genes 数量
n_signature_genes <- 2500


## =========================================================
## 2. 工具函数
## =========================================================

guess_column <- function(meta, candidates) {
  
  hit <- candidates[candidates %in% colnames(meta)]
  
  if (length(hit) > 0) {
    return(hit[1])
  } else {
    return(NA)
  }
}

map_genes_to_available <- function(genes, available_genes) {
  
  genes <- unique(genes)
  genes <- genes[!is.na(genes)]
  genes <- genes[genes != ""]
  
  mapped <- sapply(genes, function(g) {
    hit <- available_genes[toupper(available_genes) == toupper(g)]
    if (length(hit) == 0) {
      return(NA)
    } else {
      return(hit[1])
    }
  })
  
  mapped <- unique(mapped[!is.na(mapped)])
  return(mapped)
}

safe_name <- function(x) {
  gsub("[^A-Za-z0-9_]+", "_", x)
}

get_seurat_data_matrix <- function(obj, assay_use = NULL) {
  
  if (is.null(assay_use)) {
    assay_use <- DefaultAssay(obj)
  }
  
  mat <- tryCatch(
    {
      GetAssayData(obj, assay = assay_use, layer = "data")
    },
    error = function(e) {
      GetAssayData(obj, assay = assay_use, slot = "data")
    }
  )
  
  return(mat)
}

row_var_fast <- function(mat) {
  
  m <- rowMeans(mat)
  v <- rowMeans(mat^2) - m^2
  
  return(v)
}

normalize_rows_by_reference_mean <- function(ref_mat, bulk_mat) {
  
  row_scale <- rowMeans(ref_mat, na.rm = TRUE)
  
  good <- is.finite(row_scale) & row_scale > 0
  
  ref_mat <- ref_mat[good, , drop = FALSE]
  bulk_mat <- bulk_mat[good, , drop = FALSE]
  row_scale <- row_scale[good]
  
  ref_scaled <- sweep(ref_mat, 1, row_scale, "/")
  bulk_scaled <- sweep(bulk_mat, 1, row_scale, "/")
  
  ref_scaled[!is.finite(ref_scaled)] <- 0
  bulk_scaled[!is.finite(bulk_scaled)] <- 0
  
  return(
    list(
      ref = ref_scaled,
      bulk = bulk_scaled
    )
  )
}


## =========================================================
## 3. 读取 bulk workspace
## =========================================================

if (!file.exists(bulk_workspace_file)) {
  stop("找不到 bulk workspace 文件：", bulk_workspace_file)
}

load(bulk_workspace_file)

if (!exists("logCPM_after_rm")) {
  stop("workspace 中没有 logCPM_after_rm")
}

if (!exists("metadata_rm")) {
  stop("workspace 中没有 metadata_rm")
}

bulk_logCPM_gene_id <- logCPM_after_rm
bulk_metadata <- metadata_rm

bulk_metadata <- bulk_metadata[colnames(bulk_logCPM_gene_id), , drop = FALSE]

bulk_metadata$group <- factor(
  bulk_metadata$group,
  levels = c("Control", "LPS3h", "LPS6h", "LPS12h", "LPS24h", "LPS48h")
)

cat("\nBulk 样本分组：\n")
print(table(bulk_metadata$group))

## 只保留 Control 样本
bulk_control_samples <- rownames(bulk_metadata)[
  as.character(bulk_metadata$group) == bulk_group_use
]

cat("\n用于反卷积的 bulk Control 样本数：", length(bulk_control_samples), "\n")
print(bulk_control_samples)

if (length(bulk_control_samples) < 3) {
  stop("bulk Control 样本少于 3 个，请检查 metadata_rm$group")
}


## =========================================================
## 4. bulk gene_id 转 gene_name
## =========================================================

anno_path <- "sva_ComBat_seq_output/gene_annotation_all_genes.txt"

if (file.exists(anno_path)) {
  
  anno <- read.delim(
    anno_path,
    header = TRUE,
    sep = "\t",
    check.names = FALSE,
    quote = "",
    comment.char = ""
  )
  
} else {
  
  file_batch1 <- "3、6、12h原始数据.txt"
  file_batch2 <- "24h+48h原始数据.txt"
  
  if (!file.exists(file_batch1) || !file.exists(file_batch2)) {
    stop("找不到 gene_annotation_all_genes.txt，也找不到两个原始 count 文件。")
  }
  
  dat1 <- read.delim(
    file_batch1,
    header = TRUE,
    sep = "\t",
    check.names = FALSE,
    quote = "",
    comment.char = ""
  )
  
  dat2 <- read.delim(
    file_batch2,
    header = TRUE,
    sep = "\t",
    check.names = FALSE,
    quote = "",
    comment.char = ""
  )
  
  anno_cols <- c(
    "gene_id",
    "gene_name",
    "gene_chr",
    "gene_start",
    "gene_end",
    "gene_strand",
    "gene_length",
    "gene_biotype",
    "gene_description",
    "Family"
  )
  
  anno1 <- dat1[, intersect(anno_cols, colnames(dat1)), drop = FALSE]
  anno2 <- dat2[, intersect(anno_cols, colnames(dat2)), drop = FALSE]
  
  common_anno_cols <- intersect(colnames(anno1), colnames(anno2))
  
  anno <- rbind(
    anno1[, common_anno_cols, drop = FALSE],
    anno2[, common_anno_cols, drop = FALSE]
  )
}

if (!"gene_id" %in% colnames(anno)) {
  stop("注释文件缺少 gene_id 列")
}

if (!"gene_name" %in% colnames(anno)) {
  stop("注释文件缺少 gene_name 列")
}

anno <- anno[!duplicated(anno$gene_id), ]

anno_expr <- anno[match(rownames(bulk_logCPM_gene_id), anno$gene_id), ]

valid <- !is.na(anno_expr$gene_name) & anno_expr$gene_name != ""

bulk_logCPM_gene_id_valid <- bulk_logCPM_gene_id[valid, , drop = FALSE]
anno_expr_valid <- anno_expr[valid, , drop = FALSE]

bulk_df <- data.frame(
  gene_id = rownames(bulk_logCPM_gene_id_valid),
  gene_name = anno_expr_valid$gene_name,
  mean_expr = rowMeans(bulk_logCPM_gene_id_valid, na.rm = TRUE),
  bulk_logCPM_gene_id_valid,
  check.names = FALSE
)

## 多个 gene_id 对应同一个 gene_name 时，保留平均表达最高者
bulk_df <- bulk_df[order(bulk_df$gene_name, -bulk_df$mean_expr), ]
bulk_df <- bulk_df[!duplicated(bulk_df$gene_name), ]

bulk_logCPM <- as.matrix(
  bulk_df[, colnames(bulk_logCPM_gene_id_valid), drop = FALSE]
)

rownames(bulk_logCPM) <- bulk_df$gene_name

## 只保留 Control 样本
bulk_logCPM_control <- bulk_logCPM[, bulk_control_samples, drop = FALSE]

## 转成非负线性表达，用于 NNLS
bulk_linear_control <- 2^bulk_logCPM_control
bulk_linear_control[!is.finite(bulk_linear_control)] <- 0
bulk_linear_control[bulk_linear_control < 0] <- 0

cat("\nBulk Control gene_name 矩阵：",
    nrow(bulk_linear_control), "genes ×",
    ncol(bulk_linear_control), "samples\n")


## =========================================================
## 5. 读取 scRNA_harmony.rds
## =========================================================

if (!file.exists(seurat_rds)) {
  stop("找不到单细胞对象：", seurat_rds)
}

sc <- readRDS(seurat_rds)

if ("RNA" %in% Assays(sc)) {
  DefaultAssay(sc) <- "RNA"
}

sc_meta <- sc@meta.data

write.csv(
  data.frame(metadata_columns = colnames(sc_meta)),
  file = file.path(outdir, "scRNA_metadata_columns.csv"),
  row.names = FALSE
)

if (!sc_group_col %in% colnames(sc_meta)) {
  stop("单细胞 metadata 中没有 orig.ident 列")
}

cat("\n单细胞 orig.ident 数量：\n")
print(table(sc_meta[[sc_group_col]]))


## =========================================================
## 6. 识别 scRNA LPS_0h baseline cells
## =========================================================

baseline_pattern <- paste(baseline_0h_keywords, collapse = "|")

baseline_cells <- rownames(sc_meta)[
  grepl(
    baseline_pattern,
    as.character(sc_meta[[sc_group_col]]),
    ignore.case = TRUE
  )
]

cat("\n识别到的 scRNA LPS_0h baseline 细胞数：",
    length(baseline_cells), "\n")

if (length(baseline_cells) < 100) {
  stop(
    "LPS_0h baseline 细胞数少于 100。\n",
    "请检查 orig.ident 中 0h 的具体名字。"
  )
}


## =========================================================
## 7. 自动识别 celltype_col
## =========================================================

if (is.null(celltype_col)) {
  
  celltype_guess <- guess_column(
    sc_meta,
    c(
      "celltype",
      "cell_type",
      "CellType",
      "celltypes",
      "annotation",
      "Annotation",
      "major_celltype",
      "major.celltype",
      "major_type",
      "majorType",
      "cell_type_major",
      "subcelltype",
      "cluster_annotation",
      "seurat_celltype"
    )
  )
  
  if (is.na(celltype_guess)) {
    
    sc$celltype_auto_for_deconv <- as.character(Idents(sc))
    celltype_col <- "celltype_auto_for_deconv"
    
  } else {
    
    celltype_col <- celltype_guess
  }
}

cat("\n使用的 celltype_col：", celltype_col, "\n")

sc_meta <- sc@meta.data

cat("\n所有细胞的 celltype 数量：\n")
print(table(sc_meta[[celltype_col]]))

cat("\nLPS_0h baseline 细胞的 celltype 数量：\n")
print(table(sc_meta[baseline_cells, celltype_col]))


## =========================================================
## 8. 提取 scRNA 表达矩阵，只保留 LPS_0h baseline cells
## =========================================================

sc_expr_log <- get_seurat_data_matrix(sc)

## Seurat data 一般是 log1p-normalized expression
sc_expr_linear <- expm1(sc_expr_log)
sc_expr_linear[!is.finite(sc_expr_linear)] <- 0

sc_expr_baseline <- sc_expr_linear[, baseline_cells, drop = FALSE]
sc_meta_baseline <- sc_meta[baseline_cells, , drop = FALSE]

target_genes_sc <- map_genes_to_available(
  target_genes_input,
  rownames(sc_expr_baseline)
)

target_genes_bulk <- map_genes_to_available(
  target_genes_input,
  rownames(bulk_linear_control)
)

cat("\nscRNA baseline 匹配到的三基因：\n")
print(target_genes_sc)

cat("\nbulk Control 匹配到的三基因：\n")
print(target_genes_bulk)

if (length(target_genes_sc) < 2 || length(target_genes_bulk) < 2) {
  stop("单细胞或 bulk 中 PHGDH / PSAT1 / PSPH 匹配不足。")
}


## =========================================================
## 9. 构建 LPS_0h baseline reference matrix
## =========================================================

celltype_vec <- as.character(sc_meta_baseline[[celltype_col]])

celltype_counts <- sort(table(celltype_vec), decreasing = TRUE)

keep_celltypes <- names(celltype_counts)[
  celltype_counts >= min_cells_per_celltype
]

keep_cells <- rownames(sc_meta_baseline)[
  celltype_vec %in% keep_celltypes
]

sc_meta_ref <- sc_meta_baseline[keep_cells, , drop = FALSE]
sc_expr_ref_cells <- sc_expr_baseline[, keep_cells, drop = FALSE]

celltype_vec_ref <- as.character(sc_meta_ref[[celltype_col]])

cat("\n进入 LPS_0h reference 的细胞类型：\n")
print(table(celltype_vec_ref))

write.csv(
  data.frame(
    celltype = names(table(celltype_vec_ref)),
    n_cells = as.numeric(table(celltype_vec_ref))
  ),
  file = file.path(outdir, "Baseline0h_reference_celltype_counts.csv"),
  row.names = FALSE
)

ref_mat <- matrix(
  0,
  nrow = nrow(sc_expr_ref_cells),
  ncol = length(keep_celltypes)
)

rownames(ref_mat) <- rownames(sc_expr_ref_cells)
colnames(ref_mat) <- keep_celltypes

for (ct in keep_celltypes) {
  
  cells_ct <- rownames(sc_meta_ref)[
    as.character(sc_meta_ref[[celltype_col]]) == ct
  ]
  
  if (length(cells_ct) == 1) {
    ref_mat[, ct] <- as.numeric(sc_expr_ref_cells[, cells_ct])
  } else {
    ref_mat[, ct] <- Matrix::rowMeans(
      sc_expr_ref_cells[, cells_ct, drop = FALSE]
    )
  }
}

ref_mat <- as.matrix(ref_mat)


## =========================================================
## 10. scRNA reference 和 bulk Control 取共同基因
## =========================================================

common_genes <- intersect(
  rownames(ref_mat),
  rownames(bulk_linear_control)
)

cat("\nscRNA baseline reference 与 bulk Control 共同基因数：",
    length(common_genes), "\n")

if (length(common_genes) < 1000) {
  warning("共同基因少于 1000，请检查基因名格式。")
}

ref_common <- ref_mat[common_genes, , drop = FALSE]
bulk_common <- bulk_linear_control[common_genes, , drop = FALSE]


## =========================================================
## 11. 选择 signature genes
## =========================================================

rv <- row_var_fast(ref_common)
rv[!is.finite(rv)] <- 0

signature_genes <- names(sort(rv, decreasing = TRUE))
signature_genes <- head(
  signature_genes,
  min(n_signature_genes, length(signature_genes))
)

## 强制加入三基因
target_genes_common <- map_genes_to_available(
  target_genes_input,
  common_genes
)

signature_genes <- unique(c(signature_genes, target_genes_common))

cat("\n用于 NNLS 的 signature genes 数量：",
    length(signature_genes), "\n")

write.csv(
  data.frame(signature_gene = signature_genes),
  file = file.path(outdir, "Baseline0h_signature_genes_used_for_NNLS.csv"),
  row.names = FALSE
)

ref_sig <- ref_common[signature_genes, , drop = FALSE]
bulk_sig <- bulk_common[signature_genes, , drop = FALSE]

scaled <- normalize_rows_by_reference_mean(ref_sig, bulk_sig)

ref_scaled <- scaled$ref
bulk_scaled <- scaled$bulk


## =========================================================
## 12. 对 bulk Control 样本做 NNLS 反卷积
## =========================================================

prop_mat <- matrix(
  NA,
  nrow = ncol(ref_scaled),
  ncol = ncol(bulk_scaled)
)

rownames(prop_mat) <- colnames(ref_scaled)
colnames(prop_mat) <- colnames(bulk_scaled)

fit_rmse <- data.frame(
  sample = colnames(bulk_scaled),
  rmse = NA,
  stringsAsFactors = FALSE
)

for (s in colnames(bulk_scaled)) {
  
  y <- as.numeric(bulk_scaled[, s])
  A <- as.matrix(ref_scaled)
  
  ok <- is.finite(y) & rowSums(is.finite(A)) == ncol(A)
  
  fit <- nnls::nnls(
    A[ok, , drop = FALSE],
    y[ok]
  )
  
  coef <- fit$x
  
  if (sum(coef) > 0) {
    coef <- coef / sum(coef)
  }
  
  prop_mat[, s] <- coef
  
  pred <- A[ok, , drop = FALSE] %*% coef
  
  fit_rmse$rmse[fit_rmse$sample == s] <- sqrt(
    mean((y[ok] - pred)^2, na.rm = TRUE)
  )
}

prop_df <- as.data.frame(t(prop_mat))
prop_df$sample <- rownames(prop_df)
prop_df$group <- bulk_metadata[prop_df$sample, "group"]
prop_df$batch <- bulk_metadata[prop_df$sample, "batch"]

prop_df <- prop_df[
  ,
  c(
    "sample",
    "group",
    "batch",
    setdiff(colnames(prop_df), c("sample", "group", "batch"))
  )
]

write.csv(
  prop_df,
  file = file.path(outdir, "Baseline0h_to_bulkControl_NNLS_celltype_proportions.csv"),
  row.names = FALSE
)

write.csv(
  fit_rmse,
  file = file.path(outdir, "Baseline0h_to_bulkControl_NNLS_fit_RMSE.csv"),
  row.names = FALSE
)

cat("\nNNLS RMSE：\n")
print(fit_rmse)


## =========================================================
## 13. 计算 Phgdh / Psat1 / Psph 的细胞类型贡献
## =========================================================

target_use <- map_genes_to_available(
  target_genes_input,
  rownames(ref_common)
)

contribution_long <- data.frame()

for (gene in target_use) {
  
  ref_gene_expr <- ref_common[gene, , drop = FALSE]
  
  for (s in colnames(prop_mat)) {
    
    prop_s <- prop_mat[, s]
    names(prop_s) <- rownames(prop_mat)
    
    contrib <- as.numeric(ref_gene_expr[1, names(prop_s)]) * prop_s
    names(contrib) <- names(prop_s)
    
    total_contrib <- sum(contrib, na.rm = TRUE)
    
    if (total_contrib > 0) {
      rel_contrib <- contrib / total_contrib
    } else {
      rel_contrib <- rep(NA, length(contrib))
    }
    
    tmp <- data.frame(
      sample = s,
      group = as.character(bulk_metadata[s, "group"]),
      batch = as.character(bulk_metadata[s, "batch"]),
      gene = gene,
      celltype = names(prop_s),
      celltype_proportion = as.numeric(prop_s),
      reference_expr = as.numeric(ref_gene_expr[1, names(prop_s)]),
      contribution_score = as.numeric(contrib),
      relative_contribution = as.numeric(rel_contrib),
      stringsAsFactors = FALSE
    )
    
    contribution_long <- rbind(contribution_long, tmp)
  }
}

write.csv(
  contribution_long,
  file = file.path(outdir, "Baseline0h_to_bulkControl_PHGDH_PSAT1_PSPH_celltype_contribution_long.csv"),
  row.names = FALSE
)


## =========================================================
## 14. 标记肾小管相关细胞类型，并汇总贡献
## =========================================================

tubule_pattern <- paste(tubule_keywords, collapse = "|")

contribution_long$is_tubule_celltype <- ifelse(
  grepl(
    tubule_pattern,
    contribution_long$celltype,
    ignore.case = TRUE
  ),
  "Tubule_related",
  "Non_tubule"
)

tubule_contrib <- data.frame()

for (gene in unique(contribution_long$gene)) {
  
  for (s in unique(contribution_long$sample)) {
    
    df_sub <- contribution_long[
      contribution_long$gene == gene &
        contribution_long$sample == s,
    ]
    
    tub_rel <- sum(
      df_sub$relative_contribution[
        df_sub$is_tubule_celltype == "Tubule_related"
      ],
      na.rm = TRUE
    )
    
    tub_abs <- sum(
      df_sub$contribution_score[
        df_sub$is_tubule_celltype == "Tubule_related"
      ],
      na.rm = TRUE
    )
    
    non_abs <- sum(
      df_sub$contribution_score[
        df_sub$is_tubule_celltype == "Non_tubule"
      ],
      na.rm = TRUE
    )
    
    tubule_contrib <- rbind(
      tubule_contrib,
      data.frame(
        sample = s,
        group = as.character(bulk_metadata[s, "group"]),
        batch = as.character(bulk_metadata[s, "batch"]),
        gene = gene,
        tubule_relative_contribution = tub_rel,
        tubule_abs_contribution = tub_abs,
        non_tubule_abs_contribution = non_abs,
        log2_tubule_vs_non_tubule_contribution = log2(
          (tub_abs + 1e-6) / (non_abs + 1e-6)
        ),
        stringsAsFactors = FALSE
      )
    )
  }
}

write.csv(
  tubule_contrib,
  file = file.path(outdir, "Baseline0h_to_bulkControl_PHGDH_PSAT1_PSPH_tubule_contribution_by_sample.csv"),
  row.names = FALSE
)


## =========================================================
## 15. 计算 baseline reference 中三基因的肾小管富集
## =========================================================

specificity_table <- data.frame()

for (gene in target_use) {
  
  ref_gene <- ref_common[gene, , drop = FALSE]
  
  ct_names <- colnames(ref_gene)
  
  is_tub <- grepl(
    tubule_pattern,
    ct_names,
    ignore.case = TRUE
  )
  
  mean_tub <- mean(as.numeric(ref_gene[1, is_tub]), na.rm = TRUE)
  mean_non <- mean(as.numeric(ref_gene[1, !is_tub]), na.rm = TRUE)
  
  max_expr <- max(as.numeric(ref_gene), na.rm = TRUE)
  
  if (max_expr > 0) {
    tau <- sum(1 - as.numeric(ref_gene) / max_expr) / (length(ref_gene) - 1)
  } else {
    tau <- NA
  }
  
  specificity_table <- rbind(
    specificity_table,
    data.frame(
      gene = gene,
      mean_tubule_reference_expr = mean_tub,
      mean_non_tubule_reference_expr = mean_non,
      log2_tubule_vs_non_tubule_reference_expr = log2(
        (mean_tub + 0.01) / (mean_non + 0.01)
      ),
      tau_celltype_specificity = tau,
      stringsAsFactors = FALSE
    )
  )
}

specificity_table$rank_tubule_reference_expr <- rank(
  -specificity_table$log2_tubule_vs_non_tubule_reference_expr,
  ties.method = "min"
)

specificity_table$rank_tau <- rank(
  -specificity_table$tau_celltype_specificity,
  ties.method = "min"
)

write.csv(
  specificity_table,
  file = file.path(outdir, "Baseline0h_PHGDH_PSAT1_PSPH_reference_tubule_specificity.csv"),
  row.names = FALSE
)


## =========================================================
## 16. 生成三基因优先级汇总表
## =========================================================

priority_summary <- aggregate(
  tubule_relative_contribution ~ gene,
  data = tubule_contrib,
  FUN = mean
)

colnames(priority_summary)[2] <- "mean_tubule_relative_contribution"

tmp_log2 <- aggregate(
  log2_tubule_vs_non_tubule_contribution ~ gene,
  data = tubule_contrib,
  FUN = mean
)

colnames(tmp_log2)[2] <- "mean_log2_tubule_vs_non_tubule_contribution"

priority_summary <- merge(
  priority_summary,
  tmp_log2,
  by = "gene",
  all.x = TRUE
)

priority_summary <- merge(
  priority_summary,
  specificity_table,
  by = "gene",
  all.x = TRUE
)

priority_summary <- priority_summary[
  order(-priority_summary$mean_tubule_relative_contribution),
]

write.csv(
  priority_summary,
  file = file.path(outdir, "Baseline0h_to_bulkControl_PHGDH_PSAT1_PSPH_deconvolution_priority_summary.csv"),
  row.names = FALSE
)

cat("\n三基因 baseline 0h → bulk Control 反卷积优先级汇总：\n")
print(priority_summary)


## =========================================================
## 17. 配对统计：Psat1 vs Phgdh / Psph
## =========================================================

wide_tub <- reshape(
  tubule_contrib[, c("sample", "gene", "tubule_relative_contribution")],
  idvar = "sample",
  timevar = "gene",
  direction = "wide"
)

write.csv(
  wide_tub,
  file = file.path(outdir, "Baseline0h_to_bulkControl_tubule_contribution_wide_for_paired_test.csv"),
  row.names = FALSE
)

stat_pairs <- data.frame()

genes_available <- unique(tubule_contrib$gene)

psat1_name <- map_genes_to_available("PSAT1", genes_available)

if (length(psat1_name) == 1) {
  
  for (g in setdiff(genes_available, psat1_name)) {
    
    col_psat1 <- paste0("tubule_relative_contribution.", psat1_name)
    col_g <- paste0("tubule_relative_contribution.", g)
    
    if (col_psat1 %in% colnames(wide_tub) && col_g %in% colnames(wide_tub)) {
      
      x <- wide_tub[[col_psat1]]
      y <- wide_tub[[col_g]]
      
      ok <- is.finite(x) & is.finite(y)
      
      wt <- wilcox.test(
        x[ok],
        y[ok],
        paired = TRUE,
        exact = FALSE
      )
      
      stat_pairs <- rbind(
        stat_pairs,
        data.frame(
          comparison = paste0(psat1_name, "_vs_", g),
          n_pairs = sum(ok),
          mean_PSAT1 = mean(x[ok], na.rm = TRUE),
          mean_other = mean(y[ok], na.rm = TRUE),
          mean_difference = mean(x[ok] - y[ok], na.rm = TRUE),
          wilcox_p = wt$p.value,
          stringsAsFactors = FALSE
        )
      )
    }
  }
}

stat_pairs$padj <- p.adjust(stat_pairs$wilcox_p, method = "BH")

write.csv(
  stat_pairs,
  file = file.path(outdir, "Baseline0h_to_bulkControl_PSAT1_vs_others_paired_test.csv"),
  row.names = FALSE
)

cat("\nPsat1 vs 其他基因配对统计：\n")
print(stat_pairs)


## =========================================================
## 18. 绘图 1：Control bulk 样本估计细胞组成
## =========================================================

prop_long <- reshape2::melt(
  prop_df,
  id.vars = c("sample", "group", "batch"),
  variable.name = "celltype",
  value.name = "proportion"
)

p_prop <- ggplot(
  prop_long,
  aes(x = sample, y = proportion, fill = celltype)
) +
  geom_bar(stat = "identity", position = "fill") +
  theme_bw(base_size = 12) +
  labs(
    title = "Baseline 0h scRNA reference to bulk Control: estimated cell-type composition",
    x = "",
    y = "Estimated proportion"
  ) +
  theme(
    plot.title = element_text(hjust = 0.5, face = "bold"),
    axis.text.x = element_text(angle = 45, hjust = 1)
  )

ggsave(
  filename = file.path(outdir, "Baseline0h_to_bulkControl_estimated_celltype_proportions.pdf"),
  plot = p_prop,
  width = 9,
  height = 5
)

ggsave(
  filename = file.path(outdir, "Baseline0h_to_bulkControl_estimated_celltype_proportions.png"),
  plot = p_prop,
  width = 9,
  height = 5,
  dpi = 300
)


## =========================================================
## 19. 绘图 2：三基因 baseline reference 表达
## =========================================================

ref_target_df <- data.frame()

for (gene in target_use) {
  
  tmp <- data.frame(
    gene = gene,
    celltype = colnames(ref_common),
    reference_expr = as.numeric(ref_common[gene, ]),
    stringsAsFactors = FALSE
  )
  
  tmp$is_tubule_celltype <- ifelse(
    grepl(
      tubule_pattern,
      tmp$celltype,
      ignore.case = TRUE
    ),
    "Tubule_related",
    "Non_tubule"
  )
  
  ref_target_df <- rbind(ref_target_df, tmp)
}

write.csv(
  ref_target_df,
  file = file.path(outdir, "Baseline0h_PHGDH_PSAT1_PSPH_reference_expression_by_celltype.csv"),
  row.names = FALSE
)

p_ref <- ggplot(
  ref_target_df,
  aes(x = celltype, y = reference_expr, fill = is_tubule_celltype)
) +
  geom_col(width = 0.7) +
  facet_wrap(~ gene, scales = "free_y", ncol = 1) +
  theme_bw(base_size = 12) +
  labs(
    title = "Baseline 0h reference expression of PHGDH-PSAT1-PSPH",
    x = "",
    y = "Average scRNA expression"
  ) +
  theme(
    plot.title = element_text(hjust = 0.5, face = "bold"),
    axis.text.x = element_text(angle = 45, hjust = 1)
  )

ggsave(
  filename = file.path(outdir, "Baseline0h_PHGDH_PSAT1_PSPH_reference_expression_by_celltype.pdf"),
  plot = p_ref,
  width = 9,
  height = 8
)

ggsave(
  filename = file.path(outdir, "Baseline0h_PHGDH_PSAT1_PSPH_reference_expression_by_celltype.png"),
  plot = p_ref,
  width = 9,
  height = 8,
  dpi = 300
)


## =========================================================
## 20. 绘图 3：三基因在 bulk Control 中的肾小管相对贡献
## =========================================================

p_tub <- ggplot(
  tubule_contrib,
  aes(x = gene, y = tubule_relative_contribution, color = gene)
) +
  geom_jitter(width = 0.12, size = 3, alpha = 0.9) +
  stat_summary(
    fun = mean,
    geom = "point",
    size = 5,
    color = "black"
  ) +
  stat_summary(
    fun.data = mean_se,
    geom = "errorbar",
    width = 0.2,
    color = "black"
  ) +
  theme_bw(base_size = 14) +
  labs(
    title = "Tubule-related contribution of PHGDH-PSAT1-PSPH in bulk Control",
    x = "",
    y = "Tubule-related relative contribution"
  ) +
  theme(
    plot.title = element_text(hjust = 0.5, face = "bold"),
    legend.position = "none"
  )

ggsave(
  filename = file.path(outdir, "Baseline0h_to_bulkControl_PHGDH_PSAT1_PSPH_tubule_contribution_dotplot.pdf"),
  plot = p_tub,
  width = 6,
  height = 5
)

ggsave(
  filename = file.path(outdir, "Baseline0h_to_bulkControl_PHGDH_PSAT1_PSPH_tubule_contribution_dotplot.png"),
  plot = p_tub,
  width = 6,
  height = 5,
  dpi = 300
)


## =========================================================
## 21. 绘图 4：三基因平均肾小管贡献排名
## =========================================================

priority_summary$gene <- factor(
  priority_summary$gene,
  levels = rev(priority_summary$gene)
)

p_rank <- ggplot(
  priority_summary,
  aes(
    x = gene,
    y = mean_tubule_relative_contribution,
    fill = gene
  )
) +
  geom_col(width = 0.65) +
  coord_flip() +
  theme_bw(base_size = 14) +
  labs(
    title = "Mean tubule-related contribution in bulk Control",
    x = "",
    y = "Mean tubule-related relative contribution"
  ) +
  theme(
    plot.title = element_text(hjust = 0.5, face = "bold"),
    legend.position = "none"
  )

ggsave(
  filename = file.path(outdir, "Baseline0h_to_bulkControl_PHGDH_PSAT1_PSPH_mean_tubule_contribution_rank.pdf"),
  plot = p_rank,
  width = 6,
  height = 4.5
)

ggsave(
  filename = file.path(outdir, "Baseline0h_to_bulkControl_PHGDH_PSAT1_PSPH_mean_tubule_contribution_rank.png"),
  plot = p_rank,
  width = 6,
  height = 4.5,
  dpi = 300
)


## =========================================================
## 22. 完成
## =========================================================

cat("\n全部完成！输出目录：\n")
cat(outdir, "\n\n")

cat("重点查看文件：\n")
cat("1. Baseline0h_to_bulkControl_PHGDH_PSAT1_PSPH_deconvolution_priority_summary.csv\n")
cat("2. Baseline0h_PHGDH_PSAT1_PSPH_reference_tubule_specificity.csv\n")
cat("3. Baseline0h_to_bulkControl_PHGDH_PSAT1_PSPH_tubule_contribution_by_sample.csv\n")
cat("4. Baseline0h_to_bulkControl_NNLS_fit_RMSE.csv\n")
cat("5. Baseline0h_to_bulkControl_PHGDH_PSAT1_PSPH_mean_tubule_contribution_rank.png\n")
cat("6. Baseline0h_to_bulkControl_PHGDH_PSAT1_PSPH_tubule_contribution_dotplot.png\n")
```

---
  
  运行完后，优先把这 4 个结果发我：

```text
scRNA_0h_bulk_Control_deconvolution_PHGDH_PSAT1_PSPH/
  Baseline0h_to_bulkControl_PHGDH_PSAT1_PSPH_deconvolution_priority_summary.csv

scRNA_0h_bulk_Control_deconvolution_PHGDH_PSAT1_PSPH/
  Baseline0h_PHGDH_PSAT1_PSPH_reference_tubule_specificity.csv

scRNA_0h_bulk_Control_deconvolution_PHGDH_PSAT1_PSPH/
  Baseline0h_to_bulkControl_PHGDH_PSAT1_PSPH_tubule_contribution_by_sample.csv

scRNA_0h_bulk_Control_deconvolution_PHGDH_PSAT1_PSPH/
  Baseline0h_to_bulkControl_NNLS_fit_RMSE.csv
```

这版结果会专门回答：

> 在 baseline 单细胞参考下，bulk Control 中 PHGDH、PSAT1、PSPH 的肾小管相关贡献谁更高。
