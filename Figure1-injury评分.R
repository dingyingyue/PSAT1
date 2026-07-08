############################################################
## 21_bulk_core_serine_score_and_correlation_after_ComBat.R
##
## 功能：
## 1. 计算 PHGDH-PSAT1-PSPH core serine biosynthesis score
## 2. 绘制 PHGDH / PSAT1 / PSPH 三基因 0-48h 变化图
## 3. 计算 PSAT1 与 VEGF / cell cycle / repair / injury 等通路 score 的相关性
##
## 输入：
## sva_ComBat_seq_output_remove_LPS24h_1/
##   ComBat_seq_workspace_remove_LPS24h_1.RData
##
## 该 RData 应包含：
## logCPM_after_rm
## metadata_rm
############################################################

rm(list = ls())
options(stringsAsFactors = FALSE)

user_lib <- file.path(Sys.getenv("USERPROFILE"), "Documents", "R", "win-library", "4.4")
.libPaths(c(user_lib, .libPaths()))

library(ggplot2)
library(limma)

## =========================================================
## 1. 输入输出路径
## =========================================================

input_dir <- "sva_ComBat_seq_output_remove_LPS24h_1"
workspace_file <- file.path(input_dir, "ComBat_seq_workspace_remove_LPS24h_1.RData")

if (!file.exists(workspace_file)) {
  stop("找不到 workspace 文件：", workspace_file)
}

outdir <- file.path(input_dir, "bulk_core_serine_score_correlation")

if (!dir.exists(outdir)) {
  dir.create(outdir, recursive = TRUE)
}

load(workspace_file)

if (!exists("logCPM_after_rm")) {
  stop("workspace 中没有 logCPM_after_rm")
}

if (!exists("metadata_rm")) {
  stop("workspace 中没有 metadata_rm")
}

expr_gene_id <- logCPM_after_rm
metadata <- metadata_rm

metadata <- metadata[colnames(expr_gene_id), , drop = FALSE]

metadata$group <- factor(
  metadata$group,
  levels = c("Control", "LPS3h", "LPS6h", "LPS12h", "LPS24h", "LPS48h")
)

cat("\n样本分组：\n")
print(table(metadata$group))


## =========================================================
## 2. 读取注释并转换 gene_id -> gene_name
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
    stop("找不到 gene_annotation_all_genes.txt，也找不到原始 count 文件。")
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

anno_expr <- anno[match(rownames(expr_gene_id), anno$gene_id), ]

valid <- !is.na(anno_expr$gene_name) & anno_expr$gene_name != ""

expr_gene_id_valid <- expr_gene_id[valid, , drop = FALSE]
anno_expr_valid <- anno_expr[valid, , drop = FALSE]

expr_df <- data.frame(
  gene_id = rownames(expr_gene_id_valid),
  gene_name = anno_expr_valid$gene_name,
  mean_expr = rowMeans(expr_gene_id_valid, na.rm = TRUE),
  expr_gene_id_valid,
  check.names = FALSE
)

## 多个 gene_id 对应同一个 gene_name 时，保留平均表达最高者
expr_df <- expr_df[order(expr_df$gene_name, -expr_df$mean_expr), ]
expr_df <- expr_df[!duplicated(expr_df$gene_name), ]

expr <- as.matrix(expr_df[, colnames(expr_gene_id_valid), drop = FALSE])
rownames(expr) <- expr_df$gene_name

cat("\n转换为 gene_name 后表达矩阵：", nrow(expr), "genes ×", ncol(expr), "samples\n")

write.csv(
  data.frame(gene_name = rownames(expr), expr, check.names = FALSE),
  file = file.path(outdir, "expression_log2CPM_gene_name_after_ComBat.csv"),
  row.names = FALSE
)


## =========================================================
## 3. 工具函数
## =========================================================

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

zscore_by_gene <- function(mat) {
  
  z <- t(scale(t(mat)))
  z[is.na(z)] <- 0
  
  return(z)
}

calculate_module_score <- function(expr, genes, score_name) {
  
  genes_use <- map_genes_to_available(genes, rownames(expr))
  
  if (length(genes_use) == 0) {
    warning("没有匹配到任何基因：", score_name)
    return(NULL)
  }
  
  sub_expr <- expr[genes_use, , drop = FALSE]
  z <- zscore_by_gene(sub_expr)
  
  score <- colMeans(z, na.rm = TRUE)
  
  score_df <- data.frame(
    sample = colnames(expr),
    score_name = score_name,
    score = as.numeric(score),
    used_genes = paste(genes_use, collapse = ";"),
    stringsAsFactors = FALSE
  )
  
  return(score_df)
}

summarize_by_group <- function(df, value_col = "score") {
  
  groups <- levels(metadata$group)
  
  out <- data.frame(
    group = groups,
    n = NA,
    mean = NA,
    sd = NA,
    se = NA,
    stringsAsFactors = FALSE
  )
  
  for (i in seq_along(groups)) {
    
    g <- groups[i]
    x <- df[df$group == g, value_col]
    
    out$n[i] <- length(x)
    out$mean[i] <- mean(x, na.rm = TRUE)
    out$sd[i] <- sd(x, na.rm = TRUE)
    out$se[i] <- sd(x, na.rm = TRUE) / sqrt(length(x))
  }
  
  return(out)
}

pairwise_ttest_vs_control <- function(df, value_col = "score") {
  
  groups <- levels(metadata$group)
  groups <- groups[groups != "Control"]
  
  out <- data.frame(
    comparison = character(),
    estimate = numeric(),
    p_value = numeric(),
    stringsAsFactors = FALSE
  )
  
  control_x <- df[df$group == "Control", value_col]
  
  for (g in groups) {
    
    case_x <- df[df$group == g, value_col]
    
    tt <- tryCatch(
      {
        t.test(case_x, control_x)
      },
      error = function(e) {
        NULL
      }
    )
    
    if (is.null(tt)) {
      
      out <- rbind(
        out,
        data.frame(
          comparison = paste0(g, "_vs_Control"),
          estimate = mean(case_x, na.rm = TRUE) - mean(control_x, na.rm = TRUE),
          p_value = NA
        )
      )
      
    } else {
      
      out <- rbind(
        out,
        data.frame(
          comparison = paste0(g, "_vs_Control"),
          estimate = mean(case_x, na.rm = TRUE) - mean(control_x, na.rm = TRUE),
          p_value = tt$p.value
        )
      )
    }
  }
  
  out$padj <- p.adjust(out$p_value, method = "BH")
  
  return(out)
}

safe_name <- function(x) {
  gsub("[^A-Za-z0-9_]+", "_", x)
}


## =========================================================
## 4. 定义 gene sets
## =========================================================

gene_sets <- list(
  
  Core_Serine_Biosynthesis = c(
    "PHGDH", "PSAT1", "PSPH"
  ),
  
  Extended_Serine_OneCarbon = c(
    "PHGDH", "PSAT1", "PSPH",
    "SHMT1", "SHMT2",
    "MTHFD1", "MTHFD2", "MTHFD1L",
    "MTHFR", "TYMS", "DHFR",
    "GLDC", "AMT", "GCSH", "DLD",
    "CBS", "CTH", "SDS",
    "GATM", "SARDH", "DAO", "GCAT", "GLYCTK"
  ),
  
  VEGF_Signaling = c(
    "VEGFA", "VEGFB", "VEGFC", "VEGFD",
    "KDR", "FLT1", "FLT4",
    "NRP1", "NRP2",
    "PLCG1", "PLCG2",
    "PIK3CA", "PIK3CB", "PIK3CD", "PIK3R1",
    "AKT1", "AKT2", "AKT3",
    "MAPK1", "MAPK3",
    "RAF1", "KRAS", "HRAS",
    "NOS3", "PTK2", "SRC"
  ),
  
  AKT_ERK_Signaling = c(
    "PIK3CA", "PIK3CB", "PIK3CD", "PIK3R1",
    "AKT1", "AKT2", "AKT3",
    "RAF1", "MAP2K1", "MAP2K2",
    "MAPK1", "MAPK3",
    "RPS6KB1", "MTOR", "GSK3B"
  ),
  
  Cell_Cycle_Proliferation = c(
    "MKI67", "TOP2A", "PCNA",
    "MCM2", "MCM3", "MCM4", "MCM5", "MCM6", "MCM7",
    "CDK1", "CDK2", "CCNA2", "CCNB1", "CCNB2",
    "CDC20", "CDC25A", "CDC25B", "CDC25C",
    "AURKA", "AURKB", "BIRC5", "STMN1"
  ),
  
  DNA_Replication = c(
    "PCNA", "MCM2", "MCM3", "MCM4", "MCM5", "MCM6", "MCM7",
    "RFC2", "RFC3", "RFC4", "RFC5",
    "RRM1", "RRM2",
    "TYMS", "TK1", "UNG", "FEN1", "POLD1", "POLE"
  ),
  
  Tubular_Injury = c(
    "HAVCR1", "LCN2", "SPP1", "VCAM1", "TIMP1",
    "IL18", "KRT8", "KRT18", "VIM", "FN1"
  ),
  
  Tubular_Repair = c(
    "SOX9", "PAX2", "VIM", "FN1",
    "KRT8", "KRT18",
    "PROM1", "ALDH1A1",
    "MKI67", "PCNA", "TOP2A"
  )
)

gene_set_used_table <- data.frame()

for (nm in names(gene_sets)) {
  
  genes_use <- map_genes_to_available(gene_sets[[nm]], rownames(expr))
  
  gene_set_used_table <- rbind(
    gene_set_used_table,
    data.frame(
      score_name = nm,
      input_gene = gene_sets[[nm]],
      matched = toupper(gene_sets[[nm]]) %in% toupper(genes_use),
      stringsAsFactors = FALSE
    )
  )
}

write.csv(
  gene_set_used_table,
  file = file.path(outdir, "gene_sets_matching_status.csv"),
  row.names = FALSE
)


## =========================================================
## 5. 计算所有 score
## =========================================================

score_all <- data.frame()

for (nm in names(gene_sets)) {
  
  tmp <- calculate_module_score(
    expr = expr,
    genes = gene_sets[[nm]],
    score_name = nm
  )
  
  if (!is.null(tmp)) {
    score_all <- rbind(score_all, tmp)
  }
}

score_all$group <- metadata[score_all$sample, "group"]
score_all$batch <- metadata[score_all$sample, "batch"]

score_all$group <- factor(
  score_all$group,
  levels = levels(metadata$group)
)

write.csv(
  score_all,
  file = file.path(outdir, "bulk_module_scores_sample_level.csv"),
  row.names = FALSE
)

score_summary_all <- data.frame()
score_stats_all <- data.frame()

for (nm in unique(score_all$score_name)) {
  
  df_nm <- score_all[score_all$score_name == nm, ]
  
  summary_nm <- summarize_by_group(df_nm, value_col = "score")
  summary_nm$score_name <- nm
  
  stats_nm <- pairwise_ttest_vs_control(df_nm, value_col = "score")
  stats_nm$score_name <- nm
  
  score_summary_all <- rbind(score_summary_all, summary_nm)
  score_stats_all <- rbind(score_stats_all, stats_nm)
}

score_summary_all <- score_summary_all[, c("score_name", "group", "n", "mean", "sd", "se")]
score_stats_all <- score_stats_all[, c("score_name", "comparison", "estimate", "p_value", "padj")]

write.csv(
  score_summary_all,
  file = file.path(outdir, "bulk_module_scores_group_summary.csv"),
  row.names = FALSE
)

write.csv(
  score_stats_all,
  file = file.path(outdir, "bulk_module_scores_vs_Control_stats.csv"),
  row.names = FALSE
)


## =========================================================
## 6. 绘制 core serine score 变化图
## =========================================================

plot_score_trend <- function(score_name_use) {
  
  df <- score_all[score_all$score_name == score_name_use, ]
  
  p <- ggplot(
    df,
    aes(x = group, y = score, color = group)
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
      title = paste0(score_name_use, " during SA-AKI"),
      x = "",
      y = "Module score"
    ) +
    theme(
      axis.text.x = element_text(angle = 45, hjust = 1),
      legend.position = "none"
    )
  
  ggsave(
    filename = file.path(outdir, paste0("ScoreTrend_", safe_name(score_name_use), ".pdf")),
    plot = p,
    width = 6,
    height = 5
  )
  
  ggsave(
    filename = file.path(outdir, paste0("ScoreTrend_", safe_name(score_name_use), ".png")),
    plot = p,
    width = 6,
    height = 5,
    dpi = 300
  )
  
  return(p)
}

for (nm in unique(score_all$score_name)) {
  plot_score_trend(nm)
}


## =========================================================
## 7. PHGDH / PSAT1 / PSPH 三基因表达变化
## =========================================================

three_genes_input <- c("PHGDH", "PSAT1", "PSPH")
three_genes <- map_genes_to_available(three_genes_input, rownames(expr))

cat("\nPHGDH-PSAT1-PSPH 匹配结果：\n")
print(three_genes)

if (length(three_genes) < 2) {
  warning("PHGDH / PSAT1 / PSPH 匹配到的基因少于 2 个，请检查 gene_name。")
}

three_gene_df <- data.frame()

for (g in three_genes) {
  
  tmp <- data.frame(
    gene = g,
    sample = colnames(expr),
    expression = as.numeric(expr[g, ]),
    group = metadata$group,
    batch = metadata$batch,
    stringsAsFactors = FALSE
  )
  
  three_gene_df <- rbind(three_gene_df, tmp)
}

three_gene_df$group <- factor(
  three_gene_df$group,
  levels = levels(metadata$group)
)

write.csv(
  three_gene_df,
  file = file.path(outdir, "PHGDH_PSAT1_PSPH_sample_expression.csv"),
  row.names = FALSE
)

three_gene_summary <- data.frame()
three_gene_stats <- data.frame()

for (g in three_genes) {
  
  df_g <- three_gene_df[three_gene_df$gene == g, ]
  
  summary_g <- summarize_by_group(df_g, value_col = "expression")
  summary_g$gene <- g
  
  stats_g <- pairwise_ttest_vs_control(df_g, value_col = "expression")
  stats_g$gene <- g
  
  three_gene_summary <- rbind(three_gene_summary, summary_g)
  three_gene_stats <- rbind(three_gene_stats, stats_g)
}

three_gene_summary <- three_gene_summary[, c("gene", "group", "n", "mean", "sd", "se")]
three_gene_stats <- three_gene_stats[, c("gene", "comparison", "estimate", "p_value", "padj")]

write.csv(
  three_gene_summary,
  file = file.path(outdir, "PHGDH_PSAT1_PSPH_group_summary.csv"),
  row.names = FALSE
)

write.csv(
  three_gene_stats,
  file = file.path(outdir, "PHGDH_PSAT1_PSPH_vs_Control_stats.csv"),
  row.names = FALSE
)

p_three_facet <- ggplot(
  three_gene_df,
  aes(x = group, y = expression, color = group)
) +
  geom_jitter(width = 0.12, size = 2.6, alpha = 0.9) +
  stat_summary(
    fun = mean,
    geom = "point",
    size = 4.2,
    color = "black"
  ) +
  stat_summary(
    fun.data = mean_se,
    geom = "errorbar",
    width = 0.2,
    color = "black"
  ) +
  facet_wrap(~ gene, scales = "free_y", nrow = 1) +
  theme_bw(base_size = 14) +
  labs(
    title = "PHGDH-PSAT1-PSPH axis after ComBat-seq",
    x = "",
    y = "log2CPM"
  ) +
  theme(
    plot.title = element_text(hjust = 0.5, face = "bold"),
    axis.text.x = element_text(angle = 45, hjust = 1),
    legend.position = "none"
  )

ggsave(
  filename = file.path(outdir, "PHGDH_PSAT1_PSPH_facet_expression.pdf"),
  plot = p_three_facet,
  width = 10,
  height = 5
)

ggsave(
  filename = file.path(outdir, "PHGDH_PSAT1_PSPH_facet_expression.png"),
  plot = p_three_facet,
  width = 10,
  height = 5,
  dpi = 300
)

## 三基因均值折线图
p_three_line <- ggplot(
  three_gene_summary,
  aes(x = group, y = mean, group = gene, color = gene)
) +
  geom_line(linewidth = 0.9) +
  geom_point(size = 3) +
  geom_errorbar(
    aes(ymin = mean - se, ymax = mean + se),
    width = 0.15,
    linewidth = 0.5
  ) +
  theme_bw(base_size = 14) +
  labs(
    title = "Temporal dynamics of PHGDH-PSAT1-PSPH axis",
    x = "",
    y = "Mean log2CPM"
  ) +
  theme(
    plot.title = element_text(hjust = 0.5, face = "bold"),
    axis.text.x = element_text(angle = 45, hjust = 1)
  )

ggsave(
  filename = file.path(outdir, "PHGDH_PSAT1_PSPH_mean_line.pdf"),
  plot = p_three_line,
  width = 7,
  height = 5
)

ggsave(
  filename = file.path(outdir, "PHGDH_PSAT1_PSPH_mean_line.png"),
  plot = p_three_line,
  width = 7,
  height = 5,
  dpi = 300
)

## 三基因 delta heatmap
control_means_gene <- three_gene_summary$mean[three_gene_summary$group == "Control"]
names(control_means_gene) <- three_gene_summary$gene[three_gene_summary$group == "Control"]

three_gene_summary$delta_vs_Control <- NA

for (i in seq_len(nrow(three_gene_summary))) {
  
  g <- three_gene_summary$gene[i]
  three_gene_summary$delta_vs_Control[i] <- three_gene_summary$mean[i] - control_means_gene[g]
}

three_gene_summary$time_label <- as.character(three_gene_summary$group)
three_gene_summary$time_label[three_gene_summary$time_label == "Control"] <- "0h"

three_gene_summary$time_label <- factor(
  three_gene_summary$time_label,
  levels = c("0h", "LPS3h", "LPS6h", "LPS12h", "LPS24h", "LPS48h"),
  labels = c("0h", "3h", "6h", "12h", "24h", "48h")
)

three_gene_summary$gene <- factor(
  three_gene_summary$gene,
  levels = rev(three_genes)
)

p_three_heat <- ggplot(
  three_gene_summary,
  aes(x = time_label, y = gene, fill = delta_vs_Control)
) +
  geom_tile(color = "white", linewidth = 0.5) +
  scale_fill_gradient2(
    low = "#4575B4",
    mid = "white",
    high = "#D73027",
    midpoint = 0,
    name = expression(Delta~log[2]~"CPM")
  ) +
  theme_bw(base_size = 13) +
  labs(
    title = "PHGDH-PSAT1-PSPH axis dynamics",
    x = "",
    y = ""
  ) +
  theme(
    plot.title = element_text(hjust = 0.5, face = "bold"),
    axis.text.y = element_text(face = "italic"),
    panel.grid = element_blank()
  )

ggsave(
  filename = file.path(outdir, "PHGDH_PSAT1_PSPH_delta_heatmap.pdf"),
  plot = p_three_heat,
  width = 6,
  height = 3.2
)

ggsave(
  filename = file.path(outdir, "PHGDH_PSAT1_PSPH_delta_heatmap.png"),
  plot = p_three_heat,
  width = 6,
  height = 3.2,
  dpi = 300
)


## =========================================================
## 8. 相关性分析：PSAT1 vs pathway scores
## =========================================================

psat1_gene <- map_genes_to_available("PSAT1", rownames(expr))

if (length(psat1_gene) == 0) {
  stop("表达矩阵中没有匹配到 PSAT1 / Psat1")
}

psat1_gene <- psat1_gene[1]

score_wide <- data.frame(
  sample = colnames(expr),
  group = metadata$group,
  batch = metadata$batch,
  PSAT1_expression = as.numeric(expr[psat1_gene, ]),
  stringsAsFactors = FALSE
)

for (nm in unique(score_all$score_name)) {
  
  tmp <- score_all[score_all$score_name == nm, c("sample", "score")]
  
  score_wide[[nm]] <- tmp$score[match(score_wide$sample, tmp$sample)]
}

write.csv(
  score_wide,
  file = file.path(outdir, "score_wide_for_correlation.csv"),
  row.names = FALSE
)

cor_pairs <- data.frame(
  x = character(),
  y = character(),
  stringsAsFactors = FALSE
)

## PSAT1 vs each score
for (nm in unique(score_all$score_name)) {
  cor_pairs <- rbind(
    cor_pairs,
    data.frame(x = "PSAT1_expression", y = nm)
  )
}

## Core serine score vs repair/proliferation/VEGF etc.
core_name <- "Core_Serine_Biosynthesis"

for (nm in c(
  "VEGF_Signaling",
  "AKT_ERK_Signaling",
  "Cell_Cycle_Proliferation",
  "DNA_Replication",
  "Tubular_Repair",
  "Tubular_Injury"
)) {
  
  if (core_name %in% colnames(score_wide) && nm %in% colnames(score_wide)) {
    cor_pairs <- rbind(
      cor_pairs,
      data.frame(x = core_name, y = nm)
    )
  }
}

cor_results <- data.frame()

for (i in seq_len(nrow(cor_pairs))) {
  
  x_name <- cor_pairs$x[i]
  y_name <- cor_pairs$y[i]
  
  x <- score_wide[[x_name]]
  y <- score_wide[[y_name]]
  
  ok <- is.finite(x) & is.finite(y)
  
  if (sum(ok) < 4) {
    next
  }
  
  sp <- cor.test(x[ok], y[ok], method = "spearman", exact = FALSE)
  pr <- cor.test(x[ok], y[ok], method = "pearson")
  
  cor_results <- rbind(
    cor_results,
    data.frame(
      x = x_name,
      y = y_name,
      n = sum(ok),
      spearman_rho = as.numeric(sp$estimate),
      spearman_p = sp$p.value,
      pearson_r = as.numeric(pr$estimate),
      pearson_p = pr$p.value,
      stringsAsFactors = FALSE
    )
  )
}

cor_results$spearman_padj <- p.adjust(cor_results$spearman_p, method = "BH")
cor_results$pearson_padj <- p.adjust(cor_results$pearson_p, method = "BH")

write.csv(
  cor_results,
  file = file.path(outdir, "PSAT1_coreSerine_pathway_score_correlations.csv"),
  row.names = FALSE
)

cat("\n相关性结果：\n")
print(cor_results)


## =========================================================
## 9. 相关性散点图
## =========================================================

plot_correlation_pair <- function(x_name, y_name) {
  
  if (!x_name %in% colnames(score_wide) || !y_name %in% colnames(score_wide)) {
    return(NULL)
  }
  
  df <- score_wide[, c("sample", "group", "batch", x_name, y_name)]
  colnames(df)[4:5] <- c("x", "y")
  
  ok <- is.finite(df$x) & is.finite(df$y)
  df <- df[ok, ]
  
  if (nrow(df) < 4) {
    return(NULL)
  }
  
  sp <- cor.test(df$x, df$y, method = "spearman", exact = FALSE)
  
  label_text <- paste0(
    "Spearman rho = ",
    round(as.numeric(sp$estimate), 3),
    "\nP = ",
    signif(sp$p.value, 3)
  )
  
  p <- ggplot(
    df,
    aes(x = x, y = y, color = group, shape = batch)
  ) +
    geom_point(size = 3.2, alpha = 0.9) +
    geom_smooth(
      method = "lm",
      se = TRUE,
      color = "black",
      linewidth = 0.6
    ) +
    annotate(
      "text",
      x = min(df$x, na.rm = TRUE),
      y = max(df$y, na.rm = TRUE),
      label = label_text,
      hjust = 0,
      vjust = 1,
      size = 4
    ) +
    theme_bw(base_size = 14) +
    labs(
      title = paste0(y_name, " vs ", x_name),
      x = x_name,
      y = y_name
    ) +
    theme(
      plot.title = element_text(hjust = 0.5, face = "bold")
    )
  
  file_tag <- paste0(safe_name(y_name), "_vs_", safe_name(x_name))
  
  ggsave(
    filename = file.path(outdir, paste0("Correlation_", file_tag, ".pdf")),
    plot = p,
    width = 6,
    height = 5
  )
  
  ggsave(
    filename = file.path(outdir, paste0("Correlation_", file_tag, ".png")),
    plot = p,
    width = 6,
    height = 5,
    dpi = 300
  )
  
  return(p)
}

for (i in seq_len(nrow(cor_pairs))) {
  plot_correlation_pair(cor_pairs$x[i], cor_pairs$y[i])
}


## =========================================================
## 10. 完成
## =========================================================

cat("\n全部完成！输出目录：\n")
cat(outdir, "\n\n")

cat("主要输出文件：\n")
cat("1. bulk_module_scores_sample_level.csv\n")
cat("2. bulk_module_scores_group_summary.csv\n")
cat("3. ScoreTrend_Core_Serine_Biosynthesis.pdf/png\n")
cat("4. PHGDH_PSAT1_PSPH_facet_expression.pdf/png\n")
cat("5. PHGDH_PSAT1_PSPH_mean_line.pdf/png\n")
cat("6. PHGDH_PSAT1_PSPH_delta_heatmap.pdf/png\n")
cat("7. PSAT1_coreSerine_pathway_score_correlations.csv\n")
cat("8. Correlation_*.pdf/png\n")
```

---
  
  # 脚本 2：单细胞 PSAT1-high vs PSAT1-low tubular epithelial cells 分析
  
  这个脚本需要你的 **Seurat 对象 `.rds`**。
你只需要改最前面的参数区：

```r
seurat_rds <- "你的Seurat对象.rds"
celltype_col <- "你的细胞类型列名"
tubule_labels <- c("Tubular", "PT", "S1", ...)
```

保存为：

```text
22_scRNA_PSAT1_high_low_tubule_analysis.R
```

```r
############################################################
## 22_scRNA_PSAT1_high_low_tubule_analysis.R
##
## 功能：
## 1. 从 Seurat 对象中提取 tubular epithelial cells
## 2. 根据 PSAT1 表达分为 PSAT1-high 和 PSAT1-low
## 3. 做 FindMarkers
## 4. 做自定义通路 fgsea
## 5. 画 PSAT1-high / low 的 UMAP、VlnPlot、module score 图
##
## 使用前需要修改：
## seurat_rds
## celltype_col
## tubule_labels
############################################################

rm(list = ls())
options(stringsAsFactors = FALSE)

user_lib <- file.path(Sys.getenv("USERPROFILE"), "Documents", "R", "win-library", "4.4")
.libPaths(c(user_lib, .libPaths()))

library(Seurat)
library(ggplot2)
library(fgsea)

## =========================================================
## 0. 用户需要修改的参数
## =========================================================

## 改成你的 Seurat 对象路径
seurat_rds <- "your_seurat_object.rds"

## 输出目录
outdir <- "scRNA_PSAT1_high_low_tubule_analysis"

## 你的细胞类型 metadata 列名
## 常见可能是：celltype / cell_type / CellType / annotation / major_celltype
celltype_col <- "celltype"

## 你的 tubule 细胞标签
## 根据你的 Seurat 对象实际 celltype 名称修改
tubule_labels <- c(
  "Tubular",
  "Tubular epithelial cell",
  "Proximal tubule",
  "PT",
  "S1",
  "S2",
  "S3",
  "TAL",
  "DCT",
  "CD"
)

## 如果你的 Seurat 对象已经是 tubule 子集，改成 TRUE
use_all_cells_as_tubule <- FALSE

## 时间 / 分组列名，不确定可以先保留 NULL
time_col <- NULL

## UMAP reduction 名称
reduction_use <- "umap"

## PSAT1 分组方法：
## "top_bottom_quartile"：最高 25% vs 最低 25%，推荐用于差异分析
## "median_positive"：按阳性细胞中位数分组
psat1_group_method <- "top_bottom_quartile"

## 目标基因
psat1_gene_input <- "Psat1"


## =========================================================
## 1. 创建输出目录，读取对象
## =========================================================

if (!dir.exists(outdir)) {
  dir.create(outdir, recursive = TRUE)
}

if (!file.exists(seurat_rds)) {
  stop("找不到 Seurat 对象：", seurat_rds, "\n请修改 seurat_rds 路径。")
}

obj <- readRDS(seurat_rds)

cat("\nSeurat 对象信息：\n")
print(obj)

meta <- obj@meta.data

write.csv(
  data.frame(metadata_columns = colnames(meta)),
  file = file.path(outdir, "metadata_columns.csv"),
  row.names = FALSE
)

cat("\nmetadata 列名已输出到 metadata_columns.csv\n")


## =========================================================
## 2. 提取 tubular epithelial cells
## =========================================================

if (use_all_cells_as_tubule) {
  
  tub <- obj
  
} else {
  
  if (!celltype_col %in% colnames(meta)) {
    stop(
      "metadata 中找不到 celltype_col: ",
      celltype_col,
      "\n请打开 metadata_columns.csv，确认细胞类型列名。"
    )
  }
  
  celltype_vec <- as.character(meta[[celltype_col]])
  
  exact_hit <- celltype_vec %in% tubule_labels
  
  pattern <- paste(tubule_labels, collapse = "|")
  grep_hit <- grepl(pattern, celltype_vec, ignore.case = TRUE)
  
  tubule_cells <- rownames(meta)[exact_hit | grep_hit]
  
  if (length(tubule_cells) < 50) {
    stop(
      "识别到的 tubular cells 少于 50 个。\n",
      "请检查 celltype_col 和 tubule_labels 是否和你的对象一致。"
    )
  }
  
  tub <- subset(obj, cells = tubule_cells)
}

cat("\nTubule subset:\n")
print(tub)

write.csv(
  tub@meta.data,
  file = file.path(outdir, "tubule_metadata.csv")
)


## =========================================================
## 3. 匹配 PSAT1 基因
## =========================================================

available_genes <- rownames(tub)

map_gene <- function(gene, available_genes) {
  
  hit <- available_genes[toupper(available_genes) == toupper(gene)]
  
  if (length(hit) == 0) {
    return(NA)
  } else {
    return(hit[1])
  }
}

psat1_gene <- map_gene(psat1_gene_input, available_genes)

if (is.na(psat1_gene)) {
  stop("没有在 Seurat 对象中匹配到 Psat1 / PSAT1")
}

cat("\n匹配到的 PSAT1 gene：", psat1_gene, "\n")


## =========================================================
## 4. 获取 PSAT1 表达，并划分 high / low
## =========================================================

psat1_expr <- FetchData(
  tub,
  vars = psat1_gene
)

psat1_expr_vec <- psat1_expr[, 1]
names(psat1_expr_vec) <- rownames(psat1_expr)

tub$PSAT1_expr <- psat1_expr_vec

if (psat1_group_method == "top_bottom_quartile") {
  
  q25 <- quantile(psat1_expr_vec, 0.25, na.rm = TRUE)
  q75 <- quantile(psat1_expr_vec, 0.75, na.rm = TRUE)
  
  group_vec <- rep("Middle", length(psat1_expr_vec))
  group_vec[psat1_expr_vec <= q25] <- "PSAT1_low"
  group_vec[psat1_expr_vec >= q75] <- "PSAT1_high"
  
} else if (psat1_group_method == "median_positive") {
  
  positive_values <- psat1_expr_vec[psat1_expr_vec > 0]
  
  if (length(positive_values) >= 20) {
    cutoff <- median(positive_values, na.rm = TRUE)
  } else {
    cutoff <- median(psat1_expr_vec, na.rm = TRUE)
  }
  
  group_vec <- rep("PSAT1_low", length(psat1_expr_vec))
  group_vec[psat1_expr_vec > cutoff] <- "PSAT1_high"
  
} else {
  
  stop("psat1_group_method 设置错误")
}

names(group_vec) <- names(psat1_expr_vec)

tub$PSAT1_group <- group_vec

cat("\nPSAT1 分组数量：\n")
print(table(tub$PSAT1_group))

write.csv(
  tub@meta.data,
  file = file.path(outdir, "tubule_metadata_with_PSAT1_group.csv")
)


## =========================================================
## 5. 定义 gene sets 并添加 module score
## =========================================================

gene_sets <- list(
  
  Core_Serine_Biosynthesis = c(
    "PHGDH", "PSAT1", "PSPH"
  ),
  
  Extended_Serine_OneCarbon = c(
    "PHGDH", "PSAT1", "PSPH",
    "SHMT1", "SHMT2",
    "MTHFD1", "MTHFD2", "MTHFD1L",
    "MTHFR", "TYMS", "DHFR",
    "GLDC", "AMT", "GCSH", "DLD",
    "CBS", "CTH", "SDS",
    "GATM", "SARDH", "DAO", "GCAT", "GLYCTK"
  ),
  
  VEGF_Signaling = c(
    "VEGFA", "VEGFB", "VEGFC", "VEGFD",
    "KDR", "FLT1", "FLT4",
    "NRP1", "NRP2",
    "PLCG1", "PLCG2",
    "PIK3CA", "PIK3CB", "PIK3CD", "PIK3R1",
    "AKT1", "AKT2", "AKT3",
    "MAPK1", "MAPK3",
    "RAF1", "KRAS", "HRAS",
    "NOS3", "PTK2", "SRC"
  ),
  
  Cell_Cycle_Proliferation = c(
    "MKI67", "TOP2A", "PCNA",
    "MCM2", "MCM3", "MCM4", "MCM5", "MCM6", "MCM7",
    "CDK1", "CDK2", "CCNA2", "CCNB1", "CCNB2",
    "CDC20", "CDC25A", "CDC25B", "CDC25C",
    "AURKA", "AURKB", "BIRC5", "STMN1"
  ),
  
  Tubular_Injury = c(
    "HAVCR1", "LCN2", "SPP1", "VCAM1", "TIMP1",
    "IL18", "KRT8", "KRT18", "VIM", "FN1"
  ),
  
  Tubular_Repair = c(
    "SOX9", "PAX2", "VIM", "FN1",
    "KRT8", "KRT18",
    "PROM1", "ALDH1A1",
    "MKI67", "PCNA", "TOP2A"
  )
)

map_genes_to_available <- function(genes, available_genes) {
  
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

gene_sets_mapped <- list()
gene_set_map_table <- data.frame()

for (nm in names(gene_sets)) {
  
  genes_use <- map_genes_to_available(gene_sets[[nm]], rownames(tub))
  
  gene_sets_mapped[[nm]] <- genes_use
  
  gene_set_map_table <- rbind(
    gene_set_map_table,
    data.frame(
      gene_set = nm,
      matched_gene = genes_use,
      stringsAsFactors = FALSE
    )
  )
}

write.csv(
  gene_set_map_table,
  file = file.path(outdir, "gene_sets_mapped_in_Seurat.csv"),
  row.names = FALSE
)

for (nm in names(gene_sets_mapped)) {
  
  genes_use <- gene_sets_mapped[[nm]]
  
  if (length(genes_use) >= 2) {
    
    tub <- AddModuleScore(
      object = tub,
      features = list(genes_use),
      name = paste0(nm, "_Score")
    )
  }
}

score_cols <- grep("_Score1$", colnames(tub@meta.data), value = TRUE)

cat("\n已生成 module score：\n")
print(score_cols)


## =========================================================
## 6. 绘制基础图
## =========================================================

pdf(file.path(outdir, "PSAT1_VlnPlot_high_low.pdf"), width = 5, height = 5)
print(
  VlnPlot(
    tub,
    features = psat1_gene,
    group.by = "PSAT1_group",
    pt.size = 0.05
  ) +
    ggtitle("PSAT1 expression in PSAT1-high vs low tubular cells")
)
dev.off()

if (reduction_use %in% names(tub@reductions)) {
  
  pdf(file.path(outdir, "PSAT1_FeaturePlot_tubule.pdf"), width = 6, height = 5)
  print(
    FeaturePlot(
      tub,
      features = psat1_gene,
      reduction = reduction_use
    ) +
      ggtitle("PSAT1 expression in tubular cells")
  )
  dev.off()
  
  pdf(file.path(outdir, "PSAT1_group_UMAP.pdf"), width = 6, height = 5)
  print(
    DimPlot(
      tub,
      reduction = reduction_use,
      group.by = "PSAT1_group"
    ) +
      ggtitle("PSAT1-high and PSAT1-low tubular cells")
  )
  dev.off()
}

if (length(score_cols) > 0) {
  
  pdf(file.path(outdir, "Module_scores_by_PSAT1_group.pdf"), width = 10, height = 6)
  print(
    VlnPlot(
      tub,
      features = score_cols,
      group.by = "PSAT1_group",
      pt.size = 0,
      ncol = 3
    )
  )
  dev.off()
}

marker_genes_plot <- unique(c(
  psat1_gene,
  map_genes_to_available(
    c(
      "PHGDH", "PSPH",
      "VEGFA", "KDR", "PLCG1", "AKT1", "MAPK1", "MAPK3",
      "MKI67", "TOP2A", "PCNA", "CCNB1", "CDK1",
      "HAVCR1", "LCN2", "SPP1",
      "SOX9", "KRT8", "KRT18"
    ),
    rownames(tub)
  )
))

Idents(tub) <- "PSAT1_group"

pdf(file.path(outdir, "Marker_DotPlot_PSAT1_high_low.pdf"), width = 12, height = 5)
print(
  DotPlot(
    tub,
    features = marker_genes_plot,
    group.by = "PSAT1_group"
  ) +
    RotatedAxis() +
    ggtitle("Markers in PSAT1-high and PSAT1-low tubular cells")
)
dev.off()


## =========================================================
## 7. PSAT1-high vs PSAT1-low 差异分析
## =========================================================

Idents(tub) <- "PSAT1_group"

cells_use <- WhichCells(tub, idents = c("PSAT1_high", "PSAT1_low"))

tub_de <- subset(tub, cells = cells_use)
Idents(tub_de) <- "PSAT1_group"

cat("\n用于差异分析的细胞数：\n")
print(table(Idents(tub_de)))

markers_high_vs_low <- FindMarkers(
  object = tub_de,
  ident.1 = "PSAT1_high",
  ident.2 = "PSAT1_low",
  test.use = "wilcox",
  logfc.threshold = 0,
  min.pct = 0.05
)

markers_high_vs_low$gene <- rownames(markers_high_vs_low)

markers_high_vs_low <- markers_high_vs_low[
  order(markers_high_vs_low$p_val_adj, -abs(markers_high_vs_low$avg_log2FC)),
]

write.csv(
  markers_high_vs_low,
  file = file.path(outdir, "FindMarkers_PSAT1_high_vs_low_tubule.csv"),
  row.names = FALSE
)

cat("\nTop markers:\n")
print(head(markers_high_vs_low, 20))


## =========================================================
## 8. 自定义 gene set fgsea
## =========================================================

rank_df <- markers_high_vs_low

if (!"avg_log2FC" %in% colnames(rank_df)) {
  stop("FindMarkers 结果中没有 avg_log2FC 列")
}

ranks <- rank_df$avg_log2FC
names(ranks) <- rank_df$gene

ranks <- ranks[is.finite(ranks)]
ranks <- sort(ranks, decreasing = TRUE)

## 只保留至少 2 个基因的 gene set
fgsea_sets <- list()

for (nm in names(gene_sets_mapped)) {
  
  genes_use <- gene_sets_mapped[[nm]]
  genes_use <- genes_use[genes_use %in% names(ranks)]
  
  if (length(genes_use) >= 2) {
    fgsea_sets[[nm]] <- genes_use
  }
}

if (length(fgsea_sets) > 0) {
  
  fgsea_res <- fgsea::fgseaMultilevel(
    pathways = fgsea_sets,
    stats = ranks,
    minSize = 2,
    maxSize = 500
  )
  
  fgsea_res <- as.data.frame(fgsea_res)
  
  fgsea_res$leadingEdge_text <- sapply(
    fgsea_res$leadingEdge,
    function(x) paste(x, collapse = ";")
  )
  
  fgsea_out <- fgsea_res
  fgsea_out$leadingEdge <- NULL
  
  write.csv(
    fgsea_out,
    file = file.path(outdir, "fgsea_PSAT1_high_vs_low_custom_gene_sets.csv"),
    row.names = FALSE
  )
  
  cat("\nFGSEA results:\n")
  print(fgsea_out)
  
} else {
  
  warning("没有可用于 fgsea 的 gene set")
}


## =========================================================
## 9. module score 统计：high vs low
## =========================================================

score_stats <- data.frame()

for (sc in score_cols) {
  
  x_high <- tub_de@meta.data[tub_de$PSAT1_group == "PSAT1_high", sc]
  x_low <- tub_de@meta.data[tub_de$PSAT1_group == "PSAT1_low", sc]
  
  tt <- tryCatch(
    {
      wilcox.test(x_high, x_low)
    },
    error = function(e) {
      NULL
    }
  )
  
  if (is.null(tt)) {
    pval <- NA
  } else {
    pval <- tt$p.value
  }
  
  score_stats <- rbind(
    score_stats,
    data.frame(
      score = sc,
      mean_high = mean(x_high, na.rm = TRUE),
      mean_low = mean(x_low, na.rm = TRUE),
      delta_high_minus_low = mean(x_high, na.rm = TRUE) - mean(x_low, na.rm = TRUE),
      p_value = pval,
      stringsAsFactors = FALSE
    )
  )
}

score_stats$padj <- p.adjust(score_stats$p_value, method = "BH")

write.csv(
  score_stats,
  file = file.path(outdir, "Module_score_stats_PSAT1_high_vs_low.csv"),
  row.names = FALSE
)

cat("\nModule score statistics:\n")
print(score_stats)


## =========================================================
## 10. 如果有 time_col，输出不同时间点中 high/low 比例
## =========================================================

if (!is.null(time_col) && time_col %in% colnames(tub@meta.data)) {
  
  prop_tab <- as.data.frame(
    table(
      time = tub@meta.data[[time_col]],
      PSAT1_group = tub$PSAT1_group
    )
  )
  
  write.csv(
    prop_tab,
    file = file.path(outdir, "PSAT1_group_counts_by_time.csv"),
    row.names = FALSE
  )
  
  p_prop <- ggplot(
    prop_tab,
    aes(x = time, y = Freq, fill = PSAT1_group)
  ) +
    geom_bar(stat = "identity", position = "fill") +
    theme_bw(base_size = 14) +
    labs(
      title = "Proportion of PSAT1-high/low cells across time",
      x = "",
      y = "Proportion"
    ) +
    theme(
      axis.text.x = element_text(angle = 45, hjust = 1)
    )
  
  ggsave(
    filename = file.path(outdir, "PSAT1_group_proportion_by_time.pdf"),
    plot = p_prop,
    width = 7,
    height = 5
  )
  
  ggsave(
    filename = file.path(outdir, "PSAT1_group_proportion_by_time.png"),
    plot = p_prop,
    width = 7,
    height = 5,
    dpi = 300
  )
}


## =========================================================
## 11. 保存 tubule 对象
## =========================================================

saveRDS(
  tub,
  file = file.path(outdir, "tubule_with_PSAT1_group_and_scores.rds")
)

saveRDS(
  tub_de,
  file = file.path(outdir, "tubule_PSAT1_high_low_for_DE.rds")
)


## =========================================================
## 12. 完成
## =========================================================

cat("\n全部完成！输出目录：\n")
cat(outdir, "\n\n")

cat("主要输出文件：\n")
cat("1. tubule_metadata_with_PSAT1_group.csv\n")
cat("2. PSAT1_VlnPlot_high_low.pdf\n")
cat("3. PSAT1_FeaturePlot_tubule.pdf\n")
cat("4. PSAT1_group_UMAP.pdf\n")
cat("5. Module_scores_by_PSAT1_group.pdf\n")
cat("6. Marker_DotPlot_PSAT1_high_low.pdf\n")
cat("7. FindMarkers_PSAT1_high_vs_low_tubule.csv\n")
cat("8. fgsea_PSAT1_high_vs_low_custom_gene_sets.csv\n")
cat("9. Module_score_stats_PSAT1_high_vs_low.csv\n")
cat("10. tubule_with_PSAT1_group_and_scores.rds\n")

