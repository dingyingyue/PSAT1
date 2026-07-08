
############################################################
## Dynamic KEGG serine metabolism GSEA after batch correction
##
## 功能：
## 1. 使用去批次后的 bulk RNA-seq 数据 logCPM_after_rm
## 2. 对 LPS3h / LPS6h / LPS12h / LPS24h / LPS48h vs Control 做 GSEA
## 3. 使用 KEGG_GLYCINE_SERINE_AND_THREONINE_METABOLISM 通路
## 4. 输出 NES / pval / padj / leadingEdge 等结果
## 5. 绘制动态 NES 图和代表性 GSEA enrichment plot
##
## 输入：
## sva_ComBat_seq_output_remove_LPS24h_1/
##   ComBat_seq_workspace_remove_LPS24h_1.RData
##
## RData 中应包含：
##   logCPM_after_rm
##   metadata_rm
############################################################

rm(list = ls())
options(stringsAsFactors = FALSE)

## =========================================================
## 1. 加载包
## =========================================================

packages_cran <- c(
  "ggplot2",
  "dplyr",
  "tidyr",
  "readr",
  "limma",
  "fgsea",
  "patchwork"
)

for (pkg in packages_cran) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    install.packages(pkg)
  }
}

library(ggplot2)
library(dplyr)
library(tidyr)
library(readr)
library(limma)
library(fgsea)
library(patchwork)

## =========================================================
## 2. 输入输出路径
## =========================================================

input_dir <- "sva_ComBat_seq_output_remove_LPS24h_1"

workspace_file <- file.path(
  input_dir,
  "ComBat_seq_workspace_remove_LPS24h_1.RData"
)

anno_path <- "sva_ComBat_seq_output/gene_annotation_all_genes.txt"

outdir <- file.path(
  input_dir,
  "KEGG_serine_dynamic_GSEA_after_ComBat"
)

if (!dir.exists(outdir)) {
  dir.create(outdir, recursive = TRUE)
}

if (!file.exists(workspace_file)) {
  stop("找不到 workspace 文件：", workspace_file)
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

cat("\n输出目录：\n")
cat(normalizePath(outdir), "\n")

## =========================================================
## 3. gene_id 转 gene_name
## =========================================================

if (!file.exists(anno_path)) {
  stop("找不到注释文件：", anno_path)
}

anno <- read.delim(
  anno_path,
  header = TRUE,
  sep = "\t",
  check.names = FALSE,
  quote = "",
  comment.char = ""
)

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
## 4. 获取 KEGG 丝氨酸相关通路基因集
##    KEGG: Glycine, serine and threonine metabolism
## =========================================================

get_kegg_serine_genes <- function() {
  
  pathway_name_use <- "KEGG_GLYCINE_SERINE_AND_THREONINE_METABOLISM"
  
  genes_from_msigdbr <- NULL
  
  if (requireNamespace("msigdbr", quietly = TRUE)) {
    
    suppressPackageStartupMessages(library(msigdbr))
    
    message("尝试从 msigdbr 提取 KEGG gene set...")
    
    m_df <- tryCatch(
      {
        msigdbr::msigdbr(
          species = "Mus musculus",
          collection = "C2",
          subcollection = "CP:KEGG_LEGACY"
        )
      },
      error = function(e) {
        NULL
      }
    )
    
    if (is.null(m_df) || nrow(m_df) == 0) {
      m_df <- tryCatch(
        {
          msigdbr::msigdbr(
            species = "Mus musculus",
            collection = "C2",
            subcollection = "CP:KEGG"
          )
        },
        error = function(e) {
          NULL
        }
      )
    }
    
    if (is.null(m_df) || nrow(m_df) == 0) {
      m_df <- tryCatch(
        {
          msigdbr::msigdbr(
            species = "Mus musculus",
            category = "C2",
            subcategory = "CP:KEGG"
          )
        },
        error = function(e) {
          NULL
        }
      )
    }
    
    if (!is.null(m_df) && nrow(m_df) > 0) {
      
      hit_df <- m_df %>%
        filter(gs_name == pathway_name_use)
      
      if (nrow(hit_df) > 0) {
        genes_from_msigdbr <- unique(hit_df$gene_symbol)
      }
    }
  }
  
  if (!is.null(genes_from_msigdbr) && length(genes_from_msigdbr) >= 10) {
    
    message("已使用 msigdbr 中的 KEGG gene set。")
    
    return(list(
      pathway_name = pathway_name_use,
      genes = genes_from_msigdbr,
      source = "msigdbr_KEGG"
    ))
    
  } else {
    
    message("未能从 msigdbr 提取 KEGG gene set，使用内置 KEGG 00260 备用基因集。")
    
    kegg_backup_genes <- c(
      "PHGDH", "PSAT1", "PSPH",
      "SHMT1", "SHMT2",
      "GLDC", "AMT", "GCSH", "DLD",
      "GCAT", "GATM", "GAMT",
      "SARDH", "DMGDH",
      "DAO", "AGXT", "AGXT2",
      "CBS", "CTH", "SDS",
      "BHMT", "CHDH",
      "ALAS1", "ALAS2",
      "GLYCTK",
      "MAOA", "MAOB",
      "AOC2", "AOC3",
      "PIPOX",
      "THNSL1", "THNSL2"
    )
    
    return(list(
      pathway_name = pathway_name_use,
      genes = unique(kegg_backup_genes),
      source = "built_in_KEGG_00260_backup"
    ))
  }
}

kegg_serine <- get_kegg_serine_genes()

pathway_name <- kegg_serine$pathway_name
serine_gsea_genes <- kegg_serine$genes

cat("\n使用 KEGG pathway：\n")
cat(pathway_name, "\n")

cat("\nKEGG gene set source：\n")
cat(kegg_serine$source, "\n")

cat("\nKEGG gene set genes：\n")
print(serine_gsea_genes)

write.csv(
  data.frame(
    pathway = pathway_name,
    source = kegg_serine$source,
    gene = serine_gsea_genes
  ),
  file = file.path(outdir, "KEGG_serine_gene_set_used.csv"),
  row.names = FALSE
)

## =========================================================
## 5. 工具函数
## =========================================================

match_genes_to_rank <- function(rank_names, genes) {
  
  matched <- sapply(genes, function(g) {
    
    hit <- rank_names[toupper(rank_names) == toupper(g)]
    
    if (length(hit) == 0) {
      return(NA)
    } else {
      return(hit[1])
    }
  })
  
  matched <- unique(matched[!is.na(matched)])
  
  return(matched)
}

theme_paper <- function(base_size = 12) {
  
  theme_classic(base_size = base_size) +
    theme(
      plot.title = element_text(
        hjust = 0.5,
        face = "bold",
        size = base_size + 2,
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

## =========================================================
## 6. 使用 limma 对去批次后的 logCPM 做各时间点 vs Control 排名
## =========================================================

group <- metadata$group
names(group) <- rownames(metadata)

keep_samples <- !is.na(group)

expr_use <- expr[, keep_samples, drop = FALSE]
group_use <- droplevels(group[keep_samples])

cat("\n用于 GSEA 的样本分组：\n")
print(table(group_use))

design <- model.matrix(~ 0 + group_use)
colnames(design) <- levels(group_use)

fit <- lmFit(expr_use, design)

contrast_matrix <- makeContrasts(
  LPS3h_vs_Control  = LPS3h  - Control,
  LPS6h_vs_Control  = LPS6h  - Control,
  LPS12h_vs_Control = LPS12h - Control,
  LPS24h_vs_Control = LPS24h - Control,
  LPS48h_vs_Control = LPS48h - Control,
  levels = design
)

fit2 <- contrasts.fit(fit, contrast_matrix)
fit2 <- eBayes(fit2)

contrast_names <- colnames(contrast_matrix)

rank_list <- list()

for (cn in contrast_names) {
  
  tt <- topTable(
    fit2,
    coef = cn,
    number = Inf,
    sort.by = "none"
  )
  
  ranks <- tt$t
  names(ranks) <- rownames(tt)
  
  ranks <- ranks[is.finite(ranks)]
  ranks <- sort(ranks, decreasing = TRUE)
  
  rank_list[[cn]] <- ranks
}

cat("\n已生成 ranked lists：\n")
print(names(rank_list))

## =========================================================
## 7. 运行 KEGG GSEA
## =========================================================

run_fgsea_one <- function(ranks, gene_set, contrast_name) {
  
  matched_genes <- match_genes_to_rank(
    rank_names = names(ranks),
    genes = gene_set
  )
  
  cat("\nContrast:", contrast_name, "\n")
  cat("Matched KEGG genes used in GSEA:", length(matched_genes), "\n")
  print(matched_genes)
  
  if (length(matched_genes) < 5) {
    warning("Matched KEGG gene number fewer than 5. GSEA result may be unstable.")
  }
  
  pathways <- list()
  pathways[[pathway_name]] <- matched_genes
  
  fgsea_res <- fgsea::fgseaMultilevel(
    pathways = pathways,
    stats = ranks,
    minSize = 3,
    maxSize = 500
  )
  
  fgsea_res <- as.data.frame(fgsea_res)
  
  fgsea_res$contrast <- contrast_name
  fgsea_res$matched_genes <- paste(matched_genes, collapse = ";")
  
  if ("leadingEdge" %in% colnames(fgsea_res)) {
    fgsea_res$leadingEdge_text <- sapply(
      fgsea_res$leadingEdge,
      function(x) paste(x, collapse = ";")
    )
  } else {
    fgsea_res$leadingEdge_text <- NA
  }
  
  return(fgsea_res)
}

gsea_results <- lapply(names(rank_list), function(nm) {
  
  run_fgsea_one(
    ranks = rank_list[[nm]],
    gene_set = serine_gsea_genes,
    contrast_name = nm
  )
  
}) %>%
  bind_rows()

## =========================================================
## 8. 整理输出结果
## =========================================================

gsea_results <- gsea_results %>%
  mutate(
    time = case_when(
      contrast == "LPS3h_vs_Control"  ~ "3h",
      contrast == "LPS6h_vs_Control"  ~ "6h",
      contrast == "LPS12h_vs_Control" ~ "12h",
      contrast == "LPS24h_vs_Control" ~ "24h",
      contrast == "LPS48h_vs_Control" ~ "48h",
      TRUE ~ contrast
    ),
    time = factor(time, levels = c("3h", "6h", "12h", "24h", "48h")),
    neg_log10_padj = -log10(padj + 1e-300),
    sig_label = case_when(
      padj < 0.001 ~ "***",
      padj < 0.01  ~ "**",
      padj < 0.05  ~ "*",
      TRUE ~ "ns"
    )
  ) %>%
  arrange(time)

gsea_results_out <- gsea_results

if ("leadingEdge" %in% colnames(gsea_results_out)) {
  gsea_results_out$leadingEdge <- NULL
}

gsea_results_out <- gsea_results_out %>%
  select(
    pathway,
    pval,
    padj,
    log2err,
    ES,
    NES,
    size,
    contrast,
    matched_genes,
    leadingEdge_text,
    time,
    neg_log10_padj,
    sig_label
  )

write.csv(
  gsea_results_out,
  file = file.path(outdir, "GSEA_KEGG_serine_results_all_timepoints_after_ComBat.csv"),
  row.names = FALSE
)

cat("\nKEGG GSEA 结果：\n")
print(gsea_results_out)

## =========================================================
## 9. 绘制动态 NES 折线图
## =========================================================

cell_green_blue_palette <- c(
  "#DFF2D8",
  "#A8DFA0",
  "#CFE9E8",
  "#A6CFF2",
  "#4A90E2",
  "#1F5FAE"
)

y_min <- min(gsea_results$NES, na.rm = TRUE)
y_max <- max(gsea_results$NES, na.rm = TRUE)
y_range <- y_max - y_min

p_nes_line <- ggplot(
  gsea_results,
  aes(
    x = time,
    y = NES,
    group = 1
  )
) +
  geom_hline(
    yintercept = 0,
    linetype = "dashed",
    color = "grey35",
    linewidth = 0.7
  ) +
  geom_line(
    color = "#303030",
    linewidth = 1.15
  ) +
  geom_point(
    aes(fill = NES),
    shape = 21,
    size = 6.5,
    color = "#202020",
    stroke = 0.75
  ) +
  geom_text(
    aes(label = sig_label),
    vjust = -1.0,
    size = 5,
    color = "#202020",
    fontface = "bold"
  ) +
  scale_fill_gradientn(
    colors = cell_green_blue_palette,
    limits = c(y_min, y_max),
    name = "NES"
  ) +
  scale_y_continuous(
    limits = c(y_min - 0.15 * y_range, y_max + 0.28 * y_range)
  ) +
  labs(
    title = "Dynamic KEGG GSEA enrichment of serine metabolism during SA-AKI",
    x = "Time after LPS treatment(h)",
    y = "Normalized enrichment score"
  ) +
  theme_paper(base_size = 13) +
  theme(
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank()
  )

print(p_nes_line)

ggsave(
  filename = file.path(outdir, "Dynamic_KEGG_serine_NES_after_ComBat.pdf"),
  plot = p_nes_line,
  width = 7,
  height = 4,
  device = cairo_pdf
)

ggsave(
  filename = file.path(outdir, "Dynamic_KEGG_serine_NES_after_ComBat.png"),
  plot = p_nes_line,
  width = 7,
  height = 4,
  dpi = 600
)

## =========================================================
## 10. 代表性 GSEA enrichment plot
## =========================================================

plot_gsea_curve <- function(ranks, gene_set, title_text, nes_text = NULL) {
  
  matched_genes <- match_genes_to_rank(
    rank_names = names(ranks),
    genes = gene_set
  )
  
  p <- fgsea::plotEnrichment(
    pathway = matched_genes,
    stats = ranks
  ) +
    labs(
      title = title_text,
      x = "Ranked genes",
      y = "Enrichment score"
    ) +
    theme_paper(base_size = 10) +
    theme(
      plot.title = element_text(
        hjust = 0.5,
        face = "bold",
        size = 11
      )
    )
  
  if (!is.null(nes_text)) {
    p <- p +
      labs(caption = nes_text) +
      theme(
        plot.caption = element_text(
          hjust = 0.5,
          face = "bold",
          size = 10,
          color = "navy"
        )
      )
  }
  
  return(p)
}

get_nes_label <- function(time_use) {
  
  tmp <- gsea_results %>%
    filter(as.character(time) == time_use)
  
  if (nrow(tmp) == 0) {
    return("")
  }
  
  paste0("NES=", round(tmp$NES[1], 2))
}

get_title_label <- function(time_use) {
  
  tmp <- gsea_results %>%
    filter(as.character(time) == time_use)
  
  if (nrow(tmp) == 0) {
    return(paste0("LPS ", time_use))
  }
  
  direction <- ifelse(tmp$NES[1] < 0, "down", "up")
  
  if (tmp$sig_label[1] == "ns") {
    paste0("LPS ", time_use, " ns")
  } else {
    paste0("LPS ", time_use, " ", direction)
  }
}

p_curve_3h <- plot_gsea_curve(
  ranks = rank_list[["LPS3h_vs_Control"]],
  gene_set = serine_gsea_genes,
  title_text = get_title_label("3h"),
  nes_text = get_nes_label("3h")
)

p_curve_12h <- plot_gsea_curve(
  ranks = rank_list[["LPS12h_vs_Control"]],
  gene_set = serine_gsea_genes,
  title_text = get_title_label("12h"),
  nes_text = get_nes_label("12h")
)

p_curve_24h <- plot_gsea_curve(
  ranks = rank_list[["LPS24h_vs_Control"]],
  gene_set = serine_gsea_genes,
  title_text = get_title_label("24h"),
  nes_text = get_nes_label("24h")
)

p_curves <- p_curve_3h + p_curve_12h + p_curve_24h +
  plot_layout(nrow = 1)

print(p_curves)

ggsave(
  filename = file.path(outdir, "Representative_KEGG_serine_GSEA_curves_after_ComBat.pdf"),
  plot = p_curves,
  width = 9,
  height = 3.2,
  device = cairo_pdf
)

ggsave(
  filename = file.path(outdir, "Representative_KEGG_serine_GSEA_curves_after_ComBat.png"),
  plot = p_curves,
  width = 9,
  height = 3.2,
  dpi = 600
)

## =========================================================
## 11. 保存 rank list
## =========================================================

rank_outdir <- file.path(outdir, "ranked_gene_lists")

if (!dir.exists(rank_outdir)) {
  dir.create(rank_outdir, recursive = TRUE)
}

for (nm in names(rank_list)) {
  
  rank_df <- data.frame(
    gene = names(rank_list[[nm]]),
    rank_stat = as.numeric(rank_list[[nm]]),
    stringsAsFactors = FALSE
  )
  
  write.csv(
    rank_df,
    file = file.path(rank_outdir, paste0(nm, "_ranked_genes.csv")),
    row.names = FALSE
  )
}

cat("\n全部完成！输出目录：\n")
cat(normalizePath(outdir), "\n\n")

cat("主要输出文件：\n")
cat("1. GSEA_KEGG_serine_results_all_timepoints_after_ComBat.csv\n")
cat("2. KEGG_serine_gene_set_used.csv\n")
cat("3. Dynamic_KEGG_serine_NES_after_ComBat.pdf/png\n")
cat("4. Representative_KEGG_serine_GSEA_curves_after_ComBat.pdf/png\n")
cat("5. ranked_gene_lists/*.csv\n")
