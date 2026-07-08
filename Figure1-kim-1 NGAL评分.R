############################################################
## Core serine score vs NGAL / KIM-1 expression
## 使用已有文件：
## 1. expression_log2CPM_gene_name_after_ComBat.csv
## 2. score_wide_for_correlation.csv
##
## 功能：
## 分析 Core_Serine_Biosynthesis score 下降时，
## NGAL / LCN2 和 KIM-1 / HAVCR1 是否升高
############################################################

rm(list = ls())
options(stringsAsFactors = FALSE)

library(ggplot2)
library(dplyr)
library(tidyr)
library(scales)

## =========================================================
## 1. 自动寻找输入文件
## =========================================================

score_file_candidates <- list.files(
  path = ".",
  pattern = "^score_wide_for_correlation\\.csv$",
  recursive = TRUE,
  full.names = TRUE
)

expr_file_candidates <- list.files(
  path = ".",
  pattern = "^expression_log2CPM_gene_name_after_ComBat\\.csv$",
  recursive = TRUE,
  full.names = TRUE
)

if (length(score_file_candidates) == 0) {
  stop("没有找到 score_wide_for_correlation.csv，请确认该文件存在。")
}

if (length(expr_file_candidates) == 0) {
  stop("没有找到 expression_log2CPM_gene_name_after_ComBat.csv，请确认该文件存在。")
}

score_file <- score_file_candidates[1]
expr_file <- expr_file_candidates[1]

cat("\n使用 score 文件：\n")
cat(score_file, "\n")

cat("\n使用表达矩阵文件：\n")
cat(expr_file, "\n")

outdir <- "CoreSerine_vs_NGAL_KIM1_result"

if (!dir.exists(outdir)) {
  dir.create(outdir, recursive = TRUE)
}

cat("\n当前工作目录：\n")
cat(getwd(), "\n")

cat("\n输出目录：\n")
cat(normalizePath(outdir), "\n")

## =========================================================
## 2. 读取数据
## =========================================================

score_wide <- read.csv(
  score_file,
  header = TRUE,
  stringsAsFactors = FALSE,
  check.names = FALSE
)

expr_df <- read.csv(
  expr_file,
  header = TRUE,
  stringsAsFactors = FALSE,
  check.names = FALSE
)

if (!"gene_name" %in% colnames(expr_df)) {
  stop("表达矩阵文件中没有 gene_name 列。")
}

required_score_cols <- c(
  "sample",
  "group",
  "batch",
  "Core_Serine_Biosynthesis"
)

missing_score_cols <- setdiff(required_score_cols, colnames(score_wide))

if (length(missing_score_cols) > 0) {
  stop("score 文件缺少以下列：", paste(missing_score_cols, collapse = ", "))
}

rownames(expr_df) <- expr_df$gene_name

expr <- as.matrix(
  expr_df[, setdiff(colnames(expr_df), "gene_name"), drop = FALSE]
)

## =========================================================
## 3. 样本对齐
## =========================================================

common_samples <- intersect(score_wide$sample, colnames(expr))

if (length(common_samples) < 4) {
  stop("score 文件和表达矩阵可匹配样本少于 4 个，请检查 sample 名称是否一致。")
}

score_wide <- score_wide[match(common_samples, score_wide$sample), ]
expr <- expr[, common_samples, drop = FALSE]

cat("\n匹配到样本数：", length(common_samples), "\n")

## =========================================================
## 4. 匹配 NGAL / KIM-1 基因
## =========================================================

map_gene <- function(alias_vec, available_genes) {
  
  for (g in alias_vec) {
    hit <- available_genes[toupper(available_genes) == toupper(g)]
    
    if (length(hit) > 0) {
      return(hit[1])
    }
  }
  
  return(NA)
}

ngal_gene <- map_gene(
  c("LCN2", "Lcn2", "NGAL", "Ngal"),
  rownames(expr)
)

kim1_gene <- map_gene(
  c("HAVCR1", "Havcr1", "KIM1", "Kim1", "KIM-1"),
  rownames(expr)
)

cat("\n基因匹配结果：\n")
cat("NGAL / LCN2:", ngal_gene, "\n")
cat("KIM-1 / HAVCR1:", kim1_gene, "\n")

if (is.na(ngal_gene) && is.na(kim1_gene)) {
  stop("没有匹配到 LCN2/NGAL 或 HAVCR1/KIM-1，请检查 gene_name。")
}

## =========================================================
## 5. 构建分析数据
## =========================================================

plot_df <- data.frame(
  sample = score_wide$sample,
  group = score_wide$group,
  batch = score_wide$batch,
  Core_Serine_Biosynthesis = as.numeric(score_wide$Core_Serine_Biosynthesis),
  stringsAsFactors = FALSE
)

if (!is.na(ngal_gene)) {
  plot_df$NGAL_LCN2 <- as.numeric(expr[ngal_gene, plot_df$sample])
}

if (!is.na(kim1_gene)) {
  plot_df$KIM1_HAVCR1 <- as.numeric(expr[kim1_gene, plot_df$sample])
}

plot_df$group <- factor(
  plot_df$group,
  levels = c("Control", "LPS3h", "LPS6h", "LPS12h", "LPS24h", "LPS48h")
)

plot_df$batch <- factor(
  plot_df$batch,
  levels = c("batch1", "batch2")
)

injury_cols <- intersect(
  c("KIM1_HAVCR1", "NGAL_LCN2"),
  colnames(plot_df)
)

plot_long <- plot_df %>%
  pivot_longer(
    cols = all_of(injury_cols),
    names_to = "injury_gene",
    values_to = "expression"
  ) %>%
  filter(
    is.finite(Core_Serine_Biosynthesis),
    is.finite(expression)
  )

plot_long$injury_gene <- factor(
  plot_long$injury_gene,
  levels = c("KIM1_HAVCR1", "NGAL_LCN2"),
  labels = c("KIM-1 / HAVCR1", "NGAL / LCN2")
)

write.csv(
  plot_long,
  file = file.path(outdir, "CoreSerine_score_NGAL_KIM1_sample_level.csv"),
  row.names = FALSE
)

## =========================================================
## 6. 相关性分析
## =========================================================

cor_results <- data.frame()

for (g in unique(plot_long$injury_gene)) {
  
  df_g <- plot_long[plot_long$injury_gene == g, ]
  
  sp <- cor.test(
    df_g$Core_Serine_Biosynthesis,
    df_g$expression,
    method = "spearman",
    exact = FALSE
  )
  
  pr <- cor.test(
    df_g$Core_Serine_Biosynthesis,
    df_g$expression,
    method = "pearson"
  )
  
  lm_fit <- lm(expression ~ Core_Serine_Biosynthesis, data = df_g)
  lm_sum <- summary(lm_fit)
  
  cor_results <- rbind(
    cor_results,
    data.frame(
      injury_gene = as.character(g),
      n = nrow(df_g),
      spearman_rho = as.numeric(sp$estimate),
      spearman_p = sp$p.value,
      pearson_r = as.numeric(pr$estimate),
      pearson_p = pr$p.value,
      lm_slope = coef(lm_fit)[2],
      lm_slope_p = coef(lm_sum)[2, 4],
      interpretation = ifelse(
        as.numeric(sp$estimate) < 0,
        "Injury gene increases when serine pathway score decreases",
        "Injury gene does not increase when serine pathway score decreases"
      ),
      stringsAsFactors = FALSE
    )
  )
}

cor_results$spearman_padj <- p.adjust(cor_results$spearman_p, method = "BH")
cor_results$pearson_padj <- p.adjust(cor_results$pearson_p, method = "BH")
cor_results$lm_slope_padj <- p.adjust(cor_results$lm_slope_p, method = "BH")

write.csv(
  cor_results,
  file = file.path(outdir, "Correlation_CoreSerine_vs_NGAL_KIM1.csv"),
  row.names = FALSE
)

cat("\n相关性结果：\n")
print(cor_results)

## =========================================================
## 7. 绘图：丝氨酸通路评分 vs NGAL / KIM-1
##    时间点颜色按照上传 PDF 图例
## =========================================================

group_colors <- c(
  "Control" = "#EB7369",
  "LPS3h"   = "#b19b19",
  "LPS6h"   = "#2aad3e",
  "LPS12h"  = "#1cb4b8",
  "LPS24h"  = "#6692cc",
  "LPS48h"  = "#c16fa9"
)

## =========================================================
## 7. 绘图：丝氨酸通路评分 vs NGAL / KIM-1
##    时间点颜色按照上传 PDF 图例
##    点无黑色外框
## =========================================================

group_colors <- c(
  "Control" = "#F8766D",
  "LPS3h"   = "#B79F00",
  "LPS6h"   = "#00BA38",
  "LPS12h"  = "#00BFC4",
  "LPS24h"  = "#619CFF",
  "LPS48h"  = "#F564E3"
)

## 先清理 group 和 batch，避免因为名称不匹配导致点被删除
plot_long$group <- trimws(as.character(plot_long$group))
plot_long$group <- factor(
  plot_long$group,
  levels = c("Control", "LPS3h", "LPS6h", "LPS12h", "LPS24h", "LPS48h")
)

plot_long$batch <- trimws(as.character(plot_long$batch))
plot_long$batch <- tolower(plot_long$batch)

plot_long$batch[plot_long$batch %in% c("1", "batch1", "batch 1")] <- "batch1"
plot_long$batch[plot_long$batch %in% c("2", "batch2", "batch 2")] <- "batch2"

plot_long$batch <- factor(
  plot_long$batch,
  levels = c("batch1", "batch2")
)

## 检查是否还有 NA
cat("\n检查 group：\n")
print(table(plot_long$group, useNA = "ifany"))

cat("\n检查 batch：\n")
print(table(plot_long$batch, useNA = "ifany"))

batch_shapes <- c(
  "batch1" = 16,  # 实心圆，无外框
  "batch2" = 17   # 实心三角，无外框
)

label_df <- cor_results %>%
  mutate(
    label = paste0(
      "Spearman rho = ",
      round(spearman_rho, 3),
      "\nP = ",
      format(spearman_p, scientific = TRUE, digits = 3)
    )
  )

p <- ggplot(
  plot_long,
  aes(
    x = Core_Serine_Biosynthesis,
    y = expression
  )
) +
  geom_point(
    aes(
      color = group,
      shape = batch
    ),
    size = 4,
    alpha = 0.9
  ) +
  geom_smooth(
    method = "lm",
    se = TRUE,
    color = "black",
    fill = "grey75",
    linewidth = 0.7
  ) +
  facet_wrap(
    ~ injury_gene,
    scales = "free_y",
    nrow = 1
  ) +
  geom_text(
    data = label_df,
    aes(
      x = -Inf,
      y = Inf,
      label = label
    ),
    inherit.aes = FALSE,
    hjust = -0.05,
    vjust = 1.15,
    size = 4
  ) +
  scale_color_manual(
    values = group_colors,
    name = "Group",
    drop = FALSE
  ) +
  scale_shape_manual(
    values = batch_shapes,
    name = "Batch",
    drop = FALSE
  ) +
  theme_classic(base_size = 14) +
  labs(
    title = "Injury genes increase as serine pathway score decreases",
    x = "Core serine biosynthesis score",
    y = "log2CPM expression"
  ) +
  theme(
    plot.title = element_text(
      hjust = 0.5,
      face = "bold"
    ),
    
    strip.background = element_rect(
      fill = "grey90",
      color = "black"
    ),
    strip.text = element_text(
      face = "bold"
    ),
    
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    
    panel.border = element_rect(
      color = "black",
      fill = NA,
      linewidth = 0.7
    ),
    
    axis.title = element_text(color = "black"),
    axis.text = element_text(color = "black"),
    axis.ticks = element_line(color = "black"),
    
    legend.position = "right",
    legend.title = element_text(face = "bold")
  )

print(p)

print(p)

ggsave(
  filename = file.path(outdir, "CoreSerine_score_vs_NGAL_KIM1.pdf"),
  plot = p,
  width = 9,
  height = 4.8
)

ggsave(
  filename = file.path(outdir, "CoreSerine_score_vs_NGAL_KIM1.png"),
  plot = p,
  width = 9,
  height = 4.8,
  dpi = 300
)

cat("\n分析完成！输出目录：\n")
cat(normalizePath(outdir), "\n")
