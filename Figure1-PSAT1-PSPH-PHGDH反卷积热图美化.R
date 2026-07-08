############################################################
## Fig2 cell-type contribution heatmap
##
## 输入文件：
## Fig2_celltype_expression_summary.csv
##
## 文件列名：
## gene celltype n_cells mean_expr pct_expr
##
## 输出：
## Fig2_celltype_contribution_heatmap.pdf
## Fig2_celltype_contribution_heatmap.png
############################################################

rm(list = ls())
options(stringsAsFactors = FALSE)

library(ggplot2)
library(dplyr)
library(tidyr)
library(scales)

## =========================================================
## 1. 读取文件
## =========================================================

input_file <- "Fig2_celltype_expression_summary.csv"

if (!file.exists(input_file)) {
  stop("找不到输入文件：", input_file)
}

df <- read.csv(
  input_file,
  header = TRUE,
  stringsAsFactors = FALSE,
  check.names = FALSE
)

## =========================================================
## 2. 检查列名
## =========================================================

required_cols <- c(
  "gene",
  "celltype",
  "n_cells",
  "mean_expr",
  "pct_expr"
)

missing_cols <- setdiff(required_cols, colnames(df))

if (length(missing_cols) > 0) {
  stop("输入文件缺少以下列：", paste(missing_cols, collapse = ", "))
}

## =========================================================
## 3. 整理数据
## =========================================================

df <- df %>%
  mutate(
    gene = as.character(gene),
    celltype = as.character(celltype),
    n_cells = as.numeric(n_cells),
    mean_expr = as.numeric(mean_expr),
    pct_expr = as.numeric(pct_expr)
  )

## 统一基因名显示
df <- df %>%
  mutate(
    gene_label = case_when(
      toupper(gene) == "PSAT1" ~ "PSAT1",
      toupper(gene) == "PSPH"  ~ "PSPH",
      toupper(gene) == "PHGDH" ~ "PHGDH",
      TRUE ~ toupper(gene)
    )
  )

## =========================================================
## 4. 按你的文件实际 celltype 进行归类
## =========================================================

df <- df %>%
  mutate(
    celltype_major = case_when(
      celltype %in% c("S1", "S3", "S3T2", "LOH", "CD-IC") ~ "Tubular epithelial",
      celltype %in% c("Endo") ~ "Endothelial",
      celltype %in% c("Macrophage cell", "Lym/Neu cell", "Mon cell") ~ "Immune",
      celltype %in% c("Peri/St cell") ~ "Fibroblast/Stromal",
      TRUE ~ celltype
    )
  )

cat("\n细胞类型映射结果：\n")
print(table(df$celltype, df$celltype_major))

## =========================================================
## 5. 计算 contribution fraction
##
## 这里使用：
## raw contribution = n_cells × mean_expr
##
## 然后对每个基因内部归一化到 0–1：
## contribution_fraction =
##   某细胞类型 raw contribution /
##   该基因所有细胞类型 raw contribution 总和
## =========================================================

df_heat <- df %>%
  mutate(
    contribution_raw = n_cells * mean_expr
  ) %>%
  group_by(gene_label, celltype_major) %>%
  summarise(
    contribution_raw = sum(contribution_raw, na.rm = TRUE),
    mean_expr = mean(mean_expr, na.rm = TRUE),
    pct_expr = mean(pct_expr, na.rm = TRUE),
    n_cells = sum(n_cells, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  group_by(gene_label) %>%
  mutate(
    contribution_fraction = contribution_raw / sum(contribution_raw, na.rm = TRUE)
  ) %>%
  ungroup()

df_heat$contribution_fraction[is.na(df_heat$contribution_fraction)] <- 0

## =========================================================
## 6. 设置显示顺序
## =========================================================

gene_order <- c("PSAT1", "PSPH", "PHGDH")

celltype_order <- c(
  "Tubular epithelial",
  "Endothelial",
  "Immune",
  "Fibroblast/Stromal"
)

df_heat <- df_heat %>%
  filter(
    gene_label %in% gene_order,
    celltype_major %in% celltype_order
  ) %>%
  complete(
    gene_label = gene_order,
    celltype_major = celltype_order,
    fill = list(
      contribution_fraction = 0,
      contribution_raw = 0,
      mean_expr = 0,
      pct_expr = 0,
      n_cells = 0
    )
  )

df_heat$gene_label <- factor(
  df_heat$gene_label,
  levels = gene_order
)

df_heat$celltype_major <- factor(
  df_heat$celltype_major,
  levels = rev(celltype_order)
)

write.csv(
  df_heat,
  "Fig2_celltype_contribution_heatmap_data.csv",
  row.names = FALSE
)

## =========================================================
## 7. 绘制热图
## =========================================================

p <- ggplot(
  df_heat,
  aes(
    x = gene_label,
    y = celltype_major,
    fill = contribution_fraction
  )
) +
  geom_tile(
    color = "white",
    linewidth = 0.8
  ) +
  scale_fill_gradient(
    low = "white",
    high = "#b2182b",
    limits = c(0, 1),
    breaks = c(0, 0.25, 0.50, 0.75, 1.00),
    labels = c("0", "0.25", "0.50", "0.75", "1.00"),
    name = "Contribution\n(fraction)"
  ) +
  coord_fixed() +
  labs(
    title = "Cell-type contribution (fraction)",
    x = "",
    y = ""
  ) +
  theme_classic(base_size = 14) +
  theme(
    plot.title = element_text(
      hjust = 0.5,
      face = "bold",
      size = 15
    ),
    axis.text.x = element_text(
      face = "italic",
      size = 13,
      color = "black"
    ),
    axis.text.y = element_text(
      size = 13,
      color = "black"
    ),
    axis.ticks = element_blank(),
    axis.line = element_blank(),
    panel.border = element_rect(
      color = "grey80",
      fill = NA,
      linewidth = 0.8
    ),
    legend.position = "bottom",
    legend.title = element_text(size = 11),
    legend.text = element_text(size = 10)
  ) +
  guides(
    fill = guide_colorbar(
      title.position = "top",
      title.hjust = 0.5,
      barwidth = 5,
      barheight = 0.45
    )
  )

print(p)

## =========================================================
## 8. 保存图片
## =========================================================

ggsave(
  filename = "Fig2_celltype_contribution_heatmap.pdf",
  plot = p,
  width = 4.8,
  height = 4.0,
  device = cairo_pdf
)

ggsave(
  filename = "Fig2_celltype_contribution_heatmap.png",
  plot = p,
  width = 4.8,
  height = 4.0,
  dpi = 300
)

cat("\n完成！输出文件：\n")
cat("Fig2_celltype_contribution_heatmap.pdf\n")
cat("Fig2_celltype_contribution_heatmap.png\n")
cat("Fig2_celltype_contribution_heatmap_data.csv\n")