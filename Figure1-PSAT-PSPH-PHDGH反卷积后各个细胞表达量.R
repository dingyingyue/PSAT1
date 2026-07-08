setwd("C:/Users/86156/Desktop/补充生信/反卷积")
# ============================================================
# Heatmap of PHGDH / PSAT1 / PSPH reference expression
# Input:
# Baseline0h_PHGDH_PSAT1_PSPH_reference_expression_by_celltype.csv
# ============================================================

rm(list = ls())
options(stringsAsFactors = FALSE)

packages <- c("ggplot2", "dplyr", "tidyr", "readr")

for (pkg in packages) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    install.packages(pkg)
  }
}

library(ggplot2)
library(dplyr)
library(tidyr)
library(readr)

# -------------------------------
# 1. Read data
# -------------------------------

df <- read.csv(
  "Baseline0h_PHGDH_PSAT1_PSPH_reference_expression_by_celltype.csv",
  check.names = FALSE
)

# 检查列名
print(colnames(df))
print(head(df))

# -------------------------------
# 2. Clean and order data
# -------------------------------

df <- df %>%
  mutate(
    gene = trimws(gene),
    celltype = trimws(celltype),
    is_tubule_celltype = trimws(is_tubule_celltype),
    gene_label = toupper(gene)
  )

# 固定基因顺序
gene_order <- c("PHGDH", "PSAT1", "PSPH")

# 固定细胞类型顺序
# 你这个文件里有 S1, S3, LOH, Macrophage cell, CD-IC, Endo, S3T2, Lym/Neu cell
celltype_order <- c(
  "S1",
  "S3",
  "S3T2",
  "LOH",
  "CD-IC",
  "Endo",
  "Macrophage cell",
  "Lym/Neu cell",
  "Mon cell",
  "Peri/St cell"
)

# 只保留文件中实际存在的 celltype
celltype_order <- celltype_order[celltype_order %in% unique(df$celltype)]

df <- df %>%
  mutate(
    gene_label = factor(gene_label, levels = gene_order),
    celltype = factor(celltype, levels = celltype_order),
    is_tubule_celltype = factor(
      is_tubule_celltype,
      levels = c("Tubule_related", "Non_tubule")
    )
  )

# -------------------------------
# 3. Add row-scaled expression
#    按每个基因内部做 z-score
#    适合展示“这个基因主要在哪些细胞类型中高表达”
# -------------------------------

df_scaled <- df %>%
  group_by(gene_label) %>%
  mutate(
    reference_expr_z = as.numeric(scale(reference_expr))
  ) %>%
  ungroup()

# 防止某个基因所有值一样导致 NA
df_scaled$reference_expr_z[is.na(df_scaled$reference_expr_z)] <- 0

# -------------------------------
# 4. Plot 1: raw expression heatmap
# -------------------------------

p_raw <- ggplot(
  df,
  aes(x = celltype, y = gene_label, fill = reference_expr)
) +
  geom_tile(color = "white", linewidth = 0.8) +
  geom_text(
    aes(label = sprintf("%.2f", reference_expr)),
    size = 3.2,
    color = "black"
  ) +
  scale_fill_gradient(
    low = "white",
    high = "#C75D6B",
    name = "Average\nscRNA\nexpression"
  ) +
  labs(
    title = "Single-cell reference expression of serine-biosynthesis enzymes",
    x = NULL,
    y = NULL
  ) +
  theme_classic(base_size = 13) +
  theme(
    plot.title = element_text(
      hjust = 0.5,
      face = "bold",
      size = 14
    ),
    axis.text.x = element_text(
      angle = 45,
      hjust = 1,
      vjust = 1,
      color = "black",
      size = 11
    ),
    axis.text.y = element_text(
      color = "black",
      size = 12,
      face = "bold"
    ),
    axis.line = element_blank(),
    axis.ticks = element_blank(),
    legend.position = "right"
  )

print(p_raw)

if (!requireNamespace("svglite", quietly = TRUE)) {
  install.packages("svglite")
}

library(svglite)

p_raw <- p_raw +
  theme(
    text = element_text(family = "Arial")
  )

# Illustrator 可编辑版，优先用这个
ggsave(
  "Baseline0h_PHGDH_PSAT1_PSPH_reference_expression_heatmap_raw_editable.svg",
  p_raw,
  width = 7.2,
  height = 3.2,
  device = svglite::svglite
)

# PDF 备份版
ggsave(
  "Baseline0h_PHGDH_PSAT1_PSPH_reference_expression_heatmap_raw_editable.pdf",
  p_raw,
  width = 7.2,
  height = 3.2,
  device = "pdf",
  useDingbats = FALSE
)

# 投稿预览用，不能编辑
ggsave(
  "Baseline0h_PHGDH_PSAT1_PSPH_reference_expression_heatmap_raw_600dpi.png",
  p_raw,
  width = 7.2,
  height = 3.2,
  dpi = 600
)
# -------------------------------
# 5. Plot 2: row-scaled heatmap
#    推荐主文使用
# -------------------------------
nature_low  <- "#3C5488FF"   # NPG blue
nature_mid  <- "#FFFFFF"
nature_high <- "#E64B35FF"   # NPG red

p_scaled <- ggplot(
  df_scaled,
  aes(x = celltype, y = gene_label, fill = reference_expr_z)
) +
  geom_tile(color = "white", linewidth = 0.8) +
  geom_text(
    aes(label = sprintf("%.2f", reference_expr)),
    size = 3.2,
    color = "black"
  ) +
  scale_fill_gradient2(
    nature_low = "white",
    
    nature_high = "#C75D6B"
    midpoint = 0,
    name = "Row-scaled\nexpression"
  ) +
  labs(
    title = "Cell-type distribution of serine-biosynthesis enzymes",
    x = NULL,
    y = NULL
  ) +
  theme_classic(base_size = 13) +
  theme(
    plot.title = element_text(
      hjust = 0.5,
      face = "bold",
      size = 14
    ),
    axis.text.x = element_text(
      angle = 45,
      hjust = 1,
      vjust = 1,
      color = "black",
      size = 11
    ),
    axis.text.y = element_text(
      color = "black",
      size = 12,
      face = "bold"
    ),
    axis.line = element_blank(),
    axis.ticks = element_blank(),
    legend.position = "right"
  )

print(p_scaled)
#cbcbca #eea2a5 #f0ac75
ggsave(
  "Baseline0h_PHGDH_PSAT1_PSPH_reference_expression_heatmap_row_scaled.pdf",
  p_scaled,
  width = 7.2,
  height = 3.2,
  device = cairo_pdf
)

ggsave(
  "Baseline0h_PHGDH_PSAT1_PSPH_reference_expression_heatmap_row_scaled.png",
  p_scaled,
  width = 7.2,
  height = 3.2,
  dpi = 600
)

# -------------------------------
# 6. Save processed table
# -------------------------------

write.csv(
  df_scaled,
  "Baseline0h_PHGDH_PSAT1_PSPH_reference_expression_heatmap_input_processed.csv",
  row.names = FALSE
)