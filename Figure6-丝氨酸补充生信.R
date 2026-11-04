# ============================================================
# Figure 2, Figure 3, Figure 4
# 24h-focused serine rescue transcriptome analysis
#
# Input:
# gene_count.xls
#
# Groups:
# Control = con24h_1-4 + con48h_1-4
# AKI24 = LPS24h_2 + LPS24h_3 + LPS24h_4
# AKI24_Ser = LPS24h_ser_1-4
#
# Removed outlier:
# LPS24h_1
#
# Main modification in this version:
# - Figure 3 is changed to a heatmap.
# - Figure 3 uses KEGG-derived gene sets for inflammation,
#   cell cycle, and cell death.
# - Figure 3 uses a curated regulatory/clinical renal injury
#   biomarker gene set for kidney/tubular injury, because KEGG
#   has no dedicated official pathway named "tubular injury".
#
# Outputs:
# Serine_24h_main_results_remove_LPS24h_1/
# ============================================================

rm(list = ls())

# -------------------------------
# 1. Load packages
# -------------------------------

packages_cran <- c(
  "tidyverse",
  "data.table",
  "ggplot2",
  "patchwork",
  "readxl",
  "ggrepel",
  "scales"
)

for (pkg in packages_cran) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    install.packages(pkg)
  }
}

packages_bioc <- c(
  "fgsea",
  "KEGGREST",
  "org.Mm.eg.db",
  "AnnotationDbi"
)

if (!requireNamespace("BiocManager", quietly = TRUE)) {
  install.packages("BiocManager")
}

for (pkg in packages_bioc) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    BiocManager::install(pkg, ask = FALSE, update = FALSE)
  }
}

library(tidyverse)
library(data.table)
library(ggplot2)
library(patchwork)
library(readxl)
library(ggrepel)
library(scales)
library(fgsea)
library(KEGGREST)
library(org.Mm.eg.db)
library(AnnotationDbi)

# -------------------------------
# 2. Input and output
# -------------------------------

expr_file <- "gene_count.xls"

out_dir <- "Serine_24h_main_results_remove_LPS24h_1"
dir.create(out_dir, showWarnings = FALSE)

# Direction:
# AKI24_vs_Control: positive = higher in AKI24 than Control
# Ser24_vs_AKI24: positive = higher in AKI24_Ser than AKI24
invert_ser_effect <- FALSE

# -------------------------------
# 3. Colors and theme
# -------------------------------

# Blue x Pink Gradient Scientific Palette
# Based on the user-provided reference palette.
# Usage logic:
# - Negative / lower scores: blue side
# - Near-zero scores: lavender / mist-blue
# - Positive / higher scores: pink side

col_blush_pink    <- "#FCE7EC"  # Background / base
col_dusty_pink    <- "#E8B3C6"  # Highlight / soft data
col_rose_mauve    <- "#D79AB7"  # Accent / warm
col_lavender_mist <- "#D8D4EA"  # Background / neutral
col_mist_blue     <- "#D4E6F2"  # Secondary / support
col_sky_blue      <- "#9CC6E6"  # Primary / mid
col_slate_blue    <- "#5B7FAF"  # Primary / strong
col_deep_navy     <- "#0F2B55"  # Accent / dark

# Main heatmap palette: blue -> pink.
# This direction makes higher gene-set scores pink and lower gene-set scores blue.
bp_score_palette <- c(
  col_deep_navy,
  col_slate_blue,
  col_sky_blue,
  col_mist_blue,
  col_lavender_mist,
  col_blush_pink,
  col_dusty_pink,
  col_rose_mauve
)

# Keep these aliases for compatibility with the rest of the script.
heatmap_low  <- col_deep_navy
heatmap_mid  <- col_lavender_mist
heatmap_high <- col_rose_mauve

# Group colors, used if any grouped dot/box plots are added.
condition_colors <- c(
  "Control" = col_lavender_mist,
  "AKI24" = col_slate_blue,
  "AKI24_Ser" = col_dusty_pink
)

# Category colors for disease-reversal plot.
reversal_colors <- c(
  "AKI-down restored by serine" = col_dusty_pink,
  "AKI-up reversed by serine" = col_slate_blue,
  "Other" = "grey86"
)

col_text   <- "#3A3A3A"
col_grid   <- "#E8E8E8"
col_border <- "#4A4A4A"

# Scientific figure theme matching the blue-pink palette.
theme_blue_pink <- function(base_size = 12) {
  theme_bw(base_size = base_size) +
    theme(
      plot.title = element_text(
        hjust = 0.5,
        face = "bold",
        size = base_size + 2,
        color = col_deep_navy
      ),
      plot.subtitle = element_text(
        hjust = 0.5,
        size = base_size - 1,
        color = col_text
      ),
      plot.caption = element_text(
        hjust = 0,
        size = base_size - 3,
        color = col_text
      ),
      axis.text = element_text(color = col_text),
      axis.title = element_text(color = col_text),
      axis.ticks = element_line(color = col_border, linewidth = 0.35),
      axis.line = element_blank(),
      panel.background = element_rect(fill = "white", color = NA),
      panel.border = element_rect(fill = NA, color = col_border, linewidth = 0.55),
      panel.grid.major = element_line(color = col_grid, linewidth = 0.45),
      panel.grid.minor = element_line(color = "#F3F3F3", linewidth = 0.25),
      strip.background = element_rect(
        fill = col_blush_pink,
        color = col_border,
        linewidth = 0.5
      ),
      strip.text = element_text(
        color = col_deep_navy,
        face = "bold",
        size = base_size
      ),
      legend.title = element_text(color = col_deep_navy, face = "bold"),
      legend.text = element_text(color = col_text),
      legend.key = element_rect(fill = "white", color = NA),
      plot.background = element_rect(fill = "white", color = NA)
    )
}

# Use the blue-pink theme throughout the script.
theme_paper <- theme_blue_pink

# Helper scale for centered pathway scores.
scale_fill_bp_score <- function(score_lim, name = "Mean gene\nset score") {
  scale_fill_gradientn(
    colors = bp_score_palette,
    values = scales::rescale(c(
      -score_lim,
      -score_lim * 0.70,
      -score_lim * 0.40,
      -score_lim * 0.15,
       0,
       score_lim * 0.25,
       score_lim * 0.60,
       score_lim
    )),
    limits = c(-score_lim, score_lim),
    oob = scales::squish,
    name = name
  )
}

# -------------------------------
# 4. Gene sets for Figure 2 / GSEA
# -------------------------------
# These are kept from the original script for Figure 2 GSEA summary.
# Figure 3 has its own KEGG/official biomarker gene sets below.

gene_sets <- list(
  
  Serine_Glycine_OneCarbon = c(
    "PHGDH", "PSAT1", "PSPH",
    "SHMT1", "SHMT2",
    "MTHFD1", "MTHFD2", "MTHFD1L",
    "MTHFR", "MTR", "MTRR",
    "TYMS", "DHFR",
    "GLDC", "AMT", "GCSH", "DLD",
    "CBS", "CTH", "SDS",
    "GCAT", "GATM", "DAO", "SRR",
    "GNMT", "SARDH", "ALDH7A1",
    "SLC1A4", "SLC1A5", "SLC7A5",
    "SLC38A1", "SLC38A2"
  ),
  
  Glutathione_Redox = c(
    "GCLC", "GCLM", "GSS", "GSR",
    "GPX1", "GPX2", "GPX3", "GPX4",
    "PRDX1", "PRDX2", "PRDX3", "PRDX4", "PRDX5", "PRDX6",
    "SOD1", "SOD2", "CAT", "TXN", "TXNRD1",
    "NQO1", "HMOX1", "GSTM1", "GSTM2", "GSTA1", "GSTA2",
    "SLC7A11"
  ),
  
  Oxidative_Phosphorylation = c(
    "NDUFA1", "NDUFA2", "NDUFA3", "NDUFA4", "NDUFA5",
    "NDUFB1", "NDUFB2", "NDUFB3", "NDUFB4", "NDUFB5",
    "NDUFS1", "NDUFS2", "NDUFS3", "NDUFS4",
    "SDHA", "SDHB", "SDHC", "SDHD",
    "UQCRC1", "UQCRC2", "UQCRB", "UQCRQ",
    "COX4I1", "COX5A", "COX5B", "COX6A1", "COX6B1",
    "ATP5F1A", "ATP5F1B", "ATP5F1C", "ATP5F1D", "ATP5MC1"
  ),
  
  Inflammation_TNF_NFkB = c(
    "TNF", "IL1B", "IL6", "IL18",
    "NFKB1", "NFKB2", "RELA", "RELB", "NFKBIA",
    "CXCL1", "CXCL2", "CXCL10",
    "CCL2", "CCL3", "CCL4",
    "ICAM1", "VCAM1", "PTGS2",
    "JUN", "FOS", "STAT3"
  ),
  
  Cell_Death = c(
    "BAX", "BAK1", "BCL2", "CASP3", "CASP7", "CASP8", "CASP9",
    "RIPK1", "RIPK3", "MLKL",
    "GSDMD", "GSDME", "NLRP3", "PYCARD",
    "HMOX1", "ACSL4", "GPX4", "SLC7A11", "FTH1", "FTL"
  ),
  
  Tubular_Injury = c(
    "HAVCR1", "LCN2", "SPP1", "VCAM1", "TIMP1",
    "IL18", "KRT8", "KRT18", "SOX9", "VIM",
    "CLU", "PROM1", "CD44"
  ),
  
  Repair_Proliferation = c(
    "SOX9", "PAX2", "VIM", "KRT8", "KRT18",
    "PCNA", "MKI67", "TOP2A", "MCM2", "MCM5",
    "FN1", "ITGA5", "CD44", "PROM1",
    "YAP1", "CTGF"
  ),
  
  VEGF_Signaling = c(
    "VEGFA", "VEGFB", "VEGFC", "PGF",
    "FLT1", "KDR", "FLT4",
    "NRP1", "NRP2",
    "HIF1A",
    "PIK3CA", "PIK3CB", "PIK3CD",
    "PIK3R1", "PIK3R2",
    "AKT1", "AKT2", "AKT3",
    "MAPK1", "MAPK3", "MAPK14",
    "PLCG1", "PLCG2",
    "PRKCA", "PRKCB", "PRKCG",
    "NOS3",
    "PTK2", "SRC", "PXN",
    "SHC1", "GRB2", "SOS1", "SOS2",
    "RAF1", "KRAS",
    "RAC1", "CDC42", "RHOA",
    "JUN", "FOS", "ELK1"
  )
)

pathway_order_fig2 <- c(
  "Serine_Glycine_OneCarbon",
  "Glutathione_Redox",
  "Oxidative_Phosphorylation",
  "Inflammation_TNF_NFkB",
  "Cell_Death",
  "Tubular_Injury",
  "Repair_Proliferation",
  "VEGF_Signaling"
)

# -------------------------------
# 4B. KEGG / official biomarker gene sets for Figure 3
# -------------------------------
# Species: mmu = Mus musculus
#
# Figure 3 programs:
# 1. Inflammation:
#    KEGG mmu04668 TNF signaling pathway
#    KEGG mmu04064 NF-kappa B signaling pathway
#
# 2. Renal injury biomarker score:
#    KEGG does not provide an official pathway named "tubular injury".
#    Therefore this score uses kidney injury biomarkers recognized in
#    regulatory/clinical contexts. These are not KEGG pathway genes.
#
# 3. Cell cycle / G2M:
#    KEGG mmu04110 Cell cycle
#    Note: KEGG uses "Cell cycle" rather than a dedicated "G2M checkpoint" map.
#
# 4. Cell death:
#    KEGG mmu04210 Apoptosis
#    KEGG mmu04217 Necroptosis
#    KEGG mmu04216 Ferroptosis

kegg_pathways_fig3 <- list(
  Inflammation = c(
    "mmu04668",  # TNF signaling pathway
    "mmu04064"   # NF-kappa B signaling pathway
  ),
  
  Cell_cycle_G2M = c(
    "mmu04110"   # Cell cycle
  ),
  
  Cell_death = c(
    "mmu04210",  # Apoptosis
    "mmu04217",  # Necroptosis
    "mmu04216"   # Ferroptosis
  )
)

kegg_pathway_names_fig3 <- list(
  Inflammation = c(
    "TNF signaling pathway",
    "NF-kappa B signaling pathway"
  ),
  
  Cell_cycle_G2M = c(
    "Cell cycle"
  ),
  
  Cell_death = c(
    "Apoptosis",
    "Necroptosis",
    "Ferroptosis"
  )
)

# Regulatory / clinical renal injury biomarker genes.
# Gene symbols are upper-case here; match_genes() will match case-insensitively.
#
# Core kidney injury biomarkers:
# HAVCR1 = KIM-1
# LCN2   = NGAL
# SPP1   = Osteopontin
# CLU    = Clusterin
# TFF3   = Trefoil factor 3
# CST3   = Cystatin C
# B2M    = Beta-2 microglobulin
# TIMP1  = TIMP-1
# ALB    = Albumin
#
# AKI risk / tubular stress biomarkers:
# TIMP2 and IGFBP7 are the NephroCheck biomarker genes.
#
# If ALB gives an unwanted tissue/plasma signal in kidney RNA-seq, set
# include_ALB_in_renal_injury_score <- FALSE.

include_ALB_in_renal_injury_score <- TRUE

renal_injury_biomarker_source <- tibble(
  Gene = c(
    "HAVCR1",
    "LCN2",
    "SPP1",
    "CLU",
    "TFF3",
    "CST3",
    "B2M",
    "TIMP1",
    "ALB",
    "TIMP2",
    "IGFBP7"
  ),
  Biomarker_name = c(
    "KIM-1",
    "NGAL",
    "Osteopontin",
    "Clusterin",
    "Trefoil factor 3",
    "Cystatin C",
    "Beta-2 microglobulin",
    "TIMP-1",
    "Albumin",
    "TIMP-2",
    "IGFBP7"
  ),
  Source_note = c(
    "Kidney injury molecule-1; kidney tubular injury biomarker",
    "Neutrophil gelatinase-associated lipocalin; AKI/kidney injury biomarker",
    "Osteopontin; renal injury / tubular injury-associated biomarker",
    "Clusterin; kidney safety / renal injury biomarker",
    "Trefoil factor 3; kidney safety / renal injury biomarker",
    "Cystatin C; renal function / kidney injury-related biomarker",
    "Beta-2 microglobulin; tubular dysfunction / kidney injury-related biomarker",
    "TIMP-1; renal injury-associated biomarker",
    "Albumin; urinary kidney injury / proteinuria biomarker; interpret cautiously in tissue RNA-seq",
    "TIMP-2; AKI risk / tubular cell-cycle arrest biomarker",
    "IGFBP7; AKI risk / tubular cell-cycle arrest biomarker"
  )
)

renal_injury_biomarkers <- renal_injury_biomarker_source$Gene

if (!include_ALB_in_renal_injury_score) {
  renal_injury_biomarkers <- setdiff(renal_injury_biomarkers, "ALB")
}

# -------------------------------
# 5. Helper functions
# -------------------------------

read_any_table <- function(file) {
  
  if (!file.exists(file)) {
    stop(paste0("没有找到文件：", file))
  }
  
  df <- tryCatch(
    {
      as.data.frame(readxl::read_excel(file))
    },
    error = function(e) {
      data.table::fread(
        file,
        data.table = FALSE,
        check.names = FALSE
      )
    }
  )
  
  colnames(df) <- trimws(colnames(df))
  return(df)
}

clean_gene_name <- function(x) {
  x <- as.character(x)
  x <- trimws(x)
  x <- gsub("\\.\\d+$", "", x)
  toupper(x)
}

match_genes <- function(rank_names, genes) {
  
  rank_names <- as.character(rank_names)
  genes <- as.character(genes)
  
  rank_clean <- clean_gene_name(rank_names)
  gene_clean <- clean_gene_name(genes)
  
  matched <- sapply(gene_clean, function(g) {
    hit <- rank_names[rank_clean == g]
    if (length(hit) == 0) {
      return(NA)
    } else {
      return(hit[1])
    }
  })
  
  matched <- unique(matched[!is.na(matched)])
  return(matched)
}

row_var <- function(mat) {
  apply(mat, 1, var, na.rm = TRUE)
}

row_t_test <- function(case_mat, control_mat) {
  
  pvals <- sapply(seq_len(nrow(case_mat)), function(i) {
    
    x <- as.numeric(case_mat[i, ])
    y <- as.numeric(control_mat[i, ])
    
    x <- x[is.finite(x)]
    y <- y[is.finite(y)]
    
    if (length(x) < 2 || length(y) < 2) {
      return(NA_real_)
    }
    
    if (sd(x) == 0 && sd(y) == 0) {
      return(NA_real_)
    }
    
    suppressWarnings(t.test(x, y)$p.value)
  })
  
  return(pvals)
}

make_de_table <- function(log_expr, case_samples, control_samples, contrast_name) {
  
  case_mat <- log_expr[, case_samples, drop = FALSE]
  ctrl_mat <- log_expr[, control_samples, drop = FALSE]
  
  mean_case <- rowMeans(case_mat, na.rm = TRUE)
  mean_ctrl <- rowMeans(ctrl_mat, na.rm = TRUE)
  
  log2FC <- mean_case - mean_ctrl
  
  pvalue <- row_t_test(
    case_mat = case_mat,
    control_mat = ctrl_mat
  )
  
  padj <- p.adjust(pvalue, method = "BH")
  
  n_case <- ncol(case_mat)
  n_ctrl <- ncol(ctrl_mat)
  var_case <- row_var(case_mat)
  var_ctrl <- row_var(ctrl_mat)
  
  t_stat <- log2FC / sqrt((var_case / n_case) + (var_ctrl / n_ctrl))
  
  res <- tibble(
    Gene = rownames(log_expr),
    contrast = contrast_name,
    mean_case = mean_case,
    mean_control = mean_ctrl,
    log2FC = log2FC,
    t_stat = t_stat,
    pvalue = pvalue,
    padj = padj
  ) %>%
    arrange(pvalue)
  
  return(res)
}

make_rank <- function(de_df) {
  
  ranks <- de_df$t_stat
  names(ranks) <- de_df$Gene
  
  ranks <- ranks[is.finite(ranks)]
  ranks <- ranks[!duplicated(names(ranks))]
  ranks <- sort(ranks, decreasing = TRUE)
  
  return(ranks)
}

run_fgsea_for_contrast <- function(ranks, gene_sets, contrast_name) {
  
  pathways_use <- lapply(gene_sets, function(gs) {
    match_genes(names(ranks), gs)
  })
  
  pathways_use <- pathways_use[lengths(pathways_use) >= 3]
  
  if (length(pathways_use) == 0) {
    warning(paste0("No gene set has >=3 matched genes for ", contrast_name))
    return(NULL)
  }
  
  res <- fgsea::fgseaMultilevel(
    pathways = pathways_use,
    stats = ranks,
    minSize = 3,
    maxSize = 500
  )
  
  res <- as_tibble(res) %>%
    mutate(
      contrast = contrast_name,
      leadingEdge_text = sapply(leadingEdge, function(x) paste(x, collapse = ";")),
      neg_log10_padj = -log10(padj + 1e-300)
    )
  
  return(res)
}

calc_gene_set_score <- function(log_expr, genes) {
  
  genes_use <- match_genes(rownames(log_expr), genes)
  
  if (length(genes_use) < 2) {
    return(rep(NA_real_, ncol(log_expr)))
  }
  
  mat <- log_expr[genes_use, , drop = FALSE]
  
  zmat <- t(scale(t(mat)))
  zmat[!is.finite(zmat)] <- NA
  
  score <- colMeans(zmat, na.rm = TRUE)
  names(score) <- colnames(log_expr)
  
  return(score)
}

sem <- function(x) {
  x <- x[is.finite(x)]
  sd(x) / sqrt(length(x))
}

format_p <- function(p) {
  if (is.na(p)) return("NA")
  if (p < 0.001) return("<0.001")
  as.character(signif(p, 2))
}

plot_gsea_curve <- function(ranks, gene_set, title_text) {
  
  genes_use <- match_genes(names(ranks), gene_set)
  
  if (length(genes_use) < 3) {
    return(
      ggplot() +
        annotate(
          "text",
          x = 0,
          y = 0,
          label = paste0(title_text, "\nMatched genes fewer than 3"),
          size = 5
        ) +
        theme_void()
    )
  }
  
  fgsea::plotEnrichment(
    pathway = genes_use,
    stats = ranks
  ) +
    labs(
      title = title_text,
      x = "Ranked genes",
      y = "Enrichment score"
    ) +
    theme_paper(base_size = 11)
}

get_kegg_genes_by_pathway <- function(pathway_id, species = "mmu") {
  
  links <- KEGGREST::keggLink(
    target = species,
    source = paste0("path:", pathway_id)
  )
  
  entrez_ids <- sub(
    pattern = paste0("^", species, ":"),
    replacement = "",
    x = as.character(links)
  )
  
  entrez_ids <- unique(entrez_ids)
  entrez_ids <- entrez_ids[!is.na(entrez_ids) & entrez_ids != ""]
  
  symbols <- AnnotationDbi::mapIds(
    x = org.Mm.eg.db,
    keys = entrez_ids,
    keytype = "ENTREZID",
    column = "SYMBOL",
    multiVals = "first"
  )
  
  symbols <- unique(as.character(symbols))
  symbols <- symbols[!is.na(symbols) & symbols != ""]
  
  return(symbols)
}

get_kegg_genes_by_program <- function(pathway_ids, species = "mmu") {
  
  gene_list <- lapply(
    pathway_ids,
    get_kegg_genes_by_pathway,
    species = species
  )
  
  genes <- unique(unlist(gene_list))
  genes <- genes[!is.na(genes) & genes != ""]
  
  return(genes)
}

# Build Figure 3 gene sets from KEGG online data and renal injury biomarkers.
score_gene_sets_fig3 <- list(
  
  Inflammation = get_kegg_genes_by_program(
    kegg_pathways_fig3$Inflammation,
    species = "mmu"
  ),
  
  Renal_injury_biomarker = renal_injury_biomarkers,
  
  Cell_cycle_G2M = get_kegg_genes_by_program(
    kegg_pathways_fig3$Cell_cycle_G2M,
    species = "mmu"
  ),
  
  Cell_death = get_kegg_genes_by_program(
    kegg_pathways_fig3$Cell_death,
    species = "mmu"
  )
)

program_order_fig3 <- c(
  "Inflammation",
  "Renal_injury_biomarker",
  "Cell_cycle_G2M",
  "Cell_death"
)

program_labels_fig3 <- c(
  "Inflammation" = "Inflammation",
  "Renal_injury_biomarker" = "Renal injury\nbiomarker score",
  "Cell_cycle_G2M" = "Cell cycle / G2M",
  "Cell_death" = "Cell death"
)

gene_set_source_fig3 <- tibble(
  Program = program_order_fig3,
  Program_label = program_labels_fig3[program_order_fig3],
  Source_type = c(
    "KEGG pathway",
    "Regulatory / clinical kidney injury biomarker genes",
    "KEGG pathway",
    "KEGG pathway"
  ),
  Source_detail = c(
    "mmu04668 TNF signaling pathway; mmu04064 NF-kappa B signaling pathway",
    paste(renal_injury_biomarkers, collapse = ";"),
    "mmu04110 Cell cycle",
    "mmu04210 Apoptosis; mmu04217 Necroptosis; mmu04216 Ferroptosis"
  )
)

write.csv(
  gene_set_source_fig3,
  file.path(out_dir, "Figure3_gene_set_sources_remove_LPS24h_1.csv"),
  row.names = FALSE
)

write.csv(
  renal_injury_biomarker_source,
  file.path(out_dir, "Figure3_renal_injury_biomarker_source_remove_LPS24h_1.csv"),
  row.names = FALSE
)

# ============================================================
# 6. Read expression matrix
# ============================================================

df <- read_any_table(expr_file)

cat("\nColumns detected:\n")
print(colnames(df))

if (!"gene_name" %in% colnames(df)) {
  stop("没有找到 gene_name 列。请确认文件中包含 gene_name。")
}

control_cols <- c(
  paste0("con24h_", 1:4),
  paste0("con48h_", 1:4)
)

# Remove outlier sample LPS24h_1.
aki24_cols <- c("LPS24h_2", "LPS24h_3", "LPS24h_4")

ser24_cols <- paste0("LPS24h_ser_", 1:4)

sample_cols <- c(
  control_cols,
  aki24_cols,
  ser24_cols
)

missing_cols <- setdiff(sample_cols, colnames(df))

if (length(missing_cols) > 0) {
  stop(
    paste0(
      "以下样本列没有在文件中找到：\n",
      paste(missing_cols, collapse = ", ")
    )
  )
}

expr_df <- df[, c("gene_name", sample_cols), drop = FALSE]
colnames(expr_df)[1] <- "Gene"

expr_df <- expr_df %>%
  mutate(Gene = as.character(Gene)) %>%
  filter(!is.na(Gene), Gene != "", Gene != "-")

expr_df[, sample_cols] <- lapply(
  expr_df[, sample_cols, drop = FALSE],
  function(x) {
    x <- as.character(x)
    x <- gsub(",", "", x)
    suppressWarnings(as.numeric(x))
  }
)

expr_df <- expr_df %>%
  group_by(Gene) %>%
  summarise(
    across(all_of(sample_cols), ~ mean(.x, na.rm = TRUE)),
    .groups = "drop"
  )

expr_mat <- as.data.frame(expr_df)
rownames(expr_mat) <- expr_mat$Gene
expr_mat$Gene <- NULL
expr_mat <- as.matrix(expr_mat)

log_expr <- log2(expr_mat + 1)

cat("\nFinal expression matrix:\n")
print(dim(log_expr))

sample_info <- tibble(
  sample = sample_cols,
  condition = case_when(
    sample %in% control_cols ~ "Control",
    sample %in% aki24_cols ~ "AKI24",
    sample %in% ser24_cols ~ "AKI24_Ser",
    TRUE ~ NA_character_
  ),
  group = condition
)

sample_info$condition <- factor(
  sample_info$condition,
  levels = c("Control", "AKI24", "AKI24_Ser")
)

sample_info$group <- factor(
  sample_info$group,
  levels = c("Control", "AKI24", "AKI24_Ser")
)

write.csv(
  sample_info,
  file.path(out_dir, "sample_info_24h_pooled_control_remove_LPS24h_1.csv"),
  row.names = FALSE
)

# ============================================================
# 7. Gene set matching summary for Figure 2 gene sets
# ============================================================

matched_summary <- tibble(
  Program = names(gene_sets),
  n_matched = sapply(gene_sets, function(gs) {
    length(match_genes(rownames(log_expr), gs))
  }),
  matched_genes = sapply(gene_sets, function(gs) {
    paste(match_genes(rownames(log_expr), gs), collapse = ";")
  })
)

cat("\nGene set matching summary:\n")
print(matched_summary)

write.csv(
  matched_summary,
  file.path(out_dir, "Gene_set_matching_summary.csv"),
  row.names = FALSE
)

# ============================================================
# 8. Differential comparisons
# ============================================================

de_AKI24 <- make_de_table(
  log_expr = log_expr,
  case_samples = aki24_cols,
  control_samples = control_cols,
  contrast_name = "AKI24_vs_Control"
)

de_Ser24 <- make_de_table(
  log_expr = log_expr,
  case_samples = ser24_cols,
  control_samples = aki24_cols,
  contrast_name = "Ser24_vs_AKI24"
)

if (invert_ser_effect) {
  de_Ser24$log2FC <- -de_Ser24$log2FC
  de_Ser24$t_stat <- -de_Ser24$t_stat
}

rank_AKI24 <- make_rank(de_AKI24)
rank_Ser24 <- make_rank(de_Ser24)

write.csv(
  de_AKI24,
  file.path(out_dir, "DE_AKI24_vs_PooledControl_remove_LPS24h_1.csv"),
  row.names = FALSE
)

write.csv(
  de_Ser24,
  file.path(out_dir, "DE_Ser24_vs_AKI24_remove_LPS24h_1.csv"),
  row.names = FALSE
)

# ============================================================
# Figure 2. GSEA NES summary
# ============================================================

gsea_results <- bind_rows(
  run_fgsea_for_contrast(
    ranks = rank_AKI24,
    gene_sets = gene_sets,
    contrast_name = "AKI24_vs_Control"
  ),
  run_fgsea_for_contrast(
    ranks = rank_Ser24,
    gene_sets = gene_sets,
    contrast_name = "Ser24_vs_AKI24"
  )
)

gsea_results <- gsea_results %>%
  mutate(
    pathway = factor(pathway, levels = pathway_order_fig2),
    contrast = factor(
      contrast,
      levels = c("AKI24_vs_Control", "Ser24_vs_AKI24")
    )
  )

write.csv(
  gsea_results %>% dplyr::select(-leadingEdge),
  file.path(out_dir, "Figure2_GSEA_24h_results_remove_LPS24h_1.csv"),
  row.names = FALSE
)

gsea_plot_df <- gsea_results %>%
  filter(pathway %in% pathway_order_fig2)

p_nes <- ggplot(
  gsea_plot_df,
  aes(x = contrast, y = pathway)
) +
  geom_point(
    aes(size = neg_log10_padj, fill = NES),
    shape = 21,
    color = col_border,
    stroke = 0.35,
    alpha = 0.95
  ) +
  scale_fill_gradientn(
    colors = bp_score_palette,
    limits = c(-max(abs(gsea_plot_df$NES), na.rm = TRUE),
               max(abs(gsea_plot_df$NES), na.rm = TRUE)),
    oob = scales::squish,
    name = "NES"
  ) +
  scale_size_continuous(
    range = c(3, 8),
    name = expression(-log[10]~"(adj. P)")
  ) +
  labs(
    title = "GSEA summary of 24 h AKI and serine rescue effects",
    x = NULL,
    y = NULL
  ) +
  theme_paper(base_size = 12) +
  theme(
    axis.text.x = element_text(angle = 25, hjust = 1)
  )

ggsave(
  file.path(out_dir, "Figure2_24h_GSEA_NES_summary_remove_LPS24h_1.pdf"),
  p_nes,
  width = 7.2,
  height = 5.6,
  device = cairo_pdf
)

ggsave(
  file.path(out_dir, "Figure2_24h_GSEA_NES_summary_remove_LPS24h_1.png"),
  p_nes,
  width = 7.2,
  height = 5.6,
  dpi = 600
)

print(p_nes)

# -------------------------------
# Figure 2B. VEGF GSEA curves
# -------------------------------

p_vegf_aki <- plot_gsea_curve(
  ranks = rank_AKI24,
  gene_set = gene_sets$VEGF_Signaling,
  title_text = "VEGF signaling: AKI24 vs Control"
)

p_vegf_ser <- plot_gsea_curve(
  ranks = rank_Ser24,
  gene_set = gene_sets$VEGF_Signaling,
  title_text = "VEGF signaling: AKI+Ser24 vs AKI24"
)

p_vegf <- p_vegf_aki | p_vegf_ser

ggsave(
  file.path(out_dir, "Figure2B_24h_VEGF_GSEA_curves_remove_LPS24h_1.pdf"),
  p_vegf,
  width = 10,
  height = 4.5,
  device = cairo_pdf
)

ggsave(
  file.path(out_dir, "Figure2B_24h_VEGF_GSEA_curves_remove_LPS24h_1.png"),
  p_vegf,
  width = 10,
  height = 4.5,
  dpi = 600
)

print(p_vegf)

# ============================================================
# Figure 3. KEGG / official-biomarker functional program heatmap
# ============================================================

# ============================================================
# Figure 3. Calculate four functional program scores
# ============================================================

score_match_summary <- tibble(
  Program = names(score_gene_sets_fig3),
  Program_label = program_labels_fig3[names(score_gene_sets_fig3)],
  Source_type = gene_set_source_fig3$Source_type[
    match(names(score_gene_sets_fig3), gene_set_source_fig3$Program)
  ],
  Source_detail = gene_set_source_fig3$Source_detail[
    match(names(score_gene_sets_fig3), gene_set_source_fig3$Program)
  ],
  n_source_genes = sapply(score_gene_sets_fig3, length),
  n_matched_in_expression = sapply(score_gene_sets_fig3, function(gs) {
    length(match_genes(rownames(log_expr), gs))
  }),
  matched_genes = sapply(score_gene_sets_fig3, function(gs) {
    paste(match_genes(rownames(log_expr), gs), collapse = ";")
  })
)

cat("\nFigure 3 gene matching summary:\n")
print(score_match_summary)

write.csv(
  score_match_summary,
  file.path(out_dir, "Figure3_four_program_gene_matching_summary_remove_LPS24h_1.csv"),
  row.names = FALSE
)

valid_programs_fig3 <- score_match_summary %>%
  dplyr::filter(n_matched_in_expression >= 2) %>%
  dplyr::pull(Program)

cat("\nValid programs used for Figure 3:\n")
print(valid_programs_fig3)

if (length(valid_programs_fig3) < 1) {
  stop("四个功能基因集中没有任何一个匹配到 >=2 个基因，无法计算评分。请检查 KEGG 基因集是否成功下载，或表达矩阵基因名是否为 gene symbol。")
}

score_list <- lapply(valid_programs_fig3, function(program_name) {
  calc_gene_set_score(
    log_expr = log_expr,
    genes = score_gene_sets_fig3[[program_name]]
  )
})

score_mat <- do.call(cbind, score_list)
colnames(score_mat) <- valid_programs_fig3

score_df <- as.data.frame(score_mat) %>%
  tibble::rownames_to_column("sample") %>%
  dplyr::left_join(sample_info, by = "sample")

score_long <- score_df %>%
  tidyr::pivot_longer(
    cols = all_of(valid_programs_fig3),
    names_to = "Program",
    values_to = "Score"
  ) %>%
  dplyr::mutate(
    Program = factor(
      Program,
      levels = program_order_fig3
    ),
    Program_label = program_labels_fig3[as.character(Program)],
    Program_label = factor(
      Program_label,
      levels = rev(program_labels_fig3[program_order_fig3])
    ),
    group = factor(
      as.character(group),
      levels = c("Control", "AKI24", "AKI24_Ser")
    ),
    condition = factor(
      as.character(condition),
      levels = c("Control", "AKI24", "AKI24_Ser")
    )
  )

cat("\nscore_long object created successfully:\n")
print(head(score_long))

write.csv(
  score_long,
  file.path(out_dir, "Figure3_24h_four_program_scores_long_remove_LPS24h_1.csv"),
  row.names = FALSE
)
stat_df <- score_long %>%
  group_by(Program, Program_label) %>%
  summarise(
    p_AKI_vs_Control = suppressWarnings(
      t.test(
        Score[group == "AKI24"],
        Score[group == "Control"]
      )$p.value
    ),
    p_Ser_vs_AKI = suppressWarnings(
      t.test(
        Score[group == "AKI24_Ser"],
        Score[group == "AKI24"]
      )$p.value
    ),
    .groups = "drop"
  ) %>%
  mutate(
    p_AKI_vs_Control_label = sapply(p_AKI_vs_Control, format_p),
    p_Ser_vs_AKI_label = sapply(p_Ser_vs_AKI, format_p)
  )

write.csv(
  stat_df,
  file.path(out_dir, "Figure3_24h_four_program_score_statistics_remove_LPS24h_1.csv"),
  row.names = FALSE
)

print(stat_df)

heatmap_df <- score_long %>%
  group_by(Program, Program_label, group) %>%
  summarise(
    Mean_score = mean(Score, na.rm = TRUE),
    SEM = sem(Score),
    .groups = "drop"
  ) %>%
  left_join(
    stat_df %>%
      dplyr::select(
        Program,
        Program_label,
        p_AKI_vs_Control_label,
        p_Ser_vs_AKI_label
      ),
    by = c("Program", "Program_label")
  ) %>%
  mutate(
    group = factor(
      group,
      levels = c("Control", "AKI24", "AKI24_Ser")
    ),
    tile_label = case_when(
      group == "Control" ~ sprintf("%.2f", Mean_score),
      group == "AKI24" ~ paste0(
        sprintf("%.2f", Mean_score),
        "\nP=", p_AKI_vs_Control_label
      ),
      group == "AKI24_Ser" ~ paste0(
        sprintf("%.2f", Mean_score),
        "\nP=", p_Ser_vs_AKI_label
      ),
      TRUE ~ sprintf("%.2f", Mean_score)
    )
  )

write.csv(
  heatmap_df,
  file.path(out_dir, "Figure3_24h_four_program_scores_heatmap_table_remove_LPS24h_1.csv"),
  row.names = FALSE
)

# Use a symmetric color scale centered at 0 so that red and blue are comparable.
score_lim <- max(abs(heatmap_df$Mean_score), na.rm = TRUE)

p_heatmap <- ggplot(
  heatmap_df,
  aes(x = group, y = Program_label, fill = Mean_score)
) +
  geom_tile(
    color = "white",
    linewidth = 1.0
  ) +
  geom_text(
    aes(label = tile_label),
    size = 3.6,
    color = col_text,
    lineheight = 0.92
  ) +
  scale_fill_bp_score(
    score_lim = score_lim,
    name = "Mean gene\nset score"
  ) +
  labs(
    title = "Functional transcriptional programs at 24 h",
    subtitle = "KEGG pathways and renal injury biomarker genes; LPS24h_1 was excluded as an outlier",
    x = NULL,
    y = NULL,
    caption = "Numbers show mean gene-set score. P values in AKI24 cells: AKI vs Control; P values in AKI24_Ser cells: Ser vs AKI."
  ) +
  theme_paper(base_size = 12) +
  theme(
    axis.line = element_blank(),
    axis.ticks = element_blank(),
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    axis.text.x = element_text(
      color = col_deep_navy,
      size = 11,
      angle = 0,
      hjust = 0.5
    ),
    axis.text.y = element_text(
      color = col_text,
      size = 11
    ),
    plot.subtitle = element_text(
      hjust = 0.5,
      size = 10,
      color = "black"
    ),
    plot.caption = element_text(
      hjust = 0,
      size = 8,
      color = "black"
    ),
    legend.title = element_text(size = 10),
    legend.text = element_text(size = 9)
  )

ggsave(
  file.path(out_dir, "Figure3_24h_four_program_scores_heatmap_remove_LPS24h_1.pdf"),
  p_heatmap,
  width = 7.2,
  height = 4.8,
  device = cairo_pdf
)

ggsave(
  file.path(out_dir, "Figure3_24h_four_program_scores_heatmap_remove_LPS24h_1.png"),
  p_heatmap,
  width = 7.2,
  height = 4.8,
  dpi = 600
)

print(p_heatmap)

# Optional: also save a sample-level heatmap for checking replicate behavior.
sample_heatmap_df <- score_long %>%
  mutate(
    sample = factor(sample, levels = sample_info$sample)
  )

# Use a symmetric color scale centered at 0 for the sample-level heatmap.
sample_score_lim <- max(abs(sample_heatmap_df$Score), na.rm = TRUE)

p_sample_heatmap <- ggplot(
  sample_heatmap_df,
  aes(x = sample, y = Program_label, fill = Score)
) +
  geom_tile(
    color = "white",
    linewidth = 0.7
  ) +
  scale_fill_bp_score(
    score_lim = sample_score_lim,
    name = "Gene set\nscore"
  ) +
  labs(
    title = "Sample-level functional transcriptional programs at 24 h",
    subtitle = "KEGG pathways and renal injury biomarker genes; LPS24h_1 was excluded as an outlier",
    x = NULL,
    y = NULL
  ) +
  theme_paper(base_size = 11) +
  theme(
    axis.line = element_blank(),
    axis.ticks = element_blank(),
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    axis.text.x = element_text(
      angle = 45,
      hjust = 1,
      color = "black"
    ),
    plot.subtitle = element_text(
      hjust = 0.5,
      size = 9,
      color = "black"
    )
  )

ggsave(
  file.path(out_dir, "Figure3_24h_four_program_scores_sample_heatmap_remove_LPS24h_1.pdf"),
  p_sample_heatmap,
  width = 8.5,
  height = 4.8,
  device = cairo_pdf
)

ggsave(
  file.path(out_dir, "Figure3_24h_four_program_scores_sample_heatmap_remove_LPS24h_1.png"),
  p_sample_heatmap,
  width = 8.5,
  height = 4.8,
  dpi = 600
)

print(p_sample_heatmap)

# ============================================================
# Figure 4. Disease reversal quadrant
# ============================================================

label_genes <- unique(c(
  "PSAT1", "PHGDH", "PSPH", "SHMT1", "SHMT2", "MTHFD1", "MTHFD2",
  "HAVCR1", "LCN2", "SPP1", "VCAM1", "TIMP1",
  "SOX9", "VIM", "KRT8", "KRT18", "MKI67", "TOP2A",
  "VEGFA", "KDR", "FLT1", "HIF1A"
))

rev_24 <- de_AKI24 %>%
  dplyr::select(
    Gene,
    AKI_vs_Control_log2FC = log2FC,
    AKI_vs_Control_padj = padj
  ) %>%
  inner_join(
    de_Ser24 %>%
      dplyr::select(
        Gene,
        Ser_vs_AKI_log2FC = log2FC,
        Ser_vs_AKI_padj = padj
      ),
    by = "Gene"
  ) %>%
  mutate(
    Category = case_when(
      AKI_vs_Control_log2FC > 0.25 &
        Ser_vs_AKI_log2FC < -0.25 ~ "AKI-up reversed by serine",
      
      AKI_vs_Control_log2FC < -0.25 &
        Ser_vs_AKI_log2FC > 0.25 ~ "AKI-down restored by serine",
      
      TRUE ~ "Other"
    ),
    Category = factor(
      Category,
      levels = c(
        "AKI-down restored by serine",
        "AKI-up reversed by serine",
        "Other"
      )
    ),
    Gene_upper = toupper(Gene),
    Label = ifelse(
      Gene_upper %in% toupper(label_genes) &
        Category != "Other",
      Gene,
      NA
    )
  )

write.csv(
  rev_24,
  file.path(out_dir, "Figure4_24h_disease_reversal_table_remove_LPS24h_1.csv"),
  row.names = FALSE
)

rev_summary <- rev_24 %>%
  count(Category)

write.csv(
  rev_summary,
  file.path(out_dir, "Figure4_24h_disease_reversal_summary_remove_LPS24h_1.csv"),
  row.names = FALSE
)

cat("\nDisease reversal summary:\n")
print(rev_summary)

n_reversed_up <- rev_summary$n[
  rev_summary$Category == "AKI-up reversed by serine"
]

n_restored_down <- rev_summary$n[
  rev_summary$Category == "AKI-down restored by serine"
]

if (length(n_reversed_up) == 0) n_reversed_up <- 0
if (length(n_restored_down) == 0) n_restored_down <- 0

p_rev <- ggplot(
  rev_24,
  aes(x = AKI_vs_Control_log2FC, y = Ser_vs_AKI_log2FC)
) +
  geom_hline(
    yintercept = 0,
    linetype = "dashed",
    color = "grey60",
    linewidth = 0.45
  ) +
  geom_vline(
    xintercept = 0,
    linetype = "dashed",
    color = "grey60",
    linewidth = 0.45
  ) +
  geom_hline(
    yintercept = c(-0.25, 0.25),
    linetype = "dotted",
    color = "grey75",
    linewidth = 0.35
  ) +
  geom_vline(
    xintercept = c(-0.25, 0.25),
    linetype = "dotted",
    color = "grey75",
    linewidth = 0.35
  ) +
  geom_point(
    aes(fill = Category),
    shape = 21,
    size = 1.5,
    color = "black",
    stroke = 0.12,
    alpha = 0.72
  ) +
  ggrepel::geom_text_repel(
    aes(label = Label),
    size = 3.1,
    max.overlaps = 40,
    box.padding = 0.35,
    min.segment.length = 0,
    na.rm = TRUE
  ) +
  annotate(
    "text",
    x = Inf,
    y = -Inf,
    label = paste0("AKI-up reversed\nn = ", n_reversed_up),
    hjust = 1.05,
    vjust = -0.2,
    size = 4,
    color = "black"
  ) +
  annotate(
    "text",
    x = -Inf,
    y = Inf,
    label = paste0("AKI-down restored\nn = ", n_restored_down),
    hjust = -0.05,
    vjust = 1.2,
    size = 4,
    color = "black"
  ) +
  scale_fill_manual(
    values = reversal_colors,
    drop = FALSE
  ) +
  labs(
    title = "Disease reversal analysis at 24 h",
    x = "AKI24 vs pooled Control log2FC",
    y = "AKI + Ser24 vs AKI24 log2FC"
  ) +
  theme_paper(base_size = 12) +
  theme(
    legend.position = "bottom",
    legend.title = element_blank()
  )

ggsave(
  file.path(out_dir, "Figure4_24h_disease_reversal_remove_LPS24h_1.pdf"),
  p_rev,
  width = 6.6,
  height = 5.8,
  device = cairo_pdf
)

ggsave(
  file.path(out_dir, "Figure4_24h_disease_reversal_remove_LPS24h_1.png"),
  p_rev,
  width = 6.6,
  height = 5.8,
  dpi = 600
)

print(p_rev)

# ============================================================
# Save session info
# ============================================================

writeLines(
  c(
    "24h-focused serine rescue analysis",
    "Pooled Control: con24h_1-4 + con48h_1-4",
    "AKI24 samples used: LPS24h_2, LPS24h_3, LPS24h_4",
    "Removed outlier: LPS24h_1",
    "AKI24_Ser samples used: LPS24h_ser_1-4",
    "Figure 3: KEGG pathways plus regulatory/clinical renal injury biomarker genes",
    paste0("Figure 3 renal injury biomarkers: ", paste(renal_injury_biomarkers, collapse = ", "))
  ),
  con = file.path(out_dir, "analysis_note.txt")
)

sink(file.path(out_dir, "sessionInfo.txt"))
sessionInfo()
sink()

cat("\nAll analyses finished.\n")
cat("Results saved in: ", out_dir, "\n")
