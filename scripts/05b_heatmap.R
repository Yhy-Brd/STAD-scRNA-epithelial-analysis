# scripts/05b_heatmap_pro.R
suppressPackageStartupMessages({
  library(pheatmap)
  library(RColorBrewer)
  library(Matrix)
})

obj <- readRDS("/mnt/d/bioinfo_projects/STAD_scRNA/results/tables/05_epithelial_pseudobulk_object.rds")

mat_raw  <- obj$mat
meta <- obj$meta

# Convert safely to base matrix (small: pseudo-bulk columns only)
mat <- as.matrix(mat_raw)

# Read DE table
de <- read.csv("/mnt/d/bioinfo_projects/STAD_scRNA/results/tables/05_epithelial_limma_Tumor_vs_Control.csv",
               stringsAsFactors = FALSE)

topN <- 30
top_genes <- head(de$gene, topN)

# Keep only genes present
top_genes <- intersect(top_genes, rownames(mat))
if (length(top_genes) < 5) stop("Too few top genes found in matrix. Check rownames(mat) and DE gene names.")

mat_top <- mat[top_genes, , drop = FALSE]

# Z-score by gene
mat_z <- t(scale(t(mat_top)))
mat_z[is.na(mat_z)] <- 0  # safety

# Column annotations (Condition)
annotation_col <- data.frame(
  Condition = meta$condition
)
rownames(annotation_col) <- meta$group

# Make sure column order matches
annotation_col <- annotation_col[colnames(mat_z), , drop = FALSE]

ann_colors <- list(
  Condition = c(
    Control = "#4DBBD5",
    Tumor   = "#E64B35"
  )
)

# Blue palette (publication-style)
heat_colors <- colorRampPalette(c("#f7fbff","#6baed6","#08306b"))(100)

png("/mnt/d/bioinfo_projects/STAD_scRNA/results/figures/05b_heatmap_top30_epithelial_pro.png",
    width = 2000, height = 1400, res = 220)

pheatmap(
  mat_z,
  color = heat_colors,
  cluster_rows = TRUE,
  cluster_cols = TRUE,
  annotation_col = annotation_col,
  annotation_colors = ann_colors,
  show_colnames = TRUE,
  show_rownames = TRUE,
  fontsize_row = 10,
  fontsize_col = 10,
  angle_col = 45,
  border_color = NA,
  main = "Top DE genes (Epithelial pseudo-bulk) – Tumor vs Control"
)

dev.off()

cat("Professional heatmap saved: 05b_heatmap_top30_epithelial_pro.png\n")
