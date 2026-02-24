# scripts/04_annotate_celltypes.R

suppressPackageStartupMessages({
  library(Seurat)
  library(ggplot2)
})

in_rds <- "/mnt/d/bioinfo_projects/STAD_scRNA/results/objects/03b_seurat_ready_for_annotation.rds"
out_base <- "/mnt/d/bioinfo_projects/STAD_scRNA/results"

dir.create(file.path(out_base, "figures"), recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(out_base, "objects"), recursive = TRUE, showWarnings = FALSE)

seu <- readRDS(in_rds)

DefaultAssay(seu) <- "RNA"

# Important for Seurat v5
if (inherits(seu[["RNA"]], "Assay5")) {
  seu[["RNA"]] <- JoinLayers(seu[["RNA"]])
}

# Ensure identities are clusters
Idents(seu) <- "seurat_clusters"

# -------- CLUSTER → CELL TYPE MAPPING --------
cluster_to_type <- c(
  "0" = "Epithelial_ITLN2_FFAR2",
  "1" = "Epithelial_ATP4A_ATP4B",
  "2" = "Epithelial_PRAP1_TM4SF20",
  "3" = "Epithelial_UPK1B_SLC5A5",
  "4" = "Cycling_Epithelial",
  "5" = "T_cells",
  "6" = "Plasma",
  "7" = "Fibroblast",
  "8" = "Cycling_Epithelial",
  "9" = "Endothelial"
)

seu$cell_type <- unname(cluster_to_type[as.character(seu$seurat_clusters)])
seu$cell_type <- factor(seu$cell_type)

# -------- Plot --------
p <- DimPlot(seu,
             reduction = "umap",
             group.by = "cell_type",
             label = TRUE) +
  ggtitle("GSE112302 – Cell Type Annotation") +
  theme_classic()

ggsave(file.path(out_base, "figures", "04_umap_celltypes.png"),
       p, width = 10, height = 7, dpi = 300, bg = "white")

# -------- Save --------
saveRDS(seu,
        file.path(out_base, "objects", "04_seurat_annotated.rds"))

message("✅ Saved:")
message(" - 04_seurat_annotated.rds")
message(" - 04_umap_celltypes.png")
