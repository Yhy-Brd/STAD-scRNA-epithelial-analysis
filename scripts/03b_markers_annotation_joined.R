# scripts/03b_markers_annotation_joined.R
suppressPackageStartupMessages({
  library(Seurat)
  library(dplyr)
  library(ggplot2)
  library(patchwork)
  library(readr)
})

in_rds <- "/mnt/d/bioinfo_projects/STAD_scRNA/results/objects/02b_seurat_TPM_clustered_joined.rds"
out_base <- "/mnt/d/bioinfo_projects/STAD_scRNA/results"
dir.create(file.path(out_base, "figures"), recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(out_base, "tables"),  recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(out_base, "objects"), recursive = TRUE, showWarnings = FALSE)

seu <- readRDS(in_rds)
DefaultAssay(seu) <- "RNA"

# Join layers again just to be safe
if (inherits(seu[["RNA"]], "Assay5")) {
  seu[["RNA"]] <- JoinLayers(seu[["RNA"]])
}

# IMPORTANT in Seurat v5: prefer `layer` argument (slot is legacy)
markers <- FindAllMarkers(
  object = seu,
  assay = "RNA",
  test.use = "wilcox",
  only.pos = TRUE,
  min.pct = 0.10,
  logfc.threshold = 0.10,
  layer = "data"
)

if (nrow(markers) == 0) {
  stop("Still 0 markers. We'll need to inspect Layers(seu[['RNA']]) and which layer exists (data vs scale.data).")
}

markers <- markers %>% arrange(cluster, desc(avg_log2FC))
write_csv(markers, file.path(out_base, "tables", "03b_markers_all_clusters.csv"))

top10 <- markers %>%
  group_by(cluster) %>%
  slice_max(order_by = avg_log2FC, n = 10, with_ties = FALSE) %>%
  ungroup()
write_csv(top10, file.path(out_base, "tables", "03b_markers_top10_per_cluster.csv"))

marker_sets <- list(
  T_cells      = c("CD3D","CD3E","TRAC","IL7R","LTB"),
  NK_cells     = c("NKG7","GNLY","PRF1","GZMB"),
  B_cells      = c("MS4A1","CD79A","CD74","HLA-DRA"),
  Plasma       = c("MZB1","XBP1","SDC1","IGHG1"),
  Myeloid      = c("LYZ","S100A8","S100A9","FCGR3A","LGALS3"),
  Macrophage   = c("C1QA","C1QB","APOE","MARCO"),
  Dendritic    = c("FCER1A","CST3"),
  Fibroblast   = c("COL1A1","COL1A2","DCN","LUM","COL3A1"),
  Endothelial  = c("PECAM1","VWF","KDR","RAMP2"),
  Epithelial   = c("EPCAM","KRT8","KRT18","KRT19","MUC1"),
  Cycling      = c("MKI67","TOP2A","TYMS","HMGB2")
)

dp <- DotPlot(seu, features = marker_sets) + RotatedAxis() +
  ggtitle("Marker panel across clusters (annotation)")
ggsave(file.path(out_base, "figures", "03b_dotplot_marker_panel.png"),
       dp, width = 14, height = 7, dpi = 200)

saveRDS(seu, file.path(out_base, "objects", "03b_seurat_ready_for_annotation.rds"))
message("Markers OK. Next: assign cluster_to_type mapping.")
