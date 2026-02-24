# scripts/02b_process_cluster_TPM_joinlayers.R
suppressPackageStartupMessages({
  library(Seurat)
  library(ggplot2)
  library(patchwork)
})

in_rds <- "/mnt/d/bioinfo_projects/STAD_scRNA/results/objects/01_seurat_TPM_merged.rds"
out_base <- "/mnt/d/bioinfo_projects/STAD_scRNA/results"
dir.create(file.path(out_base, "figures"), recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(out_base, "objects"), recursive = TRUE, showWarnings = FALSE)

seu <- readRDS(in_rds)
DefaultAssay(seu) <- "RNA"

# ---- Seurat v5 fix: Join layers ASAP ----
# If RNA assay is Assay5, join at the assay level (most reliable)
if (inherits(seu[["RNA"]], "Assay5")) {
  seu[["RNA"]] <- JoinLayers(seu[["RNA"]])
} else if ("JoinLayers" %in% getNamespaceExports("Seurat")) {
  seu <- JoinLayers(seu)
}

# QC plot (still ok)
p_qc1 <- VlnPlot(seu, features = c("nFeature_RNA", "nCount_RNA", "percent.mt"),
                 ncol = 3, pt.size = 0.1) + plot_annotation(title = "QC (TPM matrix)")
ggsave(file.path(out_base, "figures", "02b_qc_violin.png"), p_qc1, width = 12, height = 4, dpi = 200)

# TPM-friendly processing
seu <- NormalizeData(seu, normalization.method = "LogNormalize", scale.factor = 1e4, verbose = FALSE)
seu <- FindVariableFeatures(seu, selection.method = "vst", nfeatures = 3000, verbose = FALSE)

if ("percent.mt" %in% colnames(seu@meta.data)) {
  seu <- ScaleData(seu, vars.to.regress = "percent.mt", verbose = FALSE)
} else {
  seu <- ScaleData(seu, verbose = FALSE)
}

seu <- RunPCA(seu, npcs = 50, verbose = FALSE)
seu <- RunUMAP(seu, dims = 1:30, verbose = FALSE)
seu <- FindNeighbors(seu, dims = 1:30, verbose = FALSE)
seu <- FindClusters(seu, resolution = 0.6, verbose = FALSE)

p1 <- DimPlot(seu, reduction="umap", group.by="seurat_clusters", label=TRUE) + ggtitle("Clusters")
p2 <- DimPlot(seu, reduction="umap", group.by="condition") + ggtitle("Condition")
p3 <- DimPlot(seu, reduction="umap", group.by="patient_id") + ggtitle("Patient")
p4 <- DimPlot(seu, reduction="umap", group.by="batch") + ggtitle("Batch")
ggsave(file.path(out_base, "figures", "02b_umap_overview.png"),
       p1 + p2 + p3 + p4, width = 14, height = 10, dpi = 200)

saveRDS(seu, file.path(out_base, "objects", "02b_seurat_TPM_clustered_joined.rds"))
message("Saved: ", file.path(out_base, "objects", "02b_seurat_TPM_clustered_joined.rds"))
