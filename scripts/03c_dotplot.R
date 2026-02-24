# scripts/03c_dotplot_pretty.R
suppressPackageStartupMessages({
  library(Seurat)
  library(ggplot2)
})

in_rds <- "/mnt/d/bioinfo_projects/STAD_scRNA/results/objects/03b_seurat_ready_for_annotation.rds"
out_base <- "/mnt/d/bioinfo_projects/STAD_scRNA/results"
dir.create(file.path(out_base, "figures"), recursive = TRUE, showWarnings = FALSE)

seu <- readRDS(in_rds)
DefaultAssay(seu) <- "RNA"

# Safety: join layers if Seurat v5 Assay5
if (inherits(seu[["RNA"]], "Assay5")) {
  seu[["RNA"]] <- JoinLayers(seu[["RNA"]])
}

marker_sets <- list(
  T_cells     = c("CD3D","CD3E","TRAC","IL7R","LTB"),
  NK_cells    = c("NKG7","GNLY","PRF1","GZMB"),
  B_cells     = c("MS4A1","CD79A","CD74","HLA-DRA"),
  Plasma      = c("MZB1","XBP1","SDC1","IGHG1"),
  Myeloid     = c("LYZ","S100A8","S100A9","FCGR3A","LGALS3"),
  Macrophage  = c("C1QA","C1QB","APOE","MARCO"),
  DC          = c("FCER1A","CST3"),               # <— renamed to avoid truncation
  Fibroblast  = c("COL1A1","COL1A2","DCN","LUM","COL3A1"),
  Endothelial = c("PECAM1","VWF","KDR","RAMP2"),
  Epithelial  = c("EPCAM","KRT8","KRT18","KRT19","MUC1"),
  Cycling     = c("MKI67","TOP2A","TYMS","HMGB2")
)

# Stronger colors: light -> intense red
# (DotPlot uses a 2-color gradient: low -> high)
dp <- DotPlot(
  seu,
  features = marker_sets,
  assay = "RNA",
  cols = c("grey95", "blue3"),
  dot.scale = 7
) +
  RotatedAxis() +
  ggtitle("GSE112302 – Marker panel (DotPlot)") +
  theme_classic(base_size = 12) +
  theme(
    plot.title = element_text(face = "bold"),
    axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1),
    axis.title = element_blank(),
    strip.background = element_rect(fill = "grey95", color = "grey60"),
    strip.text = element_text(face = "bold", size = 11),
    panel.spacing.x = unit(0.9, "lines"),  # more space so titles fit well
    plot.background  = element_rect(fill = "white", color = NA)
  )

# Bigger width helps readability + avoids strip truncation
ggsave(
  file.path(out_base, "figures", "03c_dotplot_marker_panel_pretty.png"),
  dp, width = 22, height = 7, dpi = 320, bg = "white"
)

ggsave(
  file.path(out_base, "figures", "03c_dotplot_marker_panel_pretty.pdf"),
  dp, width = 22, height = 7, device = cairo_pdf
)

message("Saved: 03c_dotplot_marker_panel_pretty.png/.pdf")
