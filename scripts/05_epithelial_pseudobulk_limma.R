# scripts/05_epithelial_pseudobulk_limma.R
suppressPackageStartupMessages({
  library(Seurat)
  library(Matrix)
  library(limma)
  library(ggplot2)
  library(readr)
})

in_rds <- "/mnt/d/bioinfo_projects/STAD_scRNA/results/objects/04_seurat_annotated.rds"
out_base <- "/mnt/d/bioinfo_projects/STAD_scRNA/results"

dir.create(file.path(out_base, "tables"),  recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(out_base, "figures"), recursive = TRUE, showWarnings = FALSE)

seu <- readRDS(in_rds)
DefaultAssay(seu) <- "RNA"

# Seurat v5: join layers if needed
if (inherits(seu[["RNA"]], "Assay5")) {
  seu[["RNA"]] <- JoinLayers(seu[["RNA"]])
}

# Ensure required metadata exists
need_cols <- c("cell_type","condition","sample_id","patient_id")
miss <- setdiff(need_cols, colnames(seu@meta.data))
if (length(miss) > 0) stop("Missing metadata columns: ", paste(miss, collapse=", "))

# ---- 1) Subset epithelial + cycling epithelial ----
epi_types <- c(
  "Epithelial_ITLN2_FFAR2",
  "Epithelial_ATP4A_ATP4B",
  "Epithelial_PRAP1_TM4SF20",
  "Epithelial_UPK1B_SLC5A5",
  "Cycling_Epithelial"
)

seu_epi <- subset(seu, subset = cell_type %in% epi_types)

# Keep only Control/Tumor
seu_epi <- subset(seu_epi, subset = condition %in% c("Control","Tumor"))
seu_epi$condition <- factor(seu_epi$condition, levels = c("Control","Tumor"))

# ---- 2) Aggregate (pseudo-bulk) by sample_id ----
# We'll build a grouping label ourselves to avoid parsing issues.
seu_epi$pb_group <- paste(seu_epi$sample_id, seu_epi$patient_id, seu_epi$condition, sep="|")

# Use normalized layer/data (log-scale) for limma
agg <- AggregateExpression(
  seu_epi,
  assays = "RNA",
  group.by = "pb_group",
  slot = "data",
  return.seurat = FALSE
)

mat <- agg$RNA  # genes x groups

# ---- 3) Build sample metadata from pb_group ----
group <- colnames(mat)
parts <- strsplit(group, "\\|")

meta <- data.frame(
  group = group,
  sample_id = vapply(parts, `[`, character(1), 1),
  patient_id = vapply(parts, `[`, character(1), 2),
  condition = vapply(parts, `[`, character(1), 3),
  stringsAsFactors = FALSE
)
meta$condition <- factor(meta$condition, levels = c("Control","Tumor"))

# sanity check: must have both conditions
if (length(unique(meta$condition)) < 2) {
  stop("Need both Control and Tumor pseudo-bulk groups. Check your metadata / annotation.")
}

# ---- 4) limma DE: Tumor vs Control, adjust for patient ----
# mat is log-expression (Seurat data), so lmFit is appropriate.
design <- model.matrix(~ patient_id + condition, data = meta)
fit <- lmFit(mat, design)
fit <- eBayes(fit)

coef_name <- "conditionTumor"
if (!coef_name %in% colnames(fit$coefficients)) {
  stop("Expected coefficient not found: ", coef_name, ". Coefs are: ", paste(colnames(fit$coefficients), collapse=", "))
}

tt <- topTable(fit, coef = coef_name, number = Inf, sort.by = "P")
tt$gene <- rownames(tt)

# Save DE table
write_csv(tt, file.path(out_base, "tables", "05_epithelial_limma_Tumor_vs_Control.csv"))

# ---- 5) Volcano plot ----
tt$neglog10P <- -log10(tt$P.Value + 1e-300)
tt$is_sig <- (tt$adj.P.Val < 0.05) & (abs(tt$logFC) >= 0.5)

p_volcano <- ggplot(tt, aes(x = logFC, y = neglog10P)) +
  geom_point(alpha = 0.55, size = 1.2) +
  geom_point(data = tt[tt$is_sig, ], alpha = 0.85, size = 1.6) +
  theme_classic() +
  ggtitle("Epithelial pseudo-bulk (limma): Tumor vs Control") +
  xlab("logFC (Tumor - Control)") +
  ylab("-log10(P)")

ggsave(file.path(out_base, "figures", "05_volcano_epithelial_limma_blue.png"),
       p_volcano, width = 8, height = 6, dpi = 320, bg = "white")

# ---- 6) Heatmap of top genes (base heatmap, z-score by gene) ----
topN <- 30
top_genes <- head(tt$gene, topN)
mat_top <- mat[top_genes, , drop = FALSE]

mat_z <- t(scale(t(as.matrix(mat_top))))
png(file.path(out_base, "figures", "05_heatmap_top30_epithelial.png"),
    width = 1600, height = 900, res = 160)
heatmap(mat_z, Colv = NA, scale = "none", margins = c(10, 10))
dev.off()

# ---- 7) Save the pseudo-bulk matrix + metadata for reuse ----
saveRDS(list(mat = mat, meta = meta),
        file.path(out_base, "tables", "05_epithelial_pseudobulk_object.rds"))

message("✅ STEP 5 done. Outputs:")
message(" - tables/05_epithelial_limma_Tumor_vs_Control.csv")
message(" - figures/05_volcano_epithelial_limma_blue.png")
message(" - figures/05_heatmap_top30_epithelial.png")
message(" - tables/05_epithelial_pseudobulk_object.rds")
