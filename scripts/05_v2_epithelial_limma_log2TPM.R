# scripts/05_v2_epithelial_limma_log2TPM.R
suppressPackageStartupMessages({
  library(Seurat)
  library(SeuratObject)
  library(Matrix)
  library(limma)
  library(ggplot2)
  library(readr)
})

in_rds <- "/mnt/d/bioinfo_projects/STAD_scRNA/results/objects/04_seurat_annotated.rds"
out_base <- "/mnt/d/bioinfo_projects/STAD_scRNA/results"
dir.create(file.path(out_base, "tables"),  recursive=TRUE, showWarnings=FALSE)
dir.create(file.path(out_base, "figures"), recursive=TRUE, showWarnings=FALSE)

seu <- readRDS(in_rds)
DefaultAssay(seu) <- "RNA"

# Join layers (Seurat v5)
if (inherits(seu[["RNA"]], "Assay5")) {
  seu[["RNA"]] <- JoinLayers(seu[["RNA"]])
}

need_cols <- c("cell_type","condition","sample_id","patient_id")
miss <- setdiff(need_cols, colnames(seu@meta.data))
if (length(miss) > 0) stop("Missing metadata columns: ", paste(miss, collapse=", "))

# ---- subset epithelial ----
epi_types <- c(
  "Epithelial_ITLN2_FFAR2",
  "Epithelial_ATP4A_ATP4B",
  "Epithelial_PRAP1_TM4SF20",
  "Epithelial_UPK1B_SLC5A5",
  "Cycling_Epithelial"
)
seu_epi <- subset(seu, subset = cell_type %in% epi_types & condition %in% c("Control","Tumor"))
seu_epi$condition <- factor(seu_epi$condition, levels=c("Control","Tumor"))

# ---- helper to get assay matrix in Seurat v5 ----
get_layer_mat <- function(seu_obj, assay="RNA", prefer=c("counts","data")) {
  a <- seu_obj[[assay]]
  # for Assay5, use layer
  if (inherits(a, "Assay5")) {
    avail <- Layers(a)
    for (lay in prefer) {
      if (lay %in% avail) return(GetAssayData(a, layer = lay))
    }
    stop("None of preferred layers found. Available layers: ", paste(avail, collapse=", "))
  } else {
    # legacy Assay (Seurat v4)
    # slot is still supported there
    for (lay in prefer) {
      if (lay == "counts") return(SeuratObject::GetAssayData(a, slot="counts"))
      if (lay == "data")   return(SeuratObject::GetAssayData(a, slot="data"))
    }
  }
}

# We want TPM-like values; in your import, TPM likely sits in counts layer.
tpm <- get_layer_mat(seu_epi, assay="RNA", prefer=c("counts","data"))

# ---- pseudo-bulk by group (mean TPM per gene) ----
seu_epi$pb_group <- paste(seu_epi$sample_id, seu_epi$patient_id, seu_epi$condition, sep="|")
grp <- seu_epi$pb_group
groups <- unique(grp)

# compute mean TPM per group
mat_tpm <- sapply(groups, function(g){
  cols <- which(grp == g)
  if (length(cols) == 1) as.numeric(tpm[, cols])
  else Matrix::rowMeans(tpm[, cols, drop=FALSE])
})

rownames(mat_tpm) <- rownames(tpm)
colnames(mat_tpm) <- groups

# ---- log2(TPM+1) ----
mat <- log2(mat_tpm + 1)

# ---- group metadata ----
parts <- strsplit(colnames(mat), "\\|")
meta <- data.frame(
  group = colnames(mat),
  sample_id  = vapply(parts, `[`, character(1), 1),
  patient_id = vapply(parts, `[`, character(1), 2),
  condition  = vapply(parts, `[`, character(1), 3),
  stringsAsFactors = FALSE
)
meta$condition <- factor(meta$condition, levels=c("Control","Tumor"))

if (length(unique(meta$condition)) < 2) stop("Need both Control and Tumor groups after subsetting.")

# ---- limma ----
design <- model.matrix(~ patient_id + condition, data=meta)
fit <- lmFit(mat, design)
fit <- eBayes(fit)

tt <- topTable(fit, coef="conditionTumor", number=Inf, sort.by="P")
tt$gene <- rownames(tt)

write_csv(tt, file.path(out_base, "tables", "05_v2_epithelial_limma_log2TPM_Tumor_vs_Control.csv"))

# ---- volcano (quick) ----
tt$neglog10P <- -log10(tt$P.Value + 1e-300)
tt$is_sig <- tt$adj.P.Val < 0.05 & abs(tt$logFC) >= 0.5

p <- ggplot(tt, aes(logFC, neglog10P)) +
  geom_point(alpha=0.6, size=1.3) +
  geom_point(data=tt[tt$is_sig,], alpha=0.85, size=1.6) +
  theme_classic() +
  ggtitle("Epithelial pseudo-bulk (limma) on log2(TPM+1): Tumor vs Control") +
  xlab("log2FC (Tumor - Control)") + ylab("-log10(P)")

ggsave(file.path(out_base, "figures", "05_v2_volcano_log2TPM.png"),
       p, width=8, height=6, dpi=320, bg="white")

saveRDS(list(mat_log2tpm = mat, mat_tpm = mat_tpm, meta = meta),
        file.path(out_base, "tables", "05_v2_epithelial_pseudobulk_log2TPM_object.rds"))

message("STEP 5 v2 done (log2TPM). Outputs:")
message(" - tables/05_v2_epithelial_limma_log2TPM_Tumor_vs_Control.csv")
message(" - figures/05_v2_volcano_log2TPM.png")
message(" - tables/05_v2_epithelial_pseudobulk_log2TPM_object.rds")
