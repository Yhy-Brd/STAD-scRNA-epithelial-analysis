# scripts/01_import_GSE112302_TPM.R
suppressPackageStartupMessages({
  library(data.table)
  library(Matrix)
  library(Seurat)
  library(stringr)
})

in_dir <- "/mnt/d/bioinfo_projects/STAD_scRNA/data/raw"
out_dir <- "/mnt/d/bioinfo_projects/STAD_scRNA/results/objects"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

files <- list.files(in_dir, pattern = "expression_TPM\\.txt\\.gz$", full.names = TRUE)
stopifnot(length(files) > 0)

parse_meta <- function(fn) {
  # GSM3067368_GAS14_C_B1_expression_TPM.txt.gz
  b <- basename(fn)
  b <- sub("_expression_TPM\\.txt\\.gz$", "", b)
  parts <- strsplit(b, "_")[[1]]
  data.frame(
    gsm = parts[1],
    patient_id = parts[2],
    condition = ifelse(parts[3] == "T", "Tumor", "Control"),
    batch = parts[4],
    sample_id = paste(parts[2], parts[3], parts[4], sep = "_"),
    stringsAsFactors = FALSE
  )
}

# robust numeric conversion: keep digits, dot, minus, exponent; else NA -> 0
to_numeric_safe <- function(x) {
  x <- as.character(x)
  x <- gsub(",", ".", x, fixed = TRUE)
  x <- gsub("[^0-9eE\\+\\-\\.]", "", x)      # remove junk
  suppressWarnings(as.numeric(x))
}

read_wide_tpm <- function(f) {
  # Many GEO "TPM matrices" are whitespace-separated even if described as tab
  dt <- fread(cmd = paste("zcat", shQuote(f)),
              header = TRUE,
              sep = "auto",
              data.table = TRUE,
              showProgress = FALSE)

  # first column = gene symbol
  gene_col <- names(dt)[1]
  genes <- dt[[gene_col]]

  # remove gene column
  dt_mat <- dt[, -1, with = FALSE]

  # convert all to numeric safely, replace NA with 0
  for (j in seq_len(ncol(dt_mat))) {
    dt_mat[[j]] <- to_numeric_safe(dt_mat[[j]])
  }
  mat <- as.matrix(dt_mat)
  mat[is.na(mat)] <- 0
  rownames(mat) <- genes

  # Ensure unique gene names (Seurat requires unique rownames)
  rownames(mat) <- make.unique(rownames(mat))

  # columns = cells; make unique just in case
  colnames(mat) <- make.unique(colnames(mat))

  # sparse
  Matrix(mat, sparse = TRUE)
}

objs <- list()

for (f in files) {
  meta <- parse_meta(f)
  message("Importing: ", basename(f), " | sample_id=", meta$sample_id)

  mat <- read_wide_tpm(f)

  # Note: these are TPM, not raw counts. Still OK for clustering/markers with transparency.
  seu <- CreateSeuratObject(counts = mat, project = "GSE112302_TPM",
                            min.cells = 1, min.features = 0)

  seu$sample_id <- meta$sample_id
  seu$gsm <- meta$gsm
  seu$patient_id <- meta$patient_id
  seu$condition <- meta$condition
  seu$batch <- meta$batch

  objs[[meta$sample_id]] <- seu
}

merged <- if (length(objs) == 1) objs[[1]] else merge(objs[[1]], y = objs[-1], add.cell.ids = names(objs))

# percent.mt if gene symbols use MT-
merged[["percent.mt"]] <- PercentageFeatureSet(merged, pattern = "^MT-")

saveRDS(merged, file.path(out_dir, "01_seurat_TPM_merged.rds"))
message("Saved: ", file.path(out_dir, "01_seurat_TPM_merged.rds"))
