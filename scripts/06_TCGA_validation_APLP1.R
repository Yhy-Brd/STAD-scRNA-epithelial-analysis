suppressPackageStartupMessages({
  library(TCGAbiolinks)
  library(SummarizedExperiment)
  library(dplyr)
  library(ggplot2)
  library(survival)
  library(survminer)
})

gene_of_interest <- "LIPF"
out_dir <- "/mnt/d/bioinfo_projects/STAD_scRNA/results/figures"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

# -----------------------------
# 1) Query / Prepare
# -----------------------------
query <- GDCquery(
  project = "TCGA-STAD",
  data.category = "Transcriptome Profiling",
  data.type = "Gene Expression Quantification",
  workflow.type = "STAR - Counts"
)

# If already downloaded, GDCdownload will reuse cache
GDCdownload(query)
data <- GDCprepare(query)

# Choose an assay (TPM is nice for expression plots)
assay_to_use <- if ("tpm_unstrand" %in% assayNames(data)) "tpm_unstrand" else "unstranded"
expr <- assays(data)[[assay_to_use]]
meta <- as.data.frame(colData(data))
rd <- as.data.frame(rowData(data))

message("Using assay: ", assay_to_use)
message("Expr dim: ", paste(dim(expr), collapse=" x "))

# -----------------------------
# 2) Build gene symbol mapping
# -----------------------------
# Try common column names for gene symbols
symbol_col <- c("gene_name", "external_gene_name", "gene", "symbol")
symbol_col <- symbol_col[symbol_col %in% colnames(rd)]

if (length(symbol_col) == 0) {
  stop("No gene symbol column found in rowData. Available cols: ",
       paste(colnames(rd), collapse=", "))
}

sym <- rd[[symbol_col[1]]]
sym <- as.character(sym)

# If rownames are Ensembl IDs with version, keep them but map by sym vector
# Remove empty symbols
keep <- !is.na(sym) & sym != ""
expr <- expr[keep, , drop=FALSE]
sym  <- sym[keep]

# Handle duplicates symbols: keep the row with highest mean expression
# (simple and robust for plotting/survival)
m <- rowMeans(expr)
ord <- order(m, decreasing = TRUE)
expr <- expr[ord, , drop=FALSE]
sym  <- sym[ord]
dup <- duplicated(sym)
expr <- expr[!dup, , drop=FALSE]
sym  <- sym[!dup]

rownames(expr) <- sym

if (!(gene_of_interest %in% rownames(expr))) {
  # Helpful debug: show closest matches
  hits <- grep(gene_of_interest, rownames(expr), value = TRUE)
  stop("Gene not found after mapping: ", gene_of_interest,
       "\nClosest matches: ", paste(head(hits, 20), collapse=", "))
}

gene_expr <- as.numeric(expr[gene_of_interest, ])

# -----------------------------
# 3) Tumor vs Normal
# -----------------------------
group <- ifelse(meta$shortLetterCode == "TP", "Tumor",
         ifelse(meta$shortLetterCode == "NT", "Normal", NA))
df <- data.frame(expression = log2(gene_expr + 1), group = group)
df <- df[!is.na(df$group), ]

p1 <- ggplot(df, aes(x = group, y = expression, fill = group)) +
  geom_boxplot(outlier.alpha = 0.4) +
  theme_classic(base_size = 14) +
  scale_fill_manual(values = c("Normal" = "#3C8DFF", "Tumor" = "#E41A1C")) +
  labs(
    title = paste("TCGA-STAD:", gene_of_interest, "(Tumor vs Normal)"),
    y = paste0("log2(", assay_to_use, " + 1)"),
    x = NULL
  )

ggsave(file.path(out_dir, "06_TCGA_APLP1_expression.png"),
       p1, width = 6.2, height = 5.2, dpi = 320, bg = "white")

# -----------------------------
# 4) Survival (Tumor only)
# -----------------------------
tum_idx <- which(meta$shortLetterCode == "TP")
if (length(tum_idx) < 20) stop("Not enough tumor samples for survival? n=", length(tum_idx))

clin <- meta[tum_idx, , drop=FALSE]
expr_t <- gene_expr[tum_idx]

time <- ifelse(is.na(clin$days_to_death),
               clin$days_to_last_follow_up,
               clin$days_to_death)
status <- ifelse(clin$vital_status == "Dead", 1, 0)

surv_data <- data.frame(
  time = as.numeric(time),
  status = status,
  expression = log2(as.numeric(expr_t) + 1)
)
surv_data <- surv_data[!is.na(surv_data$time), ]

med <- median(surv_data$expression, na.rm = TRUE)
surv_data$group <- ifelse(surv_data$expression > med, "High", "Low")

fit <- survfit(Surv(time, status) ~ group, data = surv_data)

p2 <- ggsurvplot(
  fit, data = surv_data,
  pval = TRUE, risk.table = TRUE,
  palette = c("#3C8DFF", "#E41A1C"),
  title = paste("TCGA-STAD Overall Survival (Tumor) –", gene_of_interest)
)

ggsave(file.path(out_dir, "06_TCGA_APLP1_survival.png"),
       p2$plot, width = 6.6, height = 5.4, dpi = 320, bg = "white")

cat("Done. Outputs:\n",
    " - ", file.path(out_dir, "06_TCGA_LIPF_expression.png"), "\n",
    " - ", file.path(out_dir, "06_TCGA_LIPF_survival.png"), "\n", sep="")
