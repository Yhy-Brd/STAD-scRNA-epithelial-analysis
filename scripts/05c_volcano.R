# scripts/05c_volcano_pro_blue.R
suppressPackageStartupMessages({
  library(ggplot2)
  library(ggrepel)
  library(readr)
})

in_csv <- "/mnt/d/bioinfo_projects/STAD_scRNA/results/tables/05_epithelial_limma_Tumor_vs_Control.csv"
out_png <- "/mnt/d/bioinfo_projects/STAD_scRNA/results/figures/05c_volcano_epithelial_limma_PRO_blue.png"

tt <- read_csv(in_csv, show_col_types = FALSE)

# thresholds
fdr_thr <- 0.05
lfc_thr <- 0.5

tt$neglog10P <- -log10(tt$P.Value + 1e-300)

tt$status <- "NS"
tt$status[tt$adj.P.Val < fdr_thr & tt$logFC >=  lfc_thr] <- "UP"
tt$status[tt$adj.P.Val < fdr_thr & tt$logFC <= -lfc_thr] <- "DOWN"
tt$status <- factor(tt$status, levels = c("NS","DOWN","UP"))

# label top genes among significant (by adj p)
lab_df <- tt[tt$adj.P.Val < fdr_thr & abs(tt$logFC) >= lfc_thr, ]
lab_df <- lab_df[order(lab_df$adj.P.Val), ]
lab_df <- head(lab_df, 12)

p <- ggplot(tt, aes(x = logFC, y = neglog10P, color = status)) +
  geom_point(alpha = 0.7, size = 1.4) +
  geom_vline(xintercept = c(-lfc_thr, lfc_thr), linetype = "dashed", linewidth = 0.4) +
  geom_hline(yintercept = -log10(0.05), linetype = "dashed", linewidth = 0.4) +
  ggrepel::geom_text_repel(
    data = lab_df,
    aes(label = gene),
    size = 3.2,
    max.overlaps = 50,
    box.padding = 0.4
  ) +
  scale_color_manual(values = c(
    "NS" = "grey70",
    "DOWN" = "#6baed6",  # blue light
    "UP" = "#E41A1C"     # Red
  )) +
  theme_classic(base_size = 14) +
  labs(
    title = "Epithelial pseudo-bulk (limma): Tumor vs Control",
    x = "logFC (Tumor - Control)",
    y = "-log10(P)"
  ) +
  theme(legend.title = element_blank())

ggsave(out_png, p, width = 9, height = 7, dpi = 320, bg = "white")
cat(" Saved:", out_png, "\n")
