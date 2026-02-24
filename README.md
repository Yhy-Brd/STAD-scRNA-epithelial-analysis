STAD Single-Cell Transcriptomic Analysis
Epithelial Tumor-Associated Expression and Cross-Platform Validation

1. Background

Gastric adenocarcinoma (STAD) exhibits substantial cellular heterogeneity, which complicates the interpretation of bulk transcriptomic profiles. While bulk RNA-seq captures global tissue-level signals, it fails to resolve cell-type–specific transcriptional programs.

Single-cell RNA sequencing (scRNA-seq) enables high-resolution characterization of tumor-associated cellular states. However, signals identified at the single-cell level may not necessarily translate to bulk datasets due to differences in cellular composition and differentiation states.

The present study aimed to:

Identify tumor-associated transcriptional signatures within epithelial cells using scRNA-seq.

Validate candidate genes using bulk RNA-seq data from TCGA-STAD.

Assess their potential prognostic value through survival analysis.

2. Data Sources

Single-Cell Dataset

GEO accession: GSE112302

Platform: scRNA-seq

Expression matrix: TPM-based

Samples: Tumor and Control gastric tissue

Bulk Validation Dataset

TCGA-STAD

RNA-seq (STAR - Counts workflow)

Expression quantified as TPM

3. Single-Cell Analysis Workflow

The analysis was performed using Seurat (R).

3.1 Preprocessing

Quality control filtering

Dimensionality reduction (PCA)

Graph-based clustering

UMAP visualization

3.2 Cell-Type Annotation

Clusters were manually annotated based on canonical markers, identifying:

Multiple epithelial subtypes

Stromal populations

Immune cell populations

Subsequent analyses were restricted to epithelial cells to avoid confounding from non-epithelial components.

4. Pseudobulk Differential Expression

To enable robust differential expression analysis:

Epithelial cells were aggregated at the sample level (pseudobulk approach).

Expression values were transformed as log2(TPM + 1).

Linear modeling was performed using limma.

Contrast tested: Tumor – Control.

4.1 Identified Candidate Genes

The analysis revealed tumor-enriched epithelial expression for:

LIPF

ATP4A

ATP4B

APLP1

These genes exhibited positive log2 fold changes in tumor epithelial cells.

Importantly, their expression was restricted to specific epithelial subpopulations rather than uniformly distributed across all epithelial cells.

5. Cross-Platform Validation in TCGA-STAD

Bulk RNA-seq data from TCGA-STAD were analyzed to compare tumor and normal gastric tissue.

In contrast to the single-cell findings:

LIPF, APLP1, ATP4A, and ATP4B were significantly downregulated in tumor bulk tissue relative to normal samples.

This apparent discrepancy reflects differences in biological resolution:

scRNA-seq captures cell-type–specific enrichment.

Bulk RNA-seq reflects global tissue composition, including stromal and immune components.

Gastric differentiation genes may appear reduced at the tissue level due to tumor dedifferentiation.

6. Survival Analysis

Kaplan–Meier survival analysis was performed using TCGA tumor samples.

Patients were stratified into high vs low expression groups (median split).

Results:

LIPF: not statistically significant

ATP4A: not statistically significant

ATP4B: not statistically significant

APLP1: not statistically significant 

None of the tested genes demonstrated independent prognostic significance in TCGA-STAD.

7. Interpretation

This study illustrates a critical concept in transcriptomic analysis:

Single-cell and bulk RNA-seq capture different biological layers.

Single-cell data resolve subpopulation-specific tumor-associated programs.

Bulk RNA-seq integrates heterogeneous tissue signals.

Differences between platforms may reflect cellular composition rather than technical artifacts.

The absence of prognostic significance suggests that epithelial tumor-enriched genes identified at the single-cell level do not necessarily translate into clinically actionable biomarkers at the bulk tissue level.

8. Conclusions

Tumor-associated epithelial subpopulations were identified using scRNA-seq.

Candidate genes showed tumor enrichment at the single-cell level.

Bulk validation revealed opposing global trends.

No robust prognostic biomarker was identified.

The results emphasize the importance of resolution-aware transcriptomic interpretation.

9. Key Takeaways

Pseudobulk approaches improve statistical robustness in scRNA-seq analyses.

Cross-platform validation is essential before inferring clinical relevance.

Transcriptomic interpretation must account for cellular heterogeneity.

Negative results, when rigorously demonstrated, contribute meaningfully to biological understanding.
