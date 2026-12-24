# Differential Gene Expression Analysis in Breast Cancer

**Author:** Naomi Kaplan

## Project Overview

This bioinformatics project investigates differences in gene expression between human breast cancer tissue and normal breast tissue using publicly available microarray data and statistical analysis in R.

The objective is to identify differentially expressed genes and explore their biological relevance to cancer-associated cellular processes.

## Research Question

Which genes are significantly upregulated or downregulated in breast cancer tissue compared with normal breast tissue?

## Dataset

- Source: NCBI Gene Expression Omnibus (GEO)
- Accession: GSE42568
- Organism: Homo sapiens
- Technology: Affymetrix microarray
- Total samples: 121
- Breast cancer samples: 104
- Normal breast samples: 17
- Microarray probe sets: 54,675

The original expression data were processed using GC-RMA and provided on a log2 scale.

Dataset: https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE42568

## Methodology

1. Retrieved gene expression data using GEOquery.
2. Extracted expression measurements, sample metadata and gene annotations.
3. Verified sample alignment and checked for missing values.
4. Performed exploratory data analysis and principal component analysis (PCA).
5. Conducted differential expression analysis using limma.
6. Applied empirical Bayes moderation and Benjamini-Hochberg multiple testing correction.
7. Classified differentially expressed probe sets using an adjusted p-value below 0.05 and an absolute log2 fold change of at least 1.
8. Generated volcano plots and a hierarchically clustered heatmap.

## Results

A total of 54,675 microarray probe sets were analyzed.

| Expression status | Probe sets |
|---|---:|
| Upregulated | 3,386 |
| Downregulated | 3,085 |
| Did not meet both thresholds | 48,204 |
| Total meeting differential expression criteria | 6,471 |

Approximately 11.84% of the tested probe sets met both significance and fold-change thresholds.

### Principal Component Analysis

![PCA Plot](PCA_plot.png)

PCA revealed partial separation between normal and breast cancer samples, primarily along PC1. The first two principal components explained approximately 27.5% of total expression variation.

### Differential Expression Volcano Plot

![Volcano Plot](labelled_volcano_plot.png)

The volcano plot illustrates the direction, magnitude and statistical significance of differential expression.

Selected upregulated genes included XPO1, DSP and ESRP1, while selected downregulated genes included PDE3B and FHL1.

### Hierarchical Clustering and Heatmap

![Expression Heatmap](gene_expression_heatmap.png)

A heatmap of 30 selected differentially expressed probe sets demonstrated distinct expression patterns across many cancer and normal tissue samples.

## Biological Interpretation

Several identified genes are associated with important cellular processes:

- XPO1: Nuclear export and cell cycle-related regulation.
- DSP: Desmosomal cell adhesion.
- ESRP1: Alternative RNA splicing in epithelial cells.
- PDE3B: Cyclic AMP signalling and metabolic regulation.

These findings provide starting points for investigating molecular differences between breast cancer and normal breast tissue.

## Limitations

- The dataset contains unequal numbers of normal and cancer samples.
- Differences in tissue composition, tumour heterogeneity and potential confounding factors may influence expression patterns.
- The model compares tissue groups without adjustment for additional clinical covariates.
- Multiple microarray probe sets may correspond to the same gene.
- Differential expression does not establish causation.
- The selected-feature heatmap provides descriptive visualization rather than independent validation.
- Further validation using independent datasets is required.

## Tools and R Packages

- R and RStudio
- BiocManager
- GEOquery
- SummarizedExperiment
- limma
- ggplot2
- dplyr
- pheatmap
- ggrepel

## Reproducibility

Download or clone this repository, open the RStudio project, install the required packages and run `breast_cancer_analysis.R`.

The analysis retrieves the publicly available dataset directly from NCBI GEO. R session and package version information are provided in `session_info.txt`.

## Acknowledgements

This educational bioinformatics project uses publicly available data contributed by the original GSE42568 study researchers and distributed through NCBI GEO.
