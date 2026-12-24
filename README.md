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

## Part II: Functional Gene Enrichment Analysis

### Objective

To investigate the biological processes and molecular pathways overrepresented among differentially expressed genes in human breast cancer tissue.

### Gene Identifier Mapping

Gene symbols were mapped to standardized Entrez Gene identifiers using AnnotationDbi and org.Hs.eg.db.

Of the 54,675 original microarray probe sets, 37,390 were successfully mapped to Entrez Gene identifiers.

A single representative probe set was selected per gene based on its highest average expression, resulting in a background population of 17,657 unique genes.

### Functional Enrichment Methodology

- Converted gene symbols to Entrez Gene identifiers.
- Excluded missing and ambiguous mappings.
- Selected representative probe sets to avoid counting the same gene repeatedly.
- Established an experiment-specific background population.
- Performed Gene Ontology Biological Process enrichment using clusterProfiler.
- Performed KEGG pathway enrichment.
- Analyzed upregulated and downregulated gene lists separately.
- Applied Benjamini-Hochberg multiple testing correction with an adjusted p-value threshold of 0.05.

### Gene Ontology Enrichment Results

| Gene list | Significantly enriched GO terms |
|---|---:|
| Upregulated genes | 146 |
| Downregulated genes | 573 |

#### Upregulated Genes

![GO Upregulated](GO_upregulated_dotplot.png)

Enriched biological processes included chromosome organization, chromosome segregation, nuclear division and cell cycle phase transition.

These findings are consistent with altered proliferation-associated transcription in breast cancer tissue.

#### Downregulated Genes

![GO Downregulated](GO_downregulated_dotplot.png)

Enriched biological processes included fatty acid metabolism, lipid catabolism, carbohydrate metabolism, angiogenesis and blood vessel morphogenesis.

### KEGG Pathway Enrichment Results

#### Upregulated Genes

![KEGG Upregulated](KEGG_upregulated_dotplot.png)

Eight KEGG pathways met the enrichment significance threshold.

#### Downregulated Genes

![KEGG Downregulated](KEGG_downregulated_dotplot.png)

Several significantly enriched pathways were associated with cellular metabolism, including carbon metabolism, the citrate cycle, fatty acid degradation and pyruvate metabolism.

Additional enriched pathways included focal adhesion, AMPK signalling, FoxO signalling and PPAR signalling.

### Focused Analysis of the TCA Cycle

![TCA Cycle-Associated Genes](TCA_cycle_gene_expression.png)

Sixteen downregulated genes were associated with the KEGG citrate cycle pathway.

Selected examples include:

- CS: Citrate synthase
- ACO2: Mitochondrial aconitase
- IDH3A: Isocitrate dehydrogenase subunit
- SDHB and SDHD: Succinate dehydrogenase subunits
- PDHA1 and DLAT: Pyruvate dehydrogenase complex components
- PCK1: Cytosolic phosphoenolpyruvate carboxykinase

PCK1 exhibited the largest negative log2 fold change among the selected pathway-associated genes.

### Biological Interpretation

Functional enrichment analysis revealed differences in gene expression associated with cell proliferation, chromosome organization, cellular metabolism and tissue-related processes.

These results are consistent with transcriptional reorganization associated with breast cancer. However, enrichment of a gene set does not establish pathway activation or inhibition.

### Additional Limitations

- Some microarray probe sets could not be mapped to current gene annotations.
- Representative probe selection may influence gene-level results.
- Biological annotations and pathway databases may be incomplete.
- Enriched GO terms can overlap and are not necessarily independent.
- Bulk tissue expression differences may reflect cellular composition.
- Gene expression does not directly measure protein abundance, enzyme activity or metabolic flux.
- Findings require independent experimental validation.

### Additional R Packages

- clusterProfiler
- org.Hs.eg.db
- AnnotationDbi
- enrichplot

### Reproducing the Enrichment Analysis

Run breast_cancer_analysis.R first to generate the differential expression results CSV file.

Then install the required enrichment packages and run functional_enrichment_analysis.R.

KEGG analysis requires an internet connection and results may change as pathway annotations are updated.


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
