# install.packages("BiocManager")
# BiocManager::install(c("GEOquery", "limma"))
# install.packages(c("ggplot2", "pheatmap", "dplyr"))
library(GEOquery)
library(limma)
library(ggplot2)
library(pheatmap)
library(dplyr)
# Download breast cancer gene expression data
gse <- getGEO("GSE42568", GSEMatrix = TRUE)
length(gse)
dataset <- gse[[1]]
dataset

# Extract gene expression measurements

library(SummarizedExperiment)

expression_matrix <- assay(dataset)
dim(expression_matrix)
expression_matrix[1:5, 1:5]
# Extract sample metadata

metadata <- as.data.frame(colData(dataset))
colnames(metadata)
table(metadata$tissue.ch1)
# Step 6: Exploratory data analysis

# Assign colours to sample groups
sample_colors <- ifelse(
  group == "Normal", "steelblue", "tomato"
)

# Visualize expression distributions
boxplot(
  expression_matrix,
  col = sample_colors,
  outline = FALSE,
  xaxt = "n",
  main = "Gene Expression Distribution Across Samples",
  xlab = "Tissue Samples",
  ylab = "Log2 Expression"
)

legend(
  "topright",
  legend = c("Normal", "Cancer"),
  fill = c("steelblue", "tomato"),
  bty = "n"
)
# Define experimental and control groups

group <- factor(
  metadata$tissue.ch1,
  levels = c("normal breast", "breast cancer"),
  labels = c("Normal", "Cancer")
)

table(group)
# Verify sample alignment

identical(colnames(expression_matrix), rownames(metadata))
# Extract gene annotation information

gene_annotation <- as.data.frame(rowData(dataset))
colnames(gene_annotation)
# Check for missing values

sum(is.na(expression_matrix))
sum(is.na(group))
# Inspect expression value distribution

summary(as.vector(expression_matrix))
# Perform principal component analysis

pca <- prcomp(
  t(expression_matrix),
  center = TRUE,
  scale. = FALSE
)
# Create a data frame of PCA scores

pca_data <- data.frame(
  PC1 = pca$x[, 1],
  PC2 = pca$x[, 2],
  Group = group
)

head(pca_data)
variance_explained <- 100 * pca$sdev^2 /
  sum(pca$sdev^2)

library(ggplot2)

pca_plot <- ggplot(
  pca_data,
  aes(x = PC1, y = PC2, color = Group)
) +
  geom_point(size = 3, alpha = 0.8) +
  scale_color_manual(
    values = c("Normal" = "steelblue",
               "Cancer" = "tomato")
  ) +
  labs(
    title = "PCA of Breast Cancer Gene Expression",
    x = paste0("PC1 (",
               round(variance_explained[1], 1), "%)"),
    y = paste0("PC2 (",
               round(variance_explained[2], 1), "%)")
  ) +
  theme_minimal()

print(pca_plot)
ggsave(
  "PCA_plot.png",
  plot = pca_plot,
  width = 8,
  height = 6,
  dpi = 300
)
# Step 7: Differential gene expression analysis

library(limma)

# Create a design matrix
design <- model.matrix(~ group)

head(design)
# Fit a linear model to each probe set

fit <- lmFit(expression_matrix, design)
# Moderate variance estimates

fit <- eBayes(fit)
# Extract differential expression results

results <- topTable(
  fit,
  coef = "groupCancer",
  number = Inf,
  adjust.method = "BH"
)

head(results)
# Add probe IDs and gene annotations

results$Probe_ID <- rownames(results)

results$Gene <- gene_annotation$Gene.Symbol[
  match(results$Probe_ID, gene_annotation$ID)
]

head(results)
# Classify differential expression results

results$Status <- "Not significant"

results$Status[
  results$adj.P.Val < 0.05 &
    results$logFC >= 1
] <- "Upregulated"

results$Status[
  results$adj.P.Val < 0.05 &
    results$logFC <= -1
] <- "Downregulated"

table(results$Status)
# Examine the top 10 results

head(
  results[, c("Gene", "logFC", "adj.P.Val", "Status")],
  10
)
write.csv(
  results,
  "differential_expression_results.csv",
  row.names = FALSE
)
table(results$Status)
head(results[, c("Gene", "logFC", "adj.P.Val", "Status")], 10)

# Step 8: Generate volcano plot

volcano_plot <- ggplot(
  results,
  aes(
    x = logFC,
    y = -log10(pmax(adj.P.Val, .Machine$double.xmin)),
    color = Status
  )
) +
  geom_point(alpha = 0.5, size = 1.2) +
  scale_color_manual(
    values = c(
      "Upregulated" = "tomato",
      "Downregulated" = "steelblue",
      "Not significant" = "grey75"
    )
  ) +
  geom_vline(
    xintercept = c(-1, 1),
    linetype = "dashed"
  ) +
  geom_hline(
    yintercept = -log10(0.05),
    linetype = "dashed"
  ) +
  labs(
    title = "Differential Gene Expression in Breast Cancer",
    x = "Log2 Fold Change",
    y = "-Log10 Adjusted P-value",
    color = "Expression Status"
  ) +
  theme_minimal()

print(volcano_plot)

ggsave(
  "volcano_plot.png",
  plot = volcano_plot,
  width = 8,
  height = 6,
  dpi = 300
)
install.packages("ggrepel")
library(ggrepel)

# Select the top upregulated and downregulated genes

top_up <- results %>%
  filter(
    Status == "Upregulated",
    !is.na(Gene),
    Gene != "",
    !grepl("///", Gene, fixed = TRUE)
  ) %>%
  arrange(adj.P.Val) %>%
  distinct(Gene, .keep_all = TRUE) %>%
  slice_head(n = 5)

top_down <- results %>%
  filter(
    Status == "Downregulated",
    !is.na(Gene),
    Gene != "",
    !grepl("///", Gene, fixed = TRUE)
  ) %>%
  arrange(adj.P.Val) %>%
  distinct(Gene, .keep_all = TRUE) %>%
  slice_head(n = 5)

top_genes <- bind_rows(top_up, top_down)

top_genes[, c("Gene", "logFC", "adj.P.Val")]

# Add gene labels to volcano plot

labelled_volcano <- volcano_plot +
  geom_text_repel(
    data = top_genes,
    aes(label = Gene),
    size = 3.5,
    color = "black",
    max.overlaps = Inf,
    box.padding = 0.5,
    seed = 42
  )

print(labelled_volcano)

ggsave(
  "labelled_volcano_plot.png",
  plot = labelled_volcano,
  width = 10,
  height = 7,
  dpi = 300
)
table(results$Status)

# Select top differentially expressed probe sets

heatmap_up <- results %>%
  filter(
    Status == "Upregulated",
    !is.na(Gene),
    Gene != "",
    !grepl("///", Gene, fixed = TRUE)
  ) %>%
  arrange(adj.P.Val) %>%
  distinct(Gene, .keep_all = TRUE) %>%
  slice_head(n = 15)

heatmap_down <- results %>%
  filter(
    Status == "Downregulated",
    !is.na(Gene),
    Gene != "",
    !grepl("///", Gene, fixed = TRUE)
  ) %>%
  arrange(adj.P.Val) %>%
  distinct(Gene, .keep_all = TRUE) %>%
  slice_head(n = 15)

heatmap_genes <- bind_rows(
  heatmap_up,
  heatmap_down
)

heatmap_matrix <- expression_matrix[
  heatmap_genes$Probe_ID, 
]

rownames(heatmap_matrix) <- paste(
  heatmap_genes$Gene,
  heatmap_genes$Probe_ID,
  sep = " | "
)
annotation_col <- data.frame(
  Tissue = group
)

rownames(annotation_col) <- colnames(
  expression_matrix
)

library(pheatmap)

pheatmap(
  heatmap_matrix,
  scale = "row",
  cluster_rows = TRUE,
  cluster_cols = TRUE,
  annotation_col = annotation_col,
  annotation_colors = list(
    Tissue = c(
      Normal = "steelblue",
      Cancer = "tomato"
    )
  ),
  color = colorRampPalette(
    c("navy", "white", "firebrick3")
  )(100),
  show_colnames = FALSE,
  fontsize_row = 8,
  main = "Top Differentially Expressed Probe Sets",
  filename = "gene_expression_heatmap.png",
  width = 13,
  height = 8
)
write.csv(
  top_genes,
  "top_differentially_expressed_genes.csv",
  row.names = FALSE
)
capture.output(
  sessionInfo(),
  file = "session_info.txt"
)
file.exists("gene_expression_heatmap.png")
list.files()
table(results$Status)
getwd()
file.exists("breast_cancer_analysis.R")
