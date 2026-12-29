# Breast Cancer RNA-seq Analysis

## Project Overview
This project focuses on transcriptomic analysis of breast cancer using R.

## Dataset
- GEO Accession: GSE47462
- Analysis: RNA-seq gene expression analysis
- Software: R 4.5.0

## Tools and Packages
- DESeq2
- ggplot2
- pheatmap
- clusterProfiler
- org.Hs.eg.db

## Analysis Performed
- Data preprocessing and quality assessment
- Exploratory data analysis
- Differential gene expression analysis
- Sensitivity analysis
- Gene Ontology enrichment analysis

## Comparison
Early Neoplasia (EN) vs Normal breast tissue

## Results
- 1,186 significant genes in the primary analysis.
- 547 upregulated and 639 downregulated genes.
- Sensitivity analysis identified 440 significant genes.
- 434 common genes showed the same direction of change.
- GO enrichment identified significant Molecular Function and Cellular Component terms.

## Author
Nirjala Kumari
## Analysis Visualizations

### 1. Expression Boxplot
![Expression Boxplot](Expression_Boxplot.png)

### 2. PCA Plot
![PCA Plot](PCA_plot.png)

### 3. Sample Distance Heatmap
![Sample Distance Heatmap](sample_distance_heatmap.png)

### 4. Volcano Plot
![Volcano Plot](Volcano_EN_vs_Normal.png)

### 5. MA Plot
![MA Plot](MA_EN_vs_Normal.png)

### 6. GO Biological Process
![GO BP](GO_BP_Exploratory_Barplot.png)

### 7. GO Molecular Function
![GO MF](GO_MF_Barplot.png)

### 8. GO Cellular Component
![GO CC](GO_CC_Barplot.png)
