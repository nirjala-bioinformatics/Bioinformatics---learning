# RNA-seq Breast Cancer Project

# Step 1: Project information

project_name <- "Breast Cancer RNA-seq Analysis"

print(project_name)

# Step 2: Check R version

R.version.string

# Step 3: Check working directory

getwd()

# Step 1: Check data file

file_path <- "data/GSE47462_Raw_counts_Refseq_genes.txt.gz"

file.exists(file_path)

# Step 2: Import raw count data

counts <- read.delim(
  file_path,
  header = TRUE,
  check.names = FALSE
)

# View first 6 rows

head(counts)

# Number of rows and columns

dim(counts)

# Column names

colnames(counts)

# First few rows

head(counts)



# Extract sample names
sample_names <- colnames(counts)[-1]

# Extract biological groups
groups <- sub(
  ".*_(normal|EN|DCIS|IDC)$",
  "\\1",
  sample_names
)

# Count samples in each group
table(groups)


# Extract patient IDs from sample names
patient_id <- sub(
  ".*_(Breast_[0-9]+)_.*",
  "\\1",
  sample_names
)

# Create sample information table
sample_info <- data.frame(
  Sample = sample_names,
  Patient = patient_id,
  Group = groups
)

# Patient-wise group distribution
table(sample_info$Patient, sample_info$Group)


# Check data types
str(counts)

# Check whether count values are integers
count_matrix <- counts[, -1]

all(sapply(count_matrix, is.numeric))

all(as.matrix(count_matrix) == 
      round(as.matrix(count_matrix)))

# Check duplicate gene symbols
sum(duplicated(counts$symbol))

# Check missing gene symbols
sum(is.na(counts$symbol))

# Check total reads in each sample
colSums(count_matrix)[1:10]


# Check missing values in count matrix
sum(is.na(count_matrix))

# Check negative values
any(count_matrix < 0)

# Check minimum and maximum count
range(as.matrix(count_matrix))

# Summary of total counts across all 72 samples
summary(colSums(count_matrix))

# Identify samples with lowest and highest total counts
sort(colSums(count_matrix))[1:5]
sort(colSums(count_matrix), decreasing = TRUE)[1:5]


# Create a table of sample-wise total counts
library_data <- data.frame(
  Sample = sample_names,
  Group = groups,
  Total_Counts = colSums(count_matrix)
)

# Boxplot of library sizes across groups
boxplot(
  Total_Counts ~ Group,
  data = library_data,
  main = "Library Size Distribution Across Groups",
  xlab = "Sample Group",
  ylab = "Total Raw Counts",
  col = "lightblue",
  las = 1
)


boxplot(
  Total_Counts ~ Group,
  data = library_data,
  log = "y",
  main = "Library Size Distribution (Log10 Scale)",
  xlab = "Sample Group",
  ylab = "Total Counts (Log10 Scale)",
  col = "lightblue",
  las = 1
)

# Increase left margin
par(mar = c(5, 8, 4, 2) + 0.1)

boxplot(
  Total_Counts ~ Group,
  data = library_data,
  log = "y",
  main = "Library Size Distribution (Log10 Scale)",
  xlab = "Sample Group",
  ylab = "Total Raw Counts",
  col = "lightblue",
  las = 1
)

# Increase left margin and bottom margin
par(mar = c(5, 10, 4, 2))

boxplot(
  Total_Counts ~ Group,
  data = library_data,
  log = "y",
  main = "Library Size Distribution",
  xlab = "Sample Group",
  ylab = "Total Raw Counts",
  col = "lightblue",
  las = 1,
  cex.lab = 0.9,
  cex.axis = 0.8
)

# Arrange samples by total counts
library_data[order(library_data$Total_Counts), ]

# Display only sample name, group and total counts
library_data[order(library_data$Total_Counts), ]

barplot(
  library_data$Total_Counts,
  names.arg = library_data$Sample,
  las = 2,
  cex.names = 0.5,
  col = "lightblue",
  main = "Library Size Across 72 Samples",
  ylab = "Total Raw Counts",
  xlab = "Samples"
)

barplot(
  library_data$Total_Counts,
  names.arg = 1:nrow(library_data),
  las = 1,
  cex.names = 0.7,
  col = "skyblue3",
  border = "white",
  main = "Library Size Across 72 Samples",
  ylab = "Total Raw Counts",
  xlab = "Sample Number"
)
head(library_data[, c("Sample", "Group", "Total_Counts")], 10)

group_colors <- c(
  normal = "steelblue",
  EN = "orange",
  DCIS = "purple",
  IDC = "darkgreen"
)

barplot(
  library_data$Total_Counts,
  names.arg = 1:nrow(library_data),
  col = group_colors[library_data$Group],
  border = NA,
  las = 1,
  cex.names = 0.7,
  main = "Library Size Across 72 Samples",
  xlab = "Sample Number",
  ylab = "Total Raw Counts"
)

legend(
  "topleft",
  legend = names(group_colors),
  fill = group_colors,
  cex = 0.8
)


par(mar = c(5, 6, 4, 2))

barplot(
  library_data$Total_Counts / 1000000,
  names.arg = 1:nrow(library_data),
  col = group_colors[library_data$Group],
  border = NA,
  las = 1,
  cex.names = 0.7,
  yaxt = "n",
  main = "Library Size Across 72 Samples",
  xlab = "Sample Number",
  ylab = "Total Counts (Millions)"
)

axis(2, at = seq(0, 9, by = 1), las = 1)

legend(
  "topleft",
  legend = names(group_colors),
  fill = group_colors,
  cex = 0.8
)

# Count how many genes have zero counts in all samples
sum(rowSums(count_matrix) == 0)

# Count genes having at least 1 read in total
sum(rowSums(count_matrix) >= 1)

# Count genes having at least 10 reads in total
sum(rowSums(count_matrix) >= 10)

head(library_data[order(library_data$Total_Counts), ], 10)

# Number of genes with at least 1 read in each sample
detected_genes <- colSums(count_matrix > 0)

# Create a table
detection_data <- data.frame(
  Sample = sample_names,
  Group = groups,
  Detected_Genes = detected_genes
)

# Show 10 samples with lowest detected genes
head(detection_data[order(detection_data$Detected_Genes), ], 10)

boxplot(
  Detected_Genes ~ Group,
  data = detection_data,
  col = c("lightblue", "orange", "purple", "lightgreen"),
  main = "Detected Genes Across Sample Groups",
  xlab = "Sample Group",
  ylab = "Number of Detected Genes",
  las = 1
)

head(library_data[order(library_data$Total_Counts), ], 10)

# Check repeated samples within each patient and group

sample_info[
  sample_info$Patient %in% c("Breast_022", "Breast_024"),
]

tail(library_data[order(library_data$Total_Counts), ], 10)
getwd()
file_path <- "data/GSE47462_Raw_counts_Refseq_genes.txt.gz"

file.exists(file_path)
counts <- read.delim(
  file_path,
  header = TRUE,
  check.names = FALSE
)

dim(counts)

# Separate gene counts from gene symbols
count_matrix <- counts[, -1]

# Extract sample names
sample_names <- colnames(count_matrix)

# Extract sample groups
groups <- sub(".*_(normal|EN|DCIS|IDC)$", "\\1", sample_names)

# Extract patient IDs
patient_id <- sub(
  ".*_(Breast_[0-9]+)_.*",
  "\\1",
  sample_names
)

# Create sample information
sample_info <- data.frame(
  Sample = sample_names,
  Patient = patient_id,
  Group = groups
)

# Calculate total counts per sample
library_data <- data.frame(
  Sample = sample_names,
  Group = groups,
  Total_Counts = colSums(count_matrix)
)
patient_id <- sub(
  ".*_(Breast_[0-9]+)_.*",
  "\\1",
  sample_names
)


sample_info <- data.frame(
  Sample = sample_names,
  Patient = patient_id,
  Group = groups
)

library_data <- data.frame(
  Sample = sample_names,
  Group = groups,
  Total_Counts = colSums(count_matrix)
)


tail(library_data[order(library_data$Total_Counts), ], 10)

barplot(
  library_data$Total_Counts,
  names.arg = library_data$Sample,
  las = 2,
  cex.names = 0.5,
  col = "lightblue",
  main = "Library Size Across 72 Samples",
  ylab = "Total Raw Counts",
  xlab = "Samples"
)


detected_genes <- colSums(count_matrix > 0)

detected_data <- data.frame(
  Sample = sample_names,
  Group = groups,
  Detected_Genes = detected_genes
)

head(detected_data)
summary(detected_data$Detected_Genes)

aggregate(
  Detected_Genes ~ Group,
  data = detected_data,
  FUN = summary
)

boxplot(
  Detected_Genes ~ Group,
  data = detected_data,
  col = "light green",
  main = "Detected Genes Across Sample Groups",
  xlab = "Sample Groups",
  ylab = "Number of Detected Genes",
  las = 1
)

boxplot(
  log10(count_matrix + 1),
  las = 2,
  outline = FALSE,
  col = "lightblue",
  main = "Gene Expression Distribution Across Samples",
  ylab = "Log10(Raw Counts + 1)",
  xlab = "Samples",
  cex.axis = 0.5
)


summary(log10(as.matrix(count_matrix) + 1))

file_path <- "data/GSE47462_Raw_counts_Refseq_genes.txt.gz"

counts <- read.delim(
  file_path,
  header = TRUE,
  check.names = FALSE
)

count_matrix <- counts[, -1]

sample_names <- colnames(count_matrix)

groups <- sub(".*_(normal|EN|DCIS|IDC)$", "\\1", sample_names)

patient_id <- sub(
  ".*_(Breast_[0-9]+)_.*",
  "\\1",
  sample_names
)

sample_info <- data.frame(
  Sample = sample_names,
  Patient = patient_id,
  Group = groups
)

library_data <- data.frame(
  Sample = sample_names,
  Group = groups,
  Total_Counts = colSums(count_matrix)
)
dim(count_matrix)

library_data <- data.frame(
  Sample = sample_names,
  Group = groups,
  Total_Counts = colSums(count_matrix)
)

dim(count_matrix)

summary(log10(as.matrix(count_matrix) + 1))

boxplot(
  log10(as.matrix(count_matrix) + 1),
  las = 2,
  outline = FALSE,
  col = "lightblue",
  main = "Gene Expression Distribution Across Samples",
  ylab = "Log10(Raw Counts + 1)",
  xlab = "Samples",
  cex.axis = 0.5
)


# Check sample names and their order
identical(colnames(count_matrix), sample_info$Sample)
table(sample_info$Group)
#Patient aur disease group
table(sample_info$Patient)

table(sample_info$Patient, sample_info$Group)

# Identify patients having multiple samples in the same group
repeated_samples <- sample_info[
  duplicated(sample_info[c("Patient", "Group")]) |
    duplicated(sample_info[c("Patient", "Group")], fromLast = TRUE),
]

repeated_samples <- sample_info[
  duplicated(sample_info[c("Patient", "Group")]) |
    duplicated(sample_info[c("Patient", "Group")], fromLast = TRUE),
]

print(repeated_samples)

repeated_samples$Sample
repeated_samples[order(repeated_samples$Patient, repeated_samples$Group), ]
repeated_samples$Sample

head(library_data)
head(sample_info)

sample_info$Diagnosis <- ifelse(
  sample_info$Group %in% c("DCIS", "IDC"),
  "Cancer",
  sample_info$Group
)

complete_patients <- c(
  "Breast_003", "Breast_006", "Breast_007",
  "Breast_009", "Breast_010", "Breast_013",
  "Breast_014", "Breast_015", "Breast_017",
  "Breast_018", "Breast_019", "Breast_020",
  "Breast_021", "Breast_022", "Breast_024"
)

subset(sample_info, Patient %in% complete_patients)

repeated_samples

depth_info <- data.frame(
  Sample = c(
    "STT5754_Breast_022_EN",
    "STT5756_Breast_022_normal",
    "STT5758_Breast_022_IDC",
    "STT5761_Breast_022_normal",
    "STT5763_Breast_022_IDC",
    "STT5828_Breast_024_normal",
    "STT5829_Breast_024_EN",
    "STT5830_Breast_024_EN",
    "STT5831_Breast_024_normal",
    "STT6088_Breast_022_EN"
  ),
  Unique_Reads = c(
    4593440, 13787001, 12073389, 11325703, 7820296,
    7572517, 11439745, 10565706, 8870163, 4562884
  )
)
table(sample_info$Patient, sample_info$Diagnosis)

merge(repeated_samples, depth_info, by = "Sample")


repeated_diagnosis <- sample_info[
  duplicated(sample_info[c("Patient", "Diagnosis")]) |
    duplicated(sample_info[c("Patient", "Diagnosis")],
               fromLast = TRUE),
]

repeated_diagnosis


table(repeated_diagnosis$Patient,
      repeated_diagnosis$Diagnosis)

cancer_depth <- data.frame(
  Sample = c(
    "STT5462_Breast_007_DCIS",
    "STT5463_Breast_007_IDC",
    "STT5669_Breast_020_DCIS",
    "STT5670_Breast_020_IDC",
    "STT5750_Breast_021_DCIS",
    "STT5751_Breast_021_IDC"
  ),
  Unique_Reads = c(
    3280028, 3877651,
    4293618, 6238793,
    9045539, 8485568
  )
)

merge(repeated_diagnosis[
  repeated_diagnosis$Patient %in%
    c("Breast_007", "Breast_020", "Breast_021"),
], cancer_depth, by = "Sample")

table(sample_info$Patient, sample_info$Diagnosis)

selected_special <- c(
  "STT5463_Breast_007_IDC",
  "STT5670_Breast_020_IDC",
  "STT5750_Breast_021_DCIS",
  "STT5754_Breast_022_EN",
  "STT5756_Breast_022_normal",
  "STT5758_Breast_022_IDC",
  "STT5761_Breast_022_normal",
  "STT5763_Breast_022_IDC",
  "STT6088_Breast_022_EN",
  "STT5831_Breast_024_normal",
  "STT5829_Breast_024_EN"
)

selected_special

sample_info[sample_info$Sample %in% selected_special, ]

sample_info[grepl("Breast_022|Breast_024", sample_info$Sample), ]

depth_info[grepl("Breast_024", depth_info$Sample), ]

depth_info[grepl("Breast_022", depth_info$Sample), ]

sample_info[, c("Sample", "Patient", "Group", "Diagnosis")]

selected_samples <- c(
  # Breast 003
  "STT5439_Breast_003_normal",
  "STT5440_Breast_003_EN",
  "STT5437_Breast_003_DCIS",
  
  # Breast 006
  "STT5451_Breast_006_normal",
  "STT5449_Breast_006_EN",
  "STT5450_Breast_006_DCIS",
  
  # Breast 007
  "STT5466_Breast_007_normal",
  "STT5465_Breast_007_EN",
  "STT5463_Breast_007_IDC",
  
  # Breast 009
  "STT5475_Breast_009_normal",
  "STT5476_Breast_009_EN",
  "STT5477_Breast_009_IDC",
  
  # Breast 010
  "STT5502_Breast_010_normal",
  "STT5503_Breast_010_EN",
  "STT5504_Breast_010_DCIS",
  
  # Breast 013
  "STT5570_Breast_013_normal",
  "STT5571_Breast_013_EN",
  "STT5572_Breast_013_IDC",
  
  # Breast 014
  "STT5573_Breast_014_normal",
  "STT5574_Breast_014_EN",
  "STT5575_Breast_014_IDC",
  
  # Breast 015
  "STT5576_Breast_015_normal",
  "STT5577_Breast_015_EN",
  "STT5578_Breast_015_IDC",
  
  # Breast 017
  "STT5611_Breast_017_normal",
  "STT5612_Breast_017_EN",
  "STT5613_Breast_017_DCIS",
  
  # Breast 018
  "STT5620_Breast_018_normal",
  "STT5619_Breast_018_EN",
  "STT5618_Breast_018_DCIS",
  
  # Breast 019
  "STT5617_Breast_019_normal",
  "STT5616_Breast_019_EN",
  "STT5614_Breast_019_IDC",
  
  # Breast 020
  "STT5668_Breast_020_normal",
  "STT5667_Breast_020_EN",
  "STT5670_Breast_020_IDC",
  
  # Breast 021
  "STT5749_Breast_021_normal",
  "STT5747_Breast_021_EN",
  "STT5750_Breast_021_DCIS",
  
  # Breast 022: two candidate cases
  "STT5756_Breast_022_normal",
  "STT5754_Breast_022_EN",
  "STT5758_Breast_022_IDC",
  "STT5761_Breast_022_normal",
  "STT6088_Breast_022_EN",
  "STT5763_Breast_022_IDC",
  
  # Breast 024
  "STT5831_Breast_024_normal",
  "STT5829_Breast_024_EN",
  "STT5825_Breast_024_IDC"
)

length(selected_samples)

setdiff(selected_samples, sample_info$Sample)

selected_info <- sample_info[
  match(selected_samples, sample_info$Sample),
]

table(selected_info$Diagnosis)

table(selected_info$Patient, selected_info$Diagnosis)

write.csv(
  selected_info,
  "results/selected_48_candidate_samples.csv",
  row.names = FALSE
)

selected_info[grepl("Breast_022|Breast_024", selected_info$Sample),
              c("Sample", "Patient", "Group", "Diagnosis")]

selected_counts <- count_matrix[, selected_info$Sample]


dim(selected_counts)

identical(colnames(selected_counts), selected_info$Sample)

keep_genes <- rowSums(selected_counts >= 10) >= 2
filtered_counts <- selected_counts[keep_genes, ]

dim(filtered_counts)

"DESeq2" %in% rownames(installed.packages())

library(DESeq2)

col_data <- data.frame(
  row.names = selected_info$Sample,
  Diagnosis = factor(selected_info$Diagnosis)
)

head(col_data)

dds <- DESeqDataSetFromMatrix(
  countData = filtered_counts,
  colData = col_data,
  design = ~ Diagnosis
)

#summary
dds
col_data$Patient <- selected_info$Patient

head(col_data)

table(col_data$Patient, col_data$Diagnosis)

dds <- DESeqDataSetFromMatrix(
  countData = filtered_counts,
  colData = col_data,
  design = ~ Patient + Diagnosis
)

col_data$Patient <- factor(col_data$Patient)
col_data$Diagnosis <- factor(col_data$Diagnosis)

col_data$Patient <- factor(col_data$Patient)
col_data$Diagnosis <- factor(col_data$Diagnosis)

dds <- DESeqDataSetFromMatrix(
  countData = filtered_counts,
  colData = col_data,
  design = ~ Patient + Diagnosis
)

design(dds)

dds$Diagnosis <- relevel(dds$Diagnosis, ref = "normal")
levels(dds$Diagnosis)
dds <- DESeq(dds)
normalized_counts <- counts(dds, normalized = TRUE)
dim(normalized_counts)

normalized_counts[1:6, 1:5]

res_EN <- results(
  dds,
  contrast = c("Diagnosis", "EN", "normal")
)
res_EN <- results(
  dds,
  contrast = c("Diagnosis", "EN", "normal")
)

library(DESeq2)
ls()
selected_info <- read.csv(
  "results/selected_48_candidate_samples.csv"
)

dim(selected_info)
selected_counts <- count_matrix[, selected_info$Sample]
dim(selected_counts)

keep_genes <- rowSums(selected_counts >= 10) >= 2

filtered_counts <- selected_counts[keep_genes, ]
dim(filtered_counts)
col_data <- data.frame(
  row.names = selected_info$Sample,
  Diagnosis = factor(selected_info$Diagnosis),
  Patient = factor(selected_info$Patient)
)
head(col_data)

table(col_data$Diagnosis)

dds <- DESeqDataSetFromMatrix(
  countData = filtered_counts,
  colData = col_data,
  design = ~ Patient + Diagnosis
)

dds$Diagnosis <- relevel(dds$Diagnosis, ref = "normal")
levels(dds$Diagnosis)

design_matrix <- model.matrix(~ Patient + Diagnosis, data = col_data)

qr(design_matrix)$rank
ncol(design_matrix)

dds <- DESeq(dds)
resultsNames(dds)

res_EN <- results(
  dds,
  contrast = c("Diagnosis", "EN", "normal")
)

summary(res_EN)

res_EN_ordered <- res_EN[order(res_EN$padj), ]
head(res_EN_ordered, 10)
res_EN_ordered$Gene <- counts$symbol[
  as.integer(rownames(res_EN_ordered))
]
head(res_EN_ordered[, c("Gene", "log2FoldChange", "pvalue", "padj")], 10)
normalized_counts["4412", ]
normalized_counts <- counts(dds, normalized = TRUE)
normalized_counts["4412", ]

boxplot(
  as.numeric(normalized_counts["4412", ]) ~ col_data$Diagnosis,
  main = "APOA4 Expression Across Groups",
  xlab = "Diagnosis",
  ylab = "Normalized Counts",
  col = "lightblue"
)

boxplot(
  log10(as.numeric(normalized_counts["4412", ]) + 1) ~ col_data$Diagnosis,
  main = "APOA4 Expression Across Groups (Log Scale)",
  xlab = "Diagnosis",
  ylab = "Log10(Normalized Counts + 1)",
  col = "lightblue"
)

sig_genes <- res_EN[!is.na(res_EN$padj) & res_EN$padj < 0.1, ]
dim(sig_genes)
sig_genes$Gene <- counts$symbol[as.integer(rownames(sig_genes))]
top10 <- sig_genes[order(sig_genes$padj), ]

head(top10[, c("Gene", "baseMean", "log2FoldChange", "pvalue", "padj")], 10)

table(ifelse(
  sig_genes$log2FoldChange > 0,
  "Upregulated in EN",
  "Downregulated in EN"
))

"EnhancedVolcano" %in% rownames(installed.packages())
library(EnhancedVolcano)

EnhancedVolcano(
  res_EN,
  lab = counts$symbol[as.integer(rownames(res_EN))],
  x = "log2FoldChange",
  y = "pvalue",
  title = "EN vs Normal",
  subtitle = "GSE47462 RNA-seq Analysis",
  pCutoff = 0.05,
  FCcutoff = 1,
  pointSize = 2,
  labSize = 3
)

head(res_EN[order(res_EN$pvalue),
            c("log2FoldChange", "pvalue", "padj")], 10)

ggsave(
  "plots/Volcano_EN_vs_Normal.png",
  width = 10,
  height = 8,
  dpi = 300
)

"apeglm" %in% rownames(installed.packages())

BiocManager::install("apeglm")
"apeglm" %in% rownames(installed.packages())

res_EN_shrunk <- lfcShrink(
  dds,
  coef = "Diagnosis_EN_vs_normal",
  type = "apeglm"
)

c(
  Original = res_EN["4412", "log2FoldChange"],
  Shrunk = res_EN_shrunk["4412", "log2FoldChange"]
)

cbind(
  Original = res_EN$log2FoldChange[1:10],
  Shrunk = res_EN_shrunk$log2FoldChange[1:10]
)

top10_comparison <- data.frame(
  Gene = counts$symbol[
    as.integer(rownames(top10))
  ],
  Original_LFC = res_EN[
    rownames(top10), "log2FoldChange"
  ],
  Shrunk_LFC = res_EN_shrunk[
    rownames(top10), "log2FoldChange"
  ],
  Adjusted_P_value = res_EN[
    rownames(top10), "padj"
  ]
)

top10_comparison

top10_shrunk <- top10_comparison[
  order(top10_comparison$Adjusted_P_value),
]

head(top10_shrunk, 10)
ls()

file.exists("results/selected_48_candidate_samples.csv")

getwd()

selected_info <- read.csv("results/selected_48_candidate_samples.csv")
table(selected_info$Diagnosis)
exists("selected_counts")
exists("dds")
library(DESeq2)
dds <- DESeqDataSetFromMatrix(
  countData = selected_counts,
  colData = col_data,
  design = ~ Patient + Diagnosis
)
head(col_data)
dds <- DESeqDataSetFromMatrix(
  countData = selected_counts,
  colData = col_data,
  design = ~ Patient + Diagnosis
)
dds
dim(dds)

keep_genes <- rowSums(selected_counts >= 10) >= 2
table(keep_genes)
filtered_counts <- selected_counts[keep_genes, ]
dim(filtered_counts)
dds <- DESeqDataSetFromMatrix(
  countData = filtered_counts,
  colData = col_data,
  design = ~ Patient + Diagnosis
)
dim(dds)

dds$Diagnosis <- relevel(dds$Diagnosis, ref = "normal")
dds <- DESeq(dds)
resultsNames
res_EN <- results(
  dds,
  contrast = c("Diagnosis", "EN", "normal")
)
summary(res_EN)

sig_genes <- res_EN[
  !is.na(res_EN$padj) & res_EN$padj < 0.1,
]

sig_genes$Gene <- counts$symbol[
  as.integer(rownames(sig_genes))
]
head(sig_genes[, c("Gene", "log2FoldChange", "pvalue", "padj")])
top10 <- sig_genes[
  order(sig_genes$padj),
][1:10, ]

top10[, c("Gene", "log2FoldChange", "pvalue", "padj")]
write.csv(
  as.data.frame(sig_genes),
  "results/EN_vs_Normal_significant_genes.csv",
  row.names = TRUE
)
file.exists("results/EN_vs_Normal_significant_genes.csv")

res_EN_shrunk <- lfcShrink(
  dds,
  coef = "Diagnosis_EN_vs_normal",
  type = "apeglm"
)

c(
  Original = res_EN["4412", "log2FoldChange"],
  Shrunk = res_EN_shrunk["4412", "log2FoldChange"]
)

top10_comparison <- data.frame(
  Gene = top10$Gene,
  Original_LFC = res_EN[
    rownames(top10), "log2FoldChange"
  ],
  Shrunk_LFC = res_EN_shrunk[
    rownames(top10), "log2FoldChange"
  ],
  Adjusted_P_value = res_EN[
    rownames(top10), "padj"
  ]
)
head(top10_comparison, 10)

write.csv(
  as.data.frame(res_EN_shrunk),
  "results/EN_vs_Normal_shrunk_results.csv",
  row.names = TRUE
)

vsd <- vst(dds, blind = FALSE)
assay(vsd)[1:5, 1:5]
plotPCA(vsd, intgroup = "Diagnosis")
sample_dists <- dist(t(assay(vsd)))
sample_dist_matrix <- as.matrix(sample_dists)
library(pheatmap)
pheatmap(
  sample_dist_matrix,
  clustering_distance_rows = sample_dists,
  clustering_distance_cols = sample_dists,
  main = "Sample-to-Sample Distance Heatmap"
)

pheatmap(
  sample_dist_matrix,
  cluster_rows = sample_tree,
  cluster_cols = sample_tree,
  show_rownames = FALSE,
  show_colnames = FALSE,
  main = "Sample-to-Sample Distance Heatmap"
)

sample_tree <- hclust(sample_dists)

pheatmap(
  sample_dist_matrix,
  cluster_rows = sample_tree,
  cluster_cols = sample_tree,
  show_rownames = FALSE,
  show_colnames = FALSE,
  main = "Sample-to-Sample Distance Heatmap"
)

pheatmap(
  sample_dist_matrix,
  cluster_rows = sample_tree,
  cluster_cols = sample_tree,
  annotation_col = col_data["Diagnosis", drop = FALSE],
  annotation_row = col_data["Diagnosis", drop = FALSE],
  main = "Sample Distance by Diagnosis"
)

png(
  "plots/PCA_plot.png",
  width = 1200,
  height = 900,
  res = 150
)

plotPCA(vsd, intgroup = "Diagnosis")

title(main = "PCA Plot")

dev.off()

library(ggplot2)

p <- plotPCA(vsd, intgroup = "Diagnosis")

p <- p + labs(title = "PCA Plot")

ggsave(
  "plots/PCA_plot.png",
  plot = p,
  width = 8,
  height = 6,
  dpi = 300
)


file.exists("plots/PCA_plot.png")

library(ggplot2)

volcano_df <- as.data.frame(res_EN)

volcano_df$Significant <- 
  !is.na(volcano_df$padj) & volcano_df$padj < 0.1

volcano_plot <- ggplot(
  volcano_df,
  aes(x = log2FoldChange, y = -log10(padj),
      color = Significant)
) +
  geom_point(alpha = 0.6, na.rm = TRUE) +
  labs(
    title = "Volcano Plot: EN vs Normal",
    x = "Log2 Fold Change",
    y = "-Log10 Adjusted P-value"
  ) +
  theme_bw()

ggsave(
  "plots/Volcano_EN_vs_Normal.png",
  plot = volcano_plot,
  width = 8,
  height = 6,
  dpi = 300
)

file.exists("plots/Volcano_EN_vs_Normal.png")


png(
  "plots/MA_EN_vs_Normal.png",
  width = 1200,
  height = 900,
  res = 150
)

plotMA(
  res_EN,
  ylim = c(-5, 5),
  main = "MA Plot: EN vs Normal"
)

dev.off()


plotMA(
  res_EN,
  ylim = c(-5, 5),
  main = "MA Plot: EN vs Normal"
)

dev.off()


save.image("results/RNAseq_workspace.RData")
load("results/RNAseq_workspace.RData")

plotMA(
  res_EN,
  ylim = c(-5, 5),
  main = "MA Plot: EN vs Normal"
)

graphics.off()

exists("res_EN")

load("results/RNAseq_workspace.RData")
exists("res_EN")

graphics.off()

plotMA(
  res_EN,
  ylim = c(-5, 5),
  main = "MA Plot: EN vs Normal"
)

library(DESeq2)

plotMA(
  res_EN,
  ylim = c(-5, 5),
  main = "MA Plot: EN vs Normal"
)

png(
  "plots/Expression_Boxplot.png",
  width = 1400,
  height = 900,
  res = 150
)

boxplot(
  log10(as.matrix(selected_counts) + 1),
  las = 2,
  outline = FALSE,
  col = "lightblue",
  main = "Gene Expression Distribution",
  ylab = "Log10(Counts + 1)",
  xlab = "Samples",
  cex.axis = 0.5
)

dev.off()

file.exists("plots/Expression_Boxplot.png")

exists("selected_counts")

getwd()
list.files("plots")

png(
  filename = "plots/Expression_Boxplot.png",
  width = 1400,
  height = 900,
  res = 150
)

boxplot(
  log10(as.matrix(selected_counts) + 1),
  las = 2,
  outline = FALSE,
  col = "lightblue",
  main = "Gene Expression Distribution",
  ylab = "Log10(Counts + 1)",
  xlab = "Samples",
  cex.axis = 0.5
)

dev.off()

dir.create("plots", showWarnings = FALSE)

png(
  "plots/Expression_Boxplot.png",
  width = 1400,
  height = 900,
  res = 150
)

boxplot(
  log10(as.matrix(selected_counts) + 1),
  las = 2,
  outline = FALSE,
  col = "lightblue",
  main = "Gene Expression Distribution",
  ylab = "Log10(Counts + 1)",
  xlab = "Samples",
  cex.axis = 0.5
)


file.exists("plots/Expression_Boxplot.png")

list.files("plots", pattern = "\\.png$")

shell.exec("plots")

library(DESeq2)
library(ggplot2)

pca_plot <- plotPCA(vsd, intgroup = "Diagnosis")

pca_plot <- pca_plot +
  labs(title = "PCA Plot: Normal, EN and Cancer")

print(pca_plot)
dev.off()

ggsave(
  "plots/PCA_plot.png",
  plot = pca_plot,
  width = 8,
  height = 6,
  dpi = 300
)

file.exists("plots/PCA_plot.png")

table(col_data$Patient, col_data$Diagnosis)
data.frame(
  Sample = rownames(col_data),
  Patient = col_data$Patient,
  Diagnosis = col_data$Diagnosis
)[col_data$Patient == "Breast_022", ]

data.frame(
  Sample = rownames(col_data),
  Patient = col_data$Patient,
  Diagnosis = col_data$Diagnosis
)[col_data$Patient == "Breast_024", ]

table(col_data$Patient)
resultsNames(dds)
model.matrix(design(dds), colData(dds)) |> qr() |> \(x) x$rank
mm <- model.matrix(design(dds), colData(dds))

qr(mm)$rank
table(col_data$Patient, col_data$Diagnosis)
names(selected_info)

table(sample_info$Patient, sample_info$Diagnosis)

sample_info[sample_info$Patient == "Breast_022", ]

write.csv(
  data.frame(
    Sample = selected_info$Sample,
    Patient = selected_info$Patient,
    Diagnosis = selected_info$Diagnosis
  ),
  "results/current_48_samples.csv",
  row.names = FALSE
)

table(selected_info$Patient, selected_info$Diagnosis)

selected_info[selected_info$Patient == "Breast_022", ]

remove_samples <- c(
  "STT5761_Breast_022_normal",
  "STT6088_Breast_022_EN",
  "STT5763_Breast_022_IDC"
)

selected_info_candidate <- selected_info[
  !selected_info$Sample %in% remove_samples,
]

table(selected_info_candidate$Diagnosis)

table(selected_info_candidate$Patient, selected_info_candidate$Diagnosis)

head(sig_genes, 10)

file.exists("results/selected_48_candidate_samples.csv")

selected_info <- read.csv("results/selected_48_candidate_samples.csv")

# 1. Select 48 samples
selected_counts <- count_matrix[, selected_info$Sample]

# 2. Keep genes with at least 10 counts in at least 2 samples
keep_genes <- rowSums(selected_counts >= 10) >= 2

# 3. Create filtered count matrix
filtered_counts <- selected_counts[keep_genes, ]

# 4. Check dimensions
dim(filtered_counts)



# Check number of samples per patient
table(selected_info$Patient)

# Check patient-wise diagnosis distribution
table(selected_info$Patient, selected_info$Diagnosis)

selected_info[selected_info$Patient == "Breast_022", ]

selected_info[selected_info$Patient == "Breast_022", "Sample"]

# Total selected samples
nrow(selected_info)

# Total unique patients
length(unique(selected_info$Patient))

# Patients having more than 3 samples
sample_count <- table(selected_info$Patient)

sample_count[sample_count > 3]

table(selected_info$Group)

with(selected_info, table(Patient, Group))


# Exclude Breast_022 for sensitivity analysis
sensitivity_info <- selected_info[
  selected_info$Patient != "Breast_022", 
]

# Check sample and patient numbers
dim(sensitivity_info)

length(unique(sensitivity_info$Patient))

table(sensitivity_info$Diagnosis)


# Select counts for 42 samples
sensitivity_counts <- count_matrix[
  , sensitivity_info$Sample
]

# Apply the same gene filtering criteria
keep_sensitivity <- rowSums(sensitivity_counts >= 10) >= 2

filtered_sensitivity_counts <- sensitivity_counts[
  keep_sensitivity, 
]

# Check dimensions
dim(filtered_sensitivity_counts)


# Prepare sample information
sensitivity_coldata <- data.frame(
  row.names = sensitivity_info$Sample,
  Diagnosis = factor(sensitivity_info$Diagnosis),
  Patient = factor(sensitivity_info$Patient)
)

# Create DESeq2 dataset
dds_sensitivity <- DESeqDataSetFromMatrix(
  countData = filtered_sensitivity_counts,
  colData = sensitivity_coldata,
  design = ~ Patient + Diagnosis
)

# Set Normal as reference
dds_sensitivity$Diagnosis <- relevel(
  dds_sensitivity$Diagnosis,
  ref = "normal"
)

# Run DESeq2
dds_sensitivity <- DESeq(dds_sensitivity)


library(DESeq2)

# Load DESeq2 package
library(DESeq2)

# Prepare sample information
sensitivity_coldata <- data.frame(
  row.names = sensitivity_info$Sample,
  Diagnosis = factor(sensitivity_info$Diagnosis),
  Patient = factor(sensitivity_info$Patient)
)

# Create DESeq2 dataset
dds_sensitivity <- DESeqDataSetFromMatrix(
  countData = filtered_sensitivity_counts,
  colData = sensitivity_coldata,
  design = ~ Patient + Diagnosis
)

# Set Normal as reference group
dds_sensitivity$Diagnosis <- relevel(
  dds_sensitivity$Diagnosis,
  ref = "normal"
)

# Run differential expression analysis
dds_sensitivity <- DESeq(dds_sensitivity)

# Check results
resultsNames(dds_sensitivity)