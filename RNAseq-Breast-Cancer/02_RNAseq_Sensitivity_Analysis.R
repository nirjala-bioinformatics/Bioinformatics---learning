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