if (!requireNamespace("BiocManager", quietly = TRUE)) 
  install.packages("BiocManager")

# Install Bioconductor packages
BiocManager::install(c("GEOquery","limma","arrayQualityMetrics"))

# Install CRAN packages for data manipulation
install.packages(c("dplyr", "R.utils"))

# Load Required Libraries
library(GEOquery)             # Download GEO datasets (series matrix, raw CEL files)
library(arrayQualityMetrics)  # QC reports for microarray data
library(dplyr)                # Data manipulation
library(limma)
library(R.utils)

gse_data <- getGEO("GSE139038", GSEMatrix = TRUE)

expression_data <- exprs(gse_data$GSE139038_series_matrix.txt.gz)
feature_data <- fData(gse_data$GSE139038_series_matrix.txt.gz)
phenotype_data <- pData(gse_data$GSE139038_series_matrix.txt.gz)

sum(is.na(phenotype_data$source_name_ch1))

getGEOSuppFiles("GSE139038", baseDir = "Raw_Data", makeDirectory = TRUE)

local_tar_path <-"C:\\Users\\VICTUS\\OneDrive\\Documents\\AI_Omics_Internship_2025\\Module_I\\Ai intern files\\GSE139038_RAW.tar"

dir.create("raw_data/CEL_Files", recursive = TRUE, showWarnings = FALSE)

untar(local_tar_path, exdir = "raw_data/GPR_Files")
gpr_files <- list.files("raw_data/GPR_Files", pattern = "\\.gpr\\.gz$", full.names = TRUE)
if (length(gpr_files) > 0) {
  cat("Decompressing .gpr.gz files...\n")
  for (file in gpr_files) {
    R.utils::gunzip(file, overwrite = TRUE)
  }
}
valid_files <- gpr_files[1:18]

raw_data$genes$UniqueID <- paste(raw_data$genes$Block, raw_data$genes$Column, raw_data$genes$Row, sep = "_")

print(raw_data)

eset_raw <- new("ExpressionSet", exprs = log2(raw_data$R / raw_data$G))

arrayQualityMetrics(expressionset = eset_raw,
                    outdir = "results/QC_Raw_Data",
                    force = TRUE,
                    do.logtransform = FALSE) 

normalized_data <- normalizeWithinArrays(raw_data, method = "loess")
normalized_data <- normalizeBetweenArrays(normalized_data, method = "quantile")
eset_normalized <- new("ExpressionSet", exprs = normalized_data$M)

arrayQualityMetrics(expressionset = eset_normalized,
                    outdir = "results/QC_Normalized_Data",
                    force = TRUE,
                    do.logtransform = FALSE)

processed_data <- as.data.frame(normalized_data$M)
dim(processed_data)

row_median <- rowMedians(as.matrix(processed_data))
hist(row_median,
     breaks = 100,
     freq = FALSE,
     main = "Median")

threshold <- 0.5
abline(v = threshold, col = "black", lwd = 2)

indx <- abs(row_median) > threshold
filtered_data <- processed_data[indx, ]

dim(filtered_data)

colnames(filtered_data) <- rownames(phenotype_data)[1:18]
processed_data <- filtered_data


phenotype_data <- phenotype_data[1:18, ]
class(phenotype_data$source_name_ch1)
groups <- factor(phenotype_data$source_name_ch1,
                 levels = c("normal prostate tissue", "prostate cancer"),
                 labels = c("normal", "cancer"))
class(groups)
levels(groups)
