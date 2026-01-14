library(DESeq2)
library(readr)
library(dplyr)
# Load count matrix
counts <- read_tsv(
  "GSE166780_raw_counts_GRCh38.p13_NCBI.tsv"
)

# Set gene IDs as rownames
rownames(counts) <- counts[[1]]
counts <- counts[,-1]

# Load metadata
meta <- read_csv("GSE166_GSM_SRR.csv")

common_samples <- intersect(colnames(counts), meta$GSM_id)
length(common_samples)

# Keep only samples present in metadata
counts <- counts[, common_samples]
meta <- meta |> filter(GSM_id %in% common_samples)

run_antigen_DE <- function(antigen_name, counts, meta) {

  antigen_samples <- meta |>
    filter(antigen == antigen_name) |>
    pull(GSM_id) |>
    unique()

  coldata <- data.frame(
    row.names = colnames(counts),
    group = ifelse(
      colnames(counts) %in% antigen_samples,
      "antigen",
      "other"
    )
  )

  # Require at least 2 samples in antigen group
  if (sum(coldata$group == "antigen") < 2) {
    stop(paste("Too few samples for", antigen_name))
  }

  dds <- DESeqDataSetFromMatrix(
    countData = counts,
    colData = coldata,
    design = ~ group
  )

  # Filter low-expression genes
  dds <- dds[rowSums(counts(dds)) >= 10, ]

  dds <- DESeq(dds)

  res <- results(
    dds,
    contrast = c("group", "antigen", "other")
  )

  res_df <- as.data.frame(res)
  res_df$gene <- rownames(res_df)
  res_df$antigen <- antigen_name

  return(res_df)
}
antigens <- unique(meta$antigen)

all_results <- lapply(
  antigens,
  run_antigen_DE,
  counts = counts,
  meta = meta
)

names(all_results) <- antigens
for (antigen in names(all_results)) {

  write.csv(
    all_results[[antigen]],
    paste0("DE_", antigen, "_vs_other_CAD.csv"),
    row.names = FALSE
  )
}
