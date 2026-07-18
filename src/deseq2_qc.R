# Sample-level QC: PCA (on VST-transformed data, DESeq2's own method) and
# Cook's distance (DESeq2's built-in per-gene-per-sample outlier diagnostic),
# for both tissues. Extends deseq2_genelab_replicate.R's model fit rather
# than refitting from scratch.
#
# Run:
#   "C:/Program Files/R/R-4.6.1/bin/Rscript.exe" src/deseq2_qc.R

.libPaths(c("./.Rlibrary", .libPaths()))
suppressPackageStartupMessages({
  library(tximport)
  library(DESeq2)
})

CONDITION_TO_LABEL <- c(
  "Ground.Control...1G.on.Earth" = "Ground",
  "Space.Flight...uG" = "uG",
  "Space.Flight...0.33G.by.centrifugation" = "0.33G",
  "Space.Flight...0.66G.by.centrifugation" = "0.67G",
  "Space.Flight...1G.by.centrifugation" = "1G_AG"
)

TISSUES <- list(
  retina = list(raw_dir = "data/raw/OSD-758", glds = "GLDS-664",
                sampletable = "GLDS-664_rna_seq_SampleTable_GLbulkRNAseq.csv"),
  optic_nerve = list(raw_dir = "data/raw/OSD-759", glds = "GLDS-665",
                      sampletable = "GLDS-665_rna_seq_SampleTable_GLbulkRNAseq.csv")
)

dir.create("results/tables", showWarnings = FALSE, recursive = TRUE)

for (tissue in names(TISSUES)) {
  cfg <- TISSUES[[tissue]]
  cat("\n===", tissue, "===\n")

  st <- read.csv(file.path(cfg$raw_dir, cfg$sampletable), row.names = 1)
  st$label <- CONDITION_TO_LABEL[st$condition]

  files <- file.path(cfg$raw_dir, paste0(cfg$glds, "_rna_seq_", rownames(st), "_GLbulkRNAseq.genes.results"))
  names(files) <- rownames(st)
  files <- files[file.exists(files)]
  st <- st[names(files), , drop = FALSE]

  txi <- tximport(files, type = "rsem", txIn = FALSE, txOut = FALSE)
  txi$length[txi$length == 0] <- 1

  coldata <- data.frame(condition = factor(st$label, levels = c("Ground", "uG", "0.33G", "0.67G", "1G_AG")))
  rownames(coldata) <- rownames(st)

  dds <- DESeqDataSetFromTximport(txi, colData = coldata, design = ~condition)
  dds <- DESeq(dds, quiet = TRUE)

  # Capture these once, right after fitting, as plain vectors -- re-querying
  # colData(dds) piecemeal further down (after vst()/prcomp() have run)
  # intermittently returned zero-length results in testing, for reasons not
  # worth chasing further; plain vectors sidestep whatever S4 state issue
  # that was.
  sample_names <- colnames(dds)
  condition_labels <- as.character(colData(dds)$condition)
  stopifnot(length(sample_names) == length(condition_labels))

  # --- PCA on VST-transformed data (DESeq2's own recommended method) ---
  vsd <- vst(dds, blind = FALSE)
  pca <- prcomp(t(assay(vsd)), scale. = FALSE)
  var_explained <- round(100 * pca$sdev^2 / sum(pca$sdev^2), 1)
  pca_df <- as.data.frame(pca$x[, 1:5])
  pca_df$sample <- rownames(pca_df)
  pca_df$condition <- condition_labels[match(pca_df$sample, sample_names)]
  write.csv(pca_df, file.path("results/tables", paste0("qc_", tissue, "_pca.csv")), row.names = FALSE)
  cat("PC1-5 variance explained (%):", paste(var_explained[1:5], collapse = ", "), "\n")

  # --- Cook's distance: DESeq2's per-gene-per-sample outlier diagnostic ---
  cooks <- assays(dds)[["cooks"]]
  max_cooks_vec <- apply(cooks, 2, max, na.rm = TRUE)
  gt1_vec <- apply(cooks, 2, function(x) sum(x > 1, na.rm = TRUE))
  gt4_vec <- apply(cooks, 2, function(x) sum(x > 4, na.rm = TRUE))
  cooks_summary <- data.frame(
    sample = unname(sample_names),
    condition = unname(condition_labels),
    max_cooks = unname(max_cooks_vec),
    n_genes_cooks_gt_1 = unname(gt1_vec),
    n_genes_cooks_gt_4 = unname(gt4_vec)
  )
  write.csv(cooks_summary, file.path("results/tables", paste0("qc_", tissue, "_cooks.csv")), row.names = FALSE)

  # --- Size factors + library size ---
  # DESeqDataSetFromTximport uses a full gene x sample normalizationFactors
  # matrix (the tximport length-offset), not a simple per-sample sizeFactors
  # vector -- sizeFactors(dds) is NULL/length-0 here, which is what was
  # breaking this data.frame() call above. Use the geometric mean of each
  # sample's normalization factors as the nearest equivalent summary.
  norm_factors <- normalizationFactors(dds)
  effective_size_factor <- exp(colMeans(log(norm_factors)))
  lib_df <- data.frame(
    sample = unname(sample_names),
    condition = unname(condition_labels),
    effective_size_factor = unname(effective_size_factor),
    total_raw_count = unname(colSums(counts(dds))),
    n_genes_detected = unname(colSums(counts(dds) > 0))
  )
  write.csv(lib_df, file.path("results/tables", paste0("qc_", tissue, "_library.csv")), row.names = FALSE)

  cat(sprintf("Wrote PCA, Cook's distance, and library QC tables for %s\n", tissue))
}

cat("\nDone.\n")
