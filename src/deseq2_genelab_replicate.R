# Replicates GeneLab's own RNA-seq DE pipeline (GL-DPPD-7101, step 9)
# as closely as possible in R, using tximport on per-sample RSEM
# .genes.results files (NOT the pre-aggregated Unnormalized_Counts.csv
# used in src/deseq_reanalysis.py -- that plain-count approach uses
# standard median-of-ratios normalization, but GeneLab actually uses
# DESeqDataSetFromTximport(), which folds RSEM's effective transcript
# length into a per-gene-per-sample normalization offset. The two methods
# diverged substantially for retina Cbs (see README) -- this script exists
# specifically to resolve that gap by matching GeneLab's exact method.
#
# Run (from project root, after per-sample .genes.results files are
# downloaded -- see download step in deseq_reanalysis.py's docstring):
#   "C:/Program Files/R/R-4.6.1/bin/Rscript.exe" src/deseq2_genelab_replicate.R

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

CONTRASTS <- list(
  c("uG_vs_Ground", "uG", "Ground"),
  c("0.33G_vs_Ground", "0.33G", "Ground"),
  c("0.67G_vs_Ground", "0.67G", "Ground"),
  c("1G_AG_vs_Ground", "1G_AG", "Ground"),
  c("0.33G_vs_uG", "0.33G", "uG"),
  c("0.67G_vs_uG", "0.67G", "uG"),
  c("1G_AG_vs_uG", "1G_AG", "uG")
)

TISSUES <- list(
  retina = list(raw_dir = "data/raw/OSD-758", glds = "GLDS-664", prefix = "RTN",
                sampletable = "GLDS-664_rna_seq_SampleTable_GLbulkRNAseq.csv"),
  optic_nerve = list(raw_dir = "data/raw/OSD-759", glds = "GLDS-665", prefix = "ON",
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
  present <- file.exists(files)
  cat(sprintf("%d of %d sample files present\n", sum(present), length(present)))
  files <- files[present]
  st <- st[names(files), , drop = FALSE]

  txi <- tximport(files, type = "rsem", txIn = FALSE, txOut = FALSE)
  # tximport/DESeq2 requirement: replace any zero effective lengths (RSEM
  # can report 0 for genes with no mapped reads) with 1 to avoid divide-by-
  # zero in the length-offset normalization -- standard, documented fix.
  txi$length[txi$length == 0] <- 1

  coldata <- data.frame(condition = factor(st$label, levels = c("Ground", "uG", "0.33G", "0.67G", "1G_AG")))
  rownames(coldata) <- rownames(st)

  dds <- DESeqDataSetFromTximport(txi, colData = coldata, design = ~condition)
  dds <- DESeq(dds, quiet = TRUE)

  norm_counts <- counts(dds, normalized = TRUE)
  group_means <- sapply(levels(coldata$condition), function(g) {
    rowMeans(norm_counts[, coldata$condition == g, drop = FALSE])
  })
  write.csv(as.data.frame(group_means), file.path("results/tables", paste0("deseq2_genelab_replicate_", tissue, "_group_means.csv")))

  all_res <- list()
  for (c in CONTRASTS) {
    name <- c[1]; level <- c[2]; ref <- c[3]
    res <- results(dds, contrast = c("condition", level, ref))
    df <- as.data.frame(res)
    df$ENSEMBL <- rownames(df)
    df$contrast <- name
    all_res[[name]] <- df
  }
  combined <- do.call(rbind, all_res)
  write.csv(combined, file.path("results/tables", paste0("deseq2_genelab_replicate_", tissue, "_contrasts.csv")), row.names = FALSE)

  cat(sprintf("Wrote %d contrast rows for %s\n", nrow(combined), tissue))
}

cat("\nDone.\n")
