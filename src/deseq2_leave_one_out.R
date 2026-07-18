# DESeq2-consistent leave-one-out for the primary uG-vs-Ground contrast.
#
# The earlier leave-one-out (src/gene_deepdive.py) used Welch's t-test on
# GeneLab's deposited normalized values -- a valid descriptive sensitivity
# check, but not a refit of the primary tximport/DESeq2 model, so its
# robustness claim didn't strictly match the primary statistical inference
# (external review correctly flagged this gap). This script refits the
# SAME 5-group model (~condition) used throughout, dropping one Ground or
# uG animal at a time (0.33G/0.67G/1G samples untouched each time), and
# extracts the uG-vs-Ground contrast for the named gene from each refit.
#
# Run:
#   "C:/Program Files/R/R-4.6.1/bin/Rscript.exe" src/deseq2_leave_one_out.R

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
  optic_nerve = list(raw_dir = "data/raw/OSD-759", glds = "GLDS-665", gene = "Vegfa"),
  retina = list(raw_dir = "data/raw/OSD-758", glds = "GLDS-664", gene = "Cbs")
)

dir.create("results/tables", showWarnings = FALSE, recursive = TRUE)

for (tissue in names(TISSUES)) {
  cfg <- TISSUES[[tissue]]
  cat("\n===", tissue, "( target gene:", cfg$gene, ") ===\n")

  st <- read.csv(file.path(cfg$raw_dir, paste0(cfg$glds, "_rna_seq_SampleTable_GLbulkRNAseq.csv")), row.names = 1)
  st$label <- CONDITION_TO_LABEL[st$condition]

  files_all <- file.path(cfg$raw_dir, paste0(cfg$glds, "_rna_seq_", rownames(st), "_GLbulkRNAseq.genes.results"))
  names(files_all) <- rownames(st)
  files_all <- files_all[file.exists(files_all)]
  st <- st[names(files_all), , drop = FALSE]

  # Load tximport ONCE for all 35 samples; subset counts/length per iteration
  # rather than re-reading RSEM files each time (much faster).
  txi_all <- tximport(files_all, type = "rsem", txIn = FALSE, txOut = FALSE)
  txi_all$length[txi_all$length == 0] <- 1

  de_map <- read.csv(file.path(cfg$raw_dir, paste0(cfg$glds, "_rna_seq_differential_expression_GLbulkRNAseq.csv")))[, c("ENSEMBL", "SYMBOL")]
  target_ens <- de_map$ENSEMBL[toupper(de_map$SYMBOL) %in% toupper(cfg$gene)][1]

  drop_candidates <- rownames(st)[st$label %in% c("Ground", "uG")]
  cat(sprintf("Leave-one-out over %d Ground+uG animals\n", length(drop_candidates)))

  rows <- list()
  for (drop_sample in drop_candidates) {
    keep_samples <- setdiff(rownames(st), drop_sample)
    txi_sub <- list(
      counts = txi_all$counts[, keep_samples],
      abundance = txi_all$abundance[, keep_samples],
      length = txi_all$length[, keep_samples],
      countsFromAbundance = txi_all$countsFromAbundance
    )
    coldata_sub <- data.frame(condition = factor(st[keep_samples, "label"],
                                                  levels = c("Ground", "uG", "0.33G", "0.67G", "1G_AG")))
    rownames(coldata_sub) <- keep_samples

    dds <- suppressMessages(DESeqDataSetFromTximport(txi_sub, colData = coldata_sub, design = ~condition))
    dds <- suppressMessages(DESeq(dds, quiet = TRUE))
    res <- results(dds, contrast = c("condition", "uG", "Ground"))
    r <- as.data.frame(res)[target_ens, ]

    rows[[drop_sample]] <- data.frame(
      dropped_sample = drop_sample,
      dropped_group = st[drop_sample, "label"],
      log2FC = r$log2FoldChange,
      lfcSE = r$lfcSE,
      pvalue = r$pvalue,
      padj_transcriptome = r$padj,
      significant_p05 = !is.na(r$pvalue) && r$pvalue < 0.05
    )
    cat(sprintf("  dropped %s (%s): log2FC=%.3f p=%.4g\n", drop_sample, st[drop_sample, "label"], r$log2FoldChange, r$pvalue))
  }
  loo_df <- do.call(rbind, rows)
  write.csv(loo_df, sprintf("results/tables/deseq2_loo_%s_%s.csv", tissue, cfg$gene), row.names = FALSE)

  n_sig <- sum(loo_df$significant_p05, na.rm = TRUE)
  cat(sprintf("\n%s %s: %d of %d leave-one-out iterations remain p<0.05\n", tissue, cfg$gene, n_sig, nrow(loo_df)))
}

cat("\nDone.\n")
