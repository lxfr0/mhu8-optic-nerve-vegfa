# Low-input/no-ERCC sensitivity re-run: refit both tissues excluding the
# samples the deposited ISA-Tab metadata reports as having <30ng RNA input
# at library prep (verified directly from each tissue's own
# i_Investigation.txt "Input RNA was approximately 100nG ... Sample X input
# was below 30ng" sentence, not from a reviewer's paraphrase):
#   optic nerve (OSD-759): FLT11, FLT21, FLT04, FLT23, FLT12, FLT02, HGC05 (7 samples)
#   retina (OSD-758): FLT17, FLT02 (2 samples)
# This is a distinct exclusion set from the RINe<5/unmeasured QC filter
# already used elsewhere (deseq2_qc_filtered.R, 3 optic-nerve samples,
# overlapping only at FLT02) -- reported as an additional sensitivity
# check, not a replacement for the all-samples primary analysis.
#
# Run:
#   "C:/Program Files/R/R-4.6.1/bin/Rscript.exe" src/deseq2_lowinput_filtered.R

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
  c("1G_AG_vs_Ground", "1G_AG", "Ground"),
  c("1G_AG_vs_uG", "1G_AG", "uG")
)

run_tissue <- function(raw_dir, glds, exclude_samples, tissue_label) {
  st <- read.csv(file.path(raw_dir, paste0(glds, "_rna_seq_SampleTable_GLbulkRNAseq.csv")), row.names = 1)
  st$label <- CONDITION_TO_LABEL[st$condition]
  n_before <- nrow(st)
  st <- st[!(rownames(st) %in% exclude_samples), , drop = FALSE]
  cat(sprintf("\n%s low-input-filtered: %d samples after dropping %d of %d\n",
              tissue_label, nrow(st), n_before - nrow(st), n_before))
  print(table(st$label))

  files <- file.path(raw_dir, paste0(glds, "_rna_seq_", rownames(st), "_GLbulkRNAseq.genes.results"))
  names(files) <- rownames(st)
  files <- files[file.exists(files)]
  st <- st[names(files), , drop = FALSE]

  txi <- tximport(files, type = "rsem", txIn = FALSE, txOut = FALSE)
  txi$length[txi$length == 0] <- 1

  coldata <- data.frame(condition = factor(st$label, levels = c("Ground", "uG", "0.33G", "0.67G", "1G_AG")))
  rownames(coldata) <- rownames(st)

  dds <- DESeqDataSetFromTximport(txi, colData = coldata, design = ~condition)
  dds <- DESeq(dds, quiet = TRUE)

  # ENSEMBL ID for Vegfa / Cbs -- match by SYMBOL_upper from the existing
  # panel screen table so we don't hardcode a species ID by hand.
  panel <- read.csv(sprintf("results/tables/deseq_panel_screen_%s.csv",
                             ifelse(tissue_label == "optic nerve", "optic_nerve", "retina")))
  target_gene <- ifelse(tissue_label == "optic nerve", "VEGFA", "CBS")
  ensembl_id <- unique(panel$ENSEMBL[panel$SYMBOL_upper == target_gene])[1]

  rows <- list()
  for (c in CONTRASTS) {
    name <- c[1]; level <- c[2]; ref <- c[3]
    res <- results(dds, contrast = c("condition", level, ref))
    df <- as.data.frame(res)
    row <- df[ensembl_id, ]
    rows[[name]] <- data.frame(
      tissue = tissue_label, gene = target_gene, contrast = name,
      log2FoldChange = row$log2FoldChange, lfcSE = row$lfcSE,
      ci_lo = row$log2FoldChange - 1.96 * row$lfcSE,
      ci_hi = row$log2FoldChange + 1.96 * row$lfcSE,
      pvalue = row$pvalue, padj = row$padj,
      n_samples = nrow(st)
    )
  }
  do.call(rbind, rows)
}

on_res <- run_tissue("data/raw/OSD-759", "GLDS-665",
                      c("MHU-8_ON_FLT_FLT11", "MHU-8_ON_FLT_FLT21", "MHU-8_ON_FLT_FLT04",
                        "MHU-8_ON_FLT_FLT23", "MHU-8_ON_FLT_FLT12", "MHU-8_ON_FLT_FLT02",
                        "MHU-8_ON_HGC_HGC05"),
                      "optic nerve")

rt_res <- run_tissue("data/raw/OSD-758", "GLDS-664",
                      c("MHU-8_RTN_FLT_FLT17", "MHU-8_RTN_FLT_FLT02"),
                      "retina")

combined <- rbind(on_res, rt_res)
dir.create("results/tables", showWarnings = FALSE, recursive = TRUE)
write.csv(combined, "results/tables/deseq2_lowinput_filtered_sensitivity.csv", row.names = FALSE)
cat("\n=== Combined low-input-filtered sensitivity results ===\n")
print(combined, row.names = FALSE)
cat("\nWrote results/tables/deseq2_lowinput_filtered_sensitivity.csv\n")
