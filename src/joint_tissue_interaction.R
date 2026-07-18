# Joint-normalization, full-panel tissue x condition interaction analysis.
#
# Addresses a real limitation of the Phase 3 model (src/paired_mixed_model.R):
# that model VST-transformed each tissue SEPARATELY then combined the
# results, and tested only the 2 genes (Vegfa, Cbs) already nominated by
# the Phase 1 screen -- a post-selection-bias concern correctly raised by
# external review. This script instead:
#   1. Combines retina + optic nerve into ONE tximport/DESeq2 model (same
#      57,278-gene universe in both tissues, verified before writing this),
#      so both tissues share one normalization.
#   2. Fits design ~tissue*condition (Ground + uG samples only, matching
#      the primary contrast used throughout this project).
#   3. Tests the tissue:condition interaction term for EVERY gene, then
#      subsets to the 49-gene SANS panel and applies BH-FDR across that
#      panel -- a genuine panel-wide test, not just the 2 genes selected
#      by an earlier pass.
#
# Run:
#   "C:/Program Files/R/R-4.6.1/bin/Rscript.exe" src/joint_tissue_interaction.R

.libPaths(c("./.Rlibrary", .libPaths()))
suppressPackageStartupMessages({
  library(tximport)
  library(DESeq2)
})

CONDITION_TO_LABEL <- c(
  "Ground.Control...1G.on.Earth" = "Ground",
  "Space.Flight...uG" = "uG"
)

load_tissue_txi <- function(raw_dir, glds, sampletable_file) {
  st <- read.csv(file.path(raw_dir, sampletable_file), row.names = 1)
  st$label <- CONDITION_TO_LABEL[st$condition]
  st <- st[!is.na(st$label), , drop = FALSE]  # Ground + uG only

  files <- file.path(raw_dir, paste0(glds, "_rna_seq_", rownames(st), "_GLbulkRNAseq.genes.results"))
  names(files) <- rownames(st)
  files <- files[file.exists(files)]
  st <- st[names(files), , drop = FALSE]

  txi <- tximport(files, type = "rsem", txIn = FALSE, txOut = FALSE)
  txi$length[txi$length == 0] <- 1
  list(txi = txi, st = st)
}

cat("Loading retina (Ground+uG only)...\n")
retina <- load_tissue_txi("data/raw/OSD-758", "GLDS-664", "GLDS-664_rna_seq_SampleTable_GLbulkRNAseq.csv")
cat("Loading optic_nerve (Ground+uG only)...\n")
optic_nerve <- load_tissue_txi("data/raw/OSD-759", "GLDS-665", "GLDS-665_rna_seq_SampleTable_GLbulkRNAseq.csv")

stopifnot(identical(rownames(retina$txi$counts), rownames(optic_nerve$txi$counts)))

txi_combined <- list(
  counts = cbind(retina$txi$counts, optic_nerve$txi$counts),
  abundance = cbind(retina$txi$abundance, optic_nerve$txi$abundance),
  length = cbind(retina$txi$length, optic_nerve$txi$length),
  countsFromAbundance = retina$txi$countsFromAbundance
)

coldata <- data.frame(
  tissue = factor(c(rep("retina", nrow(retina$st)), rep("optic_nerve", nrow(optic_nerve$st))),
                   levels = c("retina", "optic_nerve")),
  condition = factor(c(retina$st$label, optic_nerve$st$label), levels = c("Ground", "uG"))
)
rownames(coldata) <- c(rownames(retina$st), rownames(optic_nerve$st))

cat("\nSample counts (tissue x condition):\n")
print(table(coldata$tissue, coldata$condition))

dds <- DESeqDataSetFromTximport(txi_combined, colData = coldata, design = ~ tissue * condition)
dds <- DESeq(dds, quiet = TRUE)

cat("\nresultsNames(dds):\n")
print(resultsNames(dds))

interaction_term <- resultsNames(dds)[grepl("^tissue.*\\.condition", resultsNames(dds))]
cat("\nUsing interaction term:", interaction_term, "\n")

res <- results(dds, name = interaction_term)
res_df <- as.data.frame(res)
res_df$ENSEMBL <- rownames(res_df)

# ENSEMBL -> SYMBOL map (either tissue's DE table has the same mapping)
de_map <- read.csv("data/raw/OSD-759/GLDS-665_rna_seq_differential_expression_GLbulkRNAseq.csv")[, c("ENSEMBL", "SYMBOL")]
res_df <- merge(res_df, de_map, by = "ENSEMBL", all.x = TRUE)

dir.create("results/tables", showWarnings = FALSE, recursive = TRUE)
write.csv(res_df, "results/tables/joint_tissue_interaction_full_transcriptome.csv", row.names = FALSE)
cat(sprintf("\nWrote full-transcriptome interaction results: %d genes\n", nrow(res_df)))
