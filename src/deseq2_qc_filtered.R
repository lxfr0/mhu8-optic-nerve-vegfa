# QC-filtered sensitivity re-run: refit optic nerve excluding the 3 samples
# objectively flagged by RINe < 5 or missing (from ISA metadata, not just
# cited from the primary paper's text) -- FLT02 (RINe missing/out of range),
# FLT06 (RINe=4.4), FLT21 (RINe=4.1). Retina has zero low-RIN samples, so
# its QC-filtered result is identical to the all-samples result -- not
# rerun here.
#
# This is a sensitivity check, not a replacement: both all-samples and
# QC-filtered results should be reported side by side (reviewer's explicit
# instruction -- do not exclude samples only because they change the
# pattern).
#
# Run:
#   "C:/Program Files/R/R-4.6.1/bin/Rscript.exe" src/deseq2_qc_filtered.R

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

EXCLUDE_SAMPLES <- c("MHU-8_ON_FLT_FLT02", "MHU-8_ON_FLT_FLT06", "MHU-8_ON_FLT_FLT21")

CONTRASTS <- list(
  c("uG_vs_Ground", "uG", "Ground"),
  c("0.33G_vs_Ground", "0.33G", "Ground"),
  c("0.67G_vs_Ground", "0.67G", "Ground"),
  c("1G_AG_vs_Ground", "1G_AG", "Ground"),
  c("0.33G_vs_uG", "0.33G", "uG"),
  c("0.67G_vs_uG", "0.67G", "uG"),
  c("1G_AG_vs_uG", "1G_AG", "uG")
)

raw_dir <- "data/raw/OSD-759"
glds <- "GLDS-665"
st <- read.csv(file.path(raw_dir, paste0(glds, "_rna_seq_SampleTable_GLbulkRNAseq.csv")), row.names = 1)
st$label <- CONDITION_TO_LABEL[st$condition]
st <- st[!(rownames(st) %in% EXCLUDE_SAMPLES), , drop = FALSE]
cat(sprintf("optic_nerve QC-filtered: %d samples after dropping %d low-RIN samples\n",
            nrow(st), length(EXCLUDE_SAMPLES)))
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
dir.create("results/tables", showWarnings = FALSE, recursive = TRUE)
write.csv(combined, "results/tables/deseq2_genelab_replicate_optic_nerve_QCFILTERED_contrasts.csv", row.names = FALSE)
cat(sprintf("Wrote %d contrast rows (QC-filtered optic nerve)\n", nrow(combined)))
