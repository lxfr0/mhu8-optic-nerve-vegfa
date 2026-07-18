# Cell-composition marker-score check (external-review priority #3).
#
# Bulk optic nerve contains multiple cell populations (endothelial,
# astrocyte, oligodendrocyte, microglial, axonal/neuronal). This script
# computes a per-sample marker score for each, using canonical, well-
# established single-gene markers, then tests (a) whether these scores
# differ by condition (uG vs Ground) -- i.e. does composition itself
# shift -- and (b) whether Vegfa's uG-vs-Ground effect survives adjustment
# for the endothelial score as a covariate (Vegfa's own biology is most
# directly tied to endothelial cell abundance/activity).
#
# Markers (canonical, single-gene, chosen for being textbook-standard, not
# for supporting any particular outcome):
#   Endothelial: Pecam1, Cldn5, Cdh5
#   Astrocyte: Gfap, Aqp4, Slc1a3
#   Oligodendrocyte: Mbp, Plp1, Mog
#   Microglial: Aif1, Cx3cr1, Tmem119
#   Neuronal/axonal: Nefl, Nefm, Nefh (optic nerve is predominantly axonal
#     tract, not neuronal cell bodies, so these mark axon density rather
#     than a resident neuronal population)
#
# Run:
#   "C:/Program Files/R/R-4.6.1/bin/Rscript.exe" src/cell_composition_check.R

.libPaths(c("./.Rlibrary", .libPaths()))
suppressPackageStartupMessages({
  library(tximport)
  library(DESeq2)
})

MARKERS <- list(
  endothelial = c("Pecam1", "Cldn5", "Cdh5"),
  astrocyte = c("Gfap", "Aqp4", "Slc1a3"),
  oligodendrocyte = c("Mbp", "Plp1", "Mog"),
  microglial = c("Aif1", "Cx3cr1", "Tmem119"),
  neuronal_axonal = c("Nefl", "Nefm", "Nefh")
)

CONDITION_TO_LABEL <- c(
  "Ground.Control...1G.on.Earth" = "Ground",
  "Space.Flight...uG" = "uG",
  "Space.Flight...0.33G.by.centrifugation" = "0.33G",
  "Space.Flight...0.66G.by.centrifugation" = "0.67G",
  "Space.Flight...1G.by.centrifugation" = "1G_AG"
)

raw_dir <- "data/raw/OSD-759"
glds <- "GLDS-665"

st <- read.csv(file.path(raw_dir, paste0(glds, "_rna_seq_SampleTable_GLbulkRNAseq.csv")), row.names = 1)
st$label <- CONDITION_TO_LABEL[st$condition]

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
vsd <- vst(dds, blind = FALSE)
expr <- assay(vsd)

de_map <- read.csv(file.path(raw_dir, paste0(glds, "_rna_seq_differential_expression_GLbulkRNAseq.csv")))[, c("ENSEMBL", "SYMBOL")]
sym_to_ens <- setNames(de_map$ENSEMBL, de_map$SYMBOL)

dir.create("results/tables", showWarnings = FALSE, recursive = TRUE)

# ---- Per-sample marker scores: mean of per-gene z-scores across all 35 samples ----
scores <- data.frame(sample = colnames(expr))
rownames(scores) <- scores$sample
for (cell_type in names(MARKERS)) {
  genes <- MARKERS[[cell_type]]
  ens <- sym_to_ens[genes]
  ens <- ens[!is.na(ens) & ens %in% rownames(expr)]
  sub_expr <- expr[ens, , drop = FALSE]
  z <- t(scale(t(sub_expr)))  # z-score each gene across samples
  scores[[cell_type]] <- colMeans(z)
}
scores$condition <- st[scores$sample, "label"]
write.csv(scores, "results/tables/cell_composition_scores.csv", row.names = FALSE)

cat("Marker score summary by condition (Ground vs uG):\n")
sub_scores <- scores[scores$condition %in% c("Ground", "uG"), ]
for (cell_type in names(MARKERS)) {
  g <- sub_scores[sub_scores$condition == "Ground", cell_type]
  u <- sub_scores[sub_scores$condition == "uG", cell_type]
  t_res <- t.test(u, g)
  cat(sprintf("  %-16s Ground_mean=%.3f uG_mean=%.3f  Welch t=%.3f p=%.4f\n",
              cell_type, mean(g), mean(u), t_res$statistic, t_res$p.value))
}

# ---- Refit Vegfa uG-vs-Ground with endothelial score as covariate ----
cat("\n--- Vegfa uG-vs-Ground: unadjusted vs endothelial-score-adjusted ---\n")
unadjusted <- results(dds, contrast = c("condition", "uG", "Ground"))
vegfa_ens <- sym_to_ens[["Vegfa"]]
cat(sprintf("Unadjusted: log2FC=%.4f p=%.6g padj=%.4g\n",
            unadjusted[vegfa_ens, "log2FoldChange"], unadjusted[vegfa_ens, "pvalue"], unadjusted[vegfa_ens, "padj"]))

coldata_adj <- coldata
coldata_adj$endothelial_score <- scores[rownames(coldata_adj), "endothelial"]
coldata_adj$endothelial_score_centered <- scale(coldata_adj$endothelial_score, scale = FALSE)[, 1]

dds_adj <- DESeqDataSetFromTximport(txi, colData = coldata_adj, design = ~condition + endothelial_score_centered)
dds_adj <- DESeq(dds_adj, quiet = TRUE)
adjusted <- results(dds_adj, name = "condition_uG_vs_Ground")
cat(sprintf("Endothelial-adjusted: log2FC=%.4f p=%.6g padj=%.4g\n",
            adjusted[vegfa_ens, "log2FoldChange"], adjusted[vegfa_ens, "pvalue"], adjusted[vegfa_ens, "padj"]))

comparison <- data.frame(
  model = c("unadjusted", "endothelial_score_adjusted"),
  log2FC = c(unadjusted[vegfa_ens, "log2FoldChange"], adjusted[vegfa_ens, "log2FoldChange"]),
  pvalue = c(unadjusted[vegfa_ens, "pvalue"], adjusted[vegfa_ens, "pvalue"]),
  padj = c(unadjusted[vegfa_ens, "padj"], adjusted[vegfa_ens, "padj"])
)
write.csv(comparison, "results/tables/cell_composition_vegfa_adjustment.csv", row.names = FALSE)

cat("\nDone.\n")
