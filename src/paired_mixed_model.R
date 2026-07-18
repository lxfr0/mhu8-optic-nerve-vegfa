# Paired tissue x condition mixed model: retina and optic nerve come from
# the SAME mice (verified via matching Comment[RFID] across both ISA
# metadata files for all 35 animals -- Source Name, e.g. "MHU-8_FLT02", is
# a reliable per-animal ID shared by both tissues' samples). This directly
# tests whether the VEGFA (optic-nerve) / CBS (retina) tissue-specificity
# claimed in Phase 1/2 is itself statistically significant, rather than
# just "significant in one tissue, not the other" (which is not the same
# claim -- see README).
#
# Model: expr ~ tissue * condition + (1 | mouse), fit on VST-transformed
# expression, restricted to Ground + uG samples (the core flight-effect
# contrast used throughout this project). The tissue:condition interaction
# term is the direct test of tissue-specificity.
#
# Run:
#   "C:/Program Files/R/R-4.6.1/bin/Rscript.exe" src/paired_mixed_model.R

.libPaths(c("./.Rlibrary", .libPaths()))
suppressPackageStartupMessages({
  library(tximport)
  library(DESeq2)
  library(lme4)
  library(lmerTest)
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
                sampletable = "GLDS-664_rna_seq_SampleTable_GLbulkRNAseq.csv",
                isa = "data/raw/OSD-758/OSD-758_metadata_OSD-758-ISA_extracted/s_OSD-758.txt"),
  optic_nerve = list(raw_dir = "data/raw/OSD-759", glds = "GLDS-665",
                      sampletable = "GLDS-665_rna_seq_SampleTable_GLbulkRNAseq.csv",
                      isa = "data/raw/OSD-759/OSD-759_metadata_OSD-759-ISA_extracted/s_OSD-759.txt")
)

GENES_OF_INTEREST <- c("Vegfa", "Cbs")  # mouse-case symbols, matched via SYMBOL below

fit_tissue <- function(tissue) {
  cfg <- TISSUES[[tissue]]
  st <- read.csv(file.path(cfg$raw_dir, cfg$sampletable), row.names = 1)
  st$label <- CONDITION_TO_LABEL[st$condition]

  isa <- read.delim(cfg$isa, check.names = FALSE)
  mouse_map <- setNames(isa[["Source Name"]], isa[["Sample Name"]])
  st$mouse <- mouse_map[rownames(st)]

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
  vsd <- vst(dds, blind = FALSE)

  # ENSEMBL -> SYMBOL map
  de_full <- read.csv(file.path(cfg$raw_dir, paste0(cfg$glds, "_rna_seq_differential_expression_GLbulkRNAseq.csv")))[, c("ENSEMBL", "SYMBOL")]

  expr <- assay(vsd)
  rows <- list()
  for (g in GENES_OF_INTEREST) {
    # %in%, not == : de_full$SYMBOL has NA for unannotated genes, and
    # `NA == "VEGFA"` is NA (not FALSE) -- subsetting with a logical vector
    # containing NAs pulls in NA elements too, silently matching ~30% of
    # all genes instead of the one intended. %in% treats NA safely.
    ens <- de_full$ENSEMBL[toupper(de_full$SYMBOL) %in% toupper(g)]
    if (length(ens) == 0 || !(ens[1] %in% rownames(expr))) next
    vals <- expr[ens[1], ]
    rows[[g]] <- data.frame(
      sample = names(vals), gene = g, expr = as.numeric(vals),
      tissue = tissue, mouse = st[names(vals), "mouse"],
      condition = st[names(vals), "label"]
    )
  }
  do.call(rbind, rows)
}

cat("Fitting retina...\n")
retina_long <- fit_tissue("retina")
cat("Fitting optic_nerve...\n")
on_long <- fit_tissue("optic_nerve")

combined <- rbind(retina_long, on_long)
combined <- combined[combined$condition %in% c("Ground", "uG"), ]
combined$tissue <- factor(combined$tissue, levels = c("optic_nerve", "retina"))
combined$condition <- factor(combined$condition, levels = c("Ground", "uG"))

dir.create("results/tables", showWarnings = FALSE, recursive = TRUE)
write.csv(combined, "results/tables/paired_mixed_model_data.csv", row.names = FALSE)

cat("\nSample counts per tissue x condition (Ground+uG only):\n")
sample_level <- unique(combined[, c("sample", "tissue", "condition")])
print(table(sample_level$tissue, sample_level$condition))

results_rows <- list()
for (g in GENES_OF_INTEREST) {
  sub <- combined[combined$gene == g, ]
  cat(sprintf("\n=== %s: expr ~ tissue * condition + (1|mouse) ===\n", g))
  m <- lmer(expr ~ tissue * condition + (1 | mouse), data = sub)
  print(summary(m))
  an <- anova(m)
  print(an)
  int_row <- an[grepl(":", rownames(an)), ]
  results_rows[[g]] <- data.frame(
    gene = g,
    interaction_F = int_row$`F value`,
    interaction_df1 = int_row$NumDF,
    interaction_df2 = int_row$DenDF,
    interaction_p = int_row$`Pr(>F)`
  )
}
results_df <- do.call(rbind, results_rows)
write.csv(results_df, "results/tables/paired_mixed_model_results.csv", row.names = FALSE)
cat("\n=== Summary: tissue x condition interaction test ===\n")
print(results_df)
