# Paired tissue-interaction sensitivity: same primary repeated-measures
# model as joint_tissue_interaction_mixed_model.R (expr ~ tissue*condition
# + (1|mouse), Ground+uG only), refit for Vegfa after excluding the mouse
# pairs affected by low RNA input (<30ng) at library prep, per the
# deposited ISA-Tab metadata. Of the 8 mice flagged across both tissues
# (7 optic-nerve + 2 retina, one overlapping sample), only 3 mice fall
# within the Ground/uG subset this model actually uses -- the rest are in
# artificial-gravity arms not part of the primary Ground-vs-uG contrast:
#   MHU-8_FLT21 (uG)    -- optic-nerve sample flagged
#   MHU-8_HGC05 (Ground) -- optic-nerve sample flagged
#   MHU-8_FLT17 (uG)    -- retina sample flagged
#
# Run:
#   "C:/Program Files/R/R-4.6.1/bin/Rscript.exe" src/joint_tissue_interaction_mixed_model_lowinput.R

.libPaths(c("./.Rlibrary", .libPaths()))
suppressPackageStartupMessages({
  library(tximport)
  library(DESeq2)
  library(lme4)
  library(lmerTest)
})

CONDITION_TO_LABEL <- c(
  "Ground.Control...1G.on.Earth" = "Ground",
  "Space.Flight...uG" = "uG"
)
EXCLUDE_MICE <- c("MHU-8_FLT21", "MHU-8_HGC05", "MHU-8_FLT17")

load_tissue_txi <- function(raw_dir, glds, sampletable_file, isa_file) {
  st <- read.csv(file.path(raw_dir, sampletable_file), row.names = 1)
  st$label <- CONDITION_TO_LABEL[st$condition]
  st <- st[!is.na(st$label), , drop = FALSE]  # Ground + uG only

  isa <- read.delim(isa_file, check.names = FALSE)
  mouse_map <- setNames(isa[["Source Name"]], isa[["Sample Name"]])
  st$mouse <- mouse_map[rownames(st)]
  st <- st[!(st$mouse %in% EXCLUDE_MICE), , drop = FALSE]

  files <- file.path(raw_dir, paste0(glds, "_rna_seq_", rownames(st), "_GLbulkRNAseq.genes.results"))
  names(files) <- rownames(st)
  files <- files[file.exists(files)]
  st <- st[names(files), , drop = FALSE]

  txi <- tximport(files, type = "rsem", txIn = FALSE, txOut = FALSE)
  txi$length[txi$length == 0] <- 1
  list(txi = txi, st = st)
}

cat("Loading retina (Ground+uG, low-input mice excluded)...\n")
retina <- load_tissue_txi(
  "data/raw/OSD-758", "GLDS-664", "GLDS-664_rna_seq_SampleTable_GLbulkRNAseq.csv",
  "data/raw/OSD-758/OSD-758_metadata_OSD-758-ISA_extracted/s_OSD-758.txt")
cat("Loading optic_nerve (Ground+uG, low-input mice excluded)...\n")
optic_nerve <- load_tissue_txi(
  "data/raw/OSD-759", "GLDS-665", "GLDS-665_rna_seq_SampleTable_GLbulkRNAseq.csv",
  "data/raw/OSD-759/OSD-759_metadata_OSD-759-ISA_extracted/s_OSD-759.txt")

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
  condition = factor(c(retina$st$label, optic_nerve$st$label), levels = c("Ground", "uG")),
  mouse = c(retina$st$mouse, optic_nerve$st$mouse)
)
rownames(coldata) <- c(rownames(retina$st), rownames(optic_nerve$st))

cat("\nSample counts (tissue x condition), low-input mice excluded:\n")
print(table(coldata$tissue, coldata$condition))
cat(sprintf("\n%d unique mice remain (of 17 in the primary model)\n", length(unique(coldata$mouse))))
stopifnot(all(table(coldata$mouse) == 2))

dds <- DESeqDataSetFromTximport(txi_combined, colData = coldata, design = ~ tissue * condition)
dds <- DESeq(dds, quiet = TRUE)
vsd <- vst(dds, blind = FALSE)
expr <- assay(vsd)

panel_on <- read.csv("results/tables/deseq_panel_screen_optic_nerve.csv")
ens <- unique(panel_on$ENSEMBL[panel_on$SYMBOL == "Vegfa"])[1]

vals <- expr[ens, ]
sub <- data.frame(
  sample = names(vals), expr = as.numeric(vals),
  tissue = coldata[names(vals), "tissue"],
  condition = coldata[names(vals), "condition"],
  mouse = coldata[names(vals), "mouse"]
)
m <- lmer(expr ~ tissue * condition + (1 | mouse), data = sub)
an <- anova(m)
int_row <- an[grepl(":", rownames(an)), ]
fe <- fixef(m)
int_name <- names(fe)[grepl(":", names(fe))]
est <- unname(fe[int_name])
se <- sqrt(diag(vcov(m)))[int_name]
tcrit <- qt(0.975, df = as.numeric(int_row$DenDF))
ci_lo <- est - tcrit * se
ci_hi <- est + tcrit * se

cat("\n=== Vegfa interaction, low-input mice excluded (n=", length(unique(coldata$mouse)), " mice) ===\n", sep = "")
cat(sprintf("Estimate=%.4f, SE=%.4f, 95%% CI [%.4f, %.4f]\n", est, se, ci_lo, ci_hi))
cat(sprintf("F=%.4f, df=%s,%s, p=%.5g\n", int_row$`F value`, int_row$NumDF, int_row$DenDF, int_row$`Pr(>F)`))
cat(sprintf("Singular fit: %s\n", isSingular(m)))

out <- data.frame(
  gene = "Vegfa", n_mice = length(unique(coldata$mouse)),
  interaction_estimate = est, interaction_se = se,
  interaction_ci_lo = ci_lo, interaction_ci_hi = ci_hi,
  interaction_F = int_row$`F value`, interaction_df1 = int_row$NumDF,
  interaction_df2 = int_row$DenDF, interaction_p = int_row$`Pr(>F)`,
  is_singular = isSingular(m)
)
write.csv(out, "results/tables/joint_tissue_interaction_mixed_model_lowinput_vegfa.csv", row.names = FALSE)
cat("\nWrote results/tables/joint_tissue_interaction_mixed_model_lowinput_vegfa.csv\n")
