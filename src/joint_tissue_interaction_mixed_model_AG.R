# Secondary artificial-gravity tissue-interaction model -- requested
# alongside the primary Ground-vs-uG interaction test by the PI-style
# external review, but not built in that pass.
#
# Same repeated-measures, jointly-normalized, full-panel structure as
# src/joint_tissue_interaction_mixed_model.R (the primary interaction
# model), but restricted to uG and 1G-artificial-gravity samples instead
# of Ground and uG. Tests whether the AG-attenuation effect itself differs
# by tissue:
#   (optic_nerve_1G - optic_nerve_uG) - (retina_1G - retina_uG)
# i.e. expr ~ tissue*condition + (1|mouse), condition = uG vs 1G_AG.
#
# This is a secondary/exploratory analysis (as the manuscript treats all
# artificial-gravity comparisons throughout), not a replacement for the
# primary Ground-vs-uG interaction test.
#
# Run:
#   "C:/Program Files/R/R-4.6.1/bin/Rscript.exe" src/joint_tissue_interaction_mixed_model_AG.R

.libPaths(c("./.Rlibrary", .libPaths()))
suppressPackageStartupMessages({
  library(tximport)
  library(DESeq2)
  library(lme4)
  library(lmerTest)
})

CONDITION_TO_LABEL <- c(
  "Space.Flight...uG" = "uG",
  "Space.Flight...1G.by.centrifugation" = "1G_AG"
)

load_tissue_txi <- function(raw_dir, glds, sampletable_file, isa_file) {
  st <- read.csv(file.path(raw_dir, sampletable_file), row.names = 1)
  st$label <- CONDITION_TO_LABEL[st$condition]
  st <- st[!is.na(st$label), , drop = FALSE]  # uG + 1G_AG only

  isa <- read.delim(isa_file, check.names = FALSE)
  mouse_map <- setNames(isa[["Source Name"]], isa[["Sample Name"]])
  st$mouse <- mouse_map[rownames(st)]

  files <- file.path(raw_dir, paste0(glds, "_rna_seq_", rownames(st), "_GLbulkRNAseq.genes.results"))
  names(files) <- rownames(st)
  files <- files[file.exists(files)]
  st <- st[names(files), , drop = FALSE]

  txi <- tximport(files, type = "rsem", txIn = FALSE, txOut = FALSE)
  txi$length[txi$length == 0] <- 1
  list(txi = txi, st = st)
}

cat("Loading retina (uG+1G_AG only)...\n")
retina <- load_tissue_txi(
  "data/raw/OSD-758", "GLDS-664", "GLDS-664_rna_seq_SampleTable_GLbulkRNAseq.csv",
  "data/raw/OSD-758/OSD-758_metadata_OSD-758-ISA_extracted/s_OSD-758.txt")
cat("Loading optic_nerve (uG+1G_AG only)...\n")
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
  condition = factor(c(retina$st$label, optic_nerve$st$label), levels = c("uG", "1G_AG")),
  mouse = c(retina$st$mouse, optic_nerve$st$mouse)
)
rownames(coldata) <- c(rownames(retina$st), rownames(optic_nerve$st))

cat("\nSample counts (tissue x condition):\n")
print(table(coldata$tissue, coldata$condition))
cat(sprintf("\n%d unique mice, each contributing %s\n", length(unique(coldata$mouse)),
            "one retina + one optic-nerve sample"))
stopifnot(all(table(coldata$mouse) == 2))  # every mouse must have exactly retina + optic_nerve

dds <- DESeqDataSetFromTximport(txi_combined, colData = coldata, design = ~ tissue * condition)
dds <- DESeq(dds, quiet = TRUE)
vsd <- vst(dds, blind = FALSE)
expr <- assay(vsd)

# Same 48-gene panel (by ENSEMBL) as the primary Ground-vs-uG interaction
# model, for direct comparability; genes not present in this uG/1G_AG
# combined matrix (independent filtering can differ by condition pair)
# are skipped and reported as such. Panel is the same full 49-gene union
# used by the primary Ground-vs-uG model (joint_tissue_interaction_mixed_model.R)
# -- not the 48-gene DESeq2-Wald-test-based subset -- so Ocln, excluded
# from that subset only because it failed the separate joint fixed-effect
# model's Wald test, is included here too.
panel_on <- read.csv("results/tables/deseq_panel_screen_optic_nerve.csv")
panel_rt <- read.csv("results/tables/deseq_panel_screen_retina.csv")
panel <- unique(rbind(panel_on[, c("SYMBOL", "ENSEMBL", "Role")],
                       panel_rt[, c("SYMBOL", "ENSEMBL", "Role")]))
panel <- panel[!duplicated(panel$SYMBOL), ]

cat(sprintf("\nFitting expr ~ tissue*condition + (1|mouse) for %d panel genes (uG vs 1G_AG)...\n", nrow(panel)))

results_rows <- list()
long_rows <- list()
for (i in seq_len(nrow(panel))) {
  ens <- panel$ENSEMBL[i]
  sym <- panel$SYMBOL[i]
  if (!(ens %in% rownames(expr))) {
    results_rows[[sym]] <- data.frame(SYMBOL = sym, ENSEMBL = ens, interaction_estimate = NA,
                                       interaction_se = NA, interaction_ci_lo = NA,
                                       interaction_ci_hi = NA, interaction_F = NA,
                                       interaction_df1 = NA, interaction_df2 = NA,
                                       interaction_p = NA, is_singular = NA, fit_error = TRUE,
                                       note = "not in uG/1G_AG combined matrix")
    next
  }
  vals <- expr[ens, ]
  sub <- data.frame(
    sample = names(vals), expr = as.numeric(vals),
    tissue = coldata[names(vals), "tissue"],
    condition = coldata[names(vals), "condition"],
    mouse = coldata[names(vals), "mouse"]
  )
  long_rows[[sym]] <- cbind(gene = sym, sub)

  m <- tryCatch(lmer(expr ~ tissue * condition + (1 | mouse), data = sub), error = function(e) NULL)
  if (is.null(m)) {
    results_rows[[sym]] <- data.frame(SYMBOL = sym, ENSEMBL = ens, interaction_estimate = NA,
                                       interaction_se = NA, interaction_ci_lo = NA,
                                       interaction_ci_hi = NA, interaction_F = NA,
                                       interaction_df1 = NA, interaction_df2 = NA,
                                       interaction_p = NA, is_singular = NA, fit_error = TRUE,
                                       note = "lmer fit error")
    next
  }
  an <- tryCatch(anova(m), error = function(e) NULL)
  if (is.null(an) || !any(grepl(":", rownames(an)))) {
    results_rows[[sym]] <- data.frame(SYMBOL = sym, ENSEMBL = ens, interaction_estimate = NA,
                                       interaction_se = NA, interaction_ci_lo = NA,
                                       interaction_ci_hi = NA, interaction_F = NA,
                                       interaction_df1 = NA, interaction_df2 = NA,
                                       interaction_p = NA, is_singular = NA, fit_error = TRUE,
                                       note = "anova failed")
    next
  }
  int_row <- an[grepl(":", rownames(an)), ]

  fe <- fixef(m)
  int_name <- names(fe)[grepl(":", names(fe))]
  est <- se <- ci_lo <- ci_hi <- NA
  if (length(int_name) == 1) {
    est <- unname(fe[int_name])
    se <- sqrt(diag(vcov(m)))[int_name]
    tcrit <- qt(0.975, df = as.numeric(int_row$DenDF))
    ci_lo <- est - tcrit * se
    ci_hi <- est + tcrit * se
  }

  results_rows[[sym]] <- data.frame(
    SYMBOL = sym, ENSEMBL = ens,
    interaction_estimate = est, interaction_se = se,
    interaction_ci_lo = ci_lo, interaction_ci_hi = ci_hi,
    interaction_F = int_row$`F value`, interaction_df1 = int_row$NumDF,
    interaction_df2 = int_row$DenDF, interaction_p = int_row$`Pr(>F)`,
    is_singular = isSingular(m), fit_error = FALSE, note = ""
  )
}

results_df <- do.call(rbind, results_rows)
results_df <- merge(results_df, panel[, c("SYMBOL", "Role")], by = "SYMBOL", all.x = TRUE)
results_df$panel_q_BH <- NA
ok <- !is.na(results_df$interaction_p)
results_df$panel_q_BH[ok] <- p.adjust(results_df$interaction_p[ok], method = "BH")
results_df$significant_panel_FDR05 <- !is.na(results_df$panel_q_BH) & results_df$panel_q_BH < 0.05
results_df <- results_df[order(results_df$interaction_p), ]

dir.create("results/tables", showWarnings = FALSE, recursive = TRUE)
write.csv(results_df, "results/tables/joint_tissue_interaction_mixed_model_AG_panel.csv", row.names = FALSE)
write.csv(do.call(rbind, long_rows), "results/tables/joint_tissue_interaction_mixed_model_AG_data.csv", row.names = FALSE)

cat("\n=== Secondary AG interaction (uG vs 1G_AG): top hits ===\n")
print(head(results_df[, c("SYMBOL", "interaction_F", "interaction_df1", "interaction_df2",
                           "interaction_p", "panel_q_BH", "significant_panel_FDR05")], 10))
cat(sprintf("\n%d of %d genes fit successfully; %d significant at panel FDR<0.05\n",
            sum(ok), nrow(results_df), sum(results_df$significant_panel_FDR05, na.rm = TRUE)))

vegfa_row <- results_df[results_df$SYMBOL == "Vegfa", ]
cat("\nVegfa (uG vs 1G_AG tissue interaction):\n"); print(vegfa_row)

cat("\nDone.\n")
