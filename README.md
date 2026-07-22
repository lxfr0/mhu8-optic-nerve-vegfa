# NASA OSDR Neuro-Ocular (SANS) Reanalysis Project

Reanalysis of public NASA Open Science Data Repository (OSDR) studies to
identify a candidate molecular signal associated with Spaceflight-
Associated Neuro-Ocular Syndrome (SANS) — the optic disc edema, choroidal
folds, and globe flattening seen in long-duration astronauts, thought to be
driven by cephalad (headward) fluid shift under microgravity. Following
the submitted manuscript, this project deliberately uses "SANS-relevant
candidate," not "biomarker" or "molecular driver": no SANS phenotype was
measured in these animals, so nothing here is validated as a correlate of
SANS severity (see "Current status" below).

## Current status

The analysis in this repository is complete and underlies a manuscript
submitted to *Life Sciences in Space Research* (LaTeX source, figures, and
supplementary material are in the private `manuscript/` directory, not
committed here — see Data Availability in the manuscript itself). The
headline result: optic-nerve *Vegfa* was lower under flight microgravity
than ground (log2FC = -1.16, panel q = 0.008, transcriptome-wide
padj = 0.026), robust across RNA-integrity-filtered, low-input-filtered,
and leave-one-out sensitivity checks, with little estimated change in
retina (log2FC = -0.08); a repeated-measures, full-panel, mouse-blocked
interaction model supports a larger optic-nerve than retinal response
(panel q = 0.009); full 1G artificial gravity shifted the estimate toward
ground without establishing equivalence (TOST, two exploratory margins,
neither satisfied). The phase-by-phase log below predates this final
LaTeX submission stage and documents how the analysis and its reporting
evolved; where it conflicts with the numbers above, trust the numbers
above.

Separate project/repo from `../NASAProject` (bone-loss/IGFBP2 work) — no
shared code or data beyond generic, domain-agnostic helpers copied over
(`download_osdr.py`, `effect_size.py`).

## Planned core datasets

- **OSD-758 / OSD-759** — JAXA MHU-8 mission, **male C57BL/6J** mouse
  **retina** (758) and **optic nerve** (759) bulk RNA-seq (verified
  directly against ISA `Characteristics[Sex]`/`[Strain]` — an earlier
  pass through this project incorrectly said "female," caught by an
  external review). Same animals' mission, matched tissue pair, with an
  artificial-gravity **dose-response** design. Mission design: 24 flight
  mice (planned 6/gravity-arm) + 12 ground = 36 total; the deposited,
  paired RNA-seq subset is 35 (one microgravity animal short of 6, cause
  not stated in the primary paper or metadata):

  | Group | n | Condition |
  |---|---|---|
  | Ground Control | 12 | 1G on Earth |
  | Flight uG | 5 | true microgravity |
  | Flight 0.33G | 6 | Mars-gravity via onboard centrifuge |
  | Flight 0.66G | 6 | via centrifuge |
  | Flight 1G | 6 | Earth-gravity via centrifuge, in space |

  (uG is n=5, not 6 — verified directly against the sample table; the other
  three flight arms and Ground Control are n=6/n=12 as listed.)

  GeneLab has precomputed full pairwise differential expression across all
  10 group contrasts for both tissues (`*_differential_expression_GLbulkRNAseq.csv`).
  The dose-response structure lets us test whether a candidate gene's
  response scales with gravity level (consistent with a fluid-shift
  mechanism) rather than just flight-vs-ground.

## Candidate marker panel

`src/sans_markers.py` — 49 genes grouped by proposed SANS mechanism:
cephalad fluid shift / vascular-angiogenic response, blood-retinal barrier
integrity, one-carbon metabolism (the strongest existing human genetic
association with SANS risk, via homocysteine), aquaporins, glial
activation/neuroinflammation, oxidative stress, ECM/optic-nerve-sheath
remodeling, retinal ganglion cell stress, and complement/immune. Mirrors
the role of `bone_markers.py` in the sibling bone-loss project.

## Known limitation going in

Unlike the bone project (which had OSD-342 plasma proteomics as a
circulating-biomarker layer), no human SANS **omics** dataset currently
exists in OSDR — OSD-679/OSD-680 (human head-down-tilt bed rest, a SANS
ground analog) are **imaging only** (MRI, OCT, tonometry, no gene/protein
panel to screen). So there is likely no cheap human-translation cross-check
available for this project the way OSD-571 served the bone project — flag
this before assuming one can be added later.

## Setup

Two separate Python dependency sets, on purpose — `pydeseq2` needs
numpy>=2, which conflicts with numpy==1.26.4 (pinned here and in the
sibling `NASAProject` repo, and used by the global interpreter on this
machine). An earlier global install of `pydeseq2` broke that pin
system-wide; don't repeat the mistake.

`sans_pipeline.py`, `gene_deepdive.py`, `sans_markers.py` — no numpy>=2
requirement, run fine against `requirements.txt` (this session ran them
against the global interpreter; a plain venv works too):

```
pip install -r requirements.txt
python src/sans_pipeline.py
```

`deseq_reanalysis.py`, `deseq_panel_screen.py` — need `pydeseq2`, **must**
run in an isolated venv, never globally:

```
python -m venv .venv
./.venv/Scripts/python.exe -m pip install -r requirements-deseq.txt
./.venv/Scripts/python.exe src/deseq_panel_screen.py
```

R (only needed for `src/deseq2_genelab_replicate.R`) — see "Setup for the R
replication" further down.

## Get the data

Data is not committed to this repo.

OSD-758/759 have large raw FASTQ/BAM files not needed for a processed-
table-level reanalysis. Use `download_selected` (not `download_all`) to
pull only the ISA metadata, the processed/differential-expression CSVs,
and (for the R replication) the per-sample RSEM `.genes.results` files —
see `src/download_osdr.py`.

## Project layout

```
data/
  raw/               downloaded ISA metadata + processed CSVs + per-sample
                      RSEM .genes.results files (selective pulls, ~400MB
                      for the .genes.results files across both tissues)
  processed/         merged/derived tables
src/
  download_osdr.py           generic OSDR file-list + download helper
  effect_size.py              shared Welch's t-test + Hedges' g + 95% CI helper
  sans_markers.py              candidate SANS-relevant gene panel
  sans_pipeline.py              GeneLab-precomputed panel screen
  gene_deepdive.py               VEGFA/CBS effect sizes, bootstrap, LOO, plots
  deseq_reanalysis.py             first-pass raw-count recount (pydeseq2,
                                   diagnostic only, see Technical corrections)
  deseq2_genelab_replicate.R       validated tximport/DESeq2 replication (R)
  deseq_panel_screen.py             authoritative panel-level FDR screen,
                                     built on the R replication's output
  deseq2_qc.R                        PCA (VST), Cook's distance, library-size
                                      QC diagnostics per sample (R)
  deseq2_qc_filtered.R                QC-filtered re-fit, optic nerve (R)
  qc_sensitivity_summary.py            all-samples vs QC-filtered comparison
results/
  tables/            CSV outputs (stats)
  figures/           PNG outputs (plots)
.venv/               isolated Python environment (gitignored)
.Rlibrary/            project-local R package library (gitignored)
requirements.txt
```

## Primary literature (read this before claiming novelty)

**Kremsky et al. 2024, IJMS, DOI 10.3390/ijms252212041, PMC11593819** —
"Artificial Gravity Attenuates the Transcriptomic Response to Spaceflight
in the Optic Nerve and Retina." This is the primary publication for
OSD-758/759 and it already established, at the pathway level, that AG
attenuates the optic-nerve/retina transcriptomic response to spaceflight
in a dose-dependent manner (206 optic-nerve DEGs, 285 retina DEGs; FoxO,
PI3K-Akt, p53, PPAR pathway hits; a glaucoma/optic-nerve-crush overlap
analysis). **Do not present "AG attenuates the transcriptome" as this
project's finding — it is already published.** This project's job is a
narrower, mechanism/gene-focused secondary analysis layered on top of that
result. Neither VEGFA nor CBS/MTRR/MTHFR appear in their reported results
(checked directly against the paper), so those specific genes/pathways look
open, but always re-check against their supplementary DEG tables before
claiming a gene is unreported.

The paper also documents real QC issues directly relevant to this panel
screen: **3 extreme PCA outliers in the optic-nerve 0.33G group** (did not
cluster with each other or the rest of that group), and **8 libraries with
RNA input below 30ng** including optic-nerve sample **FLT21 — one of only 5
uG-group animals**, and the specific sample whose removal flips CBS
non-significant in the leave-one-out check below. This is independent,
external confirmation that CBS's fragility is a real QC-linked issue, not
noise. VEGFA's result survives leave-one-out (17/17) *including* dropping
FLT21, which is a genuine point in its favor.

## Headline result (validated against a from-scratch DESeq2/tximport replication)

**Two methodology bugs were caught and fixed before this section was
written (see "Technical corrections" below):** (1) GeneLab's `LRT.p.value`
column is already BH-adjusted — an earlier pass here double-corrected it;
(2) a first attempt at re-deriving statistics from raw counts used plain
median-of-ratios normalization, which diverges from GeneLab's actual
method (tximport's RSEM-effective-length offset) enough to matter for some
genes. Both are now resolved: an R replication using `tximport` +
`DESeqDataSetFromTximport` (GeneLab's exact method) reproduces their
published numbers almost exactly (VEGFA/CBS log2FC and p-value match to
~4 decimal places in both tissues — see "Technical corrections"). This
gives genuine raw p-values for every prespecified pairwise contrast for
the first time, enabling a legitimate panel-level BH-FDR correction
(previously only possible, and only validly, for the custom dose-response
test).

**Core flight-effect result (uG vs Ground, 49-gene panel, validated raw-p
panel BH-FDR, `src/deseq_panel_screen.py`):**

- **Optic nerve (3 hits, but see Phase 2 QC below — 2 of these 3 turned
  out not to be robust)**: **VEGFA** (q=0.0084, log2FC=-1.16, down in
  microgravity), **OCLN** (q=0.043, tight-junction/barrier, up),
  **NQO1** (q=0.043, oxidative stress, up).
- **Retina (3 hits)**: **CBS** (q=0.0025, log2FC=+1.51, up in
  microgravity), **MTRR** (q=0.016, one-carbon metabolism, down),
  **COL1A1** (q=0.016, largest fold-change of any hit, up).
- **No gene is significant in both tissues for this specific contrast** —
  a clean, statistically defensible tissue-specific split: a
  vascular/barrier signal in optic nerve, a one-carbon-metabolism module
  (CBS + MTRR together) in retina.

**Reconciling this with the earlier "CBS in both tissues" claim**: that
was based on GeneLab's omnibus LRT (tests "does this gene differ across
*any* of the 5 groups", not specifically uG-vs-Ground), where optic-nerve
CBS does pass (q=0.0049) — but the core uG-vs-Ground pairwise contrast
specifically does not survive panel correction there (q=0.096, close but
short). Optic-nerve CBS's omnibus significance is most likely driven by
its 0.67G-vs-Ground swing (log2FC=1.24, the largest single deviation in
the deep dive below), not the uG-vs-ground comparison. **Treat CBS as a
retina-primary, one-carbon-module finding; its optic-nerve signal is real
but attached to a different contrast than the "core flight effect."**
(Phase 3's formal paired mixed model goes further: CBS's tissue-specificity
itself does not reach significance, interaction p=0.89 — see below. VEGFA's
does, p=0.00016. This is the more authoritative test; treat it as
superseding the informal reasoning in this paragraph.)

The custom dose-response Spearman test (raw p-values, panel-level BH-FDR)
still found **no gene significant after correction** in either tissue.
VEGFA (rho=+0.49, p=0.017 uncorrected) remains the closest to a real
trend.

### VEGFA deep dive (`results/tables/deepdive_vegfa_optic_nerve_*`)

- uG vs Ground: log2FC=-1.16, Hedges' g=-2.04, bootstrap 95% CI
  [-4.21, -1.62]. Leave-one-out: **17/17** iterations remain p<0.05,
  including when FLT21 (a documented low-RNA-input sample) is dropped.
- 1G(AG) vs Ground: g=-0.43, 95% CI **[-1.38, 0.51]**. This interval is
  wide and still permits a real residual deficit — **a non-significant
  difference from ground is not evidence of equivalence.** The honest
  claim is "AG shifted VEGFA substantially toward ground," not "fully
  restored" or "proven equivalent."
  **Phase 4 TOST result (`src/equivalence_test.py`)**: formally tested
  under two prespecified margins (±0.5 log2FC, a conventional "meaningful
  fold change" default; and ±0.29 log2FC, 25% of the confirmed uG-vs-Ground
  effect) — **1G(AG) vs Ground is NOT declared equivalent under either
  margin** (p_tost=0.21 and 0.46 respectively; residual mean difference
  -0.26 log2FC, ~17%). The method was validated with a negative control
  (uG vs Ground, known different, correctly NOT called equivalent,
  p_tost>0.99 both margins — rules out the margins being too loose). **The
  correct, fully precise claim is: this project cannot currently determine
  whether 1G-AG restores VEGFA to ground levels** — n=6 AG samples is
  underpowered to resolve "different" vs. "equivalent" at either margin;
  the true effect sits in the statistically ambiguous zone between them.
  Do not describe this as "partial restoration" either — that implies more
  certainty than a TOST-indeterminate result supports.
- Descriptive fraction of the uG deficit recovered at each AG level
  (using GeneLab's own log2FC values): ~1% at 0.33G, ~16% at 0.67G, ~82% at
  1G — a threshold/nonlinear shape, not a clean linear dose-response.
  "Monotonic dose-response" is not yet an established claim; "large
  attenuation concentrated near 1G" is what the data currently show.
- **The formal statistical test for this, previously computed but not
  reported here until an external review flagged the gap**: 1G(AG) vs
  uG (both flight arms, so this is the contrast most specific to gravity
  exposure rather than flight-vs-ground confounds), from
  `results/tables/deseq_panel_screen_optic_nerve.csv`:
  log2FC=+0.95, nominal p=0.0071, **panel q=0.086 — not significant**.
  This is the actual statistical basis for calling the AG effect
  "suggestive attenuation," not "confirmed rescue" — the descriptive
  percentages above are not, on their own, an inferential claim.

### CBS deep dive (`results/tables/deepdive_cbs_optic_nerve_*`)

- uG vs Ground (optic nerve): g=+1.45, bootstrap CI [0.50, 4.02], but
  leave-one-out loses significance in 3/17 drops — all three are the same
  uG-group animals, and FLT21 (documented low RNA input) is one of them.
  Consistent with this contrast not surviving panel-level FDR in optic
  nerve (see above) — the optic-nerve CBS signal is real but weaker and
  less central than retina's.
- Retina CBS (q=0.0025, log2FC=+1.51, now validated against the R
  replication) is the solid arm — the primary CBS finding.
- Note: this deep dive's per-sample values came directly from GeneLab's own
  published columns (not the flawed plain-count recount), so these
  bootstrap/LOO numbers were never affected by the tximport gap below and
  did not need to be rerun.

## Technical corrections (read before trusting any q-value above)

**1. GeneLab's `LRT.p.value` is already BH-adjusted.** An earlier version
of `src/sans_pipeline.py` treated it as a raw p-value and ran BH-FDR on top
of it across the 49-gene panel — wrong. GeneLab's own RNA-seq pipeline
source (`GL-DPPD-7101`, step 9f) assigns
`output_table$LRT.p.value <- res_lrt@listData$padj`. Verified two ways:
directly against the pipeline source on GitHub, and empirically (the raw
distribution of `LRT.p.value` across ~26,000 genes is strongly right-skewed
toward 1.0 — the signature of already-adjusted p-values). Fixed:
`LRT_q_genelab` is now used as-is, no second correction.

**2. A from-scratch recount using plain median-of-ratios normalization
(`src/deseq_reanalysis.py`, `pydeseq2` on the aggregated RSEM count matrix)
diverged substantially from GeneLab's own numbers for retina CBS**
(mine: log2FC=0.71, p=0.016; GeneLab: log2FC=1.51, p=0.00005 — a ~300x
difference in significance), while optic-nerve VEGFA/CBS matched closely.
Root cause, confirmed against GeneLab's pipeline source: GeneLab uses
`DESeqDataSetFromTximport()`, which folds RSEM's per-sample **effective
transcript length** into a gene×sample normalization offset — not the
same as standard total-count-based size factors, and `pydeseq2` 0.5.4 has
no API for supplying a full offset matrix (checked directly against the
installed package source). **Resolved** by installing R + Bioconductor
DESeq2 + tximport (`src/deseq2_genelab_replicate.R`) and reading the
original per-sample RSEM `.genes.results` files (which include effective
length, unlike the pre-aggregated counts CSV). This reproduces GeneLab's
own log2FC/p-value to ~4 decimal places for every gene checked in both
tissues — confirms GeneLab's numbers were correct all along, and gives a
validated, from-scratch source of genuine raw p-values for legitimate
panel-level FDR on every prespecified pairwise contrast
(`src/deseq_panel_screen.py`, results above). `deseq_reanalysis.py` is kept
for its useful diagnostic role (it's what surfaced the gap) but its
numbers should not be cited as final — use `deseq_panel_screen.py`'s output
instead.

**Environment note**: installing `pydeseq2` initially upgraded the
*global* Python environment's numpy and broke the sibling `NASAProject`
repo's pinned dependency. Caught and reverted; `pydeseq2` now lives only in
this project's isolated `.venv/` (see Setup). R was installed system-wide
via winget with Bioconductor packages in a project-local library
(`.Rlibrary/`, not `Program Files`) to avoid needing admin rights and to
keep the install reasonably contained.

## Honest limitations

- **"Fully restored," "clean dose-dependent," and "statistically robust
  rescue" were overclaims in an earlier pass of this README** — corrected.
  Non-significance vs. ground is not equivalence; the AG dose shape looks
  threshold-like (concentrated near 1G), not linear; and the dose-response
  trend test does not survive FDR for any gene.
- **Novelty is constrained by the primary paper** (see above) — this
  project cannot claim "AG attenuates the transcriptome," only specific
  genes/mechanisms not already reported there.
- **The vascular/barrier (optic nerve) vs. one-carbon (retina) split is
  now the best-supported framing**, validated against a from-scratch
  DESeq2/tximport replication that reproduces GeneLab's numbers almost
  exactly — this is a real improvement over the earlier "CBS in both
  tissues" claim, which conflated an omnibus test with the specific
  flight-effect contrast (see "Technical corrections").
- 0.66G (this codebase, matching OSDR's own condition-string label) vs.
  0.67G (the actual centrifuge setting, per the primary paper's
  terminology) — same group, two labels; reconciled by using "0.67G" in
  prose/labels going forward, keeping "0.66G" only where it must match
  OSDR's literal condition strings in code.
- As flagged before pulling any data: there is no human SANS omics dataset
  in OSDR to cross-check these against (OSD-679/680 are imaging-only).
- Still outstanding (see Status): no module-level/GSEA framing; no
  deconvolution; no external replication or protein-level validation.
- The TOST equivalence test (Phase 4, see VEGFA deep dive above) could not
  determine whether AG restores VEGFA to ground levels — this remains
  genuinely unresolved, not just uncorrected overclaiming. A larger AG
  sample size (currently n=6) would be needed to distinguish "restored"
  from "partially restored" with statistical confidence.

## Phase 2: sample-level QC (`src/deseq2_qc.R`, `deseq2_qc_filtered.R`, `qc_sensitivity_summary.py`)

Real per-sample RIN scores and read depth were pulled directly from OSDR's
ISA metadata (`Parameter Value[QA Score]`, TapeStation RINe) — objective,
not just cited from the primary paper's text.

- **Retina: 0 samples with RINe<5 or missing.** Its all-samples result is
  already its QC-filtered result — nothing to re-run.
- **Optic nerve: 3 samples flagged** — `FLT02` (0.33G, RINe missing/out of
  range), `FLT06` (0.33G, RINe=4.4), `FLT21` (uG, RINe=4.1). FLT21 is also
  the single sample with by far the most genes flagged by high Cook's
  distance (1,090 genes with Cook's D>1 — next highest sample: ~660) and
  independently matches the primary paper's own low-RNA-input list and the
  sample whose removal flipped optic-nerve CBS non-significant in Phase 1's
  leave-one-out check — three independent signals agreeing on the same
  sample.

**QC-filtered sensitivity re-run (optic nerve, uG vs Ground, n=32 vs n=35,
`results/tables/qc_sensitivity_optic_nerve_uGvGround.csv`):**

| Gene | All-samples (n=35) | QC-filtered (n=32) | Robust? |
|---|---|---|---|
| **VEGFA** | q=0.0084 | **q=0.0006 (stronger)** | **Yes** |
| OCLN | q=0.043, significant | q=0.89 (p=0.28), NOT significant | **No — QC-driven artifact** |
| NQO1 | q=0.043, significant | q=0.998 (p=0.66), NOT significant | **No — QC-driven artifact** |

**This changes the optic-nerve headline**: VEGFA is the only genuinely
robust hit there — it survives QC filtering and gets *stronger*, not
weaker. OCLN and NQO1 (both reported as hits in the "Headline result"
section above) turn out to be entirely dependent on the 3 low-quality
samples and should be dropped from the confident hit list. This is exactly
the kind of result the QC phase was supposed to surface, and it further
strengthens VEGFA's case as the project's best finding while correctly
demoting two false leads.

A from-scratch PCA (VST-transformed, top 3 PCs) independently shows
elevated within-group dispersion specifically in the optic-nerve 0.33G
group, broadly consistent with the primary paper's reported "3 extreme
0.33G outliers" — but reconstructing their *exact* 3-sample split from PCA
alone was only approximate (pairwise-distance clustering suggested
FLT02/FLT10/FLT18 as the scattered trio vs. FLT06/FLT14/FLT22 as tighter,
but this wasn't as clean or decisive as the RINe-based flag, which is why
RINe — an objective, directly-measured per-sample quantity — was used for
the actual QC-filtered rerun rather than an inferred PCA clustering).
Full sample-flow detail: `results/tables/sample_flow.md`.

## Phase 3: paired tissue×condition mixed model (`src/paired_mixed_model.R`)

Retina and optic nerve are genuinely paired — **verified directly**: both
tissues' ISA metadata carry a `Comment[RFID]` animal barcode, and all 35
animals' RFIDs match exactly between the two tissues' sample sheets (0
mismatches). `Source Name` (e.g. `MHU-8_FLT02`) is therefore a reliable
per-mouse ID shared across tissues, used as the random-effect grouping
variable below.

This directly tests the question the reviewer raised: is
"significant in one tissue, not the other" actually a statistically
confirmed *tissue difference*, or just two separate single-tissue tests
that happened to land on opposite sides of p=0.05? Model:
`expr ~ tissue * condition + (1 | mouse)` on VST-transformed expression,
Ground vs. uG only (the core flight-effect contrast used throughout),
Satterthwaite-approximated F-test on the `tissue:condition` interaction
term (`lme4`/`lmerTest`).

| Gene | tissue:condition F | df | p | Verdict |
|---|---|---|---|---|
| **VEGFA** | F=24.79 | 1, 15 | **p=0.00016** | **Supports a different response between tissues** |
| **CBS** | F=0.019 | 1, 30 | p=0.89 | **No evidence of a tissue interaction** (singular fit — mouse random-effect variance ≈0) |

**This is an important, asymmetric result — stated with the precision an
external review correctly insisted on.** VEGFA's optic-nerve-specific
response is not just "significant in optic nerve, not in retina" — the
interaction term itself is significant, supporting a real difference
between the two tissues' responses. CBS does not clear this bar: despite
reaching significance in the retina-only screen, this test found no
evidence that its response differs between tissues (interaction p=0.89).
**A non-significant interaction does not itself prove the two tissues'
responses are identical** — "no evidence of an interaction" is the
correct claim, not "proven identical."

**Known limitation of this specific model, not yet resolved**: it
VST-transforms each tissue separately, then combines them, rather than
jointly normalizing both tissues in one model — and it was applied only
to the two genes (VEGFA, CBS) already nominated by the Phase 1 screen,
not the full 47-48-gene testable panel. Both mean these interaction
p-values are post-selection, not an independently confirmatory,
panel-wide test. A joint-normalization model tested across the full
panel with its own multiple-testing correction has not yet been built —
see Status.

Model data + full `lmer`/ANOVA output: `results/tables/paired_mixed_model_data.csv`,
`results/tables/paired_mixed_model_results.csv`.

## Phase 4: TOST equivalence test (`src/equivalence_test.py`, `effect_size.tost_equivalence`)

Formally tests the "AG restores VEGFA to ground levels" claim rather than
relying on non-significance. TOST (Schuirmann 1987): declare equivalence
only if the mean difference is statistically confined within a
**prespecified** margin — the margin choice must come from outside the
data being tested, so two are reported for transparency:

- **Conventional**: ±0.5 log2FC (~41% change; half of the common
  |log2FC|>1 "meaningful fold change" threshold, following Lakens (2017)'s
  default when no other prior exists).
- **Data-driven**: ±0.29 log2FC (25% of the confirmed uG-vs-Ground effect,
  log2FC=-1.16).

| Comparison | Margin | p_tost | Equivalent? |
|---|---|---|---|
| 1G(AG) vs Ground (the claim) | ±0.5 | 0.21 | **No** |
| 1G(AG) vs Ground (the claim) | ±0.29 | 0.46 | **No** |
| uG vs Ground (negative control) | ±0.5 | >0.99 | No (correct — validates the margins aren't too loose) |
| uG vs Ground (negative control) | ±0.29 | >0.99 | No (correct) |

**Neither margin supports declaring 1G(AG) equivalent to Ground** — but the
negative control confirms the test isn't just failing to detect anything.
The residual difference (-0.26 log2FC, ~17%) sits in the genuinely
ambiguous zone between "significantly different" and "significantly
equivalent": **n=6 AG samples cannot resolve this either way.** This is a
real, unresolved limitation, not an artifact of an earlier overclaim — a
larger AG sample size is needed to determine whether restoration is
complete, partial, or absent.

## Phase 5: the four highest-priority analyses from a second external review

A second, more technical external review prioritized four specific
analyses before submission. All four are now done.

**5a. Joint-normalization, full-panel tissue×condition interaction**
(`src/joint_tissue_interaction.R`) — replaces Phase 3's known limitation
(separate per-tissue VST transforms combined afterward, only 2
pre-selected genes tested). Retina and optic nerve share an identical
57,278-gene universe (verified before combining them), so both were
combined into **one** `DESeqDataSetFromTximport` model
(`~tissue*condition`, Ground+uG only), and the interaction term was
tested for every gene, then BH-corrected across the 49-gene panel (48
testable in the joint model).

- **VEGFA remains the strongest hit, now more significant**: interaction
  p=0.00002, **panel q=0.001** (vs. the Phase 3 model's p=0.00016 — same
  conclusion, more rigorous test, not a contradiction).
- **CBS remains non-significant** (p=0.39) — consistent with Phase 3.
- **Two new genes emerge**: *COL4A1* (panel q=0.003) and *COL1A1* (panel
  q=0.006), both flat in optic nerve but strongly up in retina — both had
  been filtered out of the single-tissue retina model (too few reads to
  pass independent filtering alone) but become testable once the joint
  model pools information across tissues. This extends the "tissue-
  selective" story to a small retina-specific ECM cluster, alongside
  optic-nerve-specific VEGFA — not a change to the VEGFA conclusion, an
  addition to it.

This is now the authoritative tissue-interaction result, superseding
Phase 3's for any claim about statistical significance (Phase 3's
model/figure are kept for the record, not deleted, since the qualitative
conclusion for VEGFA and CBS is unchanged).

**5b. Vascular/barrier module test** (`src/vascular_module_test.py`) — a
14-gene module frozen as part of the original panel design (VEGFA, KDR,
FLT1, ANGPT1, ANGPT2, TEK, HIF1A, NOS3, EDN1, OCLN, CLDN5, TJP1, CDH5,
PECAM1 — not selected post hoc for this test), tested via permutation
(mean |Wald statistic| vs. 10,000 random same-size gene sets from the
full transcriptome):

- **Optic nerve: p=0.014** — the module as a whole shows more
  differential expression than chance. VEGFA is the strongest single
  gene, but its own receptor *KDR* (down, same direction) and *OCLN*
  (barrier, up) also show real nominal signal in a mechanistically
  coherent pattern.
- **Retina: p=0.079** — not significant, consistent with VEGFA itself
  showing no signal there (stat=-0.79).

This is real, additive support for the vascular/fluid-shift mechanism
being a tissue-specific *program*, not just one isolated gene.

**5c. Cell-composition marker-score check** (`src/cell_composition_check.R`)
— canonical single-gene markers for 5 cell types (endothelial: *Pecam1*,
*Cldn5*, *Cdh5*; astrocyte: *Gfap*, *Aqp4*, *Slc1a3*; oligodendrocyte:
*Mbp*, *Plp1*, *Mog*; microglial: *Aif1*, *Cx3cr1*, *Tmem119*;
axonal: *Nefl*, *Nefm*, *Nefh*), scored per sample (mean z-score across
each type's markers) in optic nerve:

- **No composition shift**: none of the 5 scores differ between uG and
  Ground (all p>0.6) — no evidence flight changed the tissue's cell-type
  mixture.
- **VEGFA survives adjustment**: refitting with the endothelial score as
  a covariate barely changes VEGFA's estimate (log2FC -1.16→-1.11) and
  *strengthens* significance (p=0.000175→0.000088). The signal is not an
  artifact of shifted endothelial cell proportions.

**5d. DESeq2-consistent leave-one-out** (`src/deseq2_leave_one_out.R`) —
the earlier leave-one-out check (Phase 1/Results) used Welch's t-test on
GeneLab's deposited normalized values, not a refit of the DESeq2 model
itself. This analysis refits the full `DESeqDataSetFromTximport` model
17 times per tissue (once per Ground/uG animal dropped), re-estimating
size factors and dispersions from the reduced sample each time, then
re-extracts the uG-vs-Ground contrast for VEGFA (optic nerve) and CBS
(retina):

- **VEGFA (optic nerve): 17 of 17 refits remain p<0.05** (log2FC ranges
  from -1.05 to -1.24 across the 17 single-animal-dropped models).
- **CBS (retina): 17 of 17 refits remain p<0.05** (log2FC ranges from
  +0.86 to +1.76).
- No single animal's removal reverses or nullifies either result — this
  rules out a single-animal outlier as the source of either signal, but
  (like any leave-one-out) cannot rule out a confound shared across an
  entire cohort (e.g., a batch/handling difference affecting all flight
  or all ground animals alike).

Outputs: `results/tables/deseq2_loo_optic_nerve_Vegfa.csv`,
`results/tables/deseq2_loo_retina_Cbs.csv`.

## Phase 6: PI-style review response (figures, tables, wording)

A third review (PI-style read of the full PI-review copy) flagged figure/
caption mismatches, imprecise wording, and documentation gaps. Each claim
was checked against project data before acting; two specific numeric
claims (a 7-sample low-RNA-input/no-ERCC list, and exact centrifuge rpm
per G-level) could not be verified from files in this repo and were left
as `[AUTHOR: ...]` placeholders rather than fabricated.

**Verified and fixed:**
- **Figure 3** (`src/gene_deepdive.py`): x-axis said "0.66G" while the rest
  of the manuscript uses "0.67G" (real bug, confirmed in code) — fixed the
  display label. The boxplot's own outlier fliers and the stripplot's
  individual points were two unrelated, visually similar marker sets
  (confirmed) — disabled `showfliers`. QC-flagged samples were not
  visually distinguished at all — added red-X markers + legend, using the
  three RINe<5/unmeasured samples already established in Phase 2.
- **Figure 5**: found a real, previously-undetected bug, not just a
  visibility issue. The RFID-verified pairing in this dataset is *within
  mouse across tissue* (each mouse has one retina + one optic-nerve
  sample); condition (Ground/uG) is *between* mice, since no mouse is
  measured in more than one condition. The old code pivoted on condition
  and tried to connect each mouse's "Ground value" to its "uG value" —
  values that never both exist for the same mouse — so matplotlib
  silently dropped every individual-mouse line (all-NaN segments), and
  only the two group-mean lines were ever visible. Rebuilt with tissue on
  the x-axis; the corrected figure now visibly shows the interaction
  (steeper retina-to-optic-nerve rise in Ground than in uG). Cbs moved to
  a supplementary figure (S1) to stop diluting the main Vegfa result.
- **Figure 1**: was a generic workflow diagram; caption claimed animal/
  sample counts it didn't show. Redesigned as an actual sample-flow
  diagram (36 mice → flight/ground split → 35-animal paired subset →
  5 condition arms with n → analysis stages).
- **Figures 2 and 4**: converted from -log10(p) ranked/grouped bars to
  forest plots (log2FC + 95% CI). Verified the specific complaint that
  motivated this for Figure 4: the QC-filtered Vegfa log2FC is smaller in
  magnitude than the all-samples estimate (-1.16 to -1.04) even though its
  q-value drops (0.0084 to 0.0006) — precision improved, effect size did
  not grow, and "strengthened" (used in the old Figure 4 and in Results
  prose) was replaced throughout with language that separates the two.
  All figures regenerated at 300 dpi (previously 150-200 dpi).
- **Pooled panel-vs-transcriptome-family FDR check**: reviewer's claimed
  pooled q-values (95 candidate gene-tissue tests treated as one family)
  were independently recomputed and matched to 3-4 significant figures;
  the same six genes clear q<0.05 either way (Supplementary Table S9).
- **DESeq2 95% CI for Vegfa** ([-1.77, -0.56]) and the **TOST-vs-DESeq2
  scale mismatch** (-0.263 Welch mean difference vs. -0.214 DESeq2
  coefficient for the same 1G-vs-Ground comparison) were both
  independently recomputed and confirmed real; both are now reconciled in
  text rather than presented as interchangeable numbers.
- **MTHFR/MTRR inconsistency**: `src/sans_markers.py` described MTHFR as
  having the "strongest human genetic SANS association," while the
  Introduction (correctly) cites MTRR A66G and SHMT1 C1420T for that
  association (Zwart et al.) — a real internal contradiction. Fixed the
  panel descriptions and regenerated the affected result tables so the
  Role/rationale text stays consistent with the cited literature.
- Softened "-selective" to "-predominant" for Vegfa's tissue-specificity
  claim (title and throughout), since the joint interaction model tests a
  fixed effect without a mouse-level random intercept — a true
  repeated-measures, full-panel version (e.g., limma-voom/dream, mouse as
  random effect) is a further refinement that has not been run. Softened
  "confirms"/"validated" language around the equivalence test's negative
  control to avoid implying it validates the margins' biological meaning.
  Restructured Table 1 and Supplementary Table S1 (split into S1A panel
  definition / S1B statistics) per the review's suggested column layout.
  Relabeled Supplementary Table S4's comparison names to neutral
  descriptions instead of "the restoration claim" / "negative control."
  Added a Cook's-distance-is-not-a-quality-score caveat to Supplementary
  Table S2.

**Left unverified at this point in the project, later resolved:** a
specific list of optic-nerve libraries reportedly under 30ng RNA input,
and the exact centrifuge rpm for each artificial-gravity level. At this
phase our local metadata pull had RINe and read depth only. The RNA-input
figure was later found directly in each tissue's own ISA-Tab
`i_Investigation.txt` file (seven optic-nerve libraries, two retinal
libraries under 30ng against a ~100ng target) and used for the low-input
sensitivity analysis in the submitted manuscript (Supplementary Table
S13); a per-sample ERCC pass/fail call was never found in the deposited
metadata and is disclosed as unavailable, not left as an author
placeholder. The centrifuge rpm figure was never found and is not in the
manuscript. The three most extreme PCA outliers in the optic-nerve 0.33G
group (FLT02, FLT10, FLT18, by PC2 magnitude) *were* confirmed directly
from `results/tables/qc_optic_nerve_pca.csv`, already computed in Phase 2.

**Deferred at the end of Phase 6, done in Phase 7 below:** the review's
top-priority ask — a true repeated-measures, full-panel tissue-interaction
model with mouse as a random effect, run across all 48 testable genes.

Still deferred: per-gene literature citations for the 49-gene panel beyond
the module-level references already in Supplementary Table S1A; DOCX
heading styles, alt text, and other Word-production polish for journal
conversion.

## Phase 7: repeated-measures, full-panel tissue-interaction model

The single largest item left open at the end of Phase 6.
`src/joint_tissue_interaction_mixed_model.R` combines what the two earlier
tissue-interaction analyses each got half right:

- Phase 3's two-gene model (`src/paired_mixed_model.R`) had the correct
  repeated-measures structure (`expr ~ tissue*condition + (1|mouse)`,
  mouse as a random effect linking each animal's retina and optic-nerve
  sample) but only tested the 2 genes already nominated by the primary
  screen, on separately-VST-transformed tissues.
- Phase 5a's joint model (`src/joint_tissue_interaction.R`) tested the
  full 48-gene panel from one jointly-normalized DESeq2 model, but as a
  fixed effect only — no mouse-level term, so the actual within-mouse
  pairing wasn't part of the statistical model even though the samples
  are paired.

Phase 7 does both at once: VST expression from the same jointly-normalized
`DESeqDataSetFromTximport` model as Phase 5a, then `expr ~
tissue*condition + (1|mouse)` fit per gene via lme4/lmerTest
(Satterthwaite F-test) across all 48 panel genes, BH-corrected across the
panel.

**Result: *Vegfa* is the panel's one robust interaction hit** (F=24.05,
df=1,15, p=0.00019, panel q=0.0092) — confirming both earlier, simpler
versions of this test.

**Also found, and reported rather than hidden: *Col4a1* and *Col1a1* do
not survive this stricter test** (p=0.045, q=0.31 and p=0.032, q=0.26,
respectively), even though both reached panel significance (q=0.003 and
q=0.006) in Phase 5a's fixed-effect model. This is the exact scenario the
repeated-measures structure exists to catch — a difference that looked
real under a simpler model didn't hold up under the more rigorous one —
and it has been propagated through the manuscript (Abstract, Results,
Table 1, Discussion, Limitations) rather than left as a discrepancy
between documents.

14 of 48 gene-level models reported a singular (boundary) fit (mouse-level
variance estimated at or near zero) — a normal occurrence at n=17 mice,
not an error, but worth disclosing; *Vegfa*'s model was not one of them.

Outputs: `results/tables/joint_tissue_interaction_mixed_model_panel.csv`
(per-gene results), `results/tables/joint_tissue_interaction_mixed_model_data.csv`
(long-format expression data underlying the fits). Figure 5 and its legend,
Table 1, the Abstract, and the Results/Discussion/Limitations text were all
updated to cite this model as primary; the two simpler models are retained
in the supplement (Tables S3 and S5) since comparing all three is itself
part of the finding.

## Phase 8: secondary AG interaction + one-carbon module test

The two remaining feasible items from the Phase 6 "remaining" list
(external replication, protein validation, and a larger cohort are not
feasible from this repo's data; these two were).

**8a. Secondary artificial-gravity tissue-interaction model**
(`src/joint_tissue_interaction_mixed_model_AG.R`) — the PI-style review's
suggested model formula included a second contrast alongside the primary
one, `(optic_nerve_1G - optic_nerve_uG) - (retina_1G - retina_uG)`, testing
whether the AG-attenuation effect itself differs by tissue. Not built in
Phase 7. Same repeated-measures, jointly-normalized, full-panel structure
as the primary model (Phase 7), applied to uG-vs-1G-AG instead of
Ground-vs-uG (11 mice instead of 17):

- **No gene reaches panel significance.** *Vegfa* is again the nominal top
  hit (F=5.60, df=1,18, p=0.029), consistent in direction with the primary
  result, but panel q=0.88 after correction.
- Read as an underpowered null, not a negative result — 11 mice for this
  contrast vs. 17 for the primary one, and a within-flight contrast has a
  smaller expected effect size than flight-vs-ground.

Output: `results/tables/joint_tissue_interaction_mixed_model_AG_panel.csv`.

**8b. One-carbon-metabolism module test** (`src/one_carbon_module_test.py`)
— flagged as "not attempted" in every earlier phase. Direct structural
copy of the vascular/barrier module test (Phase 5b), applied to the
panel's other frozen mechanism category: *MTHFR*, *MTRR*, *MTR*, *TCN2*,
*CBS*, *SHMT1* (6 genes, all testable in both tissues).

- **Retina: p=0.006** — the module as a whole shows more differential
  expression than chance, even though *CBS* and *MTRR* individually move
  in opposite directions (the test evaluates magnitude, not direction).
- **Optic nerve: p=0.063** — not significant.
- This is the mirror image of the vascular/barrier module result
  (optic-nerve-significant, retina-not) — a genuine tissue-dissociation
  pattern between the two mechanism-level modules in the panel, not
  something either module test was designed to produce.

Outputs: `results/tables/one_carbon_module_test.csv`,
`one_carbon_module_genes_optic_nerve.csv`, `one_carbon_module_genes_retina.csv`.

Both results integrated into Results (two new paragraphs), Methods (two
new paragraphs), Limitations (removed the "not attempted" language), and
Supplementary Tables S11/S12 in the PI-review copy.

## Phase 9: third-round documentation fixes (correctness bugs + wording)

A third review (arriving after Phase 7/8 were already done, though written
as if the repeated-measures model were still pending) caught several real
issues, verified individually before fixing:

**Confirmed real bugs:**
- **`body_para()` bold lead-ins bypassed italic parsing.** Every Results/
  Discussion paragraph's bold topic sentence (e.g., "Optic-nerve *Vegfa*
  is the strongest...") was added as a single raw bold run instead of
  being parsed for `*gene*` -> italic markup, so the actual .docx showed
  literal asterisks around gene names in every bold lead-in. One-line fix
  in `manuscript_content.py`'s `body_para()`. Also removed three literal
  backtick-wrapped code identifiers (backticks aren't parsed either).
- **Col1a1/Col4a1 Results paragraph was factually wrong.** Said both genes
  were "filtered out of the single-tissue retina model" -- true for
  Col4a1, false for Col1a1 (it's untestable in *optic nerve*, and is
  already one of the six primary single-tissue panel hits *in retina*,
  q=0.016). Rewritten to state each gene's actual untestable tissue
  correctly.
- **"Absent from the processed count matrix" was contradicted by the rest of the manuscript.** Verified directly: Col1a1 has
  substantial optic-nerve counts (baseMean~18,500) and IS present in the
  RSEM matrix; DESeq2 returned `pvalue=NaN` for it in that single-tissue
  model, almost certainly Cook's-distance outlier flagging given the high
  count, not independent low-count filtering and not absence. Methods and
  Supplementary Table S1A both corrected to describe this precisely
  ("non-missing DESeq2 p-value," not "present in the count matrix").

**Verified as NOT bugs (reviewer's concern didn't hold up against the code):**
- TOST margin/comparison units: `equivalence_test.py` already log2-
  transforms per-sample values before computing the mean difference
  (line 73), so the comparison and the margins are already on the same
  log2FC scale. The manuscript's wording was just ambiguous about this;
  clarified rather than changed the analysis.
- The specific claim that `sans_pipeline.py` "still" double-adjusts
  GeneLab's LRT p-value: that bug was already fixed in an earlier phase
  (the fix is documented in the file's own docstring). Added a
  superseded-script notice instead, since the file's output genuinely
  isn't what the manuscript cites.

**Wording softened to match what the analyses actually support:**
cell-composition "not attributable to" -> "did not indicate a large
shift" (three-marker scores are a coarse check, not deconvolution);
vascular/one-carbon module "frozen"/"enriched" -> "exploratory"/"showed
stronger evidence... although no direct comparison was performed"
(no dated prespecification record exists, and the permutation null isn't
expression-matched -- both now disclosed in Methods/Limitations); LOO
"rules out a single-animal outlier" -> "no single animal was necessary
for..." plus the actual 13/17 and 16/17 transcriptome-adjusted-
significance retention counts (nominal p<0.05 was 17/17 for both, that
distinction wasn't reported before); "retinal Vegfa was unchanged" ->
"showed little estimated change... (log2FC=-0.08, panel q=0.68)";
"conventional ±0.5" margin -> "exploratory ±0.5"; "threshold concentrated
at the highest gravity level" -> "descriptively compatible with," since
no nonlinear-vs-linear model comparison was actually run. Added the 95%
CIs the review requested for the 1G-vs-uG (log2FC=+0.95, [0.26, 1.64])
and 1G-vs-Ground (log2FC=-0.21, [-0.79, 0.36]) Vegfa estimates.

**Tables/figures:** Figure 3's y-axis label corrected to "tximport/DESeq2
normalized counts" (median-of-ratios alone is inaccurate once
tximport-derived normalization factors are in play); Figure 4's gene
labels changed from all-caps human-style (VEGFA) to mouse-style (*Vegfa*,
italic); Supplementary Table S1A's testability columns renamed to state
precisely what they mean ("non-missing DESeq2 p-value," not "testable in
RSEM output"); Supplementary Table S5 lost its redundant Role column (now
only in S1A) and gained SE/95% CI/contrast-direction columns with a
footnote defining the sign convention; added Supplementary Table S7c
(the five cell-type marker scores' actual group-comparison statistics,
supporting the "all p>0.6" claim, which had no table behind it before).

**Not done this pass, flagged rather than silently skipped:** a dedicated
inferential AG-contrast forest plot (uG/0.33G/0.67G/1G vs. ground, with
equivalence bounds); a supplementary PCA figure colored by condition and
QC status; expression-matched null redraws for the two module permutation
tests (currently uniform-random, now disclosed as a limitation); Word
heading styles, figure alt text, and repeating table headers; a funding
statement and CRediT-taxonomy author contributions; splitting Figure 5's
caption cleanly across a page break. These are real, reasonable asks —
just not completed here.

## Phase 10: the five items deferred at the end of Phase 9

All five were completed in this pass.

**Expression-matched module-test null** (`src/module_test_utils.py`, new
shared helper) — the original permutation null drew random genes uniformly
from the transcriptome; added a stricter null where each module gene is
replaced by one gene from the *same expression decile*, since more highly
expressed genes tend to yield more stable Wald statistics. Result was
substantive, not just a formality: **the vascular/barrier module's
optic-nerve result does not survive expression-matching** (p=0.014 to
p=0.102), while **the one-carbon module's retina result does**
(p=0.006 to p=0.024). This changes the evidentiary weight of the
vascular/barrier module — it's now reported as the weaker of the two
module-level findings, not a second confirmed result alongside *Vegfa*
and the one-carbon module. Propagated through Abstract, Results (both
module paragraphs rewritten), the Discussion paragraph that had cited it
as independent support, Methods, Limitations, and Supplementary Tables
S6a/S12a (both null constructions now shown side by side).

**Supplementary Figure S2 (PCA)** — both tissues, PC1 vs. PC2, colored by
condition, QC-flagged optic-nerve samples marked with a red X; visibly
shows the three RINe-flagged samples separated on PC2. Built from the
PCA already computed in Phase 2 (`results/tables/qc_*_pca.csv`).

**Supplementary Figure S3 (AG contrasts)** — all five DESeq2 contrasts for
optic-nerve *Vegfa* (uG-vs-Ground, 0.33G/0.67G/1G-vs-uG, 1G-vs-Ground) as
one forest plot, log2FC with 95% CI and each contrast's own panel q, with
the two exploratory TOST equivalence margins shown as shaded bands at the
1G-vs-Ground row — visualizes directly why the point estimate looking
close to zero didn't establish equivalence (the CI extends well past both
margins).

**DOCX production polish** (`manuscript_content.py`): a real "GSR Section
Heading" Word style now backs every section heading (previously just bold
text with no style, invisible to Word's navigation pane); alt text added
to all 8 embedded images via direct `docPr` XML manipulation
(`set_last_picture_alt_text`); all 18 tables now have a repeating header
row (`make_table_header_repeat`, `<w:tblHeader/>`); `keep_with_next`/
`keep_together` applied to every figure-caption pair to reduce page-break
splits.

**Funding statement + CRediT contributions** — added a Funding Statement
section (currently "no specific funding," flagged `[AUTHOR: confirm]`)
and rewrote Author Contributions using the actual CRediT taxonomy
(Brand et al., 2015, added to References) instead of free-text
"conceived/acquired/analyzed."

## Phase 11: fourth-round review — a real rendering bug and a real panel gap

Most of this review's headline claims (AG interaction "still missing,"
one-carbon module "still missing") were stale — both were done in Phase 8.
Two of its specific, checkable claims were real, though, and neither had
been caught before.

**A genuine, previously-unnoticed rendering bug: single asterisks used for "tissue\*condition" collided across sentences.**
The manuscript's `*text*` -> italic parser pairs the first `*` it finds
with the next one, with no limit on how far apart they are. The Methods
paragraph describing the three tissue-interaction models used the R
formula notation `tissue*condition` three times in one paragraph -- three
unpaired single asterisks. The parser paired the first occurrence's `*`
with the second occurrence's `*`, silently deleting both characters and
italicizing everything in between, exactly matching the reviewer's
description ("tissuecondition, losing the multiplication/interaction
symbol"). Confirmed by directly testing the regex against the actual
paragraph text before fixing. Fix: replaced every formula instance of
`tissue*condition` with `tissue × condition` (Unicode multiplication
sign) throughout `manuscript_content.py` and `build_pi_review_copy.py` --
immune to the parser by construction, and typographically more standard
for an interaction term in prose anyway. Verified post-fix: zero
"tissuecondition"-pattern instances in the rendered document.

**Ocln was missing from the repeated-measures model for a reason that
doesn't actually apply to it.** `joint_tissue_interaction_mixed_model.R`
had reused the 48-gene panel list from the *fixed-effect* joint model
(`joint_tissue_interaction_panel.csv`), which excludes Ocln because its
DESeq2 Wald test in that specific model returned a non-estimable p-value
(baseMean=390, most likely a Cook's-distance outlier in that fit). But
the repeated-measures model fits `lmer` on VST values directly -- it
never runs that Wald test at all, so there was no actual reason to
exclude Ocln from it. Fixed both `joint_tissue_interaction_mixed_model.R`
and `joint_tissue_interaction_mixed_model_AG.R` to build their panel from
the union of each single-tissue screen's testable genes (49 of 49
curated genes) instead of the 48-gene Wald-test-passing subset, and
re-ran both. Result: **Ocln fits successfully and is not a significant
interaction** (primary model: estimate=+0.31, p=0.61, panel q=0.95;
secondary AG model: p=0.70) -- doesn't change any conclusion, but the
panel is now genuinely complete and the exclusion reason is gone.

While re-running, also added what the review separately asked for and
was genuinely missing: **interaction coefficient estimates and 95% CIs**
(not just F/p/q) in both models' output and Supplementary Tables S10/S11,
and a **formal `isSingular()` count** replacing an unreliable count of
printed R console warnings -- the true singular-fit count is 24 of 49,
not the 14 of 48 previously reported (R can silently collapse repeated
warning messages, so counting them was never a reliable method; this was
a real error in earlier reporting, now corrected and disclosed as such
in Limitations). Vegfa's own result is unaffected: interaction
estimate=-1.09, 95% CI [-1.53,-0.66], F=24.05, p=0.00019, panel q=0.0093
(was 0.0092 at n=48; negligible shift from the denominator change to
n=49). Col4a1/Col1a1 also essentially unchanged (q=0.31 and 0.27).

Also fixed: Supplementary Table S1B's footnote still said Col1a1/Col4a1/
Il6 were "absent from the processed count matrix" -- the exact
contradiction fixed everywhere else in Phase 9 but missed in this one
footnote. Corrected with the precise per-gene reason (Col1a1/Col4a1: Cook's-
outlier-type non-estimable p-value in one tissue; Il6: present in the
count matrix but essentially undetected, mean raw count 0.11 across 35
retina samples, not a filtering artifact). Also fixed Supplementary Table
S3's caption, which still said it was "superseded by Table S5" (the
intermediate fixed-effect model) and that the superseding model lacked a
mouse random effect -- both true when S5 was the most rigorous model
available, both wrong now that S10 (which has both the full panel and
the mouse random effect) supersedes it.

Not done this pass: recomputing candidate-panel q-values within each of
the 34 DESeq2 leave-one-out refits (would require rerunning the full
48-gene panel screen, not just Vegfa/Cbs, inside each refit -- a
substantial new computation, not a quick fix); moving detailed model-
history/module-permutation material out of the main Results into the
supplement (an editorial restructuring call, not made unilaterally); a
model-based (rather than Welch two-group) equivalence estimate on the
DESeq2 scale. Flagged for a future pass if wanted.

## Phase 12: fifth-round review — a real multiplicity gap, verified speculation, real abstract trim

Most "still missing" claims in this review were stale (the 49-gene panel
fix, interaction estimate/CI, and S1B/S3 caption fixes were all already
done in Phase 11 — checked directly against `joint_tissue_interaction_mixed_model_panel.csv`
before touching anything). Several items were genuinely new and correct:

**Module multiplicity was a real, uncorrected gap.** Four module-by-
tissue expression-matched-null tests are reported (vascular/barrier:
optic nerve p=0.102, retina p=0.362; one-carbon: optic nerve p=0.207,
retina p=0.024) but had never been corrected as a family. Verified the
math independently: BH correction across all four gives the retinal
one-carbon result **q=0.097, which does not survive q<0.05**. Rewrote
that Results paragraph to report this honestly — the retinal one-carbon
module is now described as nominal/exploratory evidence, not an
independently confirmed finding, and removed from the abstract entirely.

**"Most likely Cook's-distance flagging" was speculation — now verified.**
Directly tested Ocln (joint model) and Col1a1 (single-tissue optic-nerve
model) with `cooksCutoff=FALSE` and `independentFiltering=FALSE`: both
recover a p-value under `cooksCutoff=FALSE` (p=0.031 and p=0.63) but stay
NA under `independentFiltering=FALSE`, and both have a maximum per-sample
Cook's distance (4.71 and 4.70) far above the ~1 guideline — confirming
Cook's-distance outlier replacement as the specific mechanism, not
independent low-count filtering. Manuscript and Supplementary Table S1A
updated to state this as confirmed, not speculated.

**Abstract actually trimmed this time**, to the reviewer's explicit
keep-list (design, primary Vegfa estimate, retinal non-change, the
repeated-measures interaction result, the 1G-vs-uG estimate and
equivalence failure, the validation limitation) with Col1a1/Col4a1
history, both module analyses, and the endothelial marker-score result
moved out: 218 words (was ~270-340 across recent passes).

**Also fixed**: "prespecified" → "literature-curated" (Study Design
section); "conventional ±0.5" → "exploratory ±0.5"; the vascular module's
"decile" vs. "20 quantile bins" terminology conflict (a decile is
specifically 10 groups); added the missing `lmerTest` citation (Kuznetsova
et al., 2017) alongside the existing `lme4` one; added Vegfa's
transcriptome-wide DESeq2 significance (padj=0.026, verified) to the main
Results, not just buried in Supplementary Table S1B, per the review's
point that this means the headline result doesn't depend solely on the
candidate-panel correction strategy; reworded the leave-one-out heading
to "No single animal was necessary for the direction or nominal
significance of either estimate" (exactly what the analysis shows); the
AG-interaction paragraph no longer says its null result is "most
plausibly" power-related, since no formal power analysis was run; added
a 90% CI to the TOST equivalence test (`effect_size.tost_equivalence`
now returns `se`/`ci90_lo`/`ci90_hi`) and to Supplementary Table S4, and
reworded S4's caption to state plainly that the TOST and DESeq2 estimates
share a log2 scale but come from different statistical models.

**Checked and found not to be bugs**: the "Vegfa*'s" / "Vegfa* panel q"
literal-asterisk artifacts — searched the actual built .docx for this
exact pattern and found none in either file; likely from a
pre-Phase-11 snapshot, since the asterisk-collision fix in that phase
would have caught this class of error too.

**Not done, and why**: recomputing panel q-values inside all 34 LOO
refits (same reason as Phase 11 — substantial new computation); a
mouse-paired VST-difference sensitivity model (explicitly framed by the
reviewer as "optional," not a required new biological analysis); a
quantitative GeneLab-reproduction validation table (moderate new work,
not started); moving Supplementary Figure S3 into the main figure set
and the QC figure to the supplement (an editorial figure-ordering call,
not made unilaterally); citing the exact GeneLab pipeline commit and
exact centrifuge rpm (both still genuinely unverifiable from data in
this repo); archiving the code release with a fixed commit/DOI (requires
actually publishing the repository, outside what can be done here).

## Phase 13: sixth-round review — remaining "confirmed" language, singular-fit disclosure, and an overclaim caught by actually building the validation table

**"Confirms"/"confirmed" fixed at the two remaining problematic sites.**
Results heading "...interaction model confirms Vegfa as the panel's one
robust tissue-interaction hit" -> "...identifies Vegfa as the only
panel-FDR-significant tissue interaction"; Discussion "...confirmed Vegfa
as the panel's one robust tissue-interaction hit" -> "...supported a
larger flight-associated Vegfa response in optic nerve than retina."
Checked all 16 remaining uses of "confirm*" in the built PI-review docx
individually — none are the overclaiming pattern; all are either factual
verification language (RFID identity match, Cook's-distance check) or
explicitly written to *reject* overclaiming ("not a confirmed finding,"
"does not confirm").

**Singular fit now stated in the AG-interaction main text, not just the
supplementary table.** Vegfa's uG-vs-1G interaction model has a singular
random-effect fit (confirmed: `is_singular=TRUE` in the results table);
this is now named explicitly as a reason the analysis is inconclusive,
alongside sample size, rather than attributing the null result mainly to
an unperformed power analysis.

**Building the GeneLab validation table (as asked) caught a real,
previously-unverified overclaim.** The Methods said re-derived values
matched GeneLab's deposited values "to four decimal places for every gene
checked" — this had never actually been checked against the full 95-gene
panel. Built `src/genelab_validation_table.py` and ran it: correlation is
essentially perfect (log2FC r=1.000000, p-value r=0.999997), but only
**41 of 95 genes** actually match to four decimal places; the rest match
within 0.0014, not 0.0001. Corrected the Methods claim to the verified
numbers and added Supplementary Table S1C with the full per-gene
comparison — this is a good example of why the review's "either build it
or remove the claim" instruction matters: the claim as originally written
was not true at the precision stated.

**"Frozen" removed from the two remaining spots** (Methods' one-carbon
module definition, Discussion's "what we did perform" list) ->
"exploratory module... defined from the pre-existing candidate panel
before permutation testing" / "exploratory, panel-defined... module
tests." Added "VST-scale" wherever the repeated-measures interaction
estimate is reported (abstract, Results, AG paragraph), since it's not a
DESeq2 log2 fold change and readers could otherwise conflate the two.
Reworded the Cook's-distance explanation to state the actual mechanism
precisely (raw pvalue unavailable via Cook's-distance handling vs.
adjusted padj unavailable via independent filtering are different
DESeq2 mechanisms) rather than citing a "~1 guideline" DESeq2 doesn't
actually use as a fixed cutoff. Added the module multiplicity correction
(retinal one-carbon corrected q=0.097) to Limitations as well as Results,
so it isn't only visible in one place. Made the panel-provenance
citation gap explicit and per-mechanism (six of eight mechanism
categories still lack a supporting reference) rather than deferred to
"if a reviewer requests them" — did not fabricate the missing citations
themselves, since verifying six new mechanism-specific literature claims
is not something to do without an actual search.

## Status

**Phases 1-4 of the reviewer-recommended "minimum analysis package" are
done and validated.**

**Phase 1** — primary inference re-derived from raw RSEM counts using
GeneLab's exact method (tximport + DESeqDataSetFromTximport), not just
their precomputed table, with a genuine from-scratch statistical result
(panel-level BH-FDR on real raw p-values) that reproduces their published
numbers almost exactly wherever compared.

**Phase 2** — sample-level QC using objective per-sample RIN/Cook's
distance/PCA diagnostics, both all-samples and QC-filtered results shown
side by side (not just excluding whichever samples weakened the pattern —
per the reviewer's explicit instruction). Correctly demoted OCLN/NQO1 from
the hit list and further validated VEGFA.

**Phase 3** — paired tissue×condition mixed model, using a verified
per-mouse pairing (RFID match) between retina and optic nerve. Formally
confirms VEGFA's tissue-specificity (interaction p=0.00016) and formally
*rejects* CBS's tissue-specificity claim (interaction p=0.89) — the
project's single most important statistical correction, since it directly
tests the exact fallacy ("significant in one tissue ≠ tissue difference")
the reviewer warned about, rather than just asserting the caveat in prose.

**Phase 4** — TOST equivalence test for the "AG restores VEGFA" claim,
under two prespecified margins, validated with a negative control. Neither
margin supports "restored"; the honest conclusion is "genuinely unresolved
with current sample size," replacing the earlier hedge with a precise,
quantified statement.

Pipeline/scripts:
- `src/sans_pipeline.py` — GeneLab-precomputed panel screen (LRT
  double-adjustment bug fixed)
- `src/gene_deepdive.py` — VEGFA/CBS effect sizes, bootstrap CI,
  leave-one-out, boxplots (uses GeneLab's own per-sample values, unaffected
  by the tximport issue)
- `src/deseq_reanalysis.py` — first-pass raw-count recount using
  `pydeseq2`/plain normalization; kept for its diagnostic role, superseded
  by the R replication for final numbers
- `src/deseq2_genelab_replicate.R` — validated tximport/DESeq2 replication
  of GeneLab's exact pipeline (requires R + `.Rlibrary/`, see below)
- `src/deseq_panel_screen.py` — panel-level FDR screen, built on the R
  replication's output (all-samples)
- `src/deseq2_qc.R` — PCA (VST), Cook's distance, library-size QC
  diagnostics per sample, both tissues
- `src/deseq2_qc_filtered.R` — QC-filtered re-fit (optic nerve only;
  retina needed no exclusions)
- `src/qc_sensitivity_summary.py` — all-samples vs QC-filtered comparison
  table
- `src/paired_mixed_model.R` — verified RFID-based mouse pairing,
  `lmer`/`lmerTest` tissue×condition interaction test for VEGFA and CBS
- `src/equivalence_test.py` (+ `effect_size.tost_equivalence`) — TOST
  equivalence test for the AG-restoration claim, two prespecified margins,
  negative-control validation

Outputs in `results/tables/` and `results/figures/`.

**Remaining (not yet done, and not feasible from data in this repo):**
1. External replication (candidate datasets: OSD-397, OSD-194, OSD-100) or
   protein-level validation (IHC/ELISA/targeted proteomics) — no in-repo
   human SANS omics exists for this. Note: MHU-8's left eyes were fixed
   for histology/IHC in the original mission — worth asking the original
   investigators whether archived material exists for this specifically.
2. Larger artificial-gravity cohort, guided by a formal power/precision
   calculation, to resolve the still-unequivocal AG-restoration question
   (Phase 4) — requires new animals/data, not analysis of the existing set.
3. Per-sample RNA-input quantity was later found in each tissue's own
   ISA-Tab `i_Investigation.txt` file and used for the submitted
   manuscript's low-input sensitivity analysis (Supplementary Table S13);
   this item is resolved, not remaining. Per-sample ERCC pass/fail data and
   the exact centrifuge rpm per artificial-gravity level were never found
   in the deposited metadata and remain genuinely unavailable, disclosed as
   such in the manuscript rather than left as author placeholders.
4. Per-gene panel citations beyond the module-level references now in
   Table S1A; a competitive gene-set method accounting for inter-gene
   correlation for the two module tests (expression-matching was added
   in Phase 10, correlation-matching was not).

Done as of Phase 5: joint-normalization full-panel tissue-interaction
test, vascular/barrier module test, cell-composition marker-score check,
DESeq2-consistent leave-one-out. Done as of Phase 6: figure/caption
mismatches (Figs. 1, 3, 4, 5 redesigned or fixed), pooled-FDR sensitivity
check, MTHFR/MTRR internal-consistency fix, Table 1/S1 restructuring,
"strengthened" wording fix, TOST/DESeq2 scale reconciliation. Done as of
Phase 7: repeated-measures, full-panel tissue-interaction model (now
primary) — confirms *Vegfa*, and correctly rules out *Col4a1*/*Col1a1* as
interaction hits (they don't survive the stricter test). Done as of
Phase 8: secondary AG tissue-interaction model (inconclusive/underpowered,
not negative) and one-carbon-metabolism module test (significant in
retina, p=0.006, not optic nerve, p=0.063 — a mirror image of the
vascular/barrier module's tissue pattern). Done as of Phase 9: literal-
asterisk rendering bug, Col1a1/Col4a1 factual error, "absent from count
matrix" contradiction, and a round of wording softened to match what the
analyses support. Done as of Phase 10: expression-matched module-test
null (vascular/barrier module's optic-nerve result did not survive it),
Supplementary Figures S2 (PCA) and S3 (AG contrasts with equivalence
bands), Word heading styles/alt text/repeating table headers, funding
statement, and CRediT author contributions.

This is a multi-week undertaking — scope each remaining phase deliberately
rather than assuming "finish the paper" is one more step.

### Setup for the R replication

```
# R + Bioconductor were installed via winget + a project-local library to
# avoid needing admin rights or touching the system R library:
winget install --id RProject.R
# then, from this project's root:
"C:/Program Files/R/R-4.6.1/bin/Rscript.exe" -e "install.packages('BiocManager', repos='https://cloud.r-project.org', lib='./.Rlibrary')"
"C:/Program Files/R/R-4.6.1/bin/Rscript.exe" -e ".libPaths(c('./.Rlibrary', .libPaths())); BiocManager::install(c('DESeq2','tximport'), lib='./.Rlibrary', ask=FALSE)"

# then run:
"C:/Program Files/R/R-4.6.1/bin/Rscript.exe" src/deseq2_genelab_replicate.R
./.venv/Scripts/python.exe src/deseq_panel_screen.py
```

Requires the 70 per-sample `.genes.results` files (35 per tissue) — pulled
selectively via `download_selected`, ~400MB total, not committed
(`data/raw/OSD-758/`, `data/raw/OSD-759/`).
