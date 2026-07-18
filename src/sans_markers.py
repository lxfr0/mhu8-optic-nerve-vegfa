# Candidate gene symbols to screen for on retina/optic-nerve transcriptomic
# (or proteomic) panels, chosen for mechanistic relevance to Spaceflight-
# Associated Neuro-Ocular Syndrome (SANS). Grouped by proposed mechanism;
# see the inline comments for the rationale behind each group.
# gene_symbol -> short description of its role
#
# All symbols are UPPERCASE (human-style); when screening a mouse dataset,
# uppercase the dataset's own gene-symbol column before matching (mouse
# symbols are Title-case by convention, e.g. "Aqp4" -> "AQP4").
SANS_MARKERS = {
    # --- Cephalad fluid shift / vascular-angiogenic response ---
    # Headward fluid shift under microgravity is the leading proposed driver
    # of SANS; these genes mediate vascular permeability and angiogenic
    # response to the resulting choroidal/venous engorgement.
    'VEGFA': 'VEGF-A (vascular permeability, angiogenic response to fluid shift)',
    'KDR': 'VEGFR2 (VEGF receptor, endothelial signaling)',
    'FLT1': 'VEGFR1 (VEGF receptor)',
    'ANGPT1': 'Angiopoietin-1 (vascular stabilization)',
    'ANGPT2': 'Angiopoietin-2 (vascular destabilization, counteracts ANGPT1)',
    'TEK': 'Tie2 (angiopoietin receptor)',
    'HIF1A': 'HIF-1alpha (hypoxia/venous-congestion response)',
    'NOS3': 'eNOS (vascular tone, endothelial nitric oxide synthase)',
    'EDN1': 'Endothelin-1 (vasoconstriction)',

    # --- Blood-retinal barrier / tight junction integrity ---
    # Optic disc edema and choroidal folds in SANS suggest barrier
    # disruption; these genes maintain the blood-retinal/blood-brain barrier.
    'OCLN': 'Occludin (tight junction protein)',
    'CLDN5': 'Claudin-5 (endothelial tight junction, blood-retinal barrier)',
    'TJP1': 'ZO-1 (tight junction scaffold protein)',
    'CDH5': 'VE-cadherin (endothelial adherens junction)',
    'PECAM1': 'CD31 (endothelial cell-cell junction)',

    # --- One-carbon metabolism / homocysteine pathway ---
    # Human genetic association with SANS risk (Zwart et al., 2016, 2023):
    # astronauts/bed-rest participants carrying MTRR A66G or SHMT1 C1420T
    # risk alleles show greater optic disc edema and retinal thickness
    # change, hypothesized to act via vascular/endothelial effects of
    # elevated homocysteine. MTHFR is pathway-adjacent (same one-carbon
    # cycle) but is not itself the gene reported with that human genetic
    # association -- see Introduction for the cited literature.
    'MTHFR': 'Methylenetetrahydrofolate reductase (one-carbon metabolism)',
    'MTRR': 'Methionine synthase reductase (one-carbon metabolism; human genetic SANS association, MTRR A66G)',
    'MTR': 'Methionine synthase',
    'TCN2': 'Transcobalamin 2 (B12 transport; SANS genetic association)',
    'CBS': 'Cystathionine beta-synthase (homocysteine clearance)',
    'SHMT1': 'Serine hydroxymethyltransferase 1 (one-carbon metabolism; human genetic SANS association, SHMT1 C1420T)',

    # --- Aquaporins / fluid and water transport ---
    # Candidate mediators of retinal/optic-nerve-head edema under sustained
    # fluid shift.
    'AQP1': 'Aquaporin-1 (water channel, ciliary body/retina)',
    'AQP4': 'Aquaporin-4 (glial water channel, optic nerve astrocytes)',
    'AQP9': 'Aquaporin-9',

    # --- Glial activation / neuroinflammation (retina + optic nerve) ---
    # Optic nerve head astrocyte/Muller glia activation is a hallmark of
    # papilledema-like optic disc edema seen in SANS.
    'GFAP': 'Glial fibrillary acidic protein (astrocyte/Muller glia activation marker)',
    'AIF1': 'Iba1 (microglial activation marker)',
    'TNF': 'TNF-alpha (neuroinflammation)',
    'IL6': 'Interleukin-6 (neuroinflammation)',
    'IL1B': 'Interleukin-1 beta (neuroinflammation)',
    'NFKB1': 'NF-kB (inflammatory transcription factor)',
    'CX3CR1': 'Fractalkine receptor (microglial surveillance/activation)',

    # --- Oxidative stress ---
    # Retinal ganglion cells and optic nerve axons are highly susceptible
    # to oxidative injury; radiation + fluid-shift stress could compound.
    'NFE2L2': 'Nrf2 (master oxidative-stress response transcription factor)',
    'SOD2': 'Manganese superoxide dismutase (mitochondrial oxidative stress)',
    'GPX1': 'Glutathione peroxidase 1',
    'HMOX1': 'Heme oxygenase-1 (oxidative/inflammatory stress response)',
    'NQO1': 'NAD(P)H quinone dehydrogenase 1 (Nrf2 target, oxidative stress)',

    # --- Extracellular matrix / optic nerve sheath / IOP regulation ---
    # ECM remodeling of the optic nerve sheath and peripapillary tissue is
    # proposed to contribute to optic disc edema and nerve sheath distension.
    'MMP9': 'MMP9 (ECM remodeling, optic nerve sheath)',
    'MMP2': 'MMP2 (ECM remodeling)',
    'TIMP1': 'TIMP1 (MMP inhibitor, ECM homeostasis)',
    'COL4A1': 'Collagen IV alpha 1 (basement membrane, optic nerve sheath)',
    'COL1A1': 'Collagen I alpha 1 (connective tissue remodeling)',
    'SPARC': 'Osteonectin/SPARC (ECM regulation, also expressed in eye tissue)',
    'TGFB1': 'TGF-beta 1 (ECM remodeling, fibrosis)',

    # --- Retinal ganglion cell stress / neurodegeneration ---
    # Direct markers of RGC health, relevant since SANS involves optic
    # nerve/RGC structural changes (peripapillary retinal folds, cotton
    # wool spots).
    'RBPMS': 'RNA-binding protein with multiple splicing (retinal ganglion cell marker)',
    'SNCG': 'Gamma-synuclein (retinal ganglion cell marker)',
    'THY1': 'CD90 (retinal ganglion cell marker)',
    'BDNF': 'Brain-derived neurotrophic factor (RGC survival/neuroprotection)',
    'NTRK2': 'TrkB (BDNF receptor, RGC survival signaling)',

    # --- Complement / systemic immune (emerging SANS literature) ---
    'C3': 'Complement C3',
    'CFH': 'Complement factor H (retinal complement regulation, AMD-associated)',
}
