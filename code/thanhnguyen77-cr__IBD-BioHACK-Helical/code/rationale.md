# Biological rationale

**Data.** The atlas holds 300,000 cells but only 343 patients, one biopsy each, so we tested per patient, not per
cell — 300,000 cells are not 300,000 independent samples, and treating them as such is the fastest route to a
confident wrong answer; QC removed low-quality and off-lineage cells (73% kept), every hit had to replicate
across the atlas's two independent donor cohorts, and we added specificity against 50 other cell types plus
ligand–receptor pairs active between fibroblasts and macrophages. **Model.** On Helical we ran every gene twice
through Geneformer and scGPT — knocked out in inflamed cells *and* overexpressed in healthy ones — crediting it
only where both opposite perturbations agreed, because planted decoys (genes strongly up in disease but known to
be passive markers) beat our real candidates on a single-direction readout; tested honestly the paired filter is
a weak positive in fibroblasts (91% of passers are established targets against a 79% base rate, Fisher p=0.18)
and falls below base rate in macrophages, so macrophage credit is halved, and genes the screen could not cover
take the median of those it did rather than a penalty. **Ranking.** Places in the 100 come from reserved slots
for clinical-stage targets plus a blended score (causal evidence 52%, model consistency 25%, single-cell data
15%, tractability 8%), and the evidence tier then sets the order — approved **for IBD** → phase 3 → phase 2 →
monogenic → GWAS locus that is also a Mendelian disease gene → GWAS → other clinical → experimental — where tier
0 is defined from FDA/EMA indication text plus a mechanism-specificity test rather than from prose, and is
ordered by how many distinct approved IBD agents name the target, which puts TNF and its four antibodies at 1;
ranks 1–25 are that pipeline end to end, and below 25 we deferred to Open Targets' IBD associations rather than
let two cell types rank genes they never measured, so 69 of the 100 are ours and 31 are theirs. **Avoided.**
Non-coding, mitochondrial, ribosomal, housekeeping, immunoglobulin, TCR and HLA genes; genes essential across
1,254 DepMap cell lines; passive response markers; genes lower in disease; promiscuous drugs, where
pentoxifylline alone nominates 25 phosphodiesterases; and polypharmacology passengers — ritlecitinib is approved
for alopecia, not IBD, and was pushing BTK, ITK and TEC above TNF until we required the licence itself to name
IBD. **Example — OSMR, rank 23.** Up in inflamed fibroblasts, replicated in both donor cohorts, 16.8-fold
fibroblast-enriched against 50 other cell types and consistent under both opposite perturbations; its ligand OSM
rises in neighbouring macrophages and high OSM predicts which patients fail anti-TNF therapy, so the pair
recovers both ends of a myeloid→stromal circuit that current biologics miss, and vixarelimab has reached phase 2.
