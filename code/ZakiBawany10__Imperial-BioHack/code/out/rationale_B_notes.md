# Rationale notes — Packet B (priors)

**(a) Genetics.** Human genetic support is scored from Open Targets Platform *direct*
target–disease associations for Crohn's disease (MONDO_0005011) and inflammatory bowel
disease (MONDO_0005265), using the `genetic_association` evidence score, whose GWAS
component is Open Targets' locus-to-gene (L2G) model over fine-mapped credible sets.
Because the atlas is Crohn's-only, genetics = 0.7 × CD + 0.3 × IBD; we use direct rather
than indirect associations because indirect IBD already propagates Crohn's evidence and
would count it twice (UC, MONDO_0005101, is kept as an annotation column only). We deliberately
did not add a TWAS floor (Devall et al., J Crohn's Colitis 2022): it is IBD-wide rather than
Crohn's-specific, TWAS over-calls co-regulated neighbouring genes, and a 0.5 floor could only
lift genes with weak fine-mapped support, so genetics rests on Open Targets alone. Non-zero scores are rank-normalised onto (0, 1]; no evidence stays 0. In total
1,334 protein-coding genes carry genetic support. Genetics is a weighted score, not a filter,
and is capped at 30% of the total because L2G is trained partly on known drug targets: it
helps recover established targets but is biased against novel ones.

**(b) Genes excluded.** Before ranking, 7,248 genes were hard-removed as technical or
non-actionable signal (matched on HGNC symbol across all locus types): ribosomal proteins
(RPL* 1,198; RPS* 587), mitochondrially encoded genes (MT-* 37), haemoglobins (HBA* 3, HBB* 2,
HBD 1), histones (115 in total: H1-* 12, H2A* 34, H2B* 31, H3* 22, H4* 16; restricted to HGNC's
histone gene groups so look-alike symbols are not caught), immunoglobulin segments (IGH* 210,
IGK* 109, IGL* 99), HLA genes (44), long intergenic non-coding RNAs (LINC* 2,342) and antisense
transcripts (*-AS1 2,501). Each gene is counted once, under the first class it matches. The filter was checked by
hand rather than applied blindly: the RPS6KA/RPS6KB kinases (RSK and S6K) match the `RPS*`
prefix but are signalling kinases with small-molecule chemistry, not ribosomal proteins, so
they were deliberately kept. A further 521 genes from four MSigDB hallmark sets (IFN-α and
IFN-γ response, inflammatory response, TNF-α signalling via NF-κB) are down-weighted × 0.85
rather than removed, because generic inflammation markers would otherwise crowd out
disease-specific mechanisms.

**(c) Worked example: the OSM–OSMR/IL6ST circuit, and why cell type matters.** Oncostatin M
(OSM) from inflammatory myeloid cells signals through the OSMR–IL6ST (gp130) receptor on
stromal cells; high mucosal OSM predicts failure of anti-TNF therapy in IBD, and blocking it
attenuates anti-TNF-refractory colitis in mice (West et al., Nat Med 2017;23:579–589). Our atlas shows the two halves
of the circuit in different cells: *OSM* is induced in diseased macrophages (log2FC 1.5), while
its receptor *OSMR* is essentially fibroblast-restricted (expressed in 38% of fibroblasts vs
<1% of macrophages), rises with disease (log2FC 0.95) and increases across donor groups
(healthy < intermediate < diseased). *OSMR* also has strong Crohn's genetic support (genetic
score 0.95) and a phase 2 IBD antibody (vixarelimab). The co-receptor *IL6ST* is expressed in
both cell types but scores far higher in fibroblasts (disease-specificity 0.93 vs 0.69 in
macrophages). This matches the perturbation result in the source study (Immunai/AstraZeneca,
bioRxiv 2026.02.06.699999): knocking out *IL6ST* in OSM-stimulated fibroblasts was
anti-fibrotic, whereas the same knockout in macrophages *increased* inflammatory output. The
same gene can be a good target in one cell and a liability in another, which is why we score
every candidate per cell type rather than in bulk, and why the rationale names the cell type
each target should be hit in. (IL6ST also has clinical precedence in IBD: the
trans-signalling blocker olamkicept succeeded in a phase 2 UC trial, Zhang et al.
JAMA 2023.)
<!-- Numbers from scores_expression.csv v1 (cc25b4c) and scores_priors.csv (9471271). Re-check
     if Zaki re-runs expression. West et al. verified via Crossref, doi:10.1038/nm.4307. -->


**(d) Limitation: direction of effect.** Our genetic and clinical evidence shows *that* a gene
is implicated in Crohn's disease, not *which way* to drug it, so a few high-ranked genes are
genetics-driven but have an unclear or opposite therapeutic direction: CYLD restrains NF-κB
signalling, and BCL2L11 (BIM) promotes apoptosis, so inhibiting either could worsen
inflammation rather than relieve it. We kept them because the target list we are scored
against is evidence-based, but we would check the risk-allele direction (and look for
agonist rather than inhibitor chemistry) before taking them forward.
