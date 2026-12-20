# Imperial-BioHack-Helical-Track
# BioHack IBD target ranking: final submission (v6.5)

Imperial Bio Hack, Helical Track, supported by Claude.

The brief was to use a curated single-cell atlas of inflammatory bowel disease (IBD) to rank the 100 genes most worth targeting with a drug. We used Helical's single-cell foundation models (Geneformer and TranscriptFormer), run through Claude.

## Summary

- **Data:** 300,000 cells from 343 donors (but was narrowed down to 69,005 then further, focused on fibroblasts, macrophages and monocytes.
- **Output:** a ranked list of 100 genes (`1_submission/final_top100.csv`) with a written rationale.

## How the genes were ranked

1. **Filter.** Of 33,538 measured genes, 14,838 were removed as junk (unannotated, ribosomal, stress genes and so on). Further filters kept genes with disease evidence that can be targeted.
2. **Disease signal.** Pseudobulk differential expression per donor, plus a pooled myeloid contrast.
3. **Upstream drivers.** Cytokine-response footprints and ligand-receptor inference.
4. **Causal evidence.** Fine-mapped GWAS (IBD, Crohn's, UC), rare variants and mouse knockouts.
5. **Foundation models.** In-silico knockouts of 1,018 genes in Geneformer and TranscriptFormer, scored by how far they move inflamed cells towards healthy.
6. **Rank.** The weighted evidence orders all 100 genes.

## Example: OSMR (rank 5)

Oncostatin M rises 22 times in inflamed myeloid cells. Its receptor OSMR rises 1.9 times in fibroblasts, replicated in 2 cohorts. The fibroblast response score is 0.99, the fine-mapped IBD risk locus score is 0.73, and the in-silico knockout moves fibroblasts towards healthy (z = 4.6). Independent of our ranking, high oncostatin M has been linked to poor response to anti-TNF treatment (West et al. 2017).

## Results

- Ranking by differential expression alone gave 6 genes with a phase 2+ IBD drug. The final list has 19 (about 2 expected by chance).
- Genes in the Open Targets IBD top 100 went from 4 to 53.
- With drug precedent hidden, the data-only version still recovered 11 of 70 held-out clinical-stage targets (1.3 expected by chance).
- Knockout reliability (split-half) rose from 0.24 to 0.88 after using up to 300 expressing cells per knockout instead of 60.
- 25 of the 81 proteins checked have a confidently modelled ligandable pocket. The rest would need antibody-type drugs.
- Of the 100 genes: 20 have IBD drugs in clinical trials or approved, 64 have IBD genetics but no drug yet, 11 are drugged elsewhere (repurposing), and 5 are novel for IBD.

## Repository contents

```
1_submission/   final_top100.csv (rank,gene) and RATIONALE.md: what to submit
2_figures/      deck figures 01-19 (300 dpi PNG)
                01 pipeline, 02 UMAP, 03 state expansion, 04 volcano, 05 cytokine activity,
                06 cell-cell interactions, 07 in-silico knockouts, 08 evidence matrix,
                09 benchmark recovery, 10 known vs novel, 11 OSMR example,
                12 structure check, 13 choosing the threshold, 14 selection funnel,
                15 first submission vs final, 16 IBD module coverage, 17 no-priors ablation,
                18 macrophage-fibroblast circuit, 19 OSMR structure
3_video/        DEMO_SCRIPT.md (3-minute shot list) and OSMR_numbers.md (figures to quote on screen)
4_tables/       final_top100_evidence.csv (every evidence component per gene), VALIDATION.md,
                benchmark and ablation tables, module assignment, circuit pairs,
                the 1,760-variant sweep, version comparison
5_code/         the pipeline scripts
```

## Notes

- Reference lists (Open Targets rankings, clinical stage) were used only to evaluate the ranking, never as inputs.
- The structural druggability check (figure 12) is a presentation-only analysis and is not an input to the ranking.
- The circuit's top arrow (ICAM1 -> IL2RA) is a weakly curated database pair. Lead with OSM -> OSMR, TNFSF13B -> CD40 and CCL2 -> CCR1.
