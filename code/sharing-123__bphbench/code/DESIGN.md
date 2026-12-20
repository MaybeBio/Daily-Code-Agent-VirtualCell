# DESIGN

Product: a donor-disjoint benchmark of cell representations on public human prostate (BPH) single-cell data.
It reports a negative result for zero-shot Geneformer. No clinical claim anywhere.

Metaphor: the same 40,354 cells drawn once per method. Scrolling redraws the tissue, so the reader sees
whether cells group by lineage (good) or by study (bad). Every point is a real cell.

World: an H&E slide at night under a brass microscope stage.

Tokens
- ink  #120a16 (hematoxylin black, page)
- plum #251530 (raised surfaces)
- eosin #e06b86 (accent, epithelium)
- brass #cda86a (rules, controls)
- bone #f3ebe0 (text)
- haze #b4a3b8 (secondary text, 7:1 on ink)

Type: Bodoni Moda (display, one italic word per heading), Instrument Sans (body). Self hosted.

Composition: right aligned editorial column, subject on the left third. Mobile: subject on top, text below, right aligned.

Motion: scroll morphs the cloud between layouts with a plateau, camera orbits slightly, headings rise from a mask.
Reduced motion snaps to the nearest chapter.

Banned: gradient text, emoji icons, hero metric cards, kickers, purple glow, glass, fake stats, clinical claims.

Chapters: hero, cohort (colour by study), PCA, Harmony, scVI, Geneformer, held-out study, limits, workbench.
Workbench input: an embedding CSV; the server runs the same protocol and places it beside the published numbers.
