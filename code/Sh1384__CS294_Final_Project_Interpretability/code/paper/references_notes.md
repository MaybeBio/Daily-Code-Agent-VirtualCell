# Notes on `references.bib`

54 entries (49 required + 5 extra), checked on 2026-12-11 against Crossref, the arXiv and bioRxiv APIs,
PMLR / NeurIPS / ICLR proceedings pages, ACL Anthology, JMLR and transformer-circuits.pub.
Compiles with `plainnat`; the only BibTeX warning is the empty year in `tenx2020multiome`.

## Not fully verified

- `tenx2020multiome` — the 10x Genomics dataset page returned HTTP 429 to every direct fetch. Title, assay,
  Cell Ranger ARC 2.0.0 and URL come from a search-engine snippet of that page. The release year could not be
  confirmed, so `year` is left out (the "2020" in the key is not a verified date).
- `yanovsky2026steering` — title, authors and workshop name come from the ICLR virtual page
  (iclr.cc/virtual/2026/10013713). The OpenReview forum page itself was blocked by a challenge, so the URL in
  the entry is the one from `docs/literature.md`, not re-checked.
- `marks2023geometry` — COLM 2024 is taken from the authors' arXiv comment field; no proceedings page,
  pages or DOI were found, so the URL is the arXiv one.
- `oki2018chipatlas` — no page/article number given (Crossref only lists an internal id); volume, issue and DOI are verified.
- `hyvarinen2000ica` — Crossref gives initials only ("A. Hyvärinen", "E. Oja"); the full first names were supplied by me.

## Content that differs from the brief

- `rajamanoharan2024gated` — NeurIPS 2024 title is "Improving Sparse Decomposition of Language Model
  Activations with Gated Sparse Autoencoders"; the arXiv title is kept in `note`.
- `pearce2025transcriptformer` — now in Science (2026) as "TranscriptFormer: A generative cell atlas across
  1.5 billion years of evolution"; year is 2026 although the key says 2025.
- `adduri2025state` — now in Cell 189(19), 2026; the author list and order changed from the preprint (32 authors).
- `katko2025` — now in Cell Reports 45(4):117103, 2026.
- `simon2024interplm` — now in Nature Methods 22(10), 2025.
- `schuster2024sae` — published in PMLR 311 (20th MLCB meeting), 2025.
- `wu2025axbench`, `karvonen2025saebench` — both ICML 2025 (PMLR 267).
- `youngblood2025scbasecount` — first author is spelled **Youngblut**. The current (v3) title ends
  "...and autonomously updated single cell data repository"; v2 said "continually expanding", v1 was "scBaseCamp".
- `rimsky2024caa` — ACL Anthology lists the first author as Rimsky and the last as "Alexander Turner";
  arXiv lists Panickssery and "Alexander Matt Turner".
- `turner2023actadd` — current title is "Steering Language Models With Activation Engineering" (arXiv only).
- `kendiukhov2026sae`, `kendiukhov2026circuit` — arXiv titles carry subtitles, included in full.
- `hu2026interpretfm` — bioRxiv shows the title without the "interpreTFM:" prefix; Crossref shows it with the prefix.
  The bioRxiv form is used.
- `shahsavand2026groundtruth` — exactly four authors (no "et al.").
- `cunningham2023sae` — the ICLR proceedings metadata lists the authors as Huben, Cunningham, Smith, Ewart,
  Sharkey. The byline of the ICLR camera-ready PDF (and arXiv) is Cunningham, Ewart, Riggs, Huben, Sharkey;
  the PDF order is used.
- `zou2024chipatlas` — ChIP-Atlas 3.0 (NAR 2024) chosen over the 2022 update.
- `bussmann2024batchtopk`, `rajamanoharan2024jumprelu` — no published venue found; cited as arXiv.

## Extra entries

- `adams2025mechbio` — ICML 2025. Trains and evaluates SAEs on the ESM-2 protein language model; finds generic
  and family-specific features and shows SAE features support linear probing of protein properties.
- `ahlmanneltze2025linear` — Nature Methods 2025. Deep-learning and foundation models for gene-perturbation
  prediction do not beat simple additive / linear baselines.
- `hosokawa2025transcoder` — arXiv 2509.14723. Transcoder-based circuit analysis of a single-cell foundation model.
- `jorgensen2026steering` — arXiv 2605.31183. Reply to AxBench: argues SAEs come close to the LoRA reference on
  AxBench steering when features are selected and labelled with a supervised pipeline. Read from the abstract only.
- `kantamneni2025probing` — arXiv 2502.16681. Case study asking whether SAEs help on sparse-probing tasks
  compared with baseline probes. Any conference version was not checked.
