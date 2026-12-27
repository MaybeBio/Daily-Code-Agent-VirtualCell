# Caco-2 drug-transport dataset landscape (research doc)

> Researcher knowledge doc for the chipsim-transport-poc pivot. **Knowledge, not
> requirements/architecture/code.** All quantitative claims are traceable to a primary
> source in **Sources**. Unratified research finding — not a principal-ratified decision.

## Findings

**Question.** Do public, citable datasets of intestinal Caco-2 drug-transport /
permeability / bidirectional-efflux data exist that could train an in-silico transport
surrogate (drug-in + barrier params -> drug-out time series, LBM supplying
occupancy/affinity, named non-LBM fallback)?

**Answer in brief.** Yes — enough for a POC, with caveats. A directly machine-ingestible
single-permeability regression set (~900 compounds, TDC `Caco2_Wang`, CC BY 4.0) plus a
P-gp efflux-flag classification set (~1,200 compounds, TDC `Pgp` / Broccatelli) covers the
passive-permeability + efflux-substrate signal at POC scale with no curation. The
richer, physically-complete signal the sandbox actually wants — **paired bidirectional
Papp (A->B and B->A) and per-assay efflux ratios** — is **not** in the TDC curated sets;
it lives in ChEMBL (CC BY-SA 3.0) and in published supplementary tables and needs human
curation. The target tissue is the deeper problem: all of this is **intestinal** Caco-2,
and the parent ChipSim programme cares about a **lung** barrier, so the corpus is a
transfer-learning *source* domain, not the target.

Bottom line: **feasible-with-caveats.** Anchor a POC on **TDC `Caco2_Wang`** (passive Papp
regression) and **TDC `Pgp` inhibition** (efflux flag); treat ChEMBL as the expansion path
for directionality/efflux ratios. See **Gap analysis** for the lung mismatch.

## Candidate datasets

### 1. TDC `Caco2_Wang` (Therapeutics Data Commons; curated from Wang et al. 2016)
- **Host/source.** Therapeutics Data Commons (TDC), ADME / Absorption group; loader
  `ADME(name='Caco2_Wang')`. Curated from Wang et al. 2016, *J Chem Inf Model* 56(4):763-773.
- **Record count.** TDC documentation and the TDC NeurIPS'21 paper state **906 drugs**; the
  Polaris mirror of the same set lists **910 datapoints**. The *original* Wang 2016 dataset
  is larger (1,272 compounds); the TDC set is a re-curation/subset — the exact relationship
  is not pinned down by the sources read (open question).
- **What each record measures.** One Caco-2 **effective/apparent permeability** value per
  compound, framed as a **regression** target from SMILES. Commonly reported as log Papp in
  cm/s; the TDC task page does **not** itself state units or the log transform (verify
  against TDC docs before modelling — open question). **No directionality (A->B vs B->A) and
  no efflux ratio** — a single scalar per molecule.
- **Licensing/access.** TDC **code** is MIT ("Copyright (c) 2020 TDC Team"). The dataset
  line shows "License: Not Specified" but links CC BY 4.0; TDC's general dataset framing is
  CC BY 4.0. Freely redistributable under CC BY 4.0 attribution; confirm the per-dataset
  term before publishing derived values.
- **Structure identifiers.** SMILES per record (loader-native). InChIKey/CID derivable.
- **Quality caveats.** Single aggregated permeability per compound hides lab-to-lab and
  assay-protocol variability (pH, monolayer age, efflux-inhibitor presence). Scaffold split
  is the generalization-stress split. No directionality limits it to passive-permeability
  surrogate training, not efflux dynamics.

### 2. TDC `Pgp` inhibition (Broccatelli et al. 2011)
- **Host/source.** TDC ADME / Absorption; curated from Broccatelli et al. 2011,
  *J Med Chem* 54(6):1740-1751, DOI 10.1021/jm101421d.
- **Record count.** TDC lists **1,212 drugs** (binary). The original Broccatelli compilation
  is cited (by a secondary study) as **1,275 compounds** from >60 literature references;
  count not verified against the 2011 full text (open question).
- **What each record measures.** Binary **P-glycoprotein (ABCB1) inhibition** label. This is
  an efflux-*transporter* interaction flag, not a Caco-2 permeability value and not a
  substrate/efflux-ratio measurement. Relevant to the efflux side of the transport model.
- **Licensing/access.** Same TDC terms as above (code MIT; dataset CC BY 4.0 link).
- **Structure identifiers.** SMILES per record.
- **Quality caveats.** It is *inhibition*, not *substrate* status — a P-gp inhibitor is not
  the same as a P-gp substrate that gets effluxed; the sandbox's "bidirectional efflux"
  signal is substrate behaviour, which this set does not give. Binary label discards
  potency. Original labels derived from heterogeneous MDRR thresholds across many papers.

### 3. TDC `PAMPA_NCATS` (adjacent, NOT Caco-2)
- **Host/source.** TDC ADME; NCATS PAMPA assay.
- **Record count.** 2,035 NCATS compounds + 142 approved drugs.
- **What it measures.** Binary high vs low-to-moderate permeability. **PAMPA is a
  non-cell-based artificial-membrane assay** — pure passive permeability, no transporters,
  no Caco-2 cells. Useful as a passive-permeability prior/pretraining signal but **off-brief**
  for Caco-2 interaction data.
- **Licensing.** TDC CC BY 4.0 link. SMILES per record.
- **Caveat.** Not a Caco-2 source; included only to mark the boundary of what TDC offers.

### 4. ChEMBL (bidirectional Papp + efflux ratios — the directionality source)
- **Host/source.** ChEMBL (EMBL-EBI), activities table; query by `standard_type` for
  permeability (Papp) and efflux-ratio activity records against Caco-2 assays.
- **Record count.** Not enumerated here (requires a live query against a release).
  Database scale is >15M bioactivity measurements overall (release 24); Caco-2 permeability
  is a sizable but un-counted slice (open question — needs a `standard_type`/assay query).
- **What each record measures.** Papp values (stored as an activity type, typically
  10^-6 cm/s via `ACTIVITY_STDS_LOOKUP` standard units) and, separately, efflux ratios —
  so **A->B and B->A directionality and efflux ratio are recoverable here** where TDC's
  curated set flattens them. (Exact `standard_type` strings/units were not confirmed from
  the ChEMBL schema docs in this pass — verify in `ACTIVITY_STDS_LOOKUP` — open question.)
- **Licensing/access.** **CC BY-SA 3.0** (EBI ChEMBL terms; confirmed via EBI page and
  PubChem RDF source record). Redistributable with attribution **and share-alike** — the
  share-alike term propagates to derived datasets and must be honoured if a ChEMBL-derived
  training corpus is published.
- **Structure identifiers.** SMILES, InChI/InChIKey, ChEMBL ID; CID mappable.
- **Quality caveats.** Heavy assay heterogeneity (different labs, pH, monolayer conditions,
  ± efflux inhibitor); unit inconsistency requiring harmonization; duplicate/aggregation
  decisions; directionality present only when the depositor recorded it. **This is the
  curation-heavy option.**

### 5. PubChem BioAssay (P-gp substrate/inhibitor, Caco-2 efflux)
- **Host/source.** PubChem BioAssay (NCBI). No single canonical Caco-2 efflux AID was
  confirmed in this pass (open question — needs a direct PubChem BioAssay query for
  "P-glycoprotein" + "Caco-2"/"MDR1").
- **Record count.** Dataset-dependent; a 2012 curated P-gp annotation study (PMC3531886)
  assembled 203 inhibitor/non-inhibitor compounds + a 198-compound QSAR set from a
  daunorubicin efflux assay.
- **What it measures.** Substrate/inhibitor flags and efflux-ratio-style readouts.
- **Licensing/access.** PubChem data are public-domain-style and freely usable.
- **Quality caveats.** **Selection bias** — a review notes PubChem focuses on collecting
  substrates and inhibitors and excludes non-substrates/non-inhibitors, which biases any
  classifier trained on it. Substrate-call thresholds vary (efflux ratio >2.1, >3 seen
  across studies), so cross-assay merging is unsafe without harmonization.

### 6. Published supplementary tables (Wang 2016 original; PKKB; others)
- **Host/source.** Wang et al. 2016 original 1,272-compound set (JCIM supplementary);
  the PKKB "Caco-2 permeability database" at cadd.zju.edu.cn/pkkb was surfaced but its
  access terms/record count were **not** verified in this pass (open question).
- **What they measure.** Papp values; some include directionality in the primary table.
- **Licensing/access.** Per-publisher / per-site; must be checked individually. Not
  assumed redistributable.
- **Quality caveats.** Semi-structured (PDF/XLS), needs human curation to machine-ingest.

### 7. DrugBank-derived — RESTRICTED, flagged per project governance
- DrugBank carries transporter/P-gp annotations, but **DrugBank record content is
  restricted** under project ruling #120: names, synonyms, descriptions, targets, **any DB
  accession**, and the `(accession, name, structure)` tuple **must not** be written from
  memory or published. A **bare public structure identifier is permitted only when paired
  with a cited public source** (PubChem CID + retrieval date). **Do not** build the training
  corpus from DrugBank record content. Use ChEMBL/PubChem/TDC as the citable substitutes.

## Gap analysis

**(1) Enough citable Caco-2 interaction data for a POC?** Yes, at POC scale.
- Passive permeability: ~906-910 compounds (TDC `Caco2_Wang`), ready-to-train regression,
  SMILES-native, CC BY 4.0, zero curation.
- Efflux/transporter: ~1,212 compounds (TDC `Pgp` inhibition), same terms.
- That is low-thousands of molecules with structures — adequate to train/evaluate a
  small transport surrogate and establish the LBM-occupancy -> permeability mapping as a
  POC, inadequate for a production model of full bidirectional dynamics.

**The signal mismatch within the Caco-2 data itself.** The sandbox target is a *time-series*
(drug-out over time) and *bidirectional efflux*. The clean, zero-curation sets (TDC) give a
**single scalar permeability** and a **binary efflux flag** — no A->B/B->A pairing, no
kinetics. Paired directional Papp and efflux ratios exist only in ChEMBL and primary supp
tables, which are curation-heavy and (ChEMBL) share-alike licensed. So the *easy* data
underdetermines the *physical* model; the data that matches the model is the expensive data.

**(2) Intestinal Caco-2 vs the lung-barrier target (off-tissue transfer risk).** This is the
dominant gap. Caco-2 is a human **colorectal adenocarcinoma** enterocyte-like line and is the
FDA-recognised reference for **intestinal/oral** absorption. The lung barrier is modelled by
**Calu-3** (air-liquid interface), primary NHBE, or alveolar systems, with **higher TEER,
lower paracellular permeability, mucus/surfactant, and a different transporter complement**.
Calu-3 permeability *correlates* with Caco-2 (reported r ~0.90 vs ~0.79 for fraction-absorbed
in one comparison), so passive transcellular permeability transfers reasonably — but
tissue-specific transporter expression and barrier parameters do not. A Caco-2-trained
surrogate is a **source domain** for transfer learning / a passive-permeability prior, **not**
a lung model. Off-tissue transfer risk is real: efflux-transporter behaviour learned on gut
epithelium can mispredict in airway epithelium.

**(3) Human curation vs direct machine-ingestion.**
- **Directly machine-ingestible:** TDC `Caco2_Wang`, TDC `Pgp`, TDC `PAMPA_NCATS` (Python
  loader, SMILES + label, pre-split). No curation.
- **Machine-ingestible but curation-heavy:** ChEMBL (SQL/API, but `standard_type` filtering,
  unit harmonization, de-dup, directionality assembly), PubChem BioAssay (query + de-bias).
- **Human curation required:** published supplementary tables (Wang original, PKKB),
  semi-structured formats.
- **Do not ingest:** DrugBank record content (governance-restricted).

## Open questions

Resolve in `/define`; none resolved to a TBD here.
- Exact relationship between TDC `Caco2_Wang` (906/910) and Wang 2016 original (1,272):
  subset vs re-curation, and why counts differ (906 vs 910).
- Exact units and log-transform of the TDC `Caco2_Wang` permeability target (TDC task page
  did not state them).
- The precise ChEMBL `standard_type`/`standard_units` strings for Caco-2 Papp and efflux
  ratio, and the actual record count of the Caco-2 directional slice (needs a live query).
- Whether a canonical PubChem BioAssay AID for Caco-2 P-gp efflux exists and its size.
- PKKB Caco-2 database: record count, directionality coverage, and access/licence terms
  (surfaced but unverified).
- Broccatelli original compound count (1,275 cited by a secondary source; unverified against
  the 2011 full text).
- The named **non-LBM fallback** for occupancy/affinity is a modelling choice outside this
  dataset question — not addressed here.
- Share-alike (CC BY-SA 3.0) propagation if a ChEMBL-derived corpus is published alongside
  CC BY 4.0 TDC data — licence-compatibility question for `/define`.

## Sources

Primary sources read this pass. Note: PubMed 27018227 and PMC9610902 returned
bot-protection interstitials (not egress blocks / not 403s) and could not be read via
WebFetch; the Wang 2016 bibliographic facts were taken from Crossref instead. No proxy 403
or egress block was encountered.

- Wang et al. 2016, *J Chem Inf Model* 56(4):763-773, DOI 10.1021/acs.jcim.5b00642 —
  verified via Crossref: <https://api.crossref.org/works/10.1021/acs.jcim.5b00642>
- TDC ADME single-prediction task page (Caco2_Wang 906 drugs, Pgp 1212, PAMPA 2035+142,
  HIA 578, Bioavailability 640; CC BY 4.0 links): <https://tdcommons.ai/single_pred_tasks/adme>
- TDC repository LICENSE (MIT): <https://raw.githubusercontent.com/mims-harvard/TDC/main/LICENSE>
- TDC home: <https://tdcommons.ai/>
- Polaris mirror "caco2-wang" (910 datapoints, cites JCIM 2016):
  <https://polaris-hub.vercel.app/datasets/tdcommons/caco2-wang>
- TDC paper (arXiv 2102.09548): <https://arxiv.org/pdf/2102.09548>
- Broccatelli et al. 2011, *J Med Chem* 54(6):1740-1751, DOI 10.1021/jm101421d (P-gp
  inhibition model) — via WebSearch bibliographic metadata.
- ChEMBL licence CC BY-SA 3.0: EBI ChEMBL <https://www.ebi.ac.uk/chembl/> ;
  PubChem RDF source record <https://rdf.ncbi.nlm.nih.gov/pubchem/source/ChEMBL> ;
  ChEMBL Wikipedia summary <https://en.wikipedia.org/wiki/ChEMBL>
- ChEMBL interface docs (ACTIVITY_STDS_LOOKUP, standard_type/pChEMBL):
  <https://chembl.gitbook.io/chembl-interface-documentation/frequently-asked-questions/chembl-data-questions>
- PubChem P-gp selection-bias + 2012 annotation set (203 + 198 compounds), PMC3531886:
  <https://www.ncbi.nlm.nih.gov/pmc/articles/PMC3531886/>
- Calu-3 ALI vs Caco-2 permeability correlation / lung-barrier model context:
  <https://www.pubmed.gov/32485216/> ; <https://link.springer.com/article/10.1007/s11095-017-2251-y>
- PKKB Caco-2 permeability database (landing, access terms unverified):
  <https://cadd.zju.edu.cn/pkkb/downloads/caco>
- Could NOT retrieve via WebFetch (bot-protection interstitial, not a 403/egress block):
  PubMed 27018227 <https://pubmed.ncbi.nlm.nih.gov/27018227/> ;
  PMC9610902 <https://pmc.ncbi.nlm.nih.gov/articles/PMC9610902>
- DrugBank restriction: project CLAUDE.md standing constraint (ruling #120, 2026-09-15,
  re-affirmed 2026-10-31) — not an external source; governs exclusion of DrugBank record
  content from the corpus.
