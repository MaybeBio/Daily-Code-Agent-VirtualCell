# Public-dataset feasibility for a drug-transport environment (research doc)

> Researcher knowledge doc for CONA-231 (bioFM / organ-chip-sim feasibility study).
> **Knowledge, not requirements/architecture/code.** Every quantitative claim is
> traceable to a primary source in **Sources**. Unratified research finding — not a
> principal-ratified decision.
>
> **Builds on** `workstreams/chipsim-transport-poc/research/caco2-dataset-landscape.md`
> (the Caco-2 permeability / P-gp / ChEMBL / PubChem landscape). This doc does **not**
> re-derive that set; it extends to (a) the rest of the TDC ADMET absorption panel,
> (b) large interaction/affinity corpora, (c) organ-on-chip / MPS *experimental*
> repositories, (d) dataset-discovery tooling incl. the user's "GXL dataset search",
> and (e) the overall bootstrap-feasibility call and the minimal reference anchor.

## Overview

**Question.** What public, citable datasets support a plan that "starts from available
reference data, then derives a methodology to build the environment WITHOUT data
constraints" for drug transport / permeability / molecular interaction in an
organ-on-chip physical system? And is there enough public data to bootstrap a transport
environment while keeping a later data-free / self-improving loop honest?

**Answer in brief.** Yes, enough to bootstrap — the molecular-property side is abundant
and permissively licensed, the interaction/affinity side is very large, and both are
machine-ingestible today. The binding constraint is **not** small-molecule data; it is
the **physical target**: there is no public, download-complete organ-on-chip transport
dataset at training scale, and the available reference data is almost all **intestinal
Caco-2**, not the lung/airway barrier the parent programme cares about. So the honest
framing is: public data is sufficient to **anchor and validate** a transport surrogate,
but the "without data constraints" (generative / self-improving) phase is a *necessity*,
not a luxury, because the chip-specific experimental corpus to supervise against does not
publicly exist at scale. The smallest credible anchor that keeps a data-free loop honest
is a two-part held-out set: **TDC `Caco2_Wang` (passive Papp regression) + TDC `Pgp`
(efflux flag)**, frozen and never trained on, as a calibration/sanity gate.

## Key Concepts

- **Reference-anchor vs. data-free loop.** The plan has two regimes: a *reference* regime
  (fit/calibrate to real measured values) and a *data-free* regime (self-play / physics-
  driven generation with no new labels). The danger in the data-free regime is silent
  drift away from physical reality. An anchor is a small, frozen, never-trained-on real
  dataset used only to *detect* that drift — it keeps the loop honest without constraining
  what the loop can generate.
- **Property data vs. interaction data vs. experimental-system data.** Three distinct
  tiers: (1) per-molecule ADMET properties (TDC panel — permeability, efflux, BBB, F%);
  (2) molecule-protein interaction/affinity (BindingDB, ChEMBL, PDBbind, BioLiP) — supply
  occupancy/affinity statistics; (3) measurements *from the physical system itself*
  (organ-on-chip / MPS repositories). Tier 3 is the scarce one.
- **Tissue-transfer gap.** Caco-2 = intestinal (colorectal-adenocarcinoma enterocyte-like)
  = FDA reference for oral absorption. Lung barrier = Calu-3 / primary NHBE / alveolar,
  with tighter junctions, mucus/surfactant, and a different transporter complement. Passive
  transcellular permeability transfers reasonably; transporter-mediated and barrier-
  parameter behaviour does not. This gap is well documented experimentally (below).
- **Licence families in play.** CC BY 4.0 (TDC curated sets, BindingDB staff-curated) —
  attribution only. CC BY-SA 3.0 (ChEMBL, and ChEMBL-derived rows inside BindingDB) —
  *share-alike* propagates to any published derived corpus. US-government/public-domain-
  style (Tox21/ToxCast/NCATS). Per-publisher/per-site (PDBbind, BioLiP, supplementary
  tables) — must be checked individually; not assumed redistributable.

## Implementation

### Tier 1 — TDC ADMET absorption panel (the ready-to-train anchor material)

All loaded via `from tdc.single_pred import ADME; ADME(name=...)`, SMILES-native, with a
default scaffold split (80/20, 20% test held out) and prescribed metric. TDC *code* is MIT;
curated datasets are framed CC BY 4.0 (per-dataset term still worth confirming before
publishing derived values — see Caveats). Counts below extend the companion doc, which
already pins `Caco2_Wang` (906; Polaris mirror 910), `Pgp` (1,212), and `PAMPA_NCATS`
(2,035 + 142):

| TDC loader | n | Task / metric | Source study | Transport relevance |
|---|---|---|---|---|
| `Caco2_Wang` | 906 (cm/s, MAE, scaffold) | regression | Wang 2016 | passive Papp — primary anchor |
| `Pgp` (Broccatelli) | 1,212 | binary, AUROC | Broccatelli 2011 | efflux-transporter flag |
| `PAMPA_NCATS` | 2,035 + 142 | binary | NCATS | passive-only prior (no cells/transporters) |
| `HIA_Hou` | 578 | binary, AUROC | Hou 2007 | human intestinal absorption endpoint |
| `Bioavailability_Ma` | 640 | binary, AUROC | Ma 2008 | oral F% systemic endpoint |
| `BBB_Martins` | 1,975 | binary, AUROC | Martins 2012 (via MoleculeNet) | **a second barrier** (blood-brain) |

`BBB_Martins` is strategically useful beyond its face value: it is a *second* epithelial/
endothelial barrier-permeability endpoint, so a surrogate that generalises across Caco-2
*and* BBB is demonstrably learning barrier physics rather than memorising the gut assay —
a cheap cross-barrier generalisation probe before the (dataless) lung step.

### Tier 2 — interaction / affinity corpora (occupancy/affinity statistics)

These are not transport datasets; they supply the *molecular-interaction* distribution the
environment can use to synthesise or validate affinity/occupancy terms (the LBM occupancy
input, in companion-doc terms).

- **BindingDB.** ~3,181,260 binding measurements, ~11,402 proteins, >1,400,263 drug-like
  molecules (April 2024 release, BindingDB site). **Split licence**: staff-curated data CC
  BY 4.0; rows *imported from ChEMBL* carry ChEMBL's CC BY-SA 3.0 — so a BindingDB-derived
  corpus inherits share-alike unless ChEMBL-origin rows are excluded.
- **ChEMBL (EMBL-EBI).** >15M bioactivity measurements overall; CC BY-SA 3.0. The companion
  doc already designates ChEMBL as the directional-Papp / efflux-ratio expansion path and
  flags the share-alike propagation question — not repeated here.
- **PDBbind (v2020).** Structure-based affinity with 3-D complexes: ~14,108 general,
  ~5,050 refined, 285 core (CASF benchmark); counts vary slightly by citing paper
  (14,127 general / 5,316 refined also reported). Per-site academic terms — **verify
  before redistribution**; known to contain some structural errors. Useful as a
  *structure-grounded* affinity reference, not for redistribution.
- **BioLiP / BioLiP2.** >900,000 biologically-relevant protein-ligand interactions curated
  from the PDB. Licence not surfaced (Caveat). Precomputed multi-source compilations exist
  (e.g. a Hugging Face set unioning BindingDB + PDBbind-cn + BioLiP + BindingMOAD → ~1.9M
  unique protein-sequence/ligand-SMILES affinity pairs) but carry no single stated licence —
  per-source terms still apply.

### Tier 3 — organ-on-chip / MPS *experimental* repositories (the scarce tier)

There is **no** general-purpose, download-complete public repository of MPS drug-transport
timeseries at training scale. What exists:

- **MPS-Db (University of Pittsburgh).** The most directly relevant resource — a web system
  aggregating experimental MPS data plus preclinical/clinical data, covering ADME-Tox
  models. **Critical limitation: the authors state MPS-Db data cannot be completely
  downloaded.** So it is a *reference/validation* resource, not a bulk training source.
- **OOCDB / Organs-on-a-Chip Database (Southeast University + Chinese organoid/OoC
  society).** Standardised system, but content is predominantly **literature + patents +
  charts**, not raw permeability/transport measurements. Discovery aid, not a label source.
- **Tox21 / ToxCast (NCATS / EPA).** Large public toxicology screen — the "10K" library
  (various subset counts cited: ~8,305 unique structures in one screen; >6,400 chemicals as
  DMSO solutions, ~6,000 in the original TOX21SL). Downloadable per-assay from NCATS open
  data, EPA ToxCast, PubChem, and EPA ICE; US-government / public-domain-style, licence
  varies by host. **These are toxicity/activity assays, not chip transport** — usable as a
  broad bioactivity prior, off-target for transport kinetics.
- **EU-ToxRisk.** Surfaced as a major EU *in-vitro* toxicology programme but **no public
  data portal / licence was confirmed** in this pass (Caveat) — do not assume a bulk
  download exists.
- **Per-paper supplements + general repositories.** Individual Lab-on-a-Chip / AAPS papers
  publish Papp and efflux-ratio tables as SI (e.g. multi-tissue chip supplements); BioStudies
  hosts integrated gut-liver MPS PK studies reporting intrinsic permeability parameters.
  These are curation-heavy, one-off, and small — human curation required.

### Tier 4 — the intestinal→lung transfer gap (is it documented? yes)

The gap is well documented experimentally, which both justifies and bounds a transfer-
learning approach:
- Calu-3 forms **tighter junctions** than Caco-2 (Stentebjerg-Andersen / 2007 study); for
  rat nasal absorption Calu-3 correlated best with in-vivo fraction-absorbed (r = 0.898) vs
  Caco-2 (r = 0.787) — passive permeability transfers, ranking roughly preserved.
- **Transporter complements differ and Caco-2 itself is unrepresentative**: relevant
  transporters (GLUT1, OATP4A1, MRP2, MRP1, OATP2B1) are 3–130× higher in Caco-2 than human
  jejunum; CYP3A4 is ~871× higher in jejunum than Caco-2; PEPT1 expression in Caco-2 is
  "highly variable and strongly dependent on cell origin." So transporter-mediated behaviour
  does **not** cleanly transfer, and even the gut reference is lab-variable.
- Net: a Caco-2-trained surrogate is a legitimate **source domain / passive-permeability
  prior** for a lung barrier, **not** a lung model. No public Calu-3 transporter-expression
  dataset comparable to the Caco-2 data was found, and no published Caco-2→lung transfer-
  learning benchmark was found (Caveats).

### "GXL dataset search" and discovery tooling

- **"GXL dataset search" is not identifiable as a named dataset-discovery product.** A
  direct search returns only **GXL = Graph eXchange Language** (an XML/DTD graph-interchange
  format; Wolfram import/export; used in graph-kernel benchmark collections) — a file
  format, not a search tool. No biomedical/cheminformatics *dataset-search* service by that
  name surfaced. **Most likely the user means "Google Dataset Search"** (a plausible
  transcription of "G… dataset search"). Flagged as an open question to confirm with the
  user — do not treat "GXL" as a located tool.
- **Google Dataset Search** is the general web-wide finder: metadata-crawl based, ~45M
  datasets from ~13,000 sources (2024 figures). Good for locating one-off SI tables and
  repository deposits; not itself a dataset.
- **Other discovery routes** relevant here: TDC itself (curated ML-ready ADMET/DTI loaders),
  Hugging Face Datasets, OpenML, BioStudies / OmicsDI (for MPS deposits), and newer research
  prototypes (DataGEMS, DataScout, SeDa) — none is required for the bootstrap.
- **Institutional access (CMU alumni email).** None of the Tier-1/Tier-2 *bulk* resources
  require academic registration — TDC, ChEMBL, BindingDB, Tox21/ToxCast, PubChem are open.
  Academic-registration value shows up mainly for **PDBbind** (historically academic sign-in)
  and for **publisher paywalled SI tables** (Wang 2016 original 1,272-cpd set, PKKB, assorted
  Lab-on-a-Chip SIs). So CMU access widens the *curation-heavy* tail, not the core anchor.

## Examples

- **Minimal anchor, concretely.** `ADME(name='Caco2_Wang')` → 906 SMILES→logPapp regression,
  frozen test fold (scaffold split) = passive-permeability calibration gate. `ADME(name='Pgp')`
  → 1,212 SMILES→binary efflux-substrate-ish flag, frozen = efflux sanity gate. Neither is
  ever used to train the data-free loop; both are scored each iteration to detect drift.
- **Cross-barrier generalisation probe.** Train/calibrate on Caco-2, evaluate zero-shot on
  `BBB_Martins` (1,975) — if the surrogate's barrier physics is real, ranking should hold on
  a second barrier it never saw. Cheap honesty check before the lung step.
- **Affinity-statistics synthesis source.** BindingDB staff-curated subset (CC BY 4.0,
  exclude ChEMBL-origin rows to avoid share-alike) → distribution of Kd/Ki/IC50 to
  parameterise occupancy terms without any new wet-lab data.
- **Prior art for "no download" constraint.** MPS-Db explicitly cannot be fully downloaded —
  a concrete instance of why the Tier-3 experimental corpus cannot supervise training and why
  the data-free phase is structurally necessary, not optional.

## Caveats

Open questions for `/define` to resolve; nothing resolved to a TBD here.

- **"GXL dataset search" unconfirmed.** Almost certainly "Google Dataset Search"; confirm
  with the user. If the user means a specific internal/field tool, re-search with context.
- **No training-scale public chip-transport corpus.** Tier 3 is literature/patent/SI-grade
  and partly non-downloadable (MPS-Db). The "without data constraints" phase is therefore
  load-bearing, not a convenience — `/define` must decide what the data-free loop is
  validated *against* given no bulk chip labels.
- **EU-ToxRisk data portal/licence unverified** this pass; do not assume a bulk download.
- **BioLiP / BioLiP2 licence not surfaced**; PDBbind per-site academic terms and known
  structural errors — verify both before any redistribution.
- **Share-alike contagion.** ChEMBL (and ChEMBL-origin BindingDB rows) are CC BY-SA 3.0; any
  published derived corpus mixing them with CC BY 4.0 TDC data raises a licence-compatibility
  question (also open in the companion doc).
- **TDC per-dataset licence.** Panel framed CC BY 4.0 but some HF model cards show bsd-2-clause
  and the Caco2 line shows "License: Not Specified" — confirm per-dataset before publishing
  derived values.
- **Lung target gap.** No public Calu-3 transporter-expression dataset matching the Caco-2
  data, and no published Caco-2→lung transfer-learning benchmark were found — the transfer is
  justified for passive permeability only, and must be stated as an assumption, not a result.
- **Count instability.** `Caco2_Wang` 906 vs 910; Tox21 library 6,000/6,400/8,305 across
  subsets; PDBbind general 14,108 vs 14,127 — cite the exact release/loader used.
- Caco-2-side open questions (Wang-original vs TDC subset, exact Papp units/log transform,
  ChEMBL `standard_type` strings, PKKB terms, Broccatelli original count) remain as listed in
  the companion doc — not re-opened here.

## Sources

Web/doc sources consulted this pass. No egress block or proxy 403 encountered.

- Companion doc (prior art, builds-on): `workstreams/chipsim-transport-poc/research/caco2-dataset-landscape.md`
- TDC ADMET benchmark group (Caco2 906, cm/s, MAE, scaffold 80/20): <https://tdc2-website-ara8agcycyfvapd0.eastus-01.azurewebsites.net/benchmark/admet_group/overview>
- TDC start / loaders: <https://zitniklab.hms.harvard.edu/TDC/start/>
- TDC NeurIPS'21 paper: <https://arxiv.org/pdf/2102.09548>
- scikit-fingerprints `load_caco2_wang` (910 samples, scaffold/MAE): <https://scikit-fingerprints.readthedocs.io/stable/modules/datasets/generated/skfp.datasets.tdc.adme.load_caco2_wang.html>
- arXiv 2506.08059 (Caco2 906 cpds, measured Papp from Wang): <https://arxiv.org/html/2506.08059v1>
- TDC BBB_Martins (1,975 drugs, Martins 2012 via MoleculeNet, AUROC/scaffold), Bioavailability_Ma (640, Ma 2008), HIA_Hou (578, Hou 2007) — HF TDC model cards: <https://huggingface.co/tdc/BBB_Martins-CNN> ; <https://huggingface.co/tdc/BBB_Martins-Morgan/blob/main/README.md>
- Martins 2012 BBB dataset (Nature Sci Data mirror): <https://ui.adsabs.harvard.edu/abs/2021NatSD...8..289M>
- BindingDB size + split licence (staff CC BY 4.0, ChEMBL rows CC BY-SA 3.0), April 2024 release: <https://library.ucsd.edu/dc/object/bb1479731z> ; BindingDB site stats <https://bindingdb.org/rwd/bind/info.jsp> ; <https://en.wikipedia.org/wiki/BindingDB>
- PDBbind v2020 counts (14,108/5,050/285; alt 14,127/5,316): <https://arxiv.org/pdf/2407.19073> ; <https://arxiv.org/pdf/2308.09639> (Leak-Proof PDBBind)
- BioLiP ">900,000 interactions" + multi-source HF compilation (~1.9M pairs): <https://pubs.rsc.org/en/content/articlepdf/2023/Rd/d4dd00357h> ; <https://huggingface.co/datasets/jglaser/binding_affinity/blob/main/README.md>
- MPS-Db (aggregates MPS + preclinical/clinical, ADME-Tox, "cannot be completely downloaded") and OOCDB (literature/patents): OOCDB paper <https://www.ncbi.nlm.nih.gov/pmc/articles/PMC10626057/> ; OOCDB preprint <https://www.biorxiv.org/content/10.1101/2022.07.05.498623.full.pdf>
- Lab-on-a-Chip multi-tissue chip SI (Papp/efflux ratios); BioStudies gut-liver MPS PK: <https://pubs.rsc.org/en/content/articlehtml/2020/lc/c9lc01047e> ; <https://www.omicsdi.org/dataset/biostudies-literature/S-EPMC6540747>
- Tox21 / ToxCast hosting + library sizes: NCATS open data <https://opendata.ncats.nih.gov/public/tox21/assay/data> ; EPA TOX21SL dashboard <https://comptox.epa.gov/dashboard/chemical-lists/TOX21SL> ; data.gov Tox21 10K <https://catalog.data.gov/dataset/the-tox21-10k-compound-library-part-1-collaborative-chemistry-advancing-toxicology>
- Caco-2 vs Calu-3 junctions / correlation (Calu-3 r=0.898, Caco-2 r=0.787): <https://pubmed.ncbi.nlm.nih.gov/17879754> ; <https://pmc.ncbi.nlm.nih.gov/articles/PMC7023391>
- Caco-2 transporter over/under-expression vs jejunum (3–130×; CYP3A4 871×; PEPT1 variability): <https://dmd.aspetjournals.org/content/dmd/early/2015/12/23/dmd.115.068429.full.pdf> ; <https://pmc.ncbi.nlm.nih.gov/articles/PMC4547930>
- GXL = Graph eXchange Language (format, NOT a search tool): <https://en.wikipedia.org/wiki/GXL> ; <https://reference.wolfram.com/language/ref/format/GXL.html>
- Google Dataset Search (likely intended tool; ~45M datasets / ~13,000 sources): <https://research.google/pubs/discovering-datasets-on-the-web-scale-challenges-and-recommendations-for-google-dataset-search/> ; <https://www.blog.google/products/search/making-it-easier-discover-datasets/>
- Dataset-discovery survey / newer tools (DataGEMS): <https://arxiv.org/pdf/1901.00735> ; <https://arxiv.org/pdf/2612.16945>
