# Feasibility: BLM + 3D structure/affinity models as tools to construct and self-improve an in-silico drug-transport environment from synthetic data on a 32 GB free-tier GPU

Ticket: CONA-231 (bioFM / organ-chip-sim). Research-phase knowledge doc. No requirements, no architecture, no code.

## Overview

The question: can biological language models (reasoning LLMs over DNA/protein) plus 3D structure/affinity co-folding models be used as "tools" to **construct** and then **progressively self-improve** an in-silico drug-transport environment, bootstrapped from synthetic (model-generated) data, with little or no labeled data, on a ~32 GB free-tier GPU?

Answer-in-brief: The component pieces are individually feasible on 32 GB. Open-weight affinity co-folders (Boltz-2, MIT license) and open biological-reasoning models (BioReason, Qwen3-1.7B/4B scale) both fit, and our own sanity run (one Boltz-2 ABCB1 co-fold peaking ≈29.9 GiB, ~230 s/compound) confirms a single co-fold is the binding constraint — it barely fits and nearly saturates the card. Self-improving generator+surrogate loops are a documented, working pattern in molecular ML. The feasibility risk is **not** hardware; it is **validity**: a loop trained purely on its own model-generated affinity/interaction data has no external anchor, and the literature robustly predicts quality/diversity degradation (model collapse) plus the specific, measured weakness that Boltz-2's affinity values are reliable for binder/non-binder classification but weak at fine-grained ranking. A small amount of real reference data is required to keep the loop honest; a fully "no labeled data" loop is not supportable from the evidence.

## Key Concepts

- **Biological language model (BLM) / biological-reasoning LLM.** A model that emits natural-language reasoning grounded in biological-sequence representations. The **BioReason** family (UofT / Vector Institute, NeurIPS 2025) couples a DNA foundation model (Evo2-1B or Nucleotide-Transformer-500M) to a Qwen3 LLM backbone (1.7B and 4B) and outputs text: step-by-step `<think>` reasoning followed by a prediction (e.g. KEGG disease pathway, or benign/pathogenic variant call). **BioReason-Pro** (Arc Institute, 2026 preprint) swaps the DNA model for ESM3 protein embeddings + Qwen3 for protein-function reasoning. These models output *reasoning/labels about biology*, not 3D coordinates or physical affinities.
- **3D structure & affinity co-folding model.** AlphaFold3-class models that jointly fold a protein + ligand and (for Boltz-2) emit an affinity readout. **Boltz-2** outputs two things: `affinity_probability_binary` (0-1 binder-vs-decoy likelihood, for hit discovery) and `affinity_pred_value` (binding affinity as log10(IC50), IC50 in μM, for hit-to-lead optimization). Peers: AlphaFold3 (structure, restrictive weights), DiffDock (diffusion docking poses, no affinity), Boltz-1 (structure only, the first open model near AF3 accuracy).
- **Interaction statistics synthesizable from these tools.** Binder probability, predicted IC50/pIC50, predicted bound pose/contacts, and derived features (interface contacts, pose confidence) — i.e. the per-(drug, transporter) numbers that could feed a transport/permeability surrogate.
- **Transport/permeability surrogate.** A cheap ML model standing in for an expensive assay, mapping compound (± predicted interaction features) to a transport endpoint. For ABCB1/P-glycoprotein the established pattern is QSAR-style SVM/SVR/XGBoost/multitask nets predicting substrate class, efflux ratio, or inhibition.
- **Self-improving / world-model loop.** Generator proposes compounds → tool labels them → surrogate retrains → surrogate guides the next generation. "World-model" framing treats the learned environment as an imperfect simulator refined over rounds.
- **Model collapse.** Degradation from training on a model's own outputs: early-stage loss of distribution tails (diversity), late-stage drift from the true distribution. Proven to always occur under fully-synthetic training; bounded only when real data is mixed in.
- **External anchor.** A small set of ground-truth (real-world) data points that keep a self-improving loop calibrated to reality rather than to its own drift.

## Implementation

**1. Biological-reasoning models — do they run in 32 GB?**
- BioReason's heaviest backbone is Qwen3-4B + Evo2-1B ≈ 5B params total. At fp16/bf16 that is ~10 GB of weights, well under 32 GB for inference; 4-bit quant trivially so. The 1.7B-LLM variant is lighter still. The paper trained on A100/H100 (4×A100 for the GRPO RL stage) but states no per-GPU VRAM figure and does not claim/deny a 32 GB fit — inference fit is a well-supported hypothesis from the parameter counts, not a sourced measurement.
- Licensing/weights: BioReason releases all data, code, and checkpoints on GitHub (`bowang-lab/BioReason`); paper is CC BY-NC-SA 4.0 (non-commercial — a real constraint if this becomes a product). Component backbones (Qwen3, NT-500M) are open; Evo2 weights are open. ESM3 (used by BioReason-Pro) has its own license and is flagged in policy discussion as a potential systemic-risk model under the EU AI Act — check terms before commercial use.
- Important scope limit: these models reason about genomics/variants/protein function. They do **not** natively produce drug-transport affinities. In this architecture their realistic role is auxiliary (hypothesis generation, annotation, candidate/target reasoning), not the quantitative label source.

**2. 3D structure & affinity — VRAM / wall-clock at batch 1.**
- Our prior sanity run is the most load-bearing datapoint: **one Boltz-2 ABCB1 co-fold peaked ≈29.9 GiB and ~230 s/compound on a 32 GB GPU** (internal). This says a single co-fold *fits but nearly saturates* 32 GB and that throughput is ~hundreds of compounds/day/GPU at best.
- External corroboration of the memory envelope: NVIDIA's Boltz-2 **NIM** container requires ≥48 GB GPU memory, and NVIDIA docs note affinity prediction needs ~2-3× the memory of structure-only, with cost scaling ~quadratically in sequence length. The open-source pip package (jwohlwend/boltz, MIT) has no published VRAM minimum but runs on a single GPU; our 29.9 GiB measurement is consistent with "fits on 32 GB for a transporter-sized target, no headroom."
- Runtime reference points (NVIDIA H100, affinity): ~6 s (TensorRT) / ~18 s (OSS) at ~200 residues, rising to ~11-14 s / ~27-34 s at ~500-700 residues. ABCB1 is ~1280 residues, consistent with our ~230 s being much slower on a smaller/free-tier card without TensorRT.
- Accuracy of the synthesized statistics: Boltz-2 developers report FEP+-benchmark performance approaching physics-based FEP at >1000× speed, and strong CASP16 affinity-track results. An independent UCL study (arXiv 2603.05532) found that on the top-100 compounds Boltz-2 had no significant correlation with fine-grained ESMACS free energies — concluding it is a good binary binder classifier but limited at ranking close analogues. This directly bounds what a surrogate trained on its IC50 values can honestly learn.

**3. Synthetic-data / self-improving loops — precedent and pitfalls.**
- Precedent that the loop *works*: Antoniuk et al. (arXiv 2501.02059) couple a molecular generator to quantum-chemical labeling and retrain the property surrogate over rounds, reporting up to ~19× RMSE reduction and top-candidate precision rising 7% → 86%. Journal-of-Cheminformatics (Dec 2024) and an RSC Chem Sci 2026 paper describe analogous iterative surrogate-refinement / active-learning loops. Active learning for interatomic potentials is a mature, uncertainty-driven version of the same idea. So "model-generated labels driving a retrained surrogate" is established — but in these cases the label source (DFT/quantum chemistry/semi-empirical) is a *physics* oracle, not another learned model.
- Pitfalls, strongly documented:
  - **Model collapse** (Shumailov et al., Nature 2024): training on one's own generations forgets the true distribution — tails first, then global drift. Seddik et al. (arXiv 2404.05090): fully-synthetic training *always* collapses; mixing real data admits a maximal synthetic fraction below which collapse can be avoided. Kovač et al. (arXiv 2504.03814): data quality and semantic diversity mitigate, lexical-only diversity amplifies the shift.
  - **Benchmark/label re-import and distribution shift** (arXiv 2606.22731): externally acquired or self-generated training data can come from a different distribution or silently re-import benchmark labels, inflating validation scores without real generalization — mandating held-out evaluation the loop never sees.
  - **No external anchor → drift** (robot world-model literature, arXiv 2602.06130, 2501.10100, survey 2605.00080): self-improving simulators that rely only on internal self-consistency can drift; working systems anchor on sparse real data, a frozen simulator prior, or a cross-model consistency constraint.

**4. Minimal external anchor to keep the loop honest.**
- The evidence converges on: a fully "no labeled data" loop is unsafe (guaranteed collapse + Boltz-2's known ranking weakness has no corrective signal). The minimal honest configuration (hypothesis, assembled from the cited patterns rather than one prescriptive source):
  - A small, fixed, held-out set of **real** transport/affinity measurements the loop never trains on, used purely to detect drift each round (the arXiv 2606.22731 held-out discipline).
  - A real-data fraction mixed into surrogate training rather than fully-synthetic retraining (the Seddik et al. collapse-avoidance condition).
  - For ABCB1 specifically, public anchors exist: curated P-gp substrate/efflux/inhibition datasets (e.g. the ~197-compound SVM substrate set; multitask permeability/efflux sets; BBB P-gp efflux datasets) and public bioactivity (ChEMBL-type IC50) for transporter ligands. These give both a calibration target for Boltz-2 IC50 outputs and a drift monitor.
  - Treat Boltz-2's `affinity_probability_binary` (classification, its reliable mode) as higher-trust signal than `affinity_pred_value` (ranking, its weak mode) when designing what the surrogate consumes.

## Examples

- **Co-fold tool output (Boltz-2, jwohlwend/boltz):** per (protein, ligand) returns `affinity_probability_binary` ∈ [0,1] and `affinity_pred_value` = log10(IC50 in μM) — the two fields a transport surrogate would ingest.
- **Internal sanity run:** Boltz-2 ABCB1 co-fold, batch 1, ≈29.9 GiB peak, ~230 s/compound, 32 GB GPU — the throughput/ memory budget for the whole loop.
- **Working loop precedent:** generator + quantum-chem labeler + retrained surrogate, 7%→86% top-candidate precision over rounds (arXiv 2501.02059).
- **Collapse demonstration:** recursive self-training forgetting the data distribution (Shumailov et al., Nature 2024).
- **Honesty failure mode:** Boltz-2 top-100 compounds showing no significant correlation with ESMACS free energies (arXiv 2603.05532) — the kind of error an internal-only loop cannot see.

## Caveats

Open questions for `/define` to resolve (none resolved here):

1. **Validity is the dominant risk, not VRAM.** A no-external-anchor loop is predicted to collapse and would bake in Boltz-2's ranking error. How much real anchor data, and in what mix ratio, is an open quantitative question — the literature gives direction (mix real in; hold out a drift set) but no number for this domain.
2. **What is the quantitative label source?** BLMs (BioReason/-Pro) do not emit transport affinities; Boltz-2 does but is only trustworthy as a binder classifier, weak at ranking. Whether the surrogate target should be binary binding, calibrated IC50, or a physics-anchored value is unresolved.
3. **32 GB headroom is marginal.** 29.9/32 GiB leaves almost nothing; larger complexes, cofactors, MSA server memory, or running a reasoning LLM concurrently on the same card may OOM. Whether co-fold and reasoning share one card or need separate scheduling is open.
4. **Throughput.** ~230 s/compound ⇒ roughly a few hundred compounds/day/GPU without TensorRT. Whether that supports a meaningful active-learning round cadence on free-tier is unquantified.
5. **Licensing.** BioReason is CC BY-NC-SA (non-commercial); ESM3 has restrictive terms and EU AI Act scrutiny; Boltz-2 is MIT (clean). Product vs. research use must be decided.
6. **Transfer to real transport.** Co-fold IC50 ≠ measured permeability/efflux ratio. Whether predicted interaction statistics actually explain organ-chip transport is an unvalidated assumption needing the real anchor to test.
7. **Boltz-2 affinity scale detail.** GitHub states log10(IC50 μM); the paper's exact regression target (pIC50 vs raw) was not independently confirmed beyond the repo README.

## Sources

- BioReason paper (NeurIPS 2025 / arXiv 2505.23579), incl. backbones and hardware: https://arxiv.org/html/2505.23579v2 ; abstract/license (CC BY-NC-SA 4.0) https://arxiv.org/abs/2505.23579 ; NeurIPS poster https://neurips.cc/virtual/2025/poster/116227 ; code/checkpoints https://github.com/bowang-lab/BioReason
- BioReason-Pro (Arc Institute, ESM3 + Qwen3 protein reasoning): https://arcinstitute.org/news/bioreason-pro ; https://arcinstitute.org/tools/bioreason-pro
- ProteinReasoner (bioRxiv 2025, modality-chain reasoning): https://www.biorxiv.org/content/10.1101/2025.07.21.665832.full.pdf
- ESM3 (generative masked PLM): https://www.biorxiv.org/content/10.1101/2024.07.01.600583.full.pdf ; EU AI Act systemic-risk discussion https://arxiv.org/pdf/2605.01611
- Protein LLM survey: https://arxiv.org/pdf/2502.17504
- Boltz-2 repo (MIT; affinity output fields, log10(IC50 μM)): https://github.com/jwohlwend/boltz
- Boltz-2 paper "Towards Accurate and Efficient Binding Affinity Prediction" (bioRxiv 10.1101/2025.06.14.659707): https://www.biorxiv.org/content/10.1101/2025.06.14.659707.full.pdf ; PMC https://pmc.ncbi.nlm.nih.gov/articles/PMC12262699/ ; MIT J-Clinic summary https://jclinic.mit.edu/boltz-2-towards-accurate-and-efficient-binding-affinity-prediction/
- Independent Boltz-2 ranking critique (UCL, arXiv 2603.05532): https://arxiv.org/html/2603.05532
- NVIDIA Boltz-2 NIM performance (runtime, affinity 2-3× memory): https://docs.nvidia.com/nim/bionemo/boltz2/latest/performance.html ; support matrix (≥48 GB NIM): https://docs.nvidia.com/nim/bionemo/boltz2/support-matrix.html ; model card https://build.nvidia.com/mit/boltz2/modelcard
- Internal: prior Boltz-2 ABCB1 co-fold sanity run (≈29.9 GiB peak, ~230 s/compound, 32 GB GPU) — bioFM/organ-chip-sim internal note (unpublished).
- Active-learning generator+surrogate loop (arXiv 2501.02059): https://arxiv.org/pdf/2501.02059 / https://www.arxiv.org/abs/2501.02059
- Surrogate extrapolation failure (OSTI): https://www.osti.gov/pages/servlets/purl/3024470
- Iterative surrogate refinement (RSC Chem Sci 2026): https://pubs.rsc.org/en/content/articlehtml/2026/sc/d5sc05749c ; human-in-the-loop AL (J. Cheminformatics Dec 2024): https://doaj.org/article/f323574a1df848b7b1dac1ab4505639a
- Closed-loop auto-research pitfalls / held-out discipline (arXiv 2606.22731): https://arxiv.org/pdf/2606.22731
- Active learning for interatomic potentials review (arXiv 2610.23776): https://arxiv.org/pdf/2610.23776
- Model collapse (Shumailov et al., Nature 2024): https://www.nature.com/articles/s41586-024-07566-y
- Statistical analysis / collapse-avoidance mixing bound (Seddik et al., arXiv 2404.05090): https://arxiv.org/pdf/2404.05090
- Collapse as distribution shift; diversity effects (Kovač et al., arXiv 2504.03814): https://arxiv.org/pdf/2504.03814
- Preventing collapse in self-consuming loops (arXiv 2502.18865): https://arxiv.org/pdf/2502.18865 ; IBM overview https://www.ibm.com/think/topics/model-collapse
- Self-improving world models / anchoring (arXiv 2602.06130; robot world model 2501.10100; survey 2605.00080): https://arxiv.org/html/2602.06130v2 , https://arxiv.org/html/2501.10100v4 , https://arxiv.org/pdf/2605.00080
- ABCB1 / P-gp ML anchors: SVM substrate set (PMC3186768) https://www.ncbi.nlm.nih.gov/pmc/articles/PMC3186768/ ; hierarchical SVR efflux (PMC6100076) https://pmc.ncbi.nlm.nih.gov/articles/PMC6100076 ; P-gp inhibition (PMC3306300) https://www.ncbi.nlm.nih.gov/pmc/articles/PMC3306300/ ; BBB P-gp efflux XGBoost (PMC10259449) https://pmc.ncbi.nlm.nih.gov/articles/PMC10259449 ; ABC-transporter ML review (PMC12587445) https://pmc.ncbi.nlm.nih.gov/articles/PMC12587445
