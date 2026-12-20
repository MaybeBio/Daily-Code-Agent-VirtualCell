# Cork

**Steroid-Sparing Cytokine-Storm Discovery Lab** — pairing Google’s **CellGemma** (`google/cellgemma-e4b`) and **Gemini Decision 2** (`gemini-decision-2`) to screen CRISPR perturbations and `<600 Da` clinical inhibitors on primary human immune cells against matched 3-arm controls.

- **Live Interactive Demo (Cloud Run):** [https://cork-lab.cloud.run](https://cork-lab.cloud.run)

---

## Dual-Model Architecture: CellGemma + Gemini Decision 2

Cork separates **whole-transcriptome biological simulation** from **zero-hallucination literature white-space triage**:

```mermaid
flowchart LR
    A["Primary Human Donor Cells\n(Parse-10M CD14+ Monocytes n=64\n& Zero-Shot FOXP3+ Treg n=48)"] --> B["CellGemma Pass 1\n4B Gemma LLM (NVIDIA L4, bfloat16)\nEmits ranked +UP / -DOWN tokens"]
    B --> C["CellGemma Pass 2\nmodel.safetensors MLP (13->32->32->32->1)\nDecodes 18,330 continuous gene LFCs"]
    C --> D["3-Arm Controlled Verdict\nCandidate vs. Broad Steroid Ctrl\nvs. Untreated Storm / IL-2 Ctrl"]
    E["Live EuropePMC / PubMed\nExact MEDLINE Abstract Retrieval"] --> F["Gemini Decision 2\n0 Generative Output Tokens\nCalibrated choice + score (0..4) + noul"]
    D --> G["Discovery & Safety Leaderboard\nUncoupling Index (Δ LFC) × White-Space Tier"]
    F --> G
```

### 1. What CellGemma Does (`google/cellgemma-e4b` @ `6212145`)
- **Pass 1 — 4B Gemma Language Model (NVIDIA L4 GPU, `bfloat16`):** Reads a measured human donor single-cell baseline profile (`1,000` ranked source genes + `1,000` mean-global genes) alongside a combinatorial CRISPR knockdown/activation, small-molecule SMILES, and multi-cytokine storm prompt, streaming ranked `+GENE` / `-GENE` residual tokens.
- **Pass 2 — Pretrained `ExpressionDecoder` (`model.safetensors`, pure float32 MLP):** Passes each gene’s rank, direction, total token counts, dataset one-hot vector, and baseline expression (`13` BatchNorm inputs) through `96` ReLU neurons (`32 → 32 → 32 → 1`) to reconstruct continuous natural-`log1p` log fold-changes (`LFC`) across all **18,330 human immune genes**.
- **Interactive Inspection:** Cork renders the actual `model.safetensors` neuron activations and signed weight fluxes layer-by-layer in the browser (`0` illustrative placeholders), alongside a 6-pathway whole-cell radar and full-transcriptome shift waterfall.

### 2. What Gemini Decision 2 Does (`gemini-decision-2`, `0` Output Tokens)
- **Zero Generative Output Tokens (`0` Citation-Hallucination Surface):** Rather than asking a generative LLM to summarize papers in free-text prose, Cork retrieves real MEDLINE/PubMed abstracts from EuropePMC and passes them to **Gemini Decision 2** (`v1beta`), which emits **calibrated probability distributions** (`choice`, `0–4` evidence maturity `score`, and `noul` direct-test probability) with `0` generated text tokens (~250 ms mean latency).
- **White-Space vs. Textbook Separation:** Separates `10,392`-paper clinical steroid benchmarks (`Dexamethasone`) from underexplored primary-human combinatorial hypotheses (`IRAK4` knockdown, `ACOD1` activation with `14` hits, and `PDE4B` knockdown with `0` direct PubMed hits).

---

## Key In Silico Findings

### Compartment A · Primary Human `CD14+` Monocytes (CAR-T CRS Storm: `IFN-γ + TNF-α + IL-1β`)
- **Steroid Failure Benchmark:** `Dexamethasone (1 uM)` collapses host `HLA-A (-0.65 LFC)` and antiviral `IFI27 (-0.82 LFC)` while failing to extinguish `EDN1 (+1.99)` or `TRAF1 (+1.56)`.
- **Top White-Space Uncouplers:** **`#1 IRAK4 Knockdown`** (`Δ +0.33 LFC`, Decision 2 `white_space_discovery` `71%` conf) and **`#3 ACOD1 Activation`** (`Δ +0.26 LFC`, `EDN1 +1.99 → +0.43`, Decision 2 `white_space_discovery` `83%` conf, `14` PubMed hits) silence CRS vascular-shock and inflammasome effectors (`IL18`, `CLEC5A`, `CCL5`, `C1QC`) while sparing `HLA-A` and antiviral `ISGs`.

### Compartment B · Zero-Shot Primary Human `FOXP3+` Regulatory T Cells (`IL-6 + IL-23` Storm)
- **100% Held-Out Zero-Shot Compartment:** Evaluates primary human `Donor1 FOXP3+ Treg` single cells (`n=48`, `0%` seen during CellGemma supervised fine-tuning) under unseen `IL-6 + IL-23` pathogenic storm.
- **Stabilizers vs. White-Space Safety Risk:** **`PRDM1 Activation`** (`80%` white-space, `16` hits), **`TYK2 Knockdown`**, and **`STAT3 Knockdown`** rescue `HLA-C`/`XAF1`/antiviral `ISG` stability by **`+1.05 LFC`** over Dexamethasone (`-0.98 LFC`), whereas **`PTPN2 Knockdown`** (`90%` white-space, `1` PubMed hit) is flagged as an autoimmune flare counter-discovery (`RGS1 +1.15`, `GBP5 +1.23`, `Treg/ISG -0.68 LFC`).

---

## Quickstart (Zero External Dependencies)

The interactive UI, float32 `model.safetensors` `ExpressionDecoder`, 32 verified NVIDIA L4 GPU runs, and Gemini Decision 2 triage bundle run out-of-the-box on **Python 3.11+ standard library only**:

```bash
git clone https://github.com/gretchenboria/cork.git
cd cork

# Launch the interactive Cork Discovery Lab at http://127.0.0.1:8765/
PYTHONPATH=src python3 -m cork.ui.server --host 127.0.0.1 --port 8765

# Run the 16-test verification suite (safetensors math, prompt wire format, controls & UI lint)
PYTHONPATH=src python3 -m unittest discover -s tests -v
```

### Re-running Live Gemini Decision 2 Literature Triage

```bash
pip install google-genai requests
export GEMINI_API_KEY="your-api-key"
python3 research/m0b/run_decision2_novelty_triage.py
```

---

## Repository Layout

- `src/cork/decode/` — Pure-Python float32 `model.safetensors` `ExpressionDecoder` (`13 → 32 → 32 → 32 → 1`) with full per-neuron post-ReLU activation and weight-flux tracing.
- `src/cork/prompt/` — Wire-exact CellGemma prompt builder & validator (`<bos><|turn>user ... Target: <turn|>`).
- `src/cork/ui/server.py` — Zero-dependency HTTP server & interactive discovery UI (Pass 1/2 inspector, animated neural circuit, 3-arm verdict, Decision 2 white-space panel, 6-pathway radar).
- `research/m0b/` — Verified NVIDIA L4 GPU outputs (`real_gpu_results.json`), Parse-10M primary human donor baselines (`CD14+ Monocytes` & zero-shot `FOXP3+ Treg`), and `Gemini Decision 2` triage (`decision2_novelty_triage.json`).
- `cloud_worker/` — Cloud Run NVIDIA L4 GPU batch & live token-streaming worker (`bfloat16`, zero CPU offload).
- `tests/` — Unit & integrity test suite (`16` tests).

---

## Academic & Commercial Dual-Licensing

Cork is dual-licensed by **Dr. Gretchen Boria**:

- **Free for Academic, Educational & Non-Commercial Research:** Available free of charge to universities, students, nonprofits, and independent researchers under the [PolyForm Noncommercial License 1.0.0](https://github.com/gretchenboria/cork/blob/HEAD/LICENSE) (`https://polyformproject.org/licenses/noncommercial/1.0.0/`).
- **Commercial Biotech / Pharma R&D License & Private GPU Screening:** For-profit evaluation, internal pharmaceutical or biotech R&D pipelines, enterprise deployment, or private NVIDIA L4/A100 batch screening on proprietary `<600 Da` SMILES libraries and custom `.h5ad` donor cohorts requires a commercial license — contact **[me@gretchenboria.com](mailto:me@gretchenboria.com)**.
- **Upstream Model Attribution:** Google DeepMind **CellGemma** reference artifacts and pretrained decoder weights (`google/cellgemma-e4b` @ `6212145e0131d3744171739ea5232afc6aaa7c76`) remain governed by their upstream Apache-2.0 license in [`LICENSES/cellgemma-apache-2.0.txt`](https://github.com/gretchenboria/cork/blob/HEAD/LICENSES/cellgemma-apache-2.0.txt), alongside Google **Gemini Decision 2** (`gemini-decision-2`).

---

## Research Use Only Disclaimer

> **RESEARCH USE ONLY — NOT FOR CLINICAL USE:** CellGemma and Cork outputs are strictly for research and study/product design. They must not be used for clinical diagnosis, patient care, individual risk estimation, or medical decision-making. All biological hypotheses and candidate interventions require independent validation in a qualified laboratory.
