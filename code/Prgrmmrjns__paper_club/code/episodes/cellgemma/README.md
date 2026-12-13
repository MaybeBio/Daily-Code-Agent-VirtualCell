# Run CellGemma Locally with Ollama

Run **Google DeepMind's CellGemma (`google/cellgemma-e4b`, Apache 2.0)** 100% locally on your own laptop via **Ollama**, complete with the **Stage 2 `ExpressionDecoder` MLP** and three ready-to-run researcher workflows.

> **Watch the companion episode:** [DeepMind's CellGemma Explained + Local Ollama Setup (18:41)](https://youtu.be/YO8RwS0iLxE) · [60-second Short](https://youtube.com/shorts/HgQfeOJ4pxI) · [Written Guide](https://jonaswolber.dev/blog/cellgemma-local-ollama-tutorial)

## How CellGemma Works (Two-Stage Pipeline)

CellGemma is **not** a conversational chatbot — it is a two-stage residual perturbation model:

1. **Stage 1 — Local Ollama (`cellgemma`):** Takes the control cell's top-1,000 expressed genes, the dataset's empirical mean-shift baseline, and the perturbation (SMILES + dose for drugs, or STRING protein-interaction triples for CRISPR/cytokines). It outputs a **ranked, signed list of residual genes** (`+GPNMB -MYC +CD274`) — direction and rank only, no numerical magnitudes yet.
2. **Stage 2 — `ExpressionDecoder` (3-layer MLP):** Converts those ranked `+`/`-` gene tokens plus baseline expression values into continuous residual shifts ($\Delta$), which are added back onto the empirical baseline to reconstruct the full perturbed gene expression profile.

> **Why the custom `Modelfile` is required:** CellGemma extends Gemma 4 with **19,881 dedicated single-gene tokens**. Standard GGUF conversions split gene symbols into subword pieces and break predictions. The `Modelfile` here pulls `hf.co/galinilin/cellgemma-e4b-GGUF:Q8_0` (~8.6 GB, which preserves all native gene tokens) and uses a raw pass-through template (`TEMPLATE "{{ .Prompt }}"`) so Ollama does not inject chat headers.

## Quickstart Installation

### 1. Install and start Ollama
```bash
# macOS (or download from https://ollama.com)
brew install ollama
ollama serve
```

### 2. Create the local `cellgemma` model
```bash
cd episodes/cellgemma
ollama create cellgemma -f Modelfile
ollama list   # verify `cellgemma` appears
```

### 3. Install Python dependencies & launch the notebook
```bash
python3 -m venv .venv
source .venv/bin/activate
pip install -r requirements.txt
jupyter notebook cellgemma_ollama_quickstart.ipynb
```

## What's Inside `cellgemma_ollama_quickstart.ipynb`

1. **Virtual Drug Screen (`tahoe`)** — Screens Panobinostat (HDACi), Trametinib (MEKi), and Bortezomib (proteasome inhibitor) on the same baseline cancer cell and compares residual pathway markers (`CDKN1A`, `HSPA1A`, `DUSP6`, `MYC`, `MT2A`, `GDF15`).
2. **CRISPR Knockdown Comparison (`k562`)** — Contrasts `MYC` vs. `GATA1` knockdowns on the same K562 cell using STRING knowledge-graph context (`kg_sentences.json`) with side-by-side residual plots.
3. **Single-Cell Dose-Response Sweep (`tahoe`)** — Sweeps Panobinostat across `0.05`, `0.5`, and `5.0 uM` on the same control cell and plots gene-level dose-response trajectories.

## Links
- **YouTube Episode (18:41):** [DeepMind's CellGemma Explained + Local Ollama Setup](https://youtu.be/YO8RwS0iLxE)
- **YouTube Short (0:59):** [Asking Gemma 4 to Kill Cancer](https://youtube.com/shorts/HgQfeOJ4pxI)
- **Full Blog Post:** [jonaswolber.dev/blog/cellgemma-local-ollama-tutorial](https://jonaswolber.dev/blog/cellgemma-local-ollama-tutorial)
- **Official Model Weights & Decoders:** [google/cellgemma-e4b](https://huggingface.co/google/cellgemma-e4b)
- **Token-Preserving GGUF:** [galinilin/cellgemma-e4b-GGUF](https://huggingface.co/galinilin/cellgemma-e4b-GGUF)
