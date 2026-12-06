"""
CellGemma (google/cellgemma-e4b) inference runner on Modal.

Runs Stage 1 (CellGemma residual DEG generation) and Stage 2 (ExpressionDecoder
continuous expression & LFC reconstruction) on a Modal GPU with a persistent
Hugging Face model cache volume.

Usage:
  # 1. Smoke test (Panobinostat drug + MYC knockdown on sample control cells):
  uvx --from modal modal run cellgemma_modal.py --mode demo

  # 2. Custom drug perturbation (multiple repeats for replicate consistency):
  uvx --from modal modal run cellgemma_modal.py --mode drug \
      --dataset tahoe \
      --drug-name "Vorinostat" \
      --smiles "O=C(CCCCCCC(=O)Nc1ccccc1)NO" \
      --concentration "1.0 uM" \
      --repeats 5 \
      --out results_vorinostat.json

  # 3. Custom genetic knockdown (uses prebuilt STRING PPI from kg_sentences.json):
  uvx --from modal modal run cellgemma_modal.py --mode knockdown \
      --dataset k562 \
      --gene "TP53" \
      --repeats 5 \
      --out results_tp53_kd.json

  # 4. Custom cytokine stimulation:
  uvx --from modal modal run cellgemma_modal.py --mode cytokine \
      --dataset parse \
      --gene "IFNG" \
      --repeats 5 \
      --out results_ifng.json

  # Optional: pass your own baseline expression JSON (mapping HGNC_SYMBOL -> log1p normalized expression)
  # via --baseline-json my_baseline.json
"""

from __future__ import annotations

import json
from pathlib import Path
from typing import Any

import modal

APP_NAME = "cellgemma-e4b"
MODEL_ID = "google/cellgemma-e4b"
CACHE_DIR = "/cache/huggingface"

PREAMBLE = (
    "Examine how the single-cell sample, captured in 'Source:', responds "
    "transcriptionally to the perturbation under the stated experimental "
    "conditions. You are given the dataset-wide average prediction in 'Mean "
    "Global prediction:' and you need to predict the residual from that mean "
    "to the true final expression."
)

image = (
    modal.Image.debian_slim(python_version="3.11")
    .pip_install(
        "torch>=2.6.0",
        "transformers>=5.18.0",
        "accelerate>=1.0.0",
        "safetensors>=0.4.5",
        "huggingface_hub>=0.28.0",
        "hf_transfer>=0.1.9",
        "numpy>=1.26.0",
    )
    .env(
        {
            "HF_HOME": CACHE_DIR,
            "HF_HUB_CACHE": f"{CACHE_DIR}/hub",
            "HF_HUB_ENABLE_HF_TRANSFER": "1",
        }
    )
)

hf_cache = modal.Volume.from_name("cellgemma-hf-cache", create_if_missing=True)
app = modal.App(APP_NAME, image=image)


def _build_decoder_class():
    import torch
    from torch import nn

    class ExpressionDecoder(nn.Module):
        """MLP decoder mapping Stage 1 ranked residual DEGs to continuous shifts."""

        def __init__(self, input_dim: int, hidden_dims: list[int], max_exp_arg: float = 88.0):
            super().__init__()
            self.input_dim = input_dim
            self.max_exp_arg = max_exp_arg
            self.bn0 = nn.BatchNorm1d(input_dim + 1)
            layers: list[nn.Module] = [self.bn0]
            d = input_dim + 1
            for h in hidden_dims:
                layers += [nn.Linear(d, h), nn.ReLU()]
                d = h
            self.mlp = nn.Sequential(*layers, nn.Linear(d, 1))

        def forward(self, features: torch.Tensor, control_expression: torch.Tensor) -> torch.Tensor:
            eps = 1e-6
            ctrl = control_expression.view(-1, 1)
            x = self.mlp(torch.cat([features, ctrl], dim=1))
            ctrl_safe = ctrl - torch.where(x >= 0, eps, -eps)
            exp_term = (x / ctrl_safe).clamp(max=self.max_exp_arg)
            neg_delta = ctrl_safe * (torch.exp(exp_term) - 1.0)
            return torch.where(x > 0, x, neg_delta) + eps

    return ExpressionDecoder


@app.cls(
    gpu="L40S",
    timeout=1800,
    volumes={CACHE_DIR: hf_cache},
    scaledown_window=300,
)
class CellGemmaRunner:
    @modal.enter()
    def load(self):
        import torch
        from huggingface_hub import hf_hub_download
        from transformers import AutoModelForCausalLM, AutoTokenizer

        print(f"Loading tokenizer & model: {MODEL_ID} ...")
        self.tokenizer = AutoTokenizer.from_pretrained(MODEL_ID)
        self.model = AutoModelForCausalLM.from_pretrained(
            MODEL_ID,
            device_map="auto",
            dtype=torch.bfloat16,
        ).eval()

        # Cache shared auxiliary files from the HF repo
        controls_path = hf_hub_download(MODEL_ID, "controls_sample.json")
        kg_path = hf_hub_download(MODEL_ID, "kg_sentences.json")
        with open(controls_path, encoding="utf-8") as f:
            self.controls_all = json.load(f)
        with open(kg_path, encoding="utf-8") as f:
            self.kg_sentences = json.load(f)

        self._decoders: dict[str, tuple[Any, dict[str, float]]] = {}
        hf_cache.commit()
        print("CellGemma ready.")

    def _get_decoder(self, dataset: str):
        if dataset in self._decoders:
            return self._decoders[dataset]

        import safetensors.torch
        from huggingface_hub import hf_hub_download

        cfg_path = hf_hub_download(MODEL_ID, f"decoders/{dataset}/config.json")
        weights_path = hf_hub_download(MODEL_ID, f"decoders/{dataset}/model.safetensors")
        deltas_path = hf_hub_download(MODEL_ID, f"decoders/{dataset}/mean_delta_global.json")

        with open(cfg_path, encoding="utf-8") as f:
            cfg = json.load(f)
        with open(deltas_path, encoding="utf-8") as f:
            mean_deltas_raw = json.load(f)

        ExpressionDecoder = _build_decoder_class()
        decoder = ExpressionDecoder(cfg["input_dim"], cfg["hidden_dims"])
        decoder.load_state_dict(safetensors.torch.load_file(weights_path))
        decoder.eval()

        mean_deltas = {k.upper(): float(v) for k, v in mean_deltas_raw.items()}
        self._decoders[dataset] = (decoder, mean_deltas)
        hf_cache.commit()
        return decoder, mean_deltas

    def _prepare_baseline(
        self,
        dataset: str,
        cell_idx: int,
        mean_deltas: dict[str, float],
        custom_baseline: dict[str, float] | None = None,
    ):
        import numpy as np

        controls = self.controls_all[dataset]
        genes = [g.upper() for g in controls["genes"]]

        if custom_baseline is not None:
            upper_map = {k.upper(): float(v) for k, v in custom_baseline.items()}
            ctrl_expr = np.array([upper_map.get(g, 0.0) for g in genes], dtype=np.float32)
            cell_meta = {"source": "custom_baseline", "matched_genes": sum(1 for g in genes if g in upper_map)}
        else:
            cell = controls["cells"][cell_idx]
            ctrl_expr = np.array(cell["expression"], dtype=np.float32)
            cell_meta = {k: v for k, v in cell.items() if k != "expression"}

        mean_vec = np.array([mean_deltas.get(g, 0.0) for g in genes], dtype=np.float32)
        baseline = np.maximum(0.0, ctrl_expr + mean_vec)
        return genes, ctrl_expr, baseline, cell_meta

    @staticmethod
    def _top_genes(vec, genes: list[str], k: int = 1000) -> str:
        import numpy as np

        order = np.argsort(vec)[::-1]
        ranked = [genes[i] for i in order if vec[i] > 0]
        return " ".join(ranked[:k])

    def _build_prompt(self, perturbation_text: str, genes: list[str], ctrl_expr, baseline) -> str:
        return (
            f"{PREAMBLE}\n\n{perturbation_text}\n\n"
            f"Source: {self._top_genes(ctrl_expr, genes)}\n\n"
            f"Mean Global prediction: {self._top_genes(baseline, genes)}\n"
            "Target: "
        )

    def _generate(self, prompt: str, temperature: float = 0.7, max_new_tokens: int = 2048) -> str:
        import torch

        inputs = self.tokenizer(
            f"<bos><|turn>user\n{prompt}<turn|>\n<|turn>model\n",
            return_tensors="pt",
            add_special_tokens=False,
        ).to(self.model.device)
        eot_id = self.tokenizer.convert_tokens_to_ids("<turn|>")
        eos_ids = [self.tokenizer.eos_token_id]
        if eot_id is not None and eot_id != self.tokenizer.unk_token_id:
            eos_ids.append(eot_id)

        with torch.no_grad():
            outputs = self.model.generate(
                **inputs,
                max_new_tokens=max_new_tokens,
                do_sample=temperature > 0.0,
                temperature=temperature if temperature > 0.0 else None,
                pad_token_id=self.tokenizer.pad_token_id,
                eos_token_id=eos_ids,
            )
        return self.tokenizer.decode(
            outputs[0, inputs["input_ids"].shape[1] :],
            skip_special_tokens=True,
        ).strip()

    @staticmethod
    def _reconstruct(text: str, genes: list[str], ctrl_expr, baseline, decoder):
        import numpy as np
        import torch

        gene_to_idx = {g: i for i, g in enumerate(genes)}
        tokens = text.split()
        up = [t[1:].upper() for t in tokens if t.startswith("+") and t[1:].upper() in gene_to_idx]
        down = [t[1:].upper() for t in tokens if t.startswith("-") and t[1:].upper() in gene_to_idx]

        # Deduplicate while preserving rank order
        up = list(dict.fromkeys(up))
        down = list(dict.fromkeys(down))

        residual_vec = np.zeros_like(baseline)
        if up or down:
            task_oh = [0.0] * 7 + [1.0]  # mean_global residual task
            feats, ctrl_vals, idxs = [], [], []
            for is_up, g_list in ((1.0, up), (0.0, down)):
                for rank, g in enumerate(g_list):
                    idx = gene_to_idx[g]
                    feats.append([is_up, float(rank), float(len(up)), float(len(down))] + task_oh)
                    ctrl_vals.append(float(baseline[idx]))
                    idxs.append(idx)
            with torch.no_grad():
                deltas = decoder(
                    torch.tensor(feats, dtype=torch.float32),
                    torch.tensor(ctrl_vals, dtype=torch.float32),
                )
            residual_vec[idxs] = deltas.cpu().numpy().flatten()

        predicted_expr = baseline + residual_vec
        predicted_lfc = predicted_expr - ctrl_expr
        return up, down, predicted_expr, predicted_lfc

    @modal.method()
    def list_datasets(self) -> dict[str, Any]:
        return {
            ds: {
                "n_genes": len(info["genes"]),
                "n_sample_cells": len(info["cells"]),
                "sample_cell_keys": [k for k in info["cells"][0].keys() if k != "expression"]
                if info["cells"]
                else [],
            }
            for ds, info in self.controls_all.items()
        }

    @modal.method()
    def predict_perturbation(
        self,
        dataset: str,
        perturbation_text: str | None = None,
        gene_symbol: str | None = None,
        perturbation_kind: str = "raw",  # raw | knockdown | cytokine
        cell_idx: int = 0,
        custom_baseline: dict[str, float] | None = None,
        repeats: int = 1,
        temperature: float = 0.7,
        max_new_tokens: int = 2048,
        genes_of_interest: list[str] | None = None,
        top_k: int = 25,
    ) -> dict[str, Any]:
        import numpy as np

        if perturbation_kind in ("knockdown", "cytokine"):
            if not gene_symbol:
                raise ValueError("gene_symbol is required for knockdown/cytokine mode.")
            sym = gene_symbol.upper()
            kg = self.kg_sentences.get(sym)
            if not kg:
                raise ValueError(f"Gene '{sym}' not found in kg_sentences.json.")
            kg = kg.strip()
            if perturbation_kind == "knockdown":
                perturbation_text = f"Gene knockdown: {kg}"
            else:
                perturbation_text = f"{sym}\n{kg}"
        elif not perturbation_text:
            raise ValueError("perturbation_text is required when perturbation_kind == 'raw'.")

        decoder, mean_deltas = self._get_decoder(dataset)
        genes, ctrl_expr, baseline, cell_meta = self._prepare_baseline(
            dataset=dataset,
            cell_idx=cell_idx,
            mean_deltas=mean_deltas,
            custom_baseline=custom_baseline,
        )
        prompt = self._build_prompt(perturbation_text, genes, ctrl_expr, baseline)

        lfcs = []
        raw_outputs = []
        up_counts: dict[str, int] = {}
        down_counts: dict[str, int] = {}

        for _ in range(repeats):
            text = self._generate(prompt, temperature=temperature, max_new_tokens=max_new_tokens)
            up, down, _, pred_lfc = self._reconstruct(text, genes, ctrl_expr, baseline, decoder)
            lfcs.append(pred_lfc)
            raw_outputs.append({"n_up": len(up), "n_down": len(down), "preview": text[:240]})
            for g in up:
                up_counts[g] = up_counts.get(g, 0) + 1
            for g in down:
                down_counts[g] = down_counts.get(g, 0) + 1

        lfc_mat = np.stack(lfcs, axis=0)  # (repeats, n_genes)
        mean_lfc = lfc_mat.mean(axis=0)
        std_lfc = lfc_mat.std(axis=0, ddof=1) if repeats > 1 else np.zeros_like(mean_lfc)
        se = np.maximum(std_lfc / np.sqrt(repeats), 1e-3)
        t_stat = mean_lfc / se

        top_up_idx = np.argsort(mean_lfc)[::-1][:top_k]
        top_down_idx = np.argsort(mean_lfc)[:top_k]

        def fmt_gene(i: int) -> dict[str, Any]:
            g = genes[i]
            return {
                "gene": g,
                "ctrl_expr": round(float(ctrl_expr[i]), 4),
                "mean_lfc": round(float(mean_lfc[i]), 4),
                "std_lfc": round(float(std_lfc[i]), 4),
                "t_stat": round(float(t_stat[i]), 3),
                "up_hits": up_counts.get(g, 0),
                "down_hits": down_counts.get(g, 0),
            }

        gene_to_idx = {g: i for i, g in enumerate(genes)}
        goi_results = {}
        if genes_of_interest:
            for g in genes_of_interest:
                gu = g.upper()
                if gu in gene_to_idx:
                    goi_results[gu] = fmt_gene(gene_to_idx[gu])
                else:
                    goi_results[gu] = None

        return {
            "dataset": dataset,
            "perturbation_text_preview": perturbation_text[:300],
            "cell_meta": cell_meta,
            "repeats": repeats,
            "temperature": temperature,
            "top_upregulated": [fmt_gene(int(i)) for i in top_up_idx],
            "top_downregulated": [fmt_gene(int(i)) for i in top_down_idx],
            "genes_of_interest": goi_results,
            "raw_runs": raw_outputs,
        }


@app.local_entrypoint()
def main(
    mode: str = "demo",
    dataset: str = "tahoe",
    drug_name: str = "",
    smiles: str = "",
    concentration: str = "1.0 uM",
    description: str = "",
    gene: str = "",
    cell_idx: int = 0,
    baseline_json: str = "",
    genes_of_interest: str = "",
    repeats: int = 1,
    temperature: float = 0.7,
    max_new_tokens: int = 2048,
    out: str = "",
):
    runner = CellGemmaRunner()

    custom_baseline = None
    if baseline_json:
        custom_baseline = json.loads(Path(baseline_json).read_text(encoding="utf-8"))

    goi = [g.strip() for g in genes_of_interest.split(",") if g.strip()] if genes_of_interest else None

    if mode == "list":
        info = runner.list_datasets.remote()
        print(json.dumps(info, indent=2))
        return

    if mode == "demo":
        print("Running official CellGemma smoke test on Modal (L40S GPU)...")
        drug_res = runner.predict_perturbation.remote(
            dataset="tahoe",
            perturbation_text=(
                "Drug name: Panobinostat\n"
                "Drug SMILES: Cc1[nH]c2ccccc2c1CCNCc1ccc(/C=C/C(=O)NO)cc1\n"
                "Concentration: 0.5 uM"
            ),
            cell_idx=0,
            repeats=repeats,
            temperature=temperature,
            max_new_tokens=max_new_tokens,
            genes_of_interest=["CDKN1A", "MYC", "GDF15", "HSPA1A"],
            top_k=10,
        )
        ko_res = runner.predict_perturbation.remote(
            dataset="k562",
            gene_symbol="MYC",
            perturbation_kind="knockdown",
            cell_idx=0,
            repeats=repeats,
            temperature=temperature,
            max_new_tokens=max_new_tokens,
            genes_of_interest=["MYC", "CDKN1A", "NPM1", "RPL13"],
            top_k=10,
        )
        result = {"demo_drug_panobinostat_tahoe": drug_res, "demo_kd_myc_k562": ko_res}
    elif mode == "drug":
        lines = [f"Drug name: {drug_name}", f"Drug SMILES: {smiles}", f"Concentration: {concentration}"]
        if description:
            lines.append(f"Drug description: {description}")
        result = runner.predict_perturbation.remote(
            dataset=dataset,
            perturbation_text="\n".join(lines),
            cell_idx=cell_idx,
            custom_baseline=custom_baseline,
            repeats=repeats,
            temperature=temperature,
            max_new_tokens=max_new_tokens,
            genes_of_interest=goi,
        )
    elif mode in ("knockdown", "cytokine"):
        result = runner.predict_perturbation.remote(
            dataset=dataset,
            gene_symbol=gene,
            perturbation_kind=mode,
            cell_idx=cell_idx,
            custom_baseline=custom_baseline,
            repeats=repeats,
            temperature=temperature,
            max_new_tokens=max_new_tokens,
            genes_of_interest=goi,
        )
    else:
        raise ValueError(f"Unknown mode: {mode}. Choose from: demo, list, drug, knockdown, cytokine.")

    text_out = json.dumps(result, indent=2)
    if out:
        Path(out).write_text(text_out, encoding="utf-8")
        print(f"Saved results to {out}")
    print(text_out)
