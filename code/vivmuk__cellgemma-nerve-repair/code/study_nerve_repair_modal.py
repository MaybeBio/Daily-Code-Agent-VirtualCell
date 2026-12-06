"""
Parallelized CellGemma (google/cellgemma-e4b) runner on Modal for the
Peripheral Nerve Regeneration In Silico CRISPRa / CRISPRi / Cytokine / Drug Study.

Methodological Design (Unconditioned Control Prediction, Table M.2 #1):
- Because primary human Schwann cells and macrophages are novel cellular contexts
  outside the cancer-line perturbation screens (K562/Norman, Tahoe), we use
  CellGemma's Unconditioned Control Prediction formulation (delta_bar = 0,
  Table M.2 #1) coupled with ExpressionDecoder task channel 0 (unconditioned
  control shift, verified to comprise ~25% of training across all 4 decoders).
- This eliminates cross-lineage dataset-prior artifacts (e.g., K562 erythroid
  hemoglobin shifts from norman mean_delta_global) while preserving CellGemma's
  full gene-native and STRING PPI / SMILES zero-shot generalization.
- M = 10 stochastic repeats (T = 0.7, max_new_tokens = 1024, ~500 ranked DEGs
  per cell) across all 90 conditions = 900 virtual single-cell profiles,
  fanned out across up to 10 Modal L40S GPUs in parallel.

Usage:
  uvx --from modal modal run study_nerve_repair_modal.py
"""

from __future__ import annotations

import json
import time
from pathlib import Path
from typing import Any

import modal

APP_NAME = "cellgemma-nerve-repair-study-v2"
MODEL_ID = "google/cellgemma-e4b"
CACHE_DIR = "/cache/huggingface"
RESULTS_VOL_DIR = "/results/study_v2_uncond"

# Exact Unconditioned Control Prediction instruction from Table M.2 (#1) of cellgemma-report.pdf
PREAMBLE_UNCOND = (
    "Given the stated experimental parameters, estimate the transcriptional "
    "adaptation of the single-cell sample, as represented by the cell sentence "
    "in 'Source:', in response to the perturbation."
)

image = (
    modal.Image.debian_slim(python_version="3.11")
    .pip_install(
        "torch>=2.6.0",
        "transformers>=5.18.0",
        "accelerate>=1.0.0",
        "safetensors>=0.4.5",
        "huggingface_hub>=0.28.0",
        "numpy>=1.26.0",
    )
    .env(
        {
            "HF_HOME": CACHE_DIR,
            "HF_HUB_CACHE": f"{CACHE_DIR}/hub",
        }
    )
)

hf_cache = modal.Volume.from_name("cellgemma-hf-cache", create_if_missing=True)
results_vol = modal.Volume.from_name("cellgemma-study-results", create_if_missing=True)
app = modal.App(APP_NAME, image=image)


def _build_decoder_class():
    import torch
    from torch import nn

    class ExpressionDecoder(nn.Module):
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
    max_containers=10,
    volumes={CACHE_DIR: hf_cache, "/results": results_vol},
    scaledown_window=180,
)
class NerveRepairStudyWorker:
    @modal.enter()
    def load(self):
        import torch
        from huggingface_hub import hf_hub_download
        from transformers import AutoModelForCausalLM, AutoTokenizer

        t0 = time.time()
        self.tokenizer = AutoTokenizer.from_pretrained(MODEL_ID)
        self.model = AutoModelForCausalLM.from_pretrained(
            MODEL_ID,
            device_map="auto",
            dtype=torch.bfloat16,
        ).eval()

        kg_path = hf_hub_download(MODEL_ID, "kg_sentences.json")
        with open(kg_path, encoding="utf-8") as f:
            self.kg_sentences = json.load(f)

        self._decoders: dict[str, tuple[Any, list[str]]] = {}
        Path(RESULTS_VOL_DIR).mkdir(parents=True, exist_ok=True)
        print(f"Worker ready in {time.time() - t0:.1f}s")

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

        genes = [k.upper() for k in mean_deltas_raw.keys()]
        self._decoders[dataset] = (decoder, genes)
        return decoder, genes

    @staticmethod
    def _normalize_control(ncpm_map: dict[str, float], genes: list[str], target_depth: float):
        import numpy as np

        raw = np.array([float(ncpm_map.get(g, 0.0)) for g in genes], dtype=np.float64)
        total = raw.sum()
        if total <= 0:
            raise ValueError("Baseline expression vector sums to zero.")
        return np.log1p(raw / total * float(target_depth)).astype(np.float32)

    @staticmethod
    def _top_genes(vec, genes: list[str], k: int = 1000) -> str:
        import numpy as np

        order = np.argsort(vec)[::-1]
        ranked = [genes[i] for i in order if vec[i] > 0]
        return " ".join(ranked[:k])

    def _build_perturbation_text(self, cond: dict[str, Any]) -> str:
        kind = cond["perturbation_kind"]
        if kind == "activation":
            return "\n".join(f"Gene activation: {self.kg_sentences[g.upper()].strip()}" for g in cond["genes"])
        elif kind == "knockdown":
            return "\n".join(f"Gene knockdown: {self.kg_sentences[g.upper()].strip()}" for g in cond["genes"])
        elif kind == "cytokine":
            return "\n".join(self.kg_sentences[g.upper()].strip() for g in cond["genes"])
        elif kind == "drug":
            return (
                f"Drug name: {cond['drug_name']}\n"
                f"Drug SMILES: {cond['smiles']}\n"
                f"Concentration: {cond['concentration']}"
            )
        else:
            raise ValueError(f"Unknown perturbation_kind: {kind}")

    def _generate_batch(
        self,
        prompt: str,
        n_repeats: int,
        temperature: float,
        max_new_tokens: int,
        base_seed: int = 42,
    ) -> list[str]:
        import torch

        formatted = f"<bos><|turn>user\n{prompt}<turn|>\n<|turn>model\n"
        inputs = self.tokenizer(
            formatted,
            return_tensors="pt",
            add_special_tokens=False,
        ).to(self.model.device)
        prompt_len = inputs["input_ids"].shape[1]

        eot_id = self.tokenizer.convert_tokens_to_ids("<turn|>")
        eos_ids = [self.tokenizer.eos_token_id]
        if eot_id is not None and eot_id != self.tokenizer.unk_token_id:
            eos_ids.append(eot_id)

        # Try batch_size=10 first (single batched pass on 48GB L40S), fallback to 5 then 1
        for bs_try in (min(10, n_repeats), min(5, n_repeats), 1):
            try:
                texts: list[str] = []
                remaining = n_repeats
                b_idx = 0
                while remaining > 0:
                    bs = min(bs_try, remaining)
                    torch.manual_seed(base_seed + b_idx * 1009)
                    if torch.cuda.is_available():
                        torch.cuda.manual_seed_all(base_seed + b_idx * 1009)
                    with torch.no_grad():
                        outputs = self.model.generate(
                            **inputs,
                            num_return_sequences=bs,
                            max_new_tokens=max_new_tokens,
                            do_sample=True,
                            temperature=temperature,
                            pad_token_id=self.tokenizer.pad_token_id,
                            eos_token_id=eos_ids,
                        )
                    for row in range(outputs.shape[0]):
                        txt = self.tokenizer.decode(
                            outputs[row, prompt_len:], skip_special_tokens=True
                        ).strip()
                        texts.append(txt)
                    remaining -= bs
                    b_idx += 1
                return texts
            except RuntimeError as e:
                if "out of memory" in str(e).lower() and bs_try > 1:
                    torch.cuda.empty_cache()
                    print(f"OOM at batch_size={bs_try}, retrying smaller batch...")
                    continue
                raise
        raise RuntimeError("Failed to generate sequences.")

    @staticmethod
    def _reconstruct_uncond(text: str, genes: list[str], gene_to_idx: dict[str, int], ctrl_expr, decoder):
        import numpy as np
        import torch

        tokens = text.split()
        up = list(dict.fromkeys(t[1:].upper() for t in tokens if t.startswith("+") and t[1:].upper() in gene_to_idx))
        down = list(dict.fromkeys(t[1:].upper() for t in tokens if t.startswith("-") and t[1:].upper() in gene_to_idx))

        lfc_vec = np.zeros_like(ctrl_expr)
        if up or down:
            # Channel 0 = Unconditioned Control Prediction (delta_bar = 0)
            task_oh = [1.0] + [0.0] * 7
            feats, ctrl_vals, idxs = [], [], []
            for is_up, g_list in ((1.0, up), (0.0, down)):
                for rank, g in enumerate(g_list):
                    idx = gene_to_idx[g]
                    feats.append([is_up, float(rank), float(len(up)), float(len(down))] + task_oh)
                    ctrl_vals.append(float(ctrl_expr[idx]))
                    idxs.append(idx)
            with torch.no_grad():
                deltas = decoder(
                    torch.tensor(feats, dtype=torch.float32),
                    torch.tensor(ctrl_vals, dtype=torch.float32),
                )
            lfc_vec[idxs] = deltas.cpu().numpy().flatten()

        return up, down, lfc_vec

    @modal.method()
    def run_condition(self, payload: dict[str, Any]) -> dict[str, Any]:
        import numpy as np

        cond = payload["condition"]
        cond_id = cond["id"]
        force = payload.get("force", False)
        ckpt_path = Path(RESULTS_VOL_DIR) / f"{cond_id}.json"

        results_vol.reload()
        if ckpt_path.exists() and not force:
            print(f"[CACHE HIT] {cond_id}")
            return json.loads(ckpt_path.read_text(encoding="utf-8"))

        t0 = time.time()
        dataset = cond["dataset"]
        target_depth = payload["decoder_target_depths"][dataset]
        ncpm_map = payload["baselines"][cond["baseline"]]
        repeats = int(payload["repeats"])
        temperature = float(payload["temperature"])
        max_new_tokens = int(payload["max_new_tokens"])
        gene_modules = payload["gene_modules"]
        tracked_genes = payload["tracked_genes"]

        decoder, genes = self._get_decoder(dataset)
        gene_to_idx = {g: i for i, g in enumerate(genes)}
        ctrl_expr = self._normalize_control(ncpm_map, genes, target_depth)
        pert_text = self._build_perturbation_text(cond)
        prompt = (
            f"{PREAMBLE_UNCOND}\n\n{pert_text}\n\n"
            f"Source: {self._top_genes(ctrl_expr, genes)}\n"
            "Target: "
        )

        seed = (abs(hash(cond_id)) % 100000) + 2026
        texts = self._generate_batch(
            prompt=prompt,
            n_repeats=repeats,
            temperature=temperature,
            max_new_tokens=max_new_tokens,
            base_seed=seed,
        )

        lfcs = []
        up_counts: dict[str, int] = {}
        down_counts: dict[str, int] = {}
        run_meta = []
        for txt in texts:
            up, down, pred_lfc = self._reconstruct_uncond(txt, genes, gene_to_idx, ctrl_expr, decoder)
            lfcs.append(pred_lfc)
            run_meta.append({"n_up": len(up), "n_down": len(down)})
            for g in up:
                up_counts[g] = up_counts.get(g, 0) + 1
            for g in down:
                down_counts[g] = down_counts.get(g, 0) + 1

        lfc_mat = np.stack(lfcs, axis=0)  # (repeats, n_genes)
        mean_lfc = lfc_mat.mean(axis=0)
        std_lfc = lfc_mat.std(axis=0, ddof=1) if repeats > 1 else np.zeros_like(mean_lfc)
        se = np.maximum(std_lfc / np.sqrt(repeats), 1e-3)
        t_stat = mean_lfc / se

        module_scores: dict[str, Any] = {}
        for mod_key, mod_info in gene_modules.items():
            idxs = [gene_to_idx[g] for g in mod_info["genes"] if g in gene_to_idx]
            if not idxs:
                continue
            per_rep_mean = lfc_mat[:, idxs].mean(axis=1)
            per_rep_net_hits = [
                int((lfc_mat[r, idxs] > 0.01).sum() - (lfc_mat[r, idxs] < -0.01).sum())
                for r in range(repeats)
            ]
            per_rep_up_hits = [int((lfc_mat[r, idxs] > 0.01).sum()) for r in range(repeats)]
            per_rep_dn_hits = [int((lfc_mat[r, idxs] < -0.01).sum()) for r in range(repeats)]
            m_mean = float(per_rep_mean.mean())
            m_std = float(per_rep_mean.std(ddof=1)) if repeats > 1 else 0.0
            m_t = m_mean / max(m_std / np.sqrt(repeats), 1e-4)
            module_scores[mod_key] = {
                "n_genes_mapped": len(idxs),
                "mean_lfc": round(m_mean, 5),
                "std_lfc": round(m_std, 5),
                "t_stat": round(float(m_t), 3),
                "per_repeat_mean_lfc": [round(float(x), 5) for x in per_rep_mean],
                "per_repeat_net_hits": per_rep_net_hits,
                "per_repeat_up_hits": per_rep_up_hits,
                "per_repeat_dn_hits": per_rep_dn_hits,
            }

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

        top_up = [fmt_gene(int(i)) for i in np.argsort(mean_lfc)[::-1][:50] if mean_lfc[i] > 0]
        top_down = [fmt_gene(int(i)) for i in np.argsort(mean_lfc)[:50] if mean_lfc[i] < 0]

        tracked = {}
        for g in tracked_genes:
            if g in gene_to_idx:
                idx = gene_to_idx[g]
                d = fmt_gene(idx)
                d["per_repeat_lfc"] = [round(float(x), 4) for x in lfc_mat[:, idx]]
                tracked[g] = d

        # Sparse non-zero genome-wide mean_lfc for full cosine/PCA/concordance analysis
        sig_indices = np.where(np.abs(mean_lfc) >= 0.005)[0]
        genome_wide_lfc = {genes[int(i)]: round(float(mean_lfc[int(i)]), 4) for i in sig_indices}

        consistent_up = sorted(
            [(g, c, round(float(mean_lfc[gene_to_idx[g]]), 4)) for g, c in up_counts.items() if c >= 2],
            key=lambda x: (-x[1], -x[2]),
        )[:300]
        consistent_down = sorted(
            [(g, c, round(float(mean_lfc[gene_to_idx[g]]), 4)) for g, c in down_counts.items() if c >= 2],
            key=lambda x: (-x[1], x[2]),
        )[:300]

        elapsed = round(time.time() - t0, 1)
        mean_up_n = sum(m["n_up"] for m in run_meta) / len(run_meta)
        mean_dn_n = sum(m["n_down"] for m in run_meta) / len(run_meta)

        result = {
            "id": cond_id,
            "condition": cond,
            "prompt_mode": "unconditioned_delta0",
            "elapsed_sec": elapsed,
            "repeats": repeats,
            "run_meta": run_meta,
            "mean_n_up": round(mean_up_n, 1),
            "mean_n_down": round(mean_dn_n, 1),
            "module_scores": module_scores,
            "tracked_genes": tracked,
            "top_up": top_up,
            "top_down": top_down,
            "consistent_up": consistent_up,
            "consistent_down": consistent_down,
            "genome_wide_lfc": genome_wide_lfc,
        }

        ckpt_path.write_text(json.dumps(result), encoding="utf-8")
        results_vol.commit()
        print(
            f"[DONE {elapsed:5.1f}s] {cond_id:32s} | DEGs={mean_up_n:5.1f}+/{mean_dn_n:5.1f}- | "
            f"Mig1={module_scores['intrinsic_migration_cytoskeleton']['mean_lfc']:+.4f} "
            f"Mig2={module_scores['collective_migration_ecm_guidance']['mean_lfc']:+.4f} "
            f"Myel={module_scores['myelination_maturation']['mean_lfc']:+.4f}"
        )
        return result


@app.local_entrypoint()
def main(
    limit: int = 0,
    arm: str = "",
    force: bool = False,
):
    base_dir = Path(__file__).resolve().parent / "study_data"
    study = json.loads((base_dir / "study_design.json").read_text(encoding="utf-8"))
    baselines = {
        "schwann_cells": json.loads((base_dir / "baselines" / "schwann_cells_ncpm.json").read_text(encoding="utf-8")),
        "macrophages": json.loads((base_dir / "baselines" / "macrophages_ncpm.json").read_text(encoding="utf-8")),
    }

    tracked_set = set(study["thesis_qpcr_panel"])
    for mod in study["gene_modules"].values():
        tracked_set.update(mod["genes"])
    tracked_genes = sorted(tracked_set)

    conditions = study["conditions"]
    if arm:
        conditions = [c for c in conditions if c["arm"] == arm]
    if limit > 0:
        conditions = conditions[:limit]

    max_tokens = 1024  # ~500 ranked residual DEGs per cell (top 250+ / 250-), optimal signal-to-noise

    payloads = [
        {
            "condition": c,
            "baselines": baselines,
            "decoder_target_depths": study["decoder_target_depths"],
            "gene_modules": study["gene_modules"],
            "tracked_genes": tracked_genes,
            "repeats": study["repeats_per_condition"],
            "temperature": study["temperature"],
            "max_new_tokens": max_tokens,
            "force": force,
        }
        for c in conditions
    ]

    results_dir = base_dir / "results_uncond"
    results_dir.mkdir(parents=True, exist_ok=True)

    all_results = []
    pending_payloads = []
    for p in payloads:
        cid = p["condition"]["id"]
        local_file = results_dir / f"{cid}.json"
        if local_file.exists() and not force:
            cached = json.loads(local_file.read_text(encoding="utf-8"))
            all_results.append({k: v for k, v in cached.items() if k != "genome_wide_lfc"})
            print(f"  [LOCAL CACHE] {cid}")
        else:
            pending_payloads.append(p)

    if pending_payloads:
        print(
            f"Launching {len(pending_payloads)} conditions x {study['repeats_per_condition']} repeats "
            f"= {len(pending_payloads) * study['repeats_per_condition']} virtual cells "
            f"(Unconditioned delta=0 mode, up to 10 L40S GPUs)..."
        )
        t_start = time.time()
        worker = NerveRepairStudyWorker()
        for res in worker.run_condition.map(pending_payloads):
            cid = res["id"]
            (results_dir / f"{cid}.json").write_text(json.dumps(res), encoding="utf-8")
            summary_res = {k: v for k, v in res.items() if k != "genome_wide_lfc"}
            all_results.append(summary_res)
            print(f"  Saved locally: {cid} ({len(all_results)}/{len(payloads)})")
        print(f"Finished {len(pending_payloads)} remote conditions in {time.time() - t_start:.1f}s!")

    if limit == 0 and not arm:
        order = {c["id"]: i for i, c in enumerate(study["conditions"])}
        all_results.sort(key=lambda r: order.get(r["id"], 999999))
        (results_dir / "all_conditions_summary.json").write_text(
            json.dumps(all_results, indent=2), encoding="utf-8"
        )
    print(f"Total conditions saved: {len(all_results)}")
