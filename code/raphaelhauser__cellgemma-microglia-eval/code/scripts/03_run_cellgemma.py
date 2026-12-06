"""Prepare CellGemma inference tasks and run full bfloat16 inference via Hugging Face Transformers."""

from __future__ import annotations

import argparse
import json
import time
from pathlib import Path
from typing import Dict, List

import numpy as np

from cellgemma_core import (
    MODEL_ID,
    build_prompt,
    compute_mean_shift_baseline,
    parse_genes,
    wrap_gemma4_turn,
)

ROOT = Path(__file__).resolve().parent.parent
ASSETS_DIR = ROOT / "data" / "cellgemma_assets"
PROC_DIR = ROOT / "data" / "processed"
RESULTS_DIR = ROOT / "results"

AGED_STATES = ["Inflammatory_Microglia", "DAM_MHCII_Microglia", "Interferon_Microglia"]
ABLATION_DRUGS = ["Dexamethasone", "Rapamycin", "Panobinostat", "MCC950"]
ABLATION_DOSES = ["0.05 uM", "0.5 uM", "5.0 uM"]
HOMEOSTATIC_CHECK_IDS = ["IFNG", "TNF", "TGFB1", "IL10", "DMSO", "Doxorubicin"]


def prepare_tasks(output_path: Path) -> List[dict]:
    """Build exact CellGemma prompts for smoke tests, main screen, and 3 ablations."""
    with open(PROC_DIR / "perturbations.json", encoding="utf-8") as f:
        perturbations = json.load(f)
    with open(ASSETS_DIR / "controls_sample.json", encoding="utf-8") as f:
        controls_all = json.load(f)
    with open(ASSETS_DIR / "kg_sentences.json", encoding="utf-8") as f:
        kg_sentences = json.load(f)

    pb_npz = np.load(PROC_DIR / "microglia_pseudobulks.npz")

    # Load gene lists & mean_delta_global per decoder
    dec_genes: Dict[str, List[str]] = {}
    dec_mean_deltas: Dict[str, Dict[str, float]] = {}
    for dec in ["tahoe", "parse", "k562"]:
        with open(ASSETS_DIR / "decoders" / dec / "mean_delta_global.json", encoding="utf-8") as f:
            md = {k.upper(): float(v) for k, v in json.load(f).items()}
        dec_mean_deltas[dec] = md
        if dec in controls_all:
            dec_genes[dec] = [g.upper() for g in controls_all[dec]["genes"]]
        else:
            dec_genes[dec] = list(md.keys())

    # Precompute baselines for each (cell_state, decoder)
    baselines: Dict[tuple, tuple] = {}
    for state in AGED_STATES + ["Homeostatic_Microglia"]:
        for dec in ["tahoe", "parse", "k562"]:
            genes = dec_genes[dec]
            ctrl_expr = pb_npz[f"{state}__{dec}"].astype(np.float32)
            base = compute_mean_shift_baseline(genes, ctrl_expr, dec_mean_deltas[dec])
            baselines[(state, dec)] = (genes, ctrl_expr, base)

    tasks: List[dict] = []

    def add_task(
        run_id: str,
        experiment: str,
        pert_id: str,
        modality: str,
        decoder: str,
        cell_state: str,
        pert_text: str,
        genes: List[str],
        ctrl_expr: np.ndarray,
        base: np.ndarray,
        concentration: str,
        masked_name: bool,
        seed: int,
    ) -> None:
        prompt = build_prompt(pert_text, genes, ctrl_expr, base)
        tasks.append(
            {
                "run_id": run_id,
                "experiment": experiment,
                "perturbation_id": pert_id,
                "modality": modality,
                "decoder": decoder,
                "cell_state": cell_state,
                "concentration": concentration,
                "masked_name": masked_name,
                "seed": seed,
                "prompt": prompt,
                "wrapped_prompt": wrap_gemma4_turn(prompt),
            }
        )

    # 1. Official Smoke Tests (2 tasks)
    t_genes = dec_genes["tahoe"]
    t_ctrl = np.array(controls_all["tahoe"]["cells"][0]["expression"], dtype=np.float32)
    t_base = compute_mean_shift_baseline(t_genes, t_ctrl, dec_mean_deltas["tahoe"])
    add_task(
        run_id="smoke__tahoe_Panobinostat_0.5uM",
        experiment="smoke_test",
        pert_id="Panobinostat",
        modality="small_molecule",
        decoder="tahoe",
        cell_state="tahoe_ctrl_0",
        pert_text=(
            "Drug name: Panobinostat\n"
            "Drug SMILES: Cc1[nH]c2ccccc2c1CCNCc1ccc(/C=C/C(=O)NO)cc1\n"
            "Concentration: 0.5 uM"
        ),
        genes=t_genes,
        ctrl_expr=t_ctrl,
        base=t_base,
        concentration="0.5 uM",
        masked_name=False,
        seed=42,
    )

    k_genes = dec_genes["k562"]
    k_ctrl = np.array(controls_all["k562"]["cells"][0]["expression"], dtype=np.float32)
    k_base = compute_mean_shift_baseline(k_genes, k_ctrl, dec_mean_deltas["k562"])
    add_task(
        run_id="smoke__k562_MYC_KD",
        experiment="smoke_test",
        pert_id="MYC_KD",
        modality="crispri",
        decoder="k562",
        cell_state="k562_ctrl_0",
        pert_text=f"Gene knockdown: {kg_sentences['MYC'].strip()}",
        genes=k_genes,
        ctrl_expr=k_ctrl,
        base=k_base,
        concentration="NA",
        masked_name=False,
        seed=42,
    )

    # 2. Main Screen: 43 perturbations x 3 aged/activated microglia states x 2 replicates (258 tasks)
    pert_by_id = {p["id"]: p for p in perturbations}
    for state in AGED_STATES:
        for p in perturbations:
            genes, ctrl_expr, base = baselines[(state, p["decoder"])]
            conc = "1.0 uM" if p["modality"] == "small_molecule" else "NA"
            for rep in range(2):
                seed = 100 + rep
                add_task(
                    run_id=f"main__{state}__{p['id']}__rep{rep}",
                    experiment="main_screen",
                    pert_id=p["id"],
                    modality=p["modality"],
                    decoder=p["decoder"],
                    cell_state=state,
                    pert_text=p["perturbation_text"],
                    genes=genes,
                    ctrl_expr=ctrl_expr,
                    base=base,
                    concentration=conc,
                    masked_name=False,
                    seed=seed,
                )

    # 3. Ablation 1: Dose Sensitivity on Inflammatory_Microglia (4 drugs x 3 doses x 2 reps = 24 tasks)
    inf_genes, inf_ctrl, inf_base = baselines[("Inflammatory_Microglia", "tahoe")]
    for drug_id in ABLATION_DRUGS:
        p = pert_by_id[drug_id]
        for dose in ABLATION_DOSES:
            pert_text = (
                f"Drug name: {p['id']}\n"
                f"Drug SMILES: {p['canonical_smiles']}\n"
                f"Concentration: {dose}"
            )
            dose_tag = dose.replace(" ", "")
            for rep in range(2):
                add_task(
                    run_id=f"dose__Inflammatory_Microglia__{drug_id}__{dose_tag}__rep{rep}",
                    experiment="ablation_dose",
                    pert_id=drug_id,
                    modality="small_molecule",
                    decoder="tahoe",
                    cell_state="Inflammatory_Microglia",
                    pert_text=pert_text,
                    genes=inf_genes,
                    ctrl_expr=inf_ctrl,
                    base=inf_base,
                    concentration=dose,
                    masked_name=False,
                    seed=200 + rep,
                )

    # 4. Ablation 2: Drug-Name Shortcut vs SMILES on Inflammatory_Microglia (4 drugs x 2 reps = 8 tasks)
    for drug_id in ABLATION_DRUGS:
        p = pert_by_id[drug_id]
        pert_text = (
            "Drug name: Unknown_Compound\n"
            f"Drug SMILES: {p['canonical_smiles']}\n"
            "Concentration: 1.0 uM"
        )
        for rep in range(2):
            add_task(
                run_id=f"mask__Inflammatory_Microglia__{drug_id}__Unknown_Compound__rep{rep}",
                experiment="ablation_name_mask",
                pert_id=drug_id,
                modality="small_molecule",
                decoder="tahoe",
                cell_state="Inflammatory_Microglia",
                pert_text=pert_text,
                genes=inf_genes,
                ctrl_expr=inf_ctrl,
                base=inf_base,
                concentration="1.0 uM",
                masked_name=True,
                seed=300 + rep,
            )

    # 5. Ablation 3: Homeostatic Baseline Check (6 perturbations x 1 rep = 6 tasks)
    for pid in HOMEOSTATIC_CHECK_IDS:
        p = pert_by_id[pid]
        genes, ctrl_expr, base = baselines[("Homeostatic_Microglia", p["decoder"])]
        conc = "1.0 uM" if p["modality"] == "small_molecule" else "NA"
        add_task(
            run_id=f"homeo__Homeostatic_Microglia__{pid}__rep0",
            experiment="ablation_homeostatic",
            pert_id=pid,
            modality=p["modality"],
            decoder=p["decoder"],
            cell_state="Homeostatic_Microglia",
            pert_text=p["perturbation_text"],
            genes=genes,
            ctrl_expr=ctrl_expr,
            base=base,
            concentration=conc,
            masked_name=False,
            seed=400,
        )

    output_path.parent.mkdir(parents=True, exist_ok=True)
    with open(output_path, "w", encoding="utf-8") as f:
        for t in tasks:
            f.write(json.dumps(t) + "\n")
    print(f"[prepare] Wrote {len(tasks)} tasks -> {output_path} ({output_path.stat().st_size / 1e6:.2f} MB)")
    return tasks


def run_transformers_backend(tasks_path: Path, output_path: Path, max_new_tokens: int = 4096) -> None:
    """Run CellGemma inference in full native torch.bfloat16 using Transformers."""
    import torch
    from transformers import AutoModelForCausalLM, AutoTokenizer

    with open(tasks_path, encoding="utf-8") as f:
        tasks = [json.loads(line) for line in f if line.strip()]

    done_ids = set()
    if output_path.exists():
        with open(output_path, encoding="utf-8") as f:
            for line in f:
                if line.strip():
                    done_ids.add(json.loads(line)["run_id"])
    remaining = [t for t in tasks if t["run_id"] not in done_ids]
    print(f"[run] Total tasks={len(tasks)}, already done={len(done_ids)}, remaining={len(remaining)}")
    if not remaining:
        return

    with open(ASSETS_DIR / "controls_sample.json", encoding="utf-8") as f:
        controls_all = json.load(f)
    dec_gene_idx: Dict[str, Dict[str, int]] = {}
    for dec in ["tahoe", "parse", "k562"]:
        if dec in controls_all:
            glist = [g.upper() for g in controls_all[dec]["genes"]]
        else:
            with open(ASSETS_DIR / "decoders" / dec / "mean_delta_global.json", encoding="utf-8") as f:
                glist = [k.upper() for k in json.load(f).keys()]
        dec_gene_idx[dec] = {g: i for i, g in enumerate(glist)}

    tokenizer = AutoTokenizer.from_pretrained(MODEL_ID)
    if tokenizer.pad_token_id is None:
        tokenizer.pad_token_id = 0
    tokenizer.padding_side = "left"

    model = AutoModelForCausalLM.from_pretrained(
        MODEL_ID,
        device_map="auto",
        dtype=torch.bfloat16,
    ).eval()
    eot_id = tokenizer.convert_tokens_to_ids("<turn|>")
    eos_ids = [i for i in [tokenizer.eos_token_id, eot_id] if i is not None and i >= 0]

    batch_size = 1
    if torch.cuda.is_available():
        vram_gb = torch.cuda.get_device_properties(0).total_memory / 1e9
        print(f"[gpu] {torch.cuda.get_device_name(0)} ({vram_gb:.1f} GB VRAM)")
        if vram_gb >= 38.0:
            batch_size = 4
    print(f"[run] Using batch_size={batch_size}, dtype=bfloat16, temperature=0.7")

    output_path.parent.mkdir(parents=True, exist_ok=True)
    with open(output_path, "a", encoding="utf-8") as out_f:
        for i in range(0, len(remaining), batch_size):
            batch = remaining[i : i + batch_size]
            torch.manual_seed(batch[0]["seed"])
            if torch.cuda.is_available():
                torch.cuda.manual_seed_all(batch[0]["seed"])
            enc = tokenizer(
                [b["wrapped_prompt"] for b in batch],
                return_tensors="pt",
                padding=True,
                add_special_tokens=False,
            ).to(model.device)
            prompt_len = enc["input_ids"].shape[1]
            t0 = time.perf_counter()
            with torch.no_grad():
                outputs = model.generate(
                    **enc,
                    max_new_tokens=max_new_tokens,
                    do_sample=True,
                    temperature=0.7,
                    pad_token_id=tokenizer.pad_token_id,
                    eos_token_id=eos_ids,
                )
            elapsed = time.perf_counter() - t0
            per_item_sec = elapsed / len(batch)

            for j, task in enumerate(batch):
                gen_ids = outputs[j, prompt_len:].tolist()
                cut = len(gen_ids)
                stop_set = set(eos_ids) | {tokenizer.pad_token_id}
                for pos, tid in enumerate(gen_ids):
                    if tid in stop_set:
                        cut = pos
                        break
                gen_ids = gen_ids[:cut]
                text = tokenizer.decode(gen_ids, skip_special_tokens=True).strip()
                up, down, n_inv = parse_genes(text, dec_gene_idx[task["decoder"]])
                p_tok = int(enc["attention_mask"][j].sum().item())
                g_tok = len(gen_ids)
                rec = {
                    "run_id": task["run_id"],
                    "experiment": task["experiment"],
                    "perturbation_id": task["perturbation_id"],
                    "modality": task["modality"],
                    "decoder": task["decoder"],
                    "cell_state": task["cell_state"],
                    "concentration": task["concentration"],
                    "masked_name": task["masked_name"],
                    "seed": task["seed"],
                    "prompt_tokens": p_tok,
                    "gen_tokens": g_tok,
                    "elapsed_sec": round(per_item_sec, 3),
                    "raw_text": text,
                    "up_genes": up,
                    "down_genes": down,
                    "n_valid_up": len(up),
                    "n_valid_down": len(down),
                    "n_invalid_tokens": n_inv,
                }
                out_f.write(json.dumps(rec) + "\n")
            out_f.flush()
            print(f"[progress] {min(i + batch_size, len(remaining))}/{len(remaining)} ({per_item_sec:.2f}s/item)")


def main() -> None:
    parser = argparse.ArgumentParser(description="Prepare and run CellGemma microglia screen.")
    parser.add_argument("--prepare-only", action="store_true", help="Only generate inference_tasks.jsonl")
    parser.add_argument("--backend", choices=["transformers"], default="transformers")
    parser.add_argument("--tasks", type=Path, default=PROC_DIR / "inference_tasks.jsonl")
    parser.add_argument("--output", type=Path, default=RESULTS_DIR / "raw_predictions.jsonl")
    parser.add_argument("--max-new-tokens", type=int, default=4096)
    args = parser.parse_args()

    if args.prepare_only or not args.tasks.exists():
        prepare_tasks(args.tasks)
    if not args.prepare_only:
        run_transformers_backend(args.tasks, args.output, max_new_tokens=args.max_new_tokens)


if __name__ == "__main__":
    main()
