# === CELL 1: SINGLE CONTROL PANEL (CONFIG) ===
CONFIG = {
    "MODE": "STAGE1",          # Options: "CALIBRATE", "CALIBRATE_V2", "STAGE1", "STAGE2"
    "BATCH_SIZE": 4,           # Auto-halves to 2 then 1 if CUDA OOM occurs
    "MAX_NEW_TOKENS": 2048,    # Must stay IDENTICAL within a stage (2048 for STAGE1 on L4; 4096 for STAGE2)
    "TEMPERATURE": 0.7,        # Never set do_sample=False (greedy causes +-only collapse)
    "STAGE1_CELLS": [0, 1],
    "STAGE1_SEEDS": [42],
    "STAGE2_CELLS": [0, 1, 2],
    "STAGE2_SEEDS": [42, 137, 2026],
    "STAGE2_COMPOUNDS": [],    # Populated after PM audits STAGE1 REPORT.md
    "OUT_DIR": "/content/dtp_experiment",
    "MOUNT_DRIVE": False,      # Set True if we want persistent Google Drive backups
}

# Exact 20-compound panel: (Compound, Arm, PubChem CID, Doses in uM)
COMPOUND_PANEL = [
    # Cross-Field (12, all 5.0 uM; Niclosamide also 0.5 uM)
    ("Atovaquone", "Cross-Field", 74989, [5.0]),
    ("Tafenoquine", "Cross-Field", 115358, [5.0]),
    ("Niclosamide", "Cross-Field", 4477, [5.0, 0.5]),
    ("Pyrimethamine", "Cross-Field", 4993, [5.0]),
    ("Doxycycline", "Cross-Field", 54671203, [5.0]),
    ("Linezolid", "Cross-Field", 441401, [5.0]),
    ("Ciclopirox", "Cross-Field", 2749, [5.0]),
    ("Disulfiram", "Cross-Field", 3117, [5.0]),
    ("Trazodone", "Cross-Field", 5533, [5.0]),
    ("Trimetazidine", "Cross-Field", 21109, [5.0]),
    ("Fluvastatin", "Cross-Field", 446155, [5.0]),
    ("Sertraline", "Cross-Field", 68617, [5.0]),
    # Positive Controls (4, both 5.0 uM and 0.5 uM except Etomoxir 5.0 uM only)
    ("RSL3", "Positive Control", 1750826, [5.0, 0.5]),
    ("Vorinostat", "Positive Control", 5311, [5.0, 0.5]),
    ("(+)-JQ1", "Positive Control", 46907787, [5.0, 0.5]),
    ("Etomoxir", "Positive Control", 9840324, [5.0]),
    ("Belinostat", "Positive Control", 6918638, [5.0, 0.5]),
    # Negative Controls (2, 5.0 uM)
    ("Acetaminophen", "Negative Control", 1983, [5.0]),
    ("Aspirin", "Negative Control", 2244, [5.0]),
    # Directional Controls (2, both 5.0 uM and 0.5 uM)
    ("Osimertinib", "Directional Control", 71496458, [5.0, 0.5]),
    ("Trametinib", "Directional Control", 11707110, [5.0, 0.5]),
]

# 22-gene HGNC scorecard
MOD_A = ["GPX4", "SLC7A11", "AIFM2", "KDM5B", "AXL", "YAP1", "CPT1A", "NFE2L2"]
MOD_B = ["ACSL4", "LPCAT3", "TFRC", "PTGS2", "TXNIP", "MYC"]
MOD_B_NO_MYC = ["ACSL4", "LPCAT3", "TFRC", "PTGS2", "TXNIP"]
MOD_C_STRESS = ["DDIT3", "HSPA5", "ATF3", "GDF15", "HSP90AA1"]
MOD_C_RIBO = ["RPLP0", "RPS6"]
SCORECARD_GENES = MOD_A + MOD_B + MOD_C_STRESS + MOD_C_RIBO
# === CELL 2: SELF-HEALING ENGINE + AUTO-REPORTER (STAGE1 READY) ===
import os
import sys
import json
import time
import math
import shutil
import subprocess
import importlib
from pathlib import Path

# 0. Silent package installation without restarting runtime
_REQUIRED_PKGS = {
    "rdkit": "rdkit",
    "datasets": "datasets",
    "requests": "requests",
    "scipy": "scipy",
    "tabulate": "tabulate",
    "pandas": "pandas",
    "gseapy": "gseapy",
}
for _mod, _pip_name in _REQUIRED_PKGS.items():
    try:
        importlib.import_module(_mod)
    except ImportError:
        subprocess.check_call(
            [sys.executable, "-m", "pip", "install", "-q", _pip_name],
            stdout=subprocess.DEVNULL,
            stderr=subprocess.DEVNULL,
        )

if shutil.which("rclone") is None:
    subprocess.run(["bash", "-c", "apt-get update -qq && apt-get install -qq -y rclone"], check=True)

import numpy as np
import pandas as pd
import requests
import torch
import gseapy as gp
from scipy.stats import fisher_exact
from rdkit import Chem, DataStructs
from rdkit.Chem import AllChem
from rdkit.Chem.MolStandardize import rdMolStandardize
from datasets import load_dataset
from tabulate import tabulate

# 1. Setup output directory & rclone config
OUT_DIR = Path(CONFIG["OUT_DIR"])
OUT_DIR.mkdir(parents=True, exist_ok=True)

HAS_RCLONE = False
if os.path.exists("/content/rclone.conf"):
    os.makedirs("/root/.config/rclone", exist_ok=True)
    shutil.move("/content/rclone.conf", "/root/.config/rclone/rclone.conf")
    os.chmod("/root/.config/rclone/rclone.conf", 0o600)
if os.path.exists("/root/.config/rclone/rclone.conf"):
    HAS_RCLONE = True
    # Pull existing Drive checkpoints/caches (e.g. CALIBRATE_V2_checkpoint.jsonl)
    subprocess.run(
        ["rclone", "copy", "gdrive:dtp_experiment", str(OUT_DIR), "--retries", "5", "--low-level-retries", "10", "--timeout", "60s", "--contimeout", "30s"],
        check=False,
    )

def sync_to_drive(wipe_conf: bool = False):
    if HAS_RCLONE and os.path.exists("/root/.config/rclone/rclone.conf"):
        subprocess.run(
            ["rclone", "copy", str(OUT_DIR), "gdrive:dtp_experiment", "--retries", "5", "--low-level-retries", "10", "--timeout", "60s", "--contimeout", "30s"],
            check=True,
        )
        if wipe_conf:
            os.remove("/root/.config/rclone/rclone.conf")
            return "Synced to gdrive:dtp_experiment (rclone.conf wiped)"
        return "Synced to gdrive:dtp_experiment"
    return "Skipped (no rclone.conf)"

# 2. Ensure official CellGemma objects exist in namespace
if "model" not in globals() or "tokenizer" not in globals():
    from huggingface_hub import hf_hub_download
    import safetensors.torch
    from torch import nn
    from transformers import AutoModelForCausalLM, AutoTokenizer

    MODEL_ID = "google/cellgemma-e4b"
    vram_gb = (
        torch.cuda.get_device_properties(0).total_memory / (1024 ** 3)
        if torch.cuda.is_available()
        else 0.0
    )
    tokenizer = AutoTokenizer.from_pretrained(MODEL_ID)
    if vram_gb > 0 and vram_gb < 20.0:
        from transformers import BitsAndBytesConfig
        bnb_cfg = BitsAndBytesConfig(load_in_4bit=True, bnb_4bit_quant_type="nf4", bnb_4bit_compute_dtype=torch.bfloat16)
        model = AutoModelForCausalLM.from_pretrained(
            MODEL_ID, device_map="auto", quantization_config=bnb_cfg, attn_implementation="sdpa"
        ).eval()
    else:
        model = AutoModelForCausalLM.from_pretrained(
            MODEL_ID, device_map="auto", torch_dtype=torch.bfloat16, attn_implementation="sdpa"
        ).eval()

    def load_hf_json(filename: str, repo_id: str = MODEL_ID):
        with open(hf_hub_download(repo_id, filename), encoding="utf-8") as f:
            return json.load(f)

    controls_data = load_hf_json("controls_sample.json")

    class ExpressionDecoder(nn.Module):
        def __init__(self, input_dim: int, hidden_dims: list[int], max_exp_arg: float = 88.0):
            super().__init__()
            self.input_dim = input_dim
            self.max_exp_arg = max_exp_arg
            self.bn0 = nn.BatchNorm1d(input_dim + 1)
            layers, d = [self.bn0], input_dim + 1
            for h in hidden_dims:
                layers += [nn.Linear(d, h), nn.ReLU()]
                d = h
            self.mlp = nn.Sequential(*layers, nn.Linear(d, 1))

        def forward(self, features: torch.Tensor, control_expression: torch.Tensor) -> torch.Tensor:
            eps, ctrl = 1e-6, control_expression.view(-1, 1)
            x = self.mlp(torch.cat([features, ctrl], dim=1))
            ctrl_safe = ctrl - torch.where(x >= 0, eps, -eps)
            exp_term = (x / ctrl_safe).clamp(max=self.max_exp_arg)
            neg_delta = ctrl_safe * (torch.exp(exp_term) - 1.0)
            return torch.where(x > 0, x, neg_delta) + eps

    def load_decoder(name: str):
        cfg = load_hf_json(f"decoders/{name}/config.json")
        decoder = ExpressionDecoder(cfg["input_dim"], cfg["hidden_dims"])
        weights = hf_hub_download(MODEL_ID, f"decoders/{name}/model.safetensors")
        decoder.load_state_dict(safetensors.torch.load_file(weights))
        mean_deltas = load_hf_json(f"decoders/{name}/mean_delta_global.json")
        return decoder.eval(), mean_deltas

    tahoe_decoder, tahoe_mean_deltas = load_decoder("tahoe")

    PROMPT_INSTRUCTION = (
        "Examine how the single-cell sample, captured in 'Source:', responds"
        " transcriptionally to the perturbation under the stated experimental"
        " conditions. You are given the dataset-wide average prediction in 'Mean"
        " Global prediction:' and you need to predict the residual from that mean"
        " to the true final expression."
    )

    def load_control_cell(dataset: str, cell_idx: int, mean_deltas: dict[str, float]):
        controls = controls_data[dataset]
        genes = [g.upper() for g in controls["genes"]]
        ctrl_expr = np.array(controls["cells"][cell_idx]["expression"], dtype=np.float32)
        mean_deltas = {k.upper(): float(v) for k, v in mean_deltas.items()}
        mean_vec = np.array([mean_deltas[g] for g in genes], dtype=np.float32)
        baseline = np.maximum(0.0, ctrl_expr + mean_vec)
        return genes, ctrl_expr, baseline

    def build_source_sentence(expr: np.ndarray, gene_names: list[str], top_k: int = 1000) -> str:
        ranked = [gene_names[i] for i in np.argsort(expr)[::-1] if expr[i] > 0]
        return " ".join(ranked[:top_k])

    def build_prompt(perturbation_text: str, gene_names: list[str], ctrl_expr: np.ndarray, baseline: np.ndarray) -> str:
        source_sentence = build_source_sentence(ctrl_expr, gene_names)
        mean_sentence = build_source_sentence(baseline, gene_names)
        return (
            f"{PROMPT_INSTRUCTION}\n\n"
            f"Perturbation:\n{perturbation_text}\n\n"
            f"Source: {source_sentence}\n\n"
            f"Mean Global prediction: {mean_sentence}"
        )

    def drug_perturbation_text(drug_name: str, smiles: str, concentration_um: float) -> str:
        return (
            f"Drug name: {drug_name}\n"
            f"Drug SMILES: {smiles}\n"
            f"Concentration: {concentration_um} uM"
        )

    _MEAN_GLOBAL_TASK_ONE_HOT = [0.0] * 7 + [1.0]

    def parse_output_sentence(sentence: str, gene_to_idx: dict[str, int]):
        tokens = sentence.split()
        up = [t[1:].upper() for t in tokens if t.startswith("+")]
        down = [t[1:].upper() for t in tokens if t.startswith("-")]
        up = [g for g in up if g in gene_to_idx]
        down = [g for g in down if g in gene_to_idx]
        return up, down

    def reconstruct_expression(response_text: str, gene_names: list[str], ctrl_expr: np.ndarray, baseline: np.ndarray, decoder: ExpressionDecoder):
        gene_to_idx = {g: i for i, g in enumerate(gene_names)}
        up, down = parse_output_sentence(response_text, gene_to_idx)
        residual_vec = np.zeros_like(baseline)
        if up or down:
            features, ctrl_vals, indices = [], [], []
            for is_up, genes in ((1.0, up), (0.0, down)):
                for rank, gene in enumerate(genes):
                    idx = gene_to_idx[gene]
                    features.append([is_up, float(rank), float(len(up)), float(len(down))] + _MEAN_GLOBAL_TASK_ONE_HOT)
                    ctrl_vals.append(baseline[idx])
                    indices.append(idx)
            with torch.no_grad():
                deltas = decoder(torch.tensor(features, dtype=torch.float32), torch.tensor(ctrl_vals, dtype=torch.float32))
            residual_vec[indices] = deltas.cpu().numpy().flatten()
        predicted_expr = baseline + residual_vec
        return predicted_expr, predicted_expr - ctrl_expr

# 3. PubChem + RDKit Desalted & InChIKey-14 OOD Metadata
OOD_CSV = OUT_DIR / "panel_ood_metadata.csv"
_LFC = rdMolStandardize.LargestFragmentChooser()

def fetch_pubchem_smiles(cid: int, max_retries: int = 4) -> str:
    url = f"https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/cid/{cid}/property/IsomericSMILES,CanonicalSMILES/JSON"
    for attempt in range(max_retries):
        try:
            r = requests.get(url, timeout=15)
            if r.status_code == 200:
                props = r.json()["PropertyTable"]["Properties"][0]
                smi = props.get("IsomericSMILES") or props.get("CanonicalSMILES") or props.get("SMILES")
                if smi:
                    return smi
        except Exception:
            pass
        time.sleep(1.5 * (2 ** attempt))
    raise RuntimeError(f"Failed to fetch SMILES from PubChem for CID {cid}")

def desalt_mol_info(smi: str):
    mol = Chem.MolFromSmiles(smi)
    assert mol is not None, f"Invalid SMILES: {smi}"
    desalted = _LFC.choose(mol)
    csmi = Chem.MolToSmiles(desalted, canonical=True)
    ik14 = Chem.MolToInchiKey(desalted)[:14]
    fp = AllChem.GetMorganFingerprintAsBitVect(desalted, radius=2, nBits=2048)
    return csmi, ik14, fp

refresh_ood = True
if OOD_CSV.exists():
    ood_df = pd.read_csv(OOD_CSV)
    if len(ood_df) == len(COMPOUND_PANEL) and "inchikey14" in ood_df.columns:
        refresh_ood = False
        print(f"[OOD] Loaded cached InChIKey-14 {OOD_CSV} ({len(ood_df)} compounds)")

if refresh_ood:
    print("[OOD] Fetching PubChem SMILES & Tahoe-100M drug_metadata (InChIKey-14 + salt-stripped)...")
    tahoe_meta = load_dataset("tahoebio/Tahoe-100M", "drug_metadata", split="train")
    tahoe_drugs = []
    tahoe_ik14_set = set()
    tahoe_base_names = set()
    for row in tahoe_meta:
        smi = row.get("canonical_smiles") or row.get("smiles") or ""
        name = str(row.get("drug") or row.get("drug_name") or row.get("pubchem_cid", ""))
        tahoe_base_names.add(name.split("(")[0].strip().lower())
        if not smi:
            continue
        try:
            csmi, ik14, fp = desalt_mol_info(smi)
            tahoe_drugs.append((name, csmi, ik14, fp))
            tahoe_ik14_set.add(ik14)
        except Exception:
            continue

    tahoe_fps = [fp for _, _, _, fp in tahoe_drugs]
    tahoe_names = [name for name, _, _, _ in tahoe_drugs]

    rows = []
    for comp, arm, cid, doses in COMPOUND_PANEL:
        raw_smi = fetch_pubchem_smiles(cid)
        csmi, ik14, fp = desalt_mol_info(raw_smi)
        sims = DataStructs.BulkTanimotoSimilarity(fp, tahoe_fps)
        best_idx = int(np.argmax(sims)) if sims else 0
        max_sim = float(sims[best_idx]) if sims else 0.0
        nearest = tahoe_names[best_idx] if sims else "N/A"
        base_comp = comp.split("(")[0].strip().lower()
        is_in_tahoe = (ik14 in tahoe_ik14_set) or (max_sim >= 0.95) or (base_comp in tahoe_base_names)
        rows.append({
            "compound": comp,
            "arm": arm,
            "cid": cid,
            "doses": json.dumps(doses),
            "desalted_smiles": csmi,
            "inchikey14": ik14,
            "in_tahoe_exact": "IN_TAHOE" if is_in_tahoe else "TRUE_UNSEEN",
            "max_tanimoto_tahoe": round(max_sim, 4),
            "nearest_tahoe_drug": nearest,
        })
    ood_df = pd.DataFrame(rows)
    ood_df.to_csv(OOD_CSV, index=False)
    print(f"[OOD] Saved {OOD_CSV} ({len(ood_df)} compounds)")

ood_map = {r["compound"]: r for _, r in ood_df.iterrows()}

# 4. MSigDB Hallmark 2020 Gene Sets (De-Confounded)
HALLMARKS_JSON = OUT_DIR / "hallmarks_2020.json"
if HALLMARKS_JSON.exists():
    with open(HALLMARKS_JSON, "r", encoding="utf-8") as f:
        hallmarks_all = json.load(f)
else:
    print("[PATHWAY] Fetching MSigDB_Hallmark_2020 via gseapy...")
    hallmarks_all = gp.get_library(name="MSigDB_Hallmark_2020", organism="Human")
    with open(HALLMARKS_JSON, "w", encoding="utf-8") as f:
        json.dump(hallmarks_all, f)

_RIBO_PREFIXES = ("RPL", "RPS", "MRPL", "MRPS", "EEF", "EIF")
PATHWAY_SETS = {
    "OXPHOS": set(g.upper() for g in hallmarks_all["Oxidative Phosphorylation"]),
    "FAO": set(g.upper() for g in hallmarks_all["Fatty Acid Metabolism"]),
    "ROS": set(g.upper() for g in hallmarks_all["Reactive Oxygen Species Pathway"]),
    "Hypoxia": set(g.upper() for g in hallmarks_all["Hypoxia"]),
    "EMT": set(g.upper() for g in hallmarks_all["Epithelial Mesenchymal Transition"]),
    "E2F": set(g.upper() for g in hallmarks_all["E2F Targets"]),
    "MYC_noRibo": set(
        g.upper() for g in hallmarks_all["Myc Targets V1"]
        if not g.upper().startswith(_RIBO_PREFIXES)
    ),
    "UPR": set(g.upper() for g in hallmarks_all["Unfolded Protein Response"]),
}

tahoe_genes_0, _, _ = load_control_cell("tahoe", cell_idx=0, mean_deltas=tahoe_mean_deltas)
tahoe_gene_set = set(tahoe_genes_0)
N_BG = len(tahoe_gene_set)
tahoe_mdg_upper = {k.upper(): float(v) for k, v in tahoe_mean_deltas.items()}

def score_pathways_v2(raw_up: list[str], raw_down: list[str]) -> dict:
    up_set = set(raw_up)
    down_set = set(raw_down)
    n_u = len(up_set)
    n_d = len(down_set)
    out = {}
    for short, pset in PATHWAY_SETS.items():
        p_in_bg = pset & tahoe_gene_set
        n_p = len(p_in_bg)
        h_u = len(up_set & p_in_bg)
        h_d = len(down_set & p_in_bg)
        _, p_up = fisher_exact([[h_u, max(0, n_u - h_u)], [max(0, n_p - h_u), max(0, N_BG - n_u - n_p + h_u)]], alternative="greater")
        _, p_dn = fisher_exact([[h_d, max(0, n_d - h_d)], [max(0, n_p - h_d), max(0, N_BG - n_d - n_p + h_d)]], alternative="greater")
        p_up = max(p_up, 1e-300)
        p_dn = max(p_dn, 1e-300)
        signed_log10p = (-math.log10(p_up)) if h_u >= h_d else (math.log10(p_dn))
        out[f"{short}_slog10p"] = round(signed_log10p, 3)

    ribo_cnt = sum(1 for g in (raw_up + raw_down) if g.startswith("RPL") or g.startswith("RPS"))
    out["Ribo_Frac"] = round(ribo_cnt / max(1, len(raw_up) + len(raw_down)), 4)
    out["Metab_Hypox_Supp"] = round(
        -(out["OXPHOS_slog10p"] + out["FAO_slog10p"] + out["ROS_slog10p"] + out["Hypoxia_slog10p"]) / 4.0, 3
    )
    out["Prolif_Clean"] = round((out["E2F_slog10p"] + out["MYC_noRibo_slog10p"]) / 2.0, 3)
    out["Raw_Composite"] = round(
        out["Metab_Hypox_Supp"] + 0.35 * out["Prolif_Clean"] - 0.15 * max(0.0, out["UPR_slog10p"]), 3
    )
    return out

# 5. Deduplication & Batched Inference Wrapper
def deduplicate_response(raw_text: str) -> str:
    seen = set()
    kept = []
    for tok in raw_text.split():
        if tok.startswith("+") or tok.startswith("-"):
            sym = tok[1:].upper()
            if sym and sym not in seen:
                seen.add(sym)
                kept.append(tok[0] + sym)
    return " ".join(kept)

tokenizer.padding_side = "left"
if tokenizer.pad_token_id is None:
    tokenizer.pad_token_id = tokenizer.eos_token_id

eot_id = tokenizer.convert_tokens_to_ids("<turn|>")
eos_ids = [i for i in [tokenizer.eos_token_id, eot_id] if i is not None]

def run_batched_generation(prompts: list[str], seeds: list[int], max_new_tokens: int, temperature: float, batch_size: int):
    results = []
    idx = 0
    cur_bs = batch_size
    while idx < len(prompts):
        chunk_prompts = prompts[idx : idx + cur_bs]
        chunk_seeds = seeds[idx : idx + cur_bs]
        formatted = [f"<bos><|turn>user\n{p}<turn|>\n<|turn>model\n" for p in chunk_prompts]
        try:
            inputs = tokenizer(formatted, return_tensors="pt", padding=True, add_special_tokens=False).to(model.device)
            torch.manual_seed(chunk_seeds[0])
            if torch.cuda.is_available():
                torch.cuda.manual_seed_all(chunk_seeds[0])
            with torch.no_grad():
                outputs = model.generate(
                    **inputs,
                    max_new_tokens=max_new_tokens,
                    do_sample=True,
                    temperature=temperature,
                    pad_token_id=tokenizer.pad_token_id,
                    eos_token_id=eos_ids,
                )
            in_len = inputs["input_ids"].shape[1]
            for b in range(len(chunk_prompts)):
                gen_tokens = outputs[b, in_len:]
                results.append(tokenizer.decode(gen_tokens, skip_special_tokens=True).strip())
            del inputs, outputs
            if torch.cuda.is_available():
                torch.cuda.empty_cache()
            idx += len(chunk_prompts)
        except torch.cuda.OutOfMemoryError:
            if torch.cuda.is_available():
                torch.cuda.empty_cache()
            if cur_bs > 1:
                cur_bs = max(1, cur_bs // 2)
                print(f"[OOM] Halving batch_size to {cur_bs} and retrying...")
            else:
                raise
    return results, cur_bs

# 6. Build Job Queue for MODE
MODE = CONFIG["MODE"]
MAX_NEW_TOKENS = CONFIG["MAX_NEW_TOKENS"]
TEMPERATURE = CONFIG["TEMPERATURE"]

jobs = []
if MODE == "CALIBRATE_V2":
    for comp, dose in [("Belinostat", 5.0), ("Niclosamide", 5.0), ("Aspirin", 5.0), ("Trametinib", 5.0)]:
        jobs.append((comp, dose, 0, 42))
elif MODE == "STAGE1":
    for comp, arm, cid, doses in COMPOUND_PANEL:
        for dose in doses:
            for cell_idx in CONFIG["STAGE1_CELLS"]:
                for seed in CONFIG["STAGE1_SEEDS"]:
                    jobs.append((comp, dose, cell_idx, seed))
elif MODE == "STAGE2":
    target_comps = set(CONFIG["STAGE2_COMPOUNDS"])
    for comp, arm, cid, doses in COMPOUND_PANEL:
        if target_comps and comp not in target_comps:
            continue
        for dose in doses:
            for cell_idx in CONFIG["STAGE2_CELLS"]:
                for seed in CONFIG["STAGE2_SEEDS"]:
                    jobs.append((comp, dose, cell_idx, seed))
else:
    raise ValueError(f"Unknown MODE: {MODE}")

# 7. Checkpoint Resume + Seed STAGE1 from CALIBRATE_V2
CKPT_PATH = OUT_DIR / f"{MODE}_checkpoint.jsonl"
completed = {}
if CKPT_PATH.exists():
    with open(CKPT_PATH, "r", encoding="utf-8") as f:
        for line in f:
            if line.strip():
                rec = json.loads(line)
                key = (rec["compound"], float(rec["dose"]), int(rec["cell_idx"]), int(rec["seed"]), int(rec["max_new_tokens"]))
                completed[key] = rec

if MODE == "STAGE1":
    cal_v2_ckpt = OUT_DIR / "CALIBRATE_V2_checkpoint.jsonl"
    if cal_v2_ckpt.exists():
        seeded = 0
        with open(cal_v2_ckpt, "r", encoding="utf-8") as f_in, open(CKPT_PATH, "a", encoding="utf-8") as f_out:
            for line in f_in:
                if line.strip():
                    rec = json.loads(line)
                    key = (rec["compound"], float(rec["dose"]), int(rec["cell_idx"]), int(rec["seed"]), int(rec["max_new_tokens"]))
                    if key not in completed:
                        f_out.write(json.dumps(rec) + "\n")
                        completed[key] = rec
                        seeded += 1
        if seeded:
            print(f"[STAGE1] Seeded {seeded} runs from CALIBRATE_V2_checkpoint.jsonl")

pending_jobs = [
    j for j in jobs
    if (j[0], float(j[1]), int(j[2]), int(j[3]), int(MAX_NEW_TOKENS)) not in completed
]
print(f"[{MODE}] Total jobs: {len(jobs)} | Already completed: {len(completed)} | Pending: {len(pending_jobs)}")

cell_cache = {}
cell_ids_used = {}
for _, _, c_idx, _ in jobs:
    if c_idx not in cell_cache:
        cell_cache[c_idx] = load_control_cell("tahoe", cell_idx=c_idx, mean_deltas=tahoe_mean_deltas)
        cell_ids_used[c_idx] = controls_data["tahoe"]["cells"][c_idx].get("cell_id", f"cell_{c_idx}")

# 8. Execute Pending Jobs
t_start = time.time()
if torch.cuda.is_available():
    torch.cuda.reset_peak_memory_stats()

cur_bs = CONFIG["BATCH_SIZE"]
batch_times = []
batch_idx = 0

for b_start in range(0, len(pending_jobs), cur_bs):
    b_jobs = pending_jobs[b_start : b_start + cur_bs]
    b_prompts = []
    b_seeds = []
    for comp, dose, c_idx, seed in b_jobs:
        genes, ctrl_expr, baseline = cell_cache[c_idx]
        smi = ood_map[comp]["desalted_smiles"]
        b_prompts.append(build_prompt(drug_perturbation_text(comp, smi, dose), genes, ctrl_expr, baseline))
        b_seeds.append(seed)

    bt0 = time.time()
    raw_texts, cur_bs = run_batched_generation(b_prompts, b_seeds, MAX_NEW_TOKENS, TEMPERATURE, cur_bs)
    bt_elapsed = time.time() - bt0
    batch_times.append(bt_elapsed)
    batch_idx += 1

    with open(CKPT_PATH, "a", encoding="utf-8") as f:
        for (comp, dose, c_idx, seed), raw_txt in zip(b_jobs, raw_texts):
            genes, ctrl_expr, baseline = cell_cache[c_idx]
            dedup_txt = deduplicate_response(raw_txt)
            gene_to_idx = {g: i for i, g in enumerate(genes)}
            up, down = parse_output_sentence(dedup_txt, gene_to_idx)
            _, lfc_vec = reconstruct_expression(dedup_txt, genes, ctrl_expr, baseline, tahoe_decoder)

            residual_lfc = {
                g: round(float(lfc_vec[gene_to_idx[g]]) - tahoe_mdg_upper[g], 4)
                for g in SCORECARD_GENES
            }
            rec = {
                "compound": comp,
                "arm": ood_map[comp]["arm"],
                "dose": float(dose),
                "cell_idx": int(c_idx),
                "seed": int(seed),
                "max_new_tokens": int(MAX_NEW_TOKENS),
                "n_up": len(up),
                "n_down": len(down),
                "plus_only_collapse": bool(len(down) == 0),
                "raw_up": up,
                "raw_down": down,
                "residual_lfc": residual_lfc,
            }
            f.write(json.dumps(rec) + "\n")
            completed[(comp, float(dose), int(c_idx), int(seed), int(MAX_NEW_TOKENS))] = rec

    done_cnt = b_start + len(b_jobs)
    avg_bt = np.mean(batch_times)
    rem_batches = math.ceil((len(pending_jobs) - done_cnt) / max(1, cur_bs))
    print(f"[{MODE}] Progress: {done_cnt}/{len(pending_jobs)} | Batch: {bt_elapsed:.1f}s | ETA: {(rem_batches * avg_bt)/60.0:.1f}m")
    if batch_idx % 3 == 0:
        sync_to_drive(wipe_conf=False)

elapsed_min = (time.time() - t_start) / 60.0
gpu_name = torch.cuda.get_device_name(0) if torch.cuda.is_available() else "CPU"
vram_peak_gb = (torch.cuda.max_memory_allocated() / (1024 ** 3)) if torch.cuda.is_available() else 0.0
cu_burned = (elapsed_min / 60.0) * 2.73

# 9. Re-score ALL records with De-Confounded Pathway Scorecard
all_recs = []
for j in jobs:
    key = (j[0], float(j[1]), int(j[2]), int(j[3]), int(MAX_NEW_TOKENS))
    if key in completed:
        rec = dict(completed[key])
        pw = score_pathways_v2(rec["raw_up"], rec["raw_down"])
        rec.update(pw)
        all_recs.append(rec)

df = pd.DataFrame(all_recs)
neg_mask = (df["compound"].isin(["Acetaminophen", "Aspirin"])) & (df["dose"] == 5.0)
neg_baseline = float(df.loc[neg_mask, "Raw_Composite"].mean()) if neg_mask.any() else 0.0
df["Delta_vs_Neg"] = (df["Raw_Composite"] - neg_baseline).round(3)

# Aggregate by (compound, arm, dose)
agg_rows = []
for (comp, arm, dose), grp in df.groupby(["compound", "arm", "dose"]):
    om = ood_map[comp]
    signs = [1 if v >= 0 else -1 for v in grp["Delta_vs_Neg"]]
    cell_agree = "YES" if len(set(signs)) == 1 else "NO"
    # Pairwise Jaccard between cell 0 and cell 1
    jacc = 0.0
    if len(grp) >= 2:
        r0, r1 = grp.iloc[0], grp.iloc[1]
        s0 = set(r0["raw_up"] + r0["raw_down"])
        s1 = set(r1["raw_up"] + r1["raw_down"])
        jacc = round(len(s0 & s1) / max(1, len(s0 | s1)), 3)
    agg_rows.append({
        "Compound": comp,
        "Arm": arm,
        "Dose_uM": dose,
        "Tahoe_Tag": om["in_tahoe_exact"],
        "Max_Tan": om["max_tanimoto_tahoe"],
        "Metab_Hypox_Supp": round(grp["Metab_Hypox_Supp"].mean(), 3),
        "Hypoxia": round(grp["Hypoxia_slog10p"].mean(), 3),
        "EMT": round(grp["EMT_slog10p"].mean(), 3),
        "Prolif_Clean": round(grp["Prolif_Clean"].mean(), 3),
        "E2F": round(grp["E2F_slog10p"].mean(), 3),
        "UPR": round(grp["UPR_slog10p"].mean(), 3),
        "Ribo_Frac": round(grp["Ribo_Frac"].mean(), 4),
        "Raw_Composite": round(grp["Raw_Composite"].mean(), 3),
        "Delta_vs_Neg": round(grp["Delta_vs_Neg"].mean(), 3),
        "Cell_Agree": cell_agree,
        "Cell_Jaccard": jacc,
    })

agg_df = pd.DataFrame(agg_rows).sort_values("Delta_vs_Neg", ascending=False)
agg_df.to_csv(OUT_DIR / f"{MODE}_ranked_table.csv", index=False)

# Gate 1 Control Check Table
ctrl_df = agg_df[agg_df["Arm"].isin(["Positive Control", "Negative Control", "Directional Control"])]

# Top 5 TRUE_UNSEEN Cross-Field Candidates (consensus movers)
unseen_cf = agg_df[(agg_df["Arm"] == "Cross-Field") & (agg_df["Tahoe_Tag"] == "TRUE_UNSEEN")].head(5)
consensus_lines = []
for _, row in unseen_cf.iterrows():
    sub = df[(df["compound"] == row["Compound"]) & (df["dose"] == row["Dose_uM"])]
    if len(sub) >= 2:
        up0, up1 = set(sub.iloc[0]["raw_up"]), set(sub.iloc[1]["raw_up"])
        dn0, dn1 = set(sub.iloc[0]["raw_down"]), set(sub.iloc[1]["raw_down"])
        cons_up = [g for g in sub.iloc[0]["raw_up"] if g in up1][:10]
        cons_dn = [g for g in sub.iloc[0]["raw_down"] if g in dn1][:10]
    else:
        cons_up = sub.iloc[0]["raw_up"][:10]
        cons_dn = sub.iloc[0]["raw_down"][:10]
    consensus_lines.append(f"- **{row['Compound']} ({row['Dose_uM']} uM) (+):** `{', '.join(cons_up)}`")
    consensus_lines.append(f"- **{row['Compound']} ({row['Dose_uM']} uM) (-):** `{', '.join(cons_dn)}`")

in_tahoe_list = list(ood_df[ood_df["in_tahoe_exact"] == "IN_TAHOE"]["compound"])
unseen_list = list(ood_df[ood_df["in_tahoe_exact"] == "TRUE_UNSEEN"]["compound"])

rclone_status = sync_to_drive(wipe_conf=True)

report_lines = [
    f"# CellGemma DTP Experiment Report ({MODE})",
    "",
    "## 1. Runtime, VRAM & Sync Telemetry",
    f"- **GPU:** `{gpu_name}` | **Peak VRAM:** `{vram_peak_gb:.2f} GB` | **Elapsed:** `{elapsed_min:.2f} min` | **CU:** `{cu_burned:.4f}`",
    f"- **Cell IDs:** `{cell_ids_used}`",
    f"- **Completed Runs:** `{len(df)}/{len(jobs)}` | **Collapses:** `{int(df['plus_only_collapse'].sum())}`",
    f"- **rclone:** `{rclone_status}`",
    "",
    "## 2. Updated InChIKey-14 OOD Summary (21 Compounds)",
    f"- **IN_TAHOE ({len(in_tahoe_list)}):** `{', '.join(in_tahoe_list)}`",
    f"- **TRUE_UNSEEN ({len(unseen_list)}):** `{', '.join(unseen_list)}`",
    "",
    "## 3. Full Ranked Table (All 28 Compound-Dose Pairs)",
    tabulate(agg_df, headers="keys", tablefmt="github", showindex=False),
    "",
    "## 4. Gate 1 Control Check Table",
    tabulate(ctrl_df, headers="keys", tablefmt="github", showindex=False),
    "",
    "## 5. Top 5 `TRUE_UNSEEN` Cross-Field Candidates (Consensus Movers)",
    *consensus_lines,
]
report_text = "\n".join(report_lines)
(OUT_DIR / f"{MODE}_REPORT.md").write_text(report_text, encoding="utf-8")

# Final sync so STAGE1_REPORT.md and STAGE1_ranked_table.csv are in Drive
if HAS_RCLONE and os.path.exists("/root/.config/rclone/rclone.conf"):
    sync_to_drive(wipe_conf=True)

print("\n=== PASTE TO PM START ===")
print(report_text)
print("=== PASTE TO PM END ===\n")
