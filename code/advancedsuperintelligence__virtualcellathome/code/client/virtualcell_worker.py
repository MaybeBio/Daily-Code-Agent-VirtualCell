#!/usr/bin/env python3
"""VirtualCellAtHome Volunteer GPU Worker Client.

Runs Google's official `google/cellgemma-e4b` (`bf16`, `sdpa`, `T=0.7`,
`max_new_tokens=8192`) with 100% mathematically lossless sign-token speculative
decoding and minimal gzip+int16 Stage-1 packing (~8 KB per 4,096-gene task).

Loop:
  POST /api/lease -> local batched GPU inference -> POST /api/submit

Maintained by @advancedsuperintelligence.
License: 0BSD (code).
"""

from __future__ import annotations

import argparse
import base64
import gzip
import hashlib
import json
import os
import signal
import struct
import sys
import time
import urllib.error
import urllib.request
from pathlib import Path
from typing import Any

import numpy as np
import torch
import torch.nn.functional as F
from huggingface_hub import hf_hub_download
from transformers import AutoModelForCausalLM, AutoTokenizer

try:
    import pack_screen_block
except ImportError:
    sys.path.insert(0, str(Path(__file__).resolve().parent))
    import pack_screen_block

CLIENT_VERSION = "1.0"
USER_AGENT = f"VirtualCellAtHome-Worker/{CLIENT_VERSION}"
DEFAULT_API_URL = "https://virtualcellathome.advancedsuperintelligence.workers.dev"
DEFAULT_MODEL_ID = "google/cellgemma-e4b"
DEFAULT_RUNTIME_PRECISION = "pytorch-bf16"
CANARY_GENE_SYMBOLS: tuple[str, ...] = ("MYC", "TP53", "CDKN1A", "HSPA5", "ALAS2")
DURATION_BUDGET_SECONDS: dict[str, int] = {
    "10m": 600,
    "1h": 3600,
    "overnight": 28800,
}

PREAMBLE = (
    "Examine how the single-cell sample, captured in 'Source:', responds "
    "transcriptionally to the perturbation under the stated experimental "
    "conditions. You are given the dataset-wide average prediction in 'Mean "
    "Global prediction:' and you need to predict the residual from that mean "
    "to the true final expression."
)

# RDKit canonical isomeric aromatic SMILES fallback (matches worker/src/validation.ts & official CellGemma README).
# Per HF google/cellgemma-e4b Discussion #9 (Apparro, p = 0.0078), feeding uppercase PubChem Kekule SMILES
# degrades aromatic drug predictions; always canonicalize to lowercase RDKit aromatic SMILES.
COMMON_FDA_SMILES: dict[str, str] = {
    "panobinostat": "Cc1[nH]c2ccccc2c1CCNCc1ccc(/C=C/C(=O)NO)cc1",
    "lbh589": "Cc1[nH]c2ccccc2c1CCNCc1ccc(/C=C/C(=O)NO)cc1",
    "trametinib": "CC(=O)Nc1cccc(-n2c(=O)n(C3CC3)c(=O)c3c(Nc4ccc(I)cc4F)n(C)c(=O)c(C)c32)c1",
    "metformin": "CN(C)C(=N)NC(=N)N",
    "sirolimus": "CO[C@H]1C[C@@H]2CC[C@@H](C)[C@@](O)(O2)C(=O)C(=O)N2CCCC[C@H]2C(=O)O[C@H]([C@H](C)C[C@@H]2CC[C@@H](O)[C@H](OC)C2)CC(=O)[C@H](C)/C=C(\\C)[C@@H](O)[C@@H](OC)C(=O)[C@H](C)C[C@H](C)/C=C/C=C/C=C/1C",
    "rapamycin": "CO[C@H]1C[C@@H]2CC[C@@H](C)[C@@](O)(O2)C(=O)C(=O)N2CCCC[C@H]2C(=O)O[C@H]([C@H](C)C[C@@H]2CC[C@@H](O)[C@H](OC)C2)CC(=O)[C@H](C)/C=C(\\C)[C@@H](O)[C@@H](OC)C(=O)[C@H](C)C[C@H](C)/C=C/C=C/C=C/1C",
    "disulfiram": "CCN(CC)C(=S)SSC(=S)N(CC)CC",
    "niclosamide": "O=C(Nc1ccc([N+](=O)[O-])cc1Cl)c1cc(Cl)ccc1O",
    "vorinostat": "O=C(CCCCCCC(=O)Nc1ccccc1)NO",
    "saha": "O=C(CCCCCCC(=O)Nc1ccccc1)NO",
    "venetoclax": "CC1(C)CCC(CN2CCN(c3ccc(C(=O)NS(=O)(=O)c4ccc(NCC5CCOCC5)c([N+](=O)[O-])c4)c(Oc4cnc5[nH]ccc5c4)c3)CC2)=C(c2ccc(Cl)cc2)C1",
    "abt-199": "CC1(C)CCC(CN2CCN(c3ccc(C(=O)NS(=O)(=O)c4ccc(NCC5CCOCC5)c([N+](=O)[O-])c4)c(Oc4cnc5[nH]ccc5c4)c3)CC2)=C(c2ccc(Cl)cc2)C1",
    "osimertinib": "C=CC(=O)Nc1cc(Nc2nccc(-c3cn(C)c4ccccc34)n2)c(OC)cc1N(C)CCN(C)C",
    "ruxolitinib": "N#CC[C@H](C1CCCC1)n1cc(-c2ncnc3[nH]ccc23)cn1",
    "celecoxib": "Cc1ccc(-c2cc(C(F)(F)F)nn2-c2ccc(S(N)(=O)=O)cc2)cc1",
    "atorvastatin": "CC(C)c1c(C(=O)Nc2ccccc2)c(-c2ccccc2)c(-c2ccc(F)cc2)n1CC[C@@H](O)C[C@@H](O)CC(=O)O",
    "valproic acid": "CCCC(CCC)C(=O)O",
    "valproate": "CCCC(CCC)C(=O)O",
    "sotorasib": "C=CC(=O)N1CCN(c2nc(=O)n(-c3c(C)ccnc3C(C)C)c3nc(-c4c(O)cccc4F)c(F)cc23)[C@@H](C)C1",
    "amg 510": "C=CC(=O)N1CCN(c2nc(=O)n(-c3c(C)ccnc3C(C)C)c3nc(-c4c(O)cccc4F)c(F)cc23)[C@@H](C)C1",
    "bortezomib": "CC(C)CC(NC(=O)C(Cc1ccccc1)NC(=O)c1cnccn1)B(O)O",
    "olaparib": "O=C(c1cc(Cc2n[nH]c(=O)c3ccccc23)ccc1F)N1CCN(C(=O)C2CC2)CC1",
    "imatinib": "Cc1ccc(NC(=O)c2ccc(CN3CCN(C)CC3)cc2)cc1Nc1nccc(-c2cccnc2)n1",
    "erlotinib": "C#Cc1cccc(Nc2ncnc3cc(OCCOC)c(OCCOC)cc23)c1",
    "gefitinib": "COc1cc2ncnc(Nc3ccc(F)c(Cl)c3)c2cc1OCCCN1CCOCC1",
    "tamoxifen": "CCC(=C(c1ccccc1)c1ccc(OCCN(C)C)cc1)c1ccccc1",
    "aspirin": "CC(=O)Oc1ccccc1C(=O)O",
    "acetylsalicylic acid": "CC(=O)Oc1ccccc1C(=O)O",
    "furosemide": "NS(=O)(=O)c1cc(C(=O)O)c(NCc2ccco2)cc1Cl",
    "piretanide": "NS(=O)(=O)c1cc(C(=O)O)cc(N2CCCC2)c1Oc1ccccc1",
    "bumetanide": "CCCCNc1cc(C(=O)O)cc(S(N)(=O)=O)c1Oc1ccccc1",
    "dmso": "CS(C)=O",
    "dmso_tf": "CS(C)=O",
}

_RDKIT_MISSING_WARNED = False


def canonicalize_smiles_rdkit(smiles: str) -> str:
    """Convert any valid SMILES (including PubChem Kekule) to RDKit canonical isomeric aromatic SMILES.

    CellGemma was trained on RDKit canonical aromatic SMILES (e.g. `c1ccccc1`); passing
    uppercase PubChem Kekule SMILES (`C1=CC=CC=C1`) degrades prediction fidelity (HF Discussion #9).
    Gracefully returns the original SMILES (with a one-time warning) if rdkit is not installed.
    """
    global _RDKIT_MISSING_WARNED
    raw = str(smiles or "").strip()
    if not raw:
        return ""
    try:
        from rdkit import Chem, RDLogger  # type: ignore
        RDLogger.DisableLog("rdApp.*")
        mol = Chem.MolFromSmiles(raw)
        if mol is not None:
            return str(Chem.MolToSmiles(mol, isomericSmiles=True, canonical=True))
    except ImportError:
        if not _RDKIT_MISSING_WARNED:
            _RDKIT_MISSING_WARNED = True
            print(
                "[warn] rdkit not installed — cannot auto-canonicalize Kekule PubChem SMILES to RDKit aromatic format "
                "(pip install rdkit recommended per CellGemma HF Discussion #9).",
                file=sys.stderr,
                flush=True,
            )
    except Exception:
        pass
    return raw

DATASET_DEFAULT_CONTEXTS: dict[str, str] = {
    "tahoe": "A549",
    "k562": "K562",
    "rpe1": "RPE1",
    "hepg2": "HepG2",
    "jurkat": "Jurkat",
}


class MissingSmilesError(ValueError):
    """Raised when a drug perturbation lacks SMILES and is not in COMMON_FDA_SMILES."""


def lookup_fda_smiles(name: str) -> str:
    """Case-insensitive lookup in COMMON_FDA_SMILES fallback table."""
    return COMMON_FDA_SMILES.get(name.strip().lower(), "")


# ---------------------------------------------------------------------------
# Stage-1 parsing & minimal lossless packing (signed int16 + gzip + base64)
# ---------------------------------------------------------------------------

def parse_genes(text: str, gene_to_idx: dict[str, int]) -> tuple[list[str], list[str], int]:
    """Parse `+GENE` / `-GENE` ranked output against a dataset's gene vocabulary."""
    tokens = text.split()
    up: list[str] = []
    down: list[str] = []
    for tok in tokens:
        if len(tok) < 2:
            continue
        sign = tok[0]
        gene = tok[1:].upper()
        if sign == "+" and gene in gene_to_idx:
            up.append(gene)
        elif sign == "-" and gene in gene_to_idx:
            down.append(gene)
    invalid = len(tokens) - len(up) - len(down)
    return up, down, invalid


def pack_minimal_stage1(
    up: list[str],
    down: list[str],
    gene_to_idx: dict[str, int],
) -> bytes:
    """Lossless minimal Stage-1 encoding: signed int16 gene indices, gzipped.

    Up-regulated genes are encoded as `+(idx + 1)` and down-regulated genes as
    `-(idx + 1)` in little-endian signed 16-bit integers, preserving exact rank
    order within each polarity.
    """
    vals = [gene_to_idx[g] + 1 for g in up] + [-(gene_to_idx[g] + 1) for g in down]
    raw = struct.pack(f"<{len(vals)}h", *vals) if vals else b""
    return gzip.compress(raw, compresslevel=9)


def pack_stage1_b64(
    up: list[str],
    down: list[str],
    gene_to_idx: dict[str, int],
) -> tuple[str, int]:
    """Pack Stage-1 up/down gene lists into base64-encoded gzipped int16 bytes."""
    gz = pack_minimal_stage1(up, down, gene_to_idx)
    return base64.b64encode(gz).decode("ascii"), len(gz)


def unpack_stage1_b64(b64_payload: str, genes: list[str]) -> tuple[list[str], list[str]]:
    """Exact lossless inverse of `pack_stage1_b64`."""
    gz = base64.b64decode(b64_payload.encode("ascii"))
    raw = gzip.decompress(gz)
    if not raw:
        return [], []
    if len(raw) % 2 != 0:
        raise ValueError(f"Corrupt Stage-1 payload: odd byte length {len(raw)}")
    n = len(raw) // 2
    vals = struct.unpack(f"<{n}h", raw)
    up: list[str] = []
    down: list[str] = []
    n_genes = len(genes)
    for v in vals:
        if v > 0:
            idx = v - 1
            if idx >= n_genes:
                raise IndexError(f"Gene index {idx} out of range (vocab size {n_genes})")
            up.append(genes[idx])
        elif v < 0:
            idx = -v - 1
            if idx >= n_genes:
                raise IndexError(f"Gene index {idx} out of range (vocab size {n_genes})")
            down.append(genes[idx])
        else:
            raise ValueError("Invalid 0 value in signed int16 Stage-1 payload")
    return up, down


# ---------------------------------------------------------------------------
# Prompt construction & HF metadata cache
# ---------------------------------------------------------------------------

def top_genes(vec: np.ndarray, genes: list[str], k: int = 1000) -> str:
    ranked = [genes[i] for i in np.argsort(vec)[::-1] if vec[i] > 0]
    return " ".join(ranked[:k])


def build_prompt(
    perturbation_text: str,
    genes: list[str],
    ctrl_expr: np.ndarray,
    baseline: np.ndarray,
) -> str:
    return (
        f"{PREAMBLE}\n\n{perturbation_text}\n\n"
        f"Source: {top_genes(ctrl_expr, genes)}\n\n"
        f"Mean Global prediction: {top_genes(baseline, genes)}\n"
        "Target: "
    )


def wrap_gemma4_turn(prompt: str) -> str:
    return f"<bos><|turn>user\n{prompt}<turn|>\n<|turn>model\n"


class DatasetAssetCache:
    """Lazy CPU-only loader for CellGemma controls, mean deltas, and KG sentences."""

    def __init__(self, model_id: str = DEFAULT_MODEL_ID):
        self.model_id = model_id
        self._controls_all: dict[str, Any] | None = None
        self._kg_sentences: dict[str, str] | None = None
        self._mean_deltas: dict[str, dict[str, float]] = {}
        self._cell_cache: dict[tuple[str, int], tuple[list[str], dict[str, int], np.ndarray, np.ndarray]] = {}

    def _load_hf_json(self, filename: str) -> Any:
        try:
            path = hf_hub_download(self.model_id, filename, local_files_only=True)
        except Exception:
            path = hf_hub_download(self.model_id, filename, local_files_only=False)
        with open(path, encoding="utf-8") as f:
            return json.load(f)

    @property
    def controls_all(self) -> dict[str, Any]:
        if self._controls_all is None:
            self._controls_all = self._load_hf_json("controls_sample.json")
        return self._controls_all

    @property
    def kg_sentences(self) -> dict[str, str]:
        if self._kg_sentences is None:
            try:
                raw = self._load_hf_json("kg_sentences.json")
                self._kg_sentences = {k.upper(): v.strip() for k, v in raw.items()}
            except Exception as exc:
                print(f"[warn] Could not load kg_sentences.json ({exc}); falling back to raw gene symbols.", flush=True)
                self._kg_sentences = {}
        return self._kg_sentences

    def get_supported_contexts(self) -> list[str]:
        """Derive supported cell contexts from loaded controls_sample.json (fallback: ['A549', 'K562'])."""
        contexts: list[str] = []
        seen: set[str] = set()

        def _add(ctx: str) -> None:
            c = ctx.strip()
            if c and c.lower() not in seen:
                seen.add(c.lower())
                contexts.append(c)

        try:
            controls = self.controls_all
            if isinstance(controls, dict):
                for ds_key, ds_obj in controls.items():
                    found_explicit = False
                    if isinstance(ds_obj, dict):
                        for cell in ds_obj.get("cells") or []:
                            if isinstance(cell, dict):
                                raw_ctx = cell.get("cell_context") or cell.get("cell_line") or cell.get("cell_type")
                                if isinstance(raw_ctx, str) and raw_ctx.strip():
                                    _add(raw_ctx)
                                    found_explicit = True
                    if not found_explicit:
                        default_ctx = DATASET_DEFAULT_CONTEXTS.get(str(ds_key).lower())
                        if default_ctx:
                            _add(default_ctx)
        except Exception as exc:
            print(f"[warn] Could not inspect controls_sample.json for contexts ({exc}); using default ['A549', 'K562'].", flush=True)

        # Advertise verified per-line baselines supported by this worker
        for extra_ctx in ("PANC-1", "MIA PaCa-2", "AsPC-1"):
            _add(extra_ctx)

        return contexts or ["A549", "K562"]

    def load_verified_per_line_baseline(
        self,
        dataset: str,
        baseline_asset: str,
        expected_baseline_id: str | None,
        expected_sha256: str | None,
        api_base_url: str = DEFAULT_API_URL,
    ) -> tuple[list[str], dict[str, int], np.ndarray, np.ndarray]:
        """Load a pinned per-line baseline JSON (local assets dir or API URL) and FAIL CLOSED on digest mismatch."""
        ds = dataset.lower()
        cache_key = ("per_line", ds, baseline_asset, expected_sha256 or "")
        if cache_key in self._cell_cache:
            return self._cell_cache[cache_key]

        # 1. Try local repo worker/public/<baseline_asset> first, then fetch from API URL
        repo_asset_path = Path(__file__).resolve().parent.parent / "worker" / "public" / baseline_asset.lstrip("/")
        if repo_asset_path.exists():
            raw_json = json.loads(repo_asset_path.read_text(encoding="utf-8"))
        else:
            url = f"{api_base_url.rstrip('/')}/{baseline_asset.lstrip('/')}"
            req = urllib.request.Request(url, headers={"User-Agent": f"VirtualCellAtHome-Worker/{CLIENT_VERSION}"})
            with urllib.request.urlopen(req, timeout=30) as resp:
                raw_json = json.loads(resp.read().decode("utf-8"))

        actual_id = str(raw_json.get("baseline_id") or "")
        actual_sha = str(raw_json.get("baseline_sha256") or "")
        if expected_baseline_id and actual_id != expected_baseline_id:
            raise ValueError(
                f"Baseline ID mismatch for {baseline_asset}: expected '{expected_baseline_id}', got '{actual_id}'."
            )

        ctrl_list = raw_json.get("ctrl_expr")
        base_list = raw_json.get("baseline")
        if not isinstance(ctrl_list, list) or not isinstance(base_list, list) or len(ctrl_list) != len(base_list):
            raise ValueError(f"Malformed per-line baseline asset {baseline_asset}: missing ctrl_expr/baseline vectors.")

        # Recompute SHA-256 directly from payload vectors to catch tampering/corruption
        depmap_id = str(raw_json.get("depmap_id") or "")
        recomputed_src = json.dumps(
            {"depmap_id": depmap_id, "n_genes": len(ctrl_list), "ctrl_expr": ctrl_list},
            separators=(",", ":"),
        ).encode("utf-8")
        recomputed_sha = hashlib.sha256(recomputed_src).hexdigest()
        if expected_sha256 and recomputed_sha.lower() != expected_sha256.lower():
            raise ValueError(
                f"Baseline SHA-256 mismatch for {baseline_asset}: expected '{expected_sha256}', recomputed '{recomputed_sha}' (file header '{actual_sha}')."
            )

        controls = self.controls_all[ds]
        genes = [g.upper() for g in controls["genes"]]
        if len(genes) != len(ctrl_list):
            raise ValueError(f"Gene count mismatch for {baseline_asset}: expected {len(genes)}, got {len(ctrl_list)}.")
        gene_to_idx = {g: i for i, g in enumerate(genes)}
        ctrl_expr = np.asarray(ctrl_list, dtype=np.float32)
        baseline = np.asarray(base_list, dtype=np.float32)

        entry = (genes, gene_to_idx, ctrl_expr, baseline)
        self._cell_cache[cache_key] = entry
        return entry

    def get_control_cell(
        self, dataset: str, cell_index: int = 0
    ) -> tuple[list[str], dict[str, int], np.ndarray, np.ndarray]:
        ds = dataset.lower()
        key = (ds, int(cell_index))
        if key in self._cell_cache:
            return self._cell_cache[key]

        if ds not in self._mean_deltas:
            raw_md = self._load_hf_json(f"decoders/{ds}/mean_delta_global.json")
            self._mean_deltas[ds] = {k.upper(): float(v) for k, v in raw_md.items()}

        controls = self.controls_all[ds]
        genes = [g.upper() for g in controls["genes"]]
        gene_to_idx = {g: i for i, g in enumerate(genes)}
        ctrl_expr = np.asarray(controls["cells"][cell_index]["expression"], dtype=np.float32)
        mean_deltas = self._mean_deltas[ds]
        mean_vec = np.asarray([mean_deltas[g] for g in genes], dtype=np.float32)
        baseline = np.maximum(0.0, ctrl_expr + mean_vec)

        entry = (genes, gene_to_idx, ctrl_expr, baseline)
        self._cell_cache[key] = entry
        return entry

    def format_perturbation_text(self, task: dict[str, Any]) -> str:
        """Convert a leased task payload into the exact CellGemma perturbation block.

        Supports all server/client JSON shapes:
        - `perturbation_json` (JSON string or dict) and `perturbation` (dict)
        - Singular `drug` / `drug_name` / `name` + `dose` / `concentration` + `smiles`
        - Plural `drugs` (list of dicts or list of strings) + `doses` / `concentrations` + `smiles`
        - `targets`, `genes`, `knockdowns` (lists), and singular `gene`
        - `cytokine`
        """
        if task.get("perturbation_text"):
            return str(task["perturbation_text"]).strip()

        raw_pert = task.get("perturbation_json")
        if raw_pert is None:
            raw_pert = task.get("perturbation")
        if raw_pert is None:
            raw_pert = {}

        if isinstance(raw_pert, str):
            try:
                pert = json.loads(raw_pert)
            except json.JSONDecodeError:
                return raw_pert.strip()
        elif isinstance(raw_pert, dict):
            pert = raw_pert
        else:
            raise ValueError(f"Unsupported perturbation payload: {type(raw_pert)}")

        if pert.get("perturbation_text"):
            return str(pert["perturbation_text"]).strip()
        if pert.get("prompt_text"):
            return str(pert["prompt_text"]).strip()

        task_id = task.get("id") or task.get("task_id") or "unknown"
        lines: list[str] = []

        # Plural drug / combo drug format: list of dicts OR list of strings
        drugs = pert.get("drugs")
        if isinstance(drugs, list) and drugs:
            doses_list = pert.get("doses") or pert.get("concentrations") or []
            smiles_field = pert.get("smiles") or pert.get("drug_smiles") or pert.get("canonical_smiles")
            default_conc = pert.get("concentration") or pert.get("dose") or "0.5 uM"
            for idx, d in enumerate(drugs):
                if isinstance(d, dict):
                    name = str(d.get("name") or d.get("drug") or d.get("drug_name") or "").strip()
                    smiles = str(
                        d.get("smiles")
                        or d.get("drug_smiles")
                        or d.get("canonical_smiles")
                        or ""
                    ).strip()
                    conc = str(d.get("concentration") or d.get("dose") or default_conc).strip()
                else:
                    name = str(d).strip()
                    smiles = ""
                    if isinstance(smiles_field, list) and idx < len(smiles_field):
                        smiles = str(smiles_field[idx] or "").strip()
                    elif isinstance(smiles_field, dict):
                        smiles = str(smiles_field.get(name) or smiles_field.get(name.lower()) or "").strip()
                    if isinstance(doses_list, list) and idx < len(doses_list) and doses_list[idx]:
                        conc = str(doses_list[idx]).strip()
                    else:
                        conc = str(default_conc).strip()

                if not name:
                    raise ValueError(f"Empty drug name in drugs[{idx}] for task {task_id}")
                if not smiles:
                    smiles = lookup_fda_smiles(name)
                if not smiles:
                    raise MissingSmilesError(
                        f"Missing SMILES for drug '{name}' in task {task_id} (not in payload or COMMON_FDA_SMILES)"
                    )
                smiles = canonicalize_smiles_rdkit(smiles)
                lines.append(f"Drug name: {name}")
                lines.append(f"Drug SMILES: {smiles}")
                lines.append(f"Concentration: {conc}")
            return "\n".join(lines)

        # Singular drug format (`drug`, `drug_name`, or `name` with `smiles`/`dose`)
        singular_drug = pert.get("drug") or pert.get("drug_name")
        if not singular_drug and pert.get("name") and (pert.get("smiles") or pert.get("drug_smiles") or pert.get("canonical_smiles") or pert.get("dose") or pert.get("concentration")):
            singular_drug = pert.get("name")
        if singular_drug:
            name = str(singular_drug).strip()
            smiles = str(
                pert.get("smiles")
                or pert.get("drug_smiles")
                or pert.get("canonical_smiles")
                or ""
            ).strip()
            if not smiles:
                smiles = lookup_fda_smiles(name)
            if not smiles:
                raise MissingSmilesError(
                    f"Missing SMILES for drug '{name}' in task {task_id} (not in payload or COMMON_FDA_SMILES)"
                )
            smiles = canonicalize_smiles_rdkit(smiles)
            conc = str(pert.get("concentration") or pert.get("dose") or "0.5 uM").strip()
            lines.append(f"Drug name: {name}")
            lines.append(f"Drug SMILES: {smiles}")
            lines.append(f"Concentration: {conc}")
            return "\n".join(lines)

        # CRISPR knockdown (single or dual/multi): `targets`, `genes`, `knockdowns`, or singular `gene`
        genes_list = pert.get("targets") or pert.get("genes") or pert.get("knockdowns")
        if isinstance(genes_list, list) and genes_list:
            kg = self.kg_sentences
            for g in genes_list:
                sym = str(g).upper().strip()
                if not sym:
                    continue
                desc = kg.get(sym, sym)
                lines.append(f"Gene knockdown: {desc}")
            if lines:
                return "\n".join(lines)

        if pert.get("gene"):
            sym = str(pert["gene"]).upper().strip()
            desc = self.kg_sentences.get(sym, sym)
            return f"Gene knockdown: {desc}"

        # Cytokine stimulation
        if pert.get("cytokine"):
            sym = str(pert["cytokine"]).upper().strip()
            desc = self.kg_sentences.get(sym, sym)
            return f"{sym} {desc}"

        raise ValueError(f"Could not format perturbation from task: {task_id}")

    def build_task_turn(
        self, task: dict[str, Any], api_base_url: str = DEFAULT_API_URL
    ) -> tuple[str, list[str], dict[str, int]]:
        dataset = str(task.get("dataset", "tahoe")).lower()
        cell_context = str(task.get("cell_context") or "").strip()
        pert = task.get("perturbation") if isinstance(task.get("perturbation"), dict) else {}
        baseline_asset = task.get("baseline_asset") or pert.get("baseline_asset")
        baseline_id = task.get("baseline_id") or pert.get("baseline_id")
        baseline_sha256 = task.get("baseline_sha256") or pert.get("baseline_sha256")

        is_default_context = (
            (dataset == "tahoe" and (not cell_context or cell_context.upper() == "A549"))
            or (dataset == "k562" and (not cell_context or cell_context.upper() == "K562"))
        )

        if baseline_asset and not str(baseline_asset).endswith("_baseline_0.json"):
            genes, gene_to_idx, ctrl_expr, baseline = self.load_verified_per_line_baseline(
                dataset=dataset,
                baseline_asset=str(baseline_asset),
                expected_baseline_id=str(baseline_id) if baseline_id else None,
                expected_sha256=str(baseline_sha256) if baseline_sha256 else None,
                api_base_url=api_base_url,
            )
        elif not is_default_context:
            raise ValueError(
                f"Refusing to fall back to default {dataset} baseline for non-default cell_context='{cell_context}' "
                f"(missing verified per-line baseline_asset / baseline_sha256)."
            )
        else:
            cell_index = int(task.get("cell_index", 0))
            genes, gene_to_idx, ctrl_expr, baseline = self.get_control_cell(dataset, cell_index)

        if task.get("prompt"):
            prompt = str(task["prompt"])
        else:
            pert_text = self.format_perturbation_text(task)
            prompt = build_prompt(pert_text, genes, ctrl_expr, baseline)

        full_turn = prompt if prompt.startswith("<bos><|turn>") else wrap_gemma4_turn(prompt)
        return full_turn, genes, gene_to_idx


# ---------------------------------------------------------------------------
# 100% Mathematically Lossless Sign-Token Speculative Decoder (Arbitrary Batch)
# ---------------------------------------------------------------------------

def _left_pad_batch(
    token_id_lists: list[list[int]],
    pad_token_id: int,
    device: torch.device,
) -> tuple[torch.Tensor, torch.Tensor | None]:
    """Left-pad a batch of variable-length prompt token ID lists.

    Returns `(input_ids, attention_mask)`. If all prompts already have identical
    length, `attention_mask` is `None` for zero-overhead inference.
    """
    lengths = [len(ids) for ids in token_id_lists]
    max_len = max(lengths)
    if all(l == max_len for l in lengths):
        input_ids = torch.tensor(token_id_lists, dtype=torch.long, device=device)
        return input_ids, None

    padded_ids = []
    masks = []
    for ids in token_id_lists:
        pad_n = max_len - len(ids)
        padded_ids.append([pad_token_id] * pad_n + ids)
        masks.append([0] * pad_n + [1] * len(ids))
    input_ids = torch.tensor(padded_ids, dtype=torch.long, device=device)
    attention_mask = torch.tensor(masks, dtype=torch.long, device=device)
    return input_ids, attention_mask


@torch.no_grad()
def generate_sign_spec_batch(
    model: AutoModelForCausalLM,
    tokenizer: AutoTokenizer,
    prompt_token_lists: list[list[int]],
    temps: list[float],
    max_new_tokens: int = 8192,
) -> tuple[list[list[int]], dict[str, Any]]:
    """100% mathematically lossless speculative decoding for CellGemma.

    Exploits the strict alternating `['+', GENE, ' -', GENE, ' +', GENE, ...]`
    structure of CellGemma's Stage-1 output. Supports arbitrary batch sizes and
    heterogeneous prompt lengths via left-padding + `attention_mask`.

    When a speculated sign token is rejected by any row in the batch, rolls back
    the KV cache by 1 token via `past.crop()` (with Gemma 4's
    `past.activate_past_recording()` enabled right after prefill) and draws from
    the exact residual distribution `P(x | reject)`.
    """
    B = len(prompt_token_lists)
    if B == 0:
        return [], {"forward_calls": 0, "spec_attempts": 0, "spec_accepts": 0, "accept_rate": 0.0}

    device = model.device
    pad_id = tokenizer.pad_token_id if tokenizer.pad_token_id is not None else tokenizer.eos_token_id
    eot_id = tokenizer.convert_tokens_to_ids("<turn|>")
    eos_ids = {tokenizer.eos_token_id, eot_id}

    tok_plus_init = tokenizer.encode("+", add_special_tokens=False)
    tok_space_plus = tokenizer.encode(" +", add_special_tokens=False)
    tok_space_minus = tokenizer.encode(" -", add_special_tokens=False)
    if len(tok_space_plus) != 1 or len(tok_space_minus) != 1:
        raise RuntimeError(
            f"Unexpected sign tokenization: ' +'={tok_space_plus}, ' -'={tok_space_minus}"
        )
    id_plus_init = tok_plus_init[0]
    id_sp_plus = tok_space_plus[0]
    id_sp_minus = tok_space_minus[0]
    sign_ids = (id_plus_init, id_sp_plus, id_sp_minus)

    def sample_from_logits(logits_row: torch.Tensor, temp: float) -> int:
        if temp <= 0.0:
            return int(torch.argmax(logits_row).item())
        probs = F.softmax(logits_row.float() / temp, dim=-1)
        return int(torch.multinomial(probs, num_samples=1).item())

    input_ids, attention_mask = _left_pad_batch(prompt_token_lists, pad_id, device)
    ones_1 = torch.ones((B, 1), dtype=torch.long, device=device)
    ones_2 = torch.ones((B, 2), dtype=torch.long, device=device)

    # Prefill
    prefill_kwargs: dict[str, Any] = {"input_ids": input_ids, "use_cache": True}
    if attention_mask is not None:
        prefill_kwargs["attention_mask"] = attention_mask
    out = model(**prefill_kwargs)
    past = out.past_key_values
    # Required for Gemma 4 sliding-window cache rollback on past.crop()
    if hasattr(past, "activate_past_recording"):
        past.activate_past_recording()

    next_logits = out.logits[:, -1, :]

    generated: list[list[int]] = [[] for _ in range(B)]
    finished = [False] * B
    cur_tokens: list[int] = []
    for b in range(B):
        t0 = sample_from_logits(next_logits[b], temps[b])
        generated[b].append(t0)
        if t0 in eos_ids:
            finished[b] = True
        cur_tokens.append(t0)

    last_sign = [t if t in sign_ids else None for t in cur_tokens]
    cur_len = input_ids.shape[1]

    spec_attempts = 0
    spec_accepts = 0
    forward_calls = 1

    while not all(finished) and max(len(g) for g in generated) < max_new_tokens:
        can_spec = (max(len(g) for g in generated) + 2 <= max_new_tokens) and all(
            finished[b] or (cur_tokens[b] not in sign_ids and last_sign[b] is not None)
            for b in range(B)
        )

        if can_spec:
            drafts: list[int] = []
            for b in range(B):
                if finished[b]:
                    drafts.append(id_sp_plus)
                elif last_sign[b] in (id_plus_init, id_sp_plus):
                    drafts.append(id_sp_minus)
                else:
                    drafts.append(id_sp_plus)

            step_in = torch.tensor(
                [[cur_tokens[b], drafts[b]] for b in range(B)],
                dtype=torch.long,
                device=device,
            )
            step_kwargs: dict[str, Any] = {
                "input_ids": step_in,
                "past_key_values": past,
                "use_cache": True,
            }
            if attention_mask is not None:
                step_mask = torch.cat([attention_mask, ones_2], dim=1)
                step_kwargs["attention_mask"] = step_mask
            else:
                step_mask = None

            out = model(**step_kwargs)
            past = out.past_key_values
            forward_calls += 1
            cur_len += 2

            all_accepted = True
            accepted_flags: list[bool] = []
            for b in range(B):
                if finished[b]:
                    accepted_flags.append(True)
                    continue
                spec_attempts += 1
                logits0 = out.logits[b, 0, :]
                if temps[b] <= 0.0:
                    ok = int(torch.argmax(logits0).item()) == drafts[b]
                else:
                    probs0 = F.softmax(logits0.float() / temps[b], dim=-1)
                    p_draft = float(probs0[drafts[b]].item())
                    ok = float(torch.rand(1).item()) < p_draft
                accepted_flags.append(ok)
                if ok:
                    spec_accepts += 1
                else:
                    all_accepted = False

            if all_accepted:
                if step_mask is not None:
                    attention_mask = step_mask
                new_cur: list[int] = []
                for b in range(B):
                    if finished[b]:
                        new_cur.append(cur_tokens[b])
                        continue
                    sgn = drafts[b]
                    generated[b].append(sgn)
                    last_sign[b] = sgn
                    if sgn in eos_ids or len(generated[b]) >= max_new_tokens:
                        finished[b] = True
                        new_cur.append(sgn)
                        continue
                    nxt = sample_from_logits(out.logits[b, 1, :], temps[b])
                    generated[b].append(nxt)
                    if nxt in sign_ids:
                        last_sign[b] = nxt
                    if nxt in eos_ids or len(generated[b]) >= max_new_tokens:
                        finished[b] = True
                    new_cur.append(nxt)
                cur_tokens = new_cur
            else:
                # Roll back the 1 speculated KV entry
                past.crop(-1)
                cur_len -= 1
                if step_mask is not None:
                    attention_mask = step_mask[:, :-1]
                new_cur = []
                for b in range(B):
                    if finished[b]:
                        new_cur.append(cur_tokens[b])
                        continue
                    if accepted_flags[b]:
                        tok = drafts[b]
                    else:
                        logits0 = out.logits[b, 0, :]
                        if temps[b] <= 0.0:
                            tok = int(torch.argmax(logits0).item())
                        else:
                            # Exact residual distribution P(x | reject) for q(draft)=1
                            probs0 = F.softmax(logits0.float() / temps[b], dim=-1)
                            probs0[drafts[b]] = 0.0
                            s = probs0.sum()
                            if s > 0:
                                probs0 /= s
                                tok = int(torch.multinomial(probs0, num_samples=1).item())
                            else:
                                tok = drafts[b]
                    generated[b].append(tok)
                    if tok in sign_ids:
                        last_sign[b] = tok
                    if tok in eos_ids or len(generated[b]) >= max_new_tokens:
                        finished[b] = True
                    new_cur.append(tok)
                cur_tokens = new_cur
        else:
            step_in = torch.tensor([[t] for t in cur_tokens], dtype=torch.long, device=device)
            step_kwargs = {
                "input_ids": step_in,
                "past_key_values": past,
                "use_cache": True,
            }
            if attention_mask is not None:
                attention_mask = torch.cat([attention_mask, ones_1], dim=1)
                step_kwargs["attention_mask"] = attention_mask

            out = model(**step_kwargs)
            past = out.past_key_values
            forward_calls += 1
            cur_len += 1
            new_cur = []
            for b in range(B):
                if finished[b]:
                    new_cur.append(cur_tokens[b])
                    continue
                nxt = sample_from_logits(out.logits[b, 0, :], temps[b])
                generated[b].append(nxt)
                if nxt in sign_ids:
                    last_sign[b] = nxt
                if nxt in eos_ids or len(generated[b]) >= max_new_tokens:
                    finished[b] = True
                new_cur.append(nxt)
            cur_tokens = new_cur

    stats = {
        "forward_calls": forward_calls,
        "spec_attempts": spec_attempts,
        "spec_accepts": spec_accepts,
        "accept_rate": round(spec_accepts / max(1, spec_attempts), 5),
    }
    del past, out, input_ids, attention_mask
    if torch.cuda.is_available():
        torch.cuda.empty_cache()
    return generated, stats


@torch.no_grad()
def generate_standard_batch(
    model: AutoModelForCausalLM,
    tokenizer: AutoTokenizer,
    prompt_token_lists: list[list[int]],
    temperature: float,
    max_new_tokens: int = 8192,
) -> tuple[list[list[int]], dict[str, Any]]:
    """Fallback standard HuggingFace `model.generate()` path (`--no-spec`)."""
    device = model.device
    pad_id = tokenizer.pad_token_id if tokenizer.pad_token_id is not None else tokenizer.eos_token_id
    eot_id = tokenizer.convert_tokens_to_ids("<turn|>")
    input_ids, attention_mask = _left_pad_batch(prompt_token_lists, pad_id, device)
    in_len = input_ids.shape[1]

    gen_kwargs: dict[str, Any] = {
        "input_ids": input_ids,
        "max_new_tokens": max_new_tokens,
        "pad_token_id": pad_id,
        "eos_token_id": [tokenizer.eos_token_id, eot_id],
    }
    if attention_mask is not None:
        gen_kwargs["attention_mask"] = attention_mask
    if temperature > 0.0:
        gen_kwargs["do_sample"] = True
        gen_kwargs["temperature"] = temperature
    else:
        gen_kwargs["do_sample"] = False

    outputs = model.generate(**gen_kwargs)
    generated = []
    eos_set = {tokenizer.eos_token_id, eot_id, pad_id}
    for row in outputs:
        tail = row[in_len:].tolist()
        # Trim trailing pad/eos after first stop token
        trimmed: list[int] = []
        for tid in tail:
            trimmed.append(tid)
            if tid in eos_set:
                break
        generated.append(trimmed)
    del outputs, input_ids, attention_mask
    if torch.cuda.is_available():
        torch.cuda.empty_cache()
    return generated, {"forward_calls": 0, "spec_attempts": 0, "spec_accepts": 0, "accept_rate": 0.0}


# ---------------------------------------------------------------------------
# Fast 2-Step Logit-Screen Scorer (1 prefill + 2 single-token forward passes)
# ---------------------------------------------------------------------------

def resolve_gene_token_ids(
    tokenizer: AutoTokenizer,
    genes: list[str],
) -> tuple[list[str], list[int]]:
    """Map gene symbols to exact single-token vocabulary IDs for 2-step logit scoring."""
    unk_id = getattr(tokenizer, "unk_token_id", None)
    valid_genes: list[str] = []
    valid_ids: list[int] = []
    for g in genes:
        sym = str(g).strip().upper()
        if not sym:
            continue
        tid = None
        if hasattr(tokenizer, "convert_tokens_to_ids"):
            cand = tokenizer.convert_tokens_to_ids(sym)
            if isinstance(cand, int) and cand >= 0 and cand != unk_id:
                tid = cand
        if tid is None:
            enc = tokenizer.encode(sym, add_special_tokens=False)
            if len(enc) == 1 and enc[0] != unk_id:
                tid = int(enc[0])
        if tid is not None:
            valid_genes.append(sym)
            valid_ids.append(tid)
    return valid_genes, valid_ids


def _build_dual_branch_inputs(
    input_ids: torch.Tensor,
    attention_mask: torch.Tensor | None,
    id_plus: int,
    id_minus: int,
    dtype: torch.dtype,
) -> tuple[torch.Tensor, torch.Tensor, torch.Tensor]:
    """Build 1-pass dual-branch inputs appending `[+, -]` at the same position `Lb`.

    Masks out `-` attending to `+` (`mask[:, :, -1, -2] = -inf`) so a single forward pass
    produces exact 0.0-ULP equivalents of running `[prompt, +]` and `[prompt, -]` separately.
    """
    B, L = input_ids.shape
    device = input_ids.device
    plus_col = torch.full((B, 1), id_plus, dtype=torch.long, device=device)
    minus_col = torch.full((B, 1), id_minus, dtype=torch.long, device=device)
    dual_ids = torch.cat([input_ids, plus_col, minus_col], dim=1)  # [B, L+2]

    if attention_mask is None:
        base_valid = torch.ones((B, L), dtype=torch.bool, device=device)
    else:
        base_valid = attention_mask.to(dtype=torch.bool)

    # Position IDs: left-padded prompts start at 0 on first real token; both '+' and '-' share pos Lb
    pos_base = torch.cumsum(base_valid.to(torch.long), dim=1) - 1
    pos_base = torch.clamp(pos_base, min=0)
    seq_lens = base_valid.to(torch.long).sum(dim=1, keepdim=True)  # [B, 1] == Lb per row
    position_ids = torch.cat([pos_base, seq_lens, seq_lens], dim=1)  # [B, L+2]

    total = L + 2
    # Standard causal lower-triangular mask, with cross-branch entry (q=L+1, k=L) masked out
    causal = torch.tril(torch.ones((total, total), dtype=torch.bool, device=device))
    causal[L + 1, L] = False

    # Combine with key padding mask (valid keys are base_valid + both branch tokens)
    key_valid = torch.cat([base_valid, torch.ones((B, 2), dtype=torch.bool, device=device)], dim=1)  # [B, total]
    allowed = causal.unsqueeze(0) & key_valid.unsqueeze(1)  # [B, total, total]

    neg_inf = torch.finfo(dtype).min
    attn_4d = torch.zeros((B, 1, total, total), dtype=dtype, device=device)
    attn_4d.masked_fill_(~allowed.unsqueeze(1), neg_inf)
    return dual_ids, attn_4d, position_ids


def rescore_htop_archive(
    h_top_fp16: np.ndarray,
    mean_z_fp32: np.ndarray,
    lm_head_weight: np.ndarray,
    gene_token_ids: Sequence[int],
    sig_up_indices: Sequence[int],
    sig_down_indices: Sequence[int],
    softcap: float | None = 30.0,
) -> np.ndarray:
    """Zero-Transformer archive rescorer using the LSE Cancellation Theorem.

    Given saved FP16 `h_top [N, 2, H]` (branch 0 = `+`, branch 1 = `-`) and FP32 `mean_z [N, 2]`
    (mean gene logit per branch), computes exact mean-centered differential scores for any
    signature `(sig_up_indices, sig_down_indices)` by multiplying ONLY the K signature rows of
    `lm_head_weight` without ever loading the 42-layer Transformer.
    """
    h = h_top_fp16.astype(np.float32)  # [N, 2, H]
    up_toks = [int(gene_token_ids[i]) for i in sig_up_indices]
    dn_toks = [int(gene_token_ids[i]) for i in sig_down_indices]

    def _branch_mean(branch_idx: int, toks: list[int]) -> np.ndarray:
        if not toks:
            return np.zeros((h.shape[0],), dtype=np.float32)
        W_sub = lm_head_weight[toks].astype(np.float32)  # [K, H]
        z = h[:, branch_idx, :] @ W_sub.T  # [N, K]
        if softcap is not None and softcap > 0:
            z = np.tanh(z / softcap) * softcap
        # LSE cancels in mean-centered differential scores: log_softmax(z)_g - mean(log_softmax(z)) == z_g - mean_z
        return (z - mean_z_fp32[:, branch_idx : branch_idx + 1]).mean(axis=1)

    return _branch_mean(0, up_toks) + _branch_mean(1, dn_toks)


@torch.no_grad()
def score_logit_screen_single_or_batch(
    model: AutoModelForCausalLM,
    tokenizer: AutoTokenizer,
    prompt_token_lists: list[list[int]],
    gene_names: list[str],
    gene_token_ids: list[int],
    dual_branch: bool = True,
    return_hidden_archive: bool = False,
) -> tuple[list[dict[str, float]], dict[str, Any]]:
    """Fast lossless logit-screen scorer: 1-pass dual-branch (`+` and `-` together) with 2-step fallback.

    Computes `log_softmax` over the vocabulary logits and returns per-gene signed scores:
        `score(G) = ln P(gene | prompt, +) - ln P(gene | prompt, -)`
    When `return_hidden_archive=True`, also returns compact FP16 `h_top [B, 2, H]` and FP32
    `mean_z [B, 2]` in the stats dict for zero-Transformer LSE-cancellation archive rescoring.
    """
    B = len(prompt_token_lists)
    if B == 0:
        return [], {"forward_calls": 0, "n_genes": len(gene_names), "kv_reused": False, "dual_branch_used": False}
    if len(gene_names) != len(gene_token_ids):
        raise ValueError(f"gene_names ({len(gene_names)}) != gene_token_ids ({len(gene_token_ids)})")

    device = model.device
    pad_id = tokenizer.pad_token_id if tokenizer.pad_token_id is not None else tokenizer.eos_token_id
    tok_plus = tokenizer.encode("+", add_special_tokens=False)
    tok_minus = tokenizer.encode("-", add_special_tokens=False)
    if not tok_plus or not tok_minus:
        raise RuntimeError(f"Could not encode sign tokens: '+'={tok_plus}, '-'={tok_minus}")
    id_plus = int(tok_plus[0])
    id_minus = int(tok_minus[0])

    input_ids, attention_mask = _left_pad_batch(prompt_token_lists, pad_id, device)
    gene_id_tensor = torch.tensor(gene_token_ids, dtype=torch.long, device=device)

    # Fast Path: 1-Pass Dual-Branch ('+' and '-' sharing position Lb with cross-branch mask)
    if dual_branch:
        try:
            model_dtype = next(model.parameters()).dtype
            if not model_dtype.is_floating_point:
                model_dtype = torch.float32
            dual_ids, attn_4d, position_ids = _build_dual_branch_inputs(
                input_ids, attention_mask, id_plus, id_minus, model_dtype
            )
            dual_kwargs: dict[str, Any] = {
                "input_ids": dual_ids,
                "attention_mask": attn_4d,
                "position_ids": position_ids,
                "use_cache": False,
            }
            config = getattr(model, "config", None)
            if getattr(config, "model_type", None) == "gemma4_text":
                # A prebuilt 4-D mask bypasses Transformers' per-layer mask construction.
                # Both final tokens occupy the same logical position after the prompt.
                positions = torch.arange(dual_ids.shape[1], device=dual_ids.device)
                positions[-1] = positions[-2]
                outside_window = positions[None, :] <= positions[:, None] - config.sliding_window
                dual_kwargs["attention_mask"] = {
                    "full_attention": attn_4d,
                    "sliding_attention": attn_4d.masked_fill(outside_window, torch.finfo(model_dtype).min),
                }
            if return_hidden_archive:
                dual_kwargs["output_hidden_states"] = True
            out_dual = model(**dual_kwargs)
            logits_up = out_dual.logits[:, -2, :].float()
            logits_down = out_dual.logits[:, -1, :].float()
            log_probs_up = F.log_softmax(logits_up, dim=-1)
            log_probs_down = F.log_softmax(logits_down, dim=-1)
            gene_log_p_up = log_probs_up.index_select(dim=-1, index=gene_id_tensor)
            gene_log_p_down = log_probs_down.index_select(dim=-1, index=gene_id_tensor)
            diff_np = (gene_log_p_up - gene_log_p_down).detach().cpu().numpy()
            batch_scores: list[dict[str, float]] = [
                {g: float(diff_np[b, i]) for i, g in enumerate(gene_names)}
                for b in range(B)
            ]
            stats: dict[str, Any] = {
                "forward_calls": 1,
                "n_genes": len(gene_names),
                "kv_reused": False,
                "dual_branch_used": True,
            }
            if return_hidden_archive and getattr(out_dual, "hidden_states", None):
                last_h = out_dual.hidden_states[-1][:, -2:, :].detach().to(torch.float16).cpu().numpy()
                z_up_g = logits_up.index_select(dim=-1, index=gene_id_tensor)
                z_dn_g = logits_down.index_select(dim=-1, index=gene_id_tensor)
                mean_z = torch.stack([z_up_g.mean(dim=-1), z_dn_g.mean(dim=-1)], dim=1).detach().cpu().numpy().astype(np.float32)
                stats["h_top_fp16"] = last_h
                stats["mean_z_fp32"] = mean_z
            del out_dual, dual_ids, attn_4d, position_ids, logits_up, logits_down, log_probs_up, log_probs_down
            del input_ids, attention_mask, gene_id_tensor
            if torch.cuda.is_available():
                torch.cuda.empty_cache()
            return batch_scores, stats
        except Exception:
            # Graceful fallback to 2-step KV-cache path if model rejects 4D mask
            pass

    ones_1 = torch.ones((B, 1), dtype=torch.long, device=device)
    step_mask = torch.cat([attention_mask, ones_1], dim=1) if attention_mask is not None else None

    # 1) Prompt prefill (once)
    prefill_kwargs: dict[str, Any] = {"input_ids": input_ids, "use_cache": True}
    if attention_mask is not None:
        prefill_kwargs["attention_mask"] = attention_mask
    out_prefill = model(**prefill_kwargs)
    past = out_prefill.past_key_values
    if hasattr(past, "activate_past_recording"):
        past.activate_past_recording()
    forward_calls = 1

    # 2) Single-token forward pass for '+'
    plus_in = torch.full((B, 1), id_plus, dtype=torch.long, device=device)
    plus_kwargs: dict[str, Any] = {
        "input_ids": plus_in,
        "past_key_values": past,
        "use_cache": True,
    }
    if step_mask is not None:
        plus_kwargs["attention_mask"] = step_mask
    out_plus = model(**plus_kwargs)
    forward_calls += 1
    log_probs_up = F.log_softmax(out_plus.logits[:, -1, :].float(), dim=-1)
    gene_log_p_up = log_probs_up.index_select(dim=-1, index=gene_id_tensor)

    # 3) Roll back KV cache by 1 token and run single-token forward pass for '-'
    minus_in = torch.full((B, 1), id_minus, dtype=torch.long, device=device)
    kv_reused = False
    past_after_plus = out_plus.past_key_values
    if past_after_plus is not None and hasattr(past_after_plus, "crop"):
        try:
            past_after_plus.crop(-1)
            minus_kwargs: dict[str, Any] = {
                "input_ids": minus_in,
                "past_key_values": past_after_plus,
                "use_cache": False,
            }
            if step_mask is not None:
                minus_kwargs["attention_mask"] = step_mask
            out_minus = model(**minus_kwargs)
            kv_reused = True
        except Exception:
            full_minus_in = torch.cat([input_ids, minus_in], dim=1)
            fallback_kwargs: dict[str, Any] = {"input_ids": full_minus_in, "use_cache": False}
            if step_mask is not None:
                fallback_kwargs["attention_mask"] = step_mask
            out_minus = model(**fallback_kwargs)
    else:
        full_minus_in = torch.cat([input_ids, minus_in], dim=1)
        fallback_kwargs = {"input_ids": full_minus_in, "use_cache": False}
        if step_mask is not None:
            fallback_kwargs["attention_mask"] = step_mask
        out_minus = model(**fallback_kwargs)
    forward_calls += 1

    log_probs_down = F.log_softmax(out_minus.logits[:, -1, :].float(), dim=-1)
    gene_log_p_down = log_probs_down.index_select(dim=-1, index=gene_id_tensor)

    diff_np = (gene_log_p_up - gene_log_p_down).detach().cpu().numpy()
    batch_scores: list[dict[str, float]] = [
        {g: float(diff_np[b, i]) for i, g in enumerate(gene_names)}
        for b in range(B)
    ]

    del out_prefill, out_plus, out_minus, past, past_after_plus
    del input_ids, attention_mask, step_mask, gene_id_tensor, log_probs_up, log_probs_down
    if torch.cuda.is_available():
        torch.cuda.empty_cache()

    return batch_scores, {
        "forward_calls": forward_calls,
        "n_genes": len(gene_names),
        "kv_reused": kv_reused,
    }


# ---------------------------------------------------------------------------
# Startup Worker Integrity Canary
# ---------------------------------------------------------------------------

def run_startup_integrity_canary(
    tokenizer: Any,
    model: Any = None,
) -> dict[str, Any]:
    """Fail-fast startup check verifying CellGemma single-token gene vocabulary and `<turn|>`.

    Catches broken BPE/GGUF/SentencePiece conversions that silently split human gene symbols
    (e.g., `MYC`, `TP53`, `CDKN1A`, `HSPA5`, `ALAS2`) into multiple subword tokens or drop
    the Gemma 4 `<turn|>` end-of-turn special token.
    """
    unk_id = getattr(tokenizer, "unk_token_id", None)
    gene_token_ids: dict[str, int] = {}
    broken_genes: list[str] = []

    for gene in CANARY_GENE_SYMBOLS:
        enc = tokenizer.encode(gene, add_special_tokens=False)
        if not isinstance(enc, list) or len(enc) != 1 or enc[0] is None or int(enc[0]) < 0 or (unk_id is not None and int(enc[0]) == unk_id):
            broken_genes.append(f"{gene}->{enc!r}")
        else:
            gene_token_ids[gene] = int(enc[0])

    if broken_genes:
        raise RuntimeError(
            "Startup integrity canary FAILED: critical human gene symbol(s) did not tokenize to "
            f"exactly 1 valid token ({', '.join(broken_genes)}). "
            "This usually indicates a broken BPE/GGUF tokenizer or non-CellGemma checkpoint. "
            "Use the official `google/cellgemma-e4b` tokenizer in PyTorch bf16."
        )

    eot_id = tokenizer.convert_tokens_to_ids("<turn|>")
    if not isinstance(eot_id, int) or eot_id < 0 or (unk_id is not None and eot_id == unk_id):
        raise RuntimeError(
            f"Startup integrity canary FAILED: `<turn|>` resolved to invalid token ID {eot_id!r} "
            f"(unk_token_id={unk_id!r}). Ensure the official Gemma 4 / `google/cellgemma-e4b` "
            "tokenizer is loaded."
        )

    vocab_size: int | None = None
    if model is not None:
        cfg = getattr(model, "config", None)
        if cfg is not None:
            raw_vs = getattr(cfg, "vocab_size", None)
            if raw_vs is None and hasattr(cfg, "text_config"):
                raw_vs = getattr(cfg.text_config, "vocab_size", None)
            if isinstance(raw_vs, int) and raw_vs > 0:
                vocab_size = raw_vs
                max_canary_id = max(max(gene_token_ids.values()), eot_id)
                if max_canary_id >= vocab_size:
                    raise RuntimeError(
                        f"Startup integrity canary FAILED: canary token ID {max_canary_id} >= "
                        f"model vocab_size {vocab_size}."
                    )

    summary = {
        "ok": True,
        "gene_token_ids": gene_token_ids,
        "eot_token_id": int(eot_id),
        "vocab_size": vocab_size,
    }
    gene_str = ", ".join(f"{g}={tid}" for g, tid in gene_token_ids.items())
    print(f"[canary] PASS | <turn|>={eot_id} | single-token genes: {gene_str}", flush=True)
    return summary


# ---------------------------------------------------------------------------
# Control Plane HTTP Client
# ---------------------------------------------------------------------------

class VirtualCellClient:
    """Minimal zero-dependency HTTP client for VirtualCellAtHome Worker API."""

    def __init__(self, api_url: str, timeout: int = 60, max_retries: int = 3):
        self.api_url = api_url.rstrip("/")
        self.timeout = timeout
        self.max_retries = max_retries

    def _post_json(self, path: str, payload: dict[str, Any]) -> dict[str, Any]:
        url = f"{self.api_url}{path}"
        body = json.dumps(payload, separators=(",", ":")).encode("utf-8")
        headers = {
            "User-Agent": USER_AGENT,
            "Content-Type": "application/json",
            "Accept": "application/json",
        }
        last_err: Exception | None = None
        for attempt in range(1, self.max_retries + 1):
            req = urllib.request.Request(url, data=body, headers=headers, method="POST")
            try:
                with urllib.request.urlopen(req, timeout=self.timeout) as resp:
                    raw = resp.read().decode("utf-8")
                    return json.loads(raw) if raw.strip() else {}
            except urllib.error.HTTPError as e:
                err_body = e.read().decode("utf-8", errors="replace")[:500]
                if e.code < 500 and e.code != 429:
                    raise RuntimeError(f"HTTP {e.code} from {url}: {err_body}") from e
                last_err = RuntimeError(f"HTTP {e.code} from {url}: {err_body}")
            except (urllib.error.URLError, TimeoutError, OSError) as e:
                last_err = e

            if attempt < self.max_retries:
                backoff = min(30, 2 ** attempt)
                print(f"[warn] POST {path} attempt {attempt} failed ({last_err}); retrying in {backoff}s...", flush=True)
                time.sleep(backoff)

        raise RuntimeError(f"POST {url} failed after {self.max_retries} attempts: {last_err}")

    def lease(
        self,
        worker_handle: str,
        batch_size: int,
        gpu_model: str,
        model_id: str,
        model_sha: str,
        task_id: str | None = None,
        supported_contexts: list[str] | None = None,
        supported_datasets: list[str] | None = None,
    ) -> tuple[str | None, list[dict[str, Any]]]:
        payload: dict[str, Any] = {
            "worker_handle": worker_handle,
            "batch_size": batch_size,
            "n": batch_size,
            "gpu_model": gpu_model,
            "model_id": model_id,
            "model_sha": model_sha,
            "client_version": CLIENT_VERSION,
            "capabilities": ["per_line_baselines_v1"],
        }
        if task_id:
            payload["task_id"] = task_id
        if supported_contexts:
            payload["supported_contexts"] = supported_contexts
        if supported_datasets:
            payload["supported_datasets"] = supported_datasets

        resp = self._post_json("/api/lease", payload)
        lease_id = resp.get("lease_id")
        tasks = resp.get("tasks")
        if tasks is None and resp.get("task"):
            tasks = [resp["task"]]
        if not isinstance(tasks, list):
            tasks = []
        return lease_id, tasks

    def submit(
        self,
        lease_id: str | None,
        worker_handle: str,
        gpu_model: str,
        model_sha: str,
        results: list[dict[str, Any]],
        runtime_precision: str = DEFAULT_RUNTIME_PRECISION,
    ) -> dict[str, Any]:
        enriched_results: list[dict[str, Any]] = []
        for item in results:
            copy = dict(item)
            if not copy.get("attempt_id"):
                tid = str(copy.get("task_id") or "")
                b64 = str(copy.get("stage1_b64") or copy.get("stage1_int16_gz_b64") or copy.get("receipt_b64") or "")
                copy["attempt_id"] = f"att_{hashlib.sha256(f'{worker_handle}:{tid}:{b64}'.encode('utf-8')).hexdigest()[:24]}"
            enriched_results.append(copy)
        payload: dict[str, Any] = {
            "lease_id": lease_id,
            "worker_handle": worker_handle,
            "gpu_model": gpu_model,
            "model_sha": model_sha,
            "runtime_precision": runtime_precision or DEFAULT_RUNTIME_PRECISION,
            "client_version": CLIENT_VERSION,
            "submissions": enriched_results,
        }
        return self._post_json("/api/submit", payload)

    def lease_block(
        self,
        worker_handle: str,
        duration: str,
        gpu_model: str,
        model_id: str,
        model_sha: str,
        supported_contexts: list[str] | None = None,
        supported_datasets: list[str] | None = None,
    ) -> dict[str, Any]:
        """Lease disjoint 250-drug logit-screen block(s) via `POST /api/blocks/lease`."""
        payload: dict[str, Any] = {
            "worker_handle": pack_screen_block.sanitize_worker_handle(worker_handle),
            "duration": duration,
            "gpu_model": gpu_model,
            "model_id": model_id,
            "model_sha": model_sha,
            "client_version": CLIENT_VERSION,
        }
        if supported_contexts:
            payload["supported_contexts"] = supported_contexts
            payload["cell_depmap_ids"] = [
                pack_screen_block.resolve_cell_depmap_id(c) for c in supported_contexts
            ]
        if supported_datasets:
            payload["supported_datasets"] = supported_datasets
        return self._post_json("/api/blocks/lease", payload)

    def submit_block(
        self,
        gz_bytes: bytes,
        records: list[dict[str, Any]],
        block_id: str,
        lease_id: str | None,
        worker_handle: str,
        gpu_model: str,
        model_id: str,
        model_sha: str,
        source_credit: str = "",
        source_license: str = "CC-BY-4.0",
        elapsed_sec: float = 0.0,
        duration: str = "",
        runtime_precision: str = DEFAULT_RUNTIME_PRECISION,
    ) -> dict[str, Any]:
        """Upload a user-side compressed `vcah-logit-screen-v1` block to `POST /api/blocks/submit`."""
        sha256_hex = hashlib.sha256(gz_bytes).hexdigest()
        payload = pack_screen_block.build_submit_payload(
            records,
            block_id=block_id,
            lease_id=lease_id,
            worker_handle=worker_handle,
            gpu_model=gpu_model,
            model_id=model_id,
            model_sha=model_sha,
            source_credit=source_credit,
            source_license=source_license,
            packed_bytes=len(gz_bytes),
            sha256_hex=sha256_hex,
            elapsed_sec=elapsed_sec,
            duration=duration,
            runtime_precision=runtime_precision or DEFAULT_RUNTIME_PRECISION,
        )
        return self._post_json("/api/blocks/submit", payload)


# ---------------------------------------------------------------------------
# Worker orchestration
# ---------------------------------------------------------------------------

def detect_model_sha(model_id: str) -> str:
    """Resolve local HF snapshot revision SHA if cached, else short hash of model_id."""
    try:
        cfg_path = Path(hf_hub_download(model_id, "config.json", local_files_only=True))
        # Path is .../snapshots/<commit_sha>/config.json
        if cfg_path.parent.parent.name == "snapshots":
            return cfg_path.parent.name[:12]
    except Exception:
        pass
    return hashlib.sha256(model_id.encode("utf-8")).hexdigest()[:12]


def run_worker_loop(args: argparse.Namespace) -> None:
    if not torch.cuda.is_available():
        raise RuntimeError(
            "CUDA GPU not detected. VirtualCellAtHome volunteer worker requires a CUDA GPU with >= 16 GB VRAM."
        )

    gpu_model = torch.cuda.get_device_name(0)
    total_vram_bytes = torch.cuda.get_device_properties(0).total_memory
    total_vram_gb = total_vram_bytes / 1e9
    total_vram_gib = total_vram_bytes / (1024 ** 3)
    model_sha = detect_model_sha(args.model_id)

    # VRAM stability guard: when Gemma 4's past.activate_past_recording() is active
    # (speculative decoding ON) on <= 24 GiB GPUs (e.g. RTX 4090), cap inference sub-batch <= 2
    # so KV-cache recording never spills into Windows PCIe shared VRAM paging.
    infer_batch_size = max(1, int(args.batch_size))
    if not args.no_spec and total_vram_gib <= 24.5 and infer_batch_size > 2:
        print(
            f"[vram] Detected {total_vram_gib:.1f} GiB VRAM with activate_past_recording() active; "
            f"capping inference sub-batch to 2 (requested --batch-size={args.batch_size}) to avoid PCIe VRAM paging.",
            flush=True,
        )
        infer_batch_size = 2

    print(
        f"VirtualCellAtHome Worker v{CLIENT_VERSION} | handle={args.handle} | "
        f"GPU={gpu_model} ({total_vram_gb:.1f} GB VRAM)",
        flush=True,
    )
    print(
        f"API={args.api_url} | model={args.model_id}@{model_sha} | "
        f"batch_size={args.batch_size} (infer_chunk={infer_batch_size}) | "
        f"spec={'OFF' if args.no_spec else 'ON (lossless)'}"
        + (f" | task_id={args.task_id}" if args.task_id else ""),
        flush=True,
    )

    t_load = time.time()
    tokenizer = AutoTokenizer.from_pretrained(args.model_id)
    run_startup_integrity_canary(tokenizer)
    model = AutoModelForCausalLM.from_pretrained(
        args.model_id,
        device_map="auto",
        dtype=torch.bfloat16,
        attn_implementation="sdpa",
        use_kernels=False,
    ).eval()
    run_startup_integrity_canary(tokenizer, model)
    vram_gb = torch.cuda.memory_allocated() / 1e9
    print(f"Model loaded in {time.time() - t_load:.1f}s | Allocated VRAM={vram_gb:.2f} GB", flush=True)

    assets = DatasetAssetCache(args.model_id)
    supported_contexts = assets.get_supported_contexts()
    print(f"Supported cell contexts (from controls_sample.json): {supported_contexts}", flush=True)
    client = VirtualCellClient(args.api_url)

    stop_requested = False

    def _handle_sigint(signum: int, _frame: Any) -> None:
        nonlocal stop_requested
        if stop_requested:
            print("\nSecond interrupt received; exiting immediately.", flush=True)
            sys.exit(130)
        stop_requested = True
        print("\nGraceful shutdown requested (Ctrl-C) — finishing current batch before exiting...", flush=True)

    signal.signal(signal.SIGINT, _handle_sigint)
    if hasattr(signal, "SIGTERM"):
        signal.signal(signal.SIGTERM, _handle_sigint)

    effective_max_batches = args.max_batches
    if args.task_id and effective_max_batches == 0:
        effective_max_batches = 1

    session_start = time.time()
    batches_done = 0
    tasks_done = 0
    total_tokens = 0

    while not stop_requested:
        if effective_max_batches > 0 and batches_done >= effective_max_batches:
            print(f"Reached --max-batches={effective_max_batches}; exiting cleanly.", flush=True)
            break

        try:
            lease_id, tasks = client.lease(
                worker_handle=args.handle,
                batch_size=args.batch_size,
                gpu_model=gpu_model,
                model_id=args.model_id,
                model_sha=model_sha,
                task_id=args.task_id,
                supported_contexts=None if args.task_id else supported_contexts,
            )
        except Exception as e:
            print(f"[error] Lease failed: {e}. Retrying in {args.poll_interval}s...", flush=True)
            time.sleep(args.poll_interval)
            continue

        if not tasks:
            if args.task_id:
                print(f"[idle] Requested --task-id={args.task_id} is not queued (already published or not found); exiting.", flush=True)
                break
            print(f"[idle] Queue empty; sleeping {args.poll_interval}s...", flush=True)
            for _ in range(args.poll_interval):
                if stop_requested:
                    break
                time.sleep(1)
            continue

        # Prepare prompts & sort by token length to minimize left-padding waste
        prepared = []
        for t in tasks:
            tid = t.get("task_id") or t.get("id") or "unknown"
            try:
                full_turn, genes, gene_to_idx = assets.build_task_turn(t, api_base_url=args.api_url)
            except (MissingSmilesError, ValueError, KeyError) as exc:
                print(f"[warn] Skipping task {tid}: {exc}", flush=True)
                continue
            tok_ids = tokenizer.encode(full_turn, add_special_tokens=False)
            temp = float(t.get("temperature", args.temperature))
            max_new = int(t.get("max_new_tokens", args.max_new_tokens))
            prepared.append({
                "task": t,
                "task_id": tid,
                "genes": genes,
                "gene_to_idx": gene_to_idx,
                "tok_ids": tok_ids,
                "temp": temp,
                "max_new": max_new,
            })

        if not prepared:
            print(f"[warn] All {len(tasks)} leased task(s) in lease {lease_id} were skipped; continuing.", flush=True)
            if args.task_id:
                break
            continue

        prepared.sort(key=lambda item: len(item["tok_ids"]))

        torch.cuda.synchronize()
        tb0 = time.time()
        gen_lists: list[list[int]] = []
        total_spec_attempts = 0
        total_spec_accepts = 0
        for chunk_start in range(0, len(prepared), infer_batch_size):
            chunk = prepared[chunk_start : chunk_start + infer_batch_size]
            prompt_lists = [p["tok_ids"] for p in chunk]
            temps = [p["temp"] for p in chunk]
            chunk_max_new = max(p["max_new"] for p in chunk)
            if args.no_spec:
                chunk_gen, chunk_stats = generate_standard_batch(
                    model=model,
                    tokenizer=tokenizer,
                    prompt_token_lists=prompt_lists,
                    temperature=temps[0],
                    max_new_tokens=chunk_max_new,
                )
            else:
                chunk_gen, chunk_stats = generate_sign_spec_batch(
                    model=model,
                    tokenizer=tokenizer,
                    prompt_token_lists=prompt_lists,
                    temps=temps,
                    max_new_tokens=chunk_max_new,
                )
            gen_lists.extend(chunk_gen)
            total_spec_attempts += int(chunk_stats.get("spec_attempts", 0))
            total_spec_accepts += int(chunk_stats.get("spec_accepts", 0))
            torch.cuda.empty_cache()

        torch.cuda.synchronize()
        batch_sec = time.time() - tb0
        spec_stats = {
            "spec_attempts": total_spec_attempts,
            "spec_accepts": total_spec_accepts,
            "accept_rate": round(total_spec_accepts / max(1, total_spec_attempts), 5),
        }

        batch_tokens = sum(len(g) for g in gen_lists)
        agg_tps = batch_tokens / max(batch_sec, 1e-6)

        results: list[dict[str, Any]] = []
        total_packed_bytes = 0
        for item, gids in zip(prepared, gen_lists):
            text = tokenizer.decode(gids, skip_special_tokens=True).strip()
            up, down, invalid = parse_genes(text, item["gene_to_idx"])
            stage1_b64, packed_bytes = pack_stage1_b64(up, down, item["gene_to_idx"])
            total_packed_bytes += packed_bytes
            t_obj = item["task"]
            t_pert = t_obj.get("perturbation") if isinstance(t_obj.get("perturbation"), dict) else {}
            sub_entry: dict[str, Any] = {
                "task_id": item["task_id"],
                "n_up": len(up),
                "n_down": len(down),
                "n_invalid": invalid,
                "packed_bytes": packed_bytes,
                "stage1_b64": stage1_b64,
                "top_up": up[:10],
                "top_down": down[:10],
                "n_tokens": len(gids),
                "elapsed_sec": round(batch_sec / len(prepared), 2),
                "spec_accept_rate": spec_stats["accept_rate"],
            }
            b_id = t_obj.get("baseline_id") or t_pert.get("baseline_id")
            b_sha = t_obj.get("baseline_sha256") or t_pert.get("baseline_sha256")
            if b_id:
                sub_entry["baseline_id"] = b_id
            if b_sha:
                sub_entry["baseline_sha256"] = b_sha
            results.append(sub_entry)

        try:
            sub_resp = client.submit(
                lease_id=lease_id,
                worker_handle=args.handle,
                gpu_model=gpu_model,
                model_sha=model_sha,
                results=results,
                runtime_precision=args.runtime_precision,
            )
        except Exception as e:
            print(f"[error] Submit failed for lease {lease_id}: {e}", flush=True)
            continue

        batches_done += 1
        tasks_done += len(results)
        total_tokens += batch_tokens
        elapsed_total = time.time() - session_start
        tasks_per_hr = tasks_done / max(elapsed_total / 3600.0, 1e-6)

        eta_str = ""
        if args.max_batches > 0 and batches_done < args.max_batches:
            avg_batch_sec = elapsed_total / batches_done
            rem_sec = avg_batch_sec * (args.max_batches - batches_done)
            eta_str = f" | ETA={rem_sec / 60.0:.1f}m"

        accepted_msg = sub_resp.get("accepted", len(results))
        print(
            f"[batch {batches_done}] lease={lease_id} | {len(results)} tasks in {batch_sec:.1f}s "
            f"({agg_tps:.1f} agg tok/s | {tasks_per_hr:.1f} tasks/hr) | "
            f"spec_accept={spec_stats['accept_rate'] * 100:.1f}% | "
            f"packed={total_packed_bytes:,} B | accepted={accepted_msg}{eta_str}",
            flush=True,
        )

    elapsed_total = time.time() - session_start
    print(
        f"Session complete: {batches_done} batches, {tasks_done} tasks, "
        f"{total_tokens:,} tokens in {elapsed_total:.1f}s.",
        flush=True,
    )


def make_attempt_id(worker_handle: str, task_id: str, stage1_b64: str) -> str:
    """Deterministic idempotency key for a worker submission receipt."""
    h = hashlib.sha256(f"{worker_handle}:{task_id}:{stage1_b64}".encode("utf-8")).hexdigest()
    return f"att_{h[:24]}"


class LocalOutbox:
    """Durable JSONL outbox so interrupted uploads replay idempotently without losing GPU work."""

    def __init__(self, path: Path | str | None = None) -> None:
        self.path = Path(path) if path is not None else (Path.home() / ".vcah_outbox.jsonl")

    def pending(self) -> list[dict[str, Any]]:
        if not self.path.exists():
            return []
        rows: list[dict[str, Any]] = []
        for line in self.path.read_text(encoding="utf-8").splitlines():
            line = line.strip()
            if not line:
                continue
            try:
                rows.append(json.loads(line))
            except Exception:
                continue
        return rows

    def enqueue(self, record: dict[str, Any]) -> None:
        self.path.parent.mkdir(parents=True, exist_ok=True)
        existing = self.pending()
        att_id = record.get("attempt_id")
        if att_id and any(r.get("attempt_id") == att_id for r in existing):
            return
        with self.path.open("a", encoding="utf-8") as fh:
            fh.write(json.dumps(record, separators=(",", ":")) + "\n")

    def mark_sent(self, attempt_ids: set[str]) -> None:
        if not self.path.exists() or not attempt_ids:
            return
        kept = [r for r in self.pending() if r.get("attempt_id") not in attempt_ids]
        if not kept:
            self.path.unlink(missing_ok=True)
            return
        tmp = self.path.with_suffix(".tmp")
        tmp.write_text("\n".join(json.dumps(r, separators=(",", ":")) for r in kept) + "\n", encoding="utf-8")
        tmp.replace(self.path)


def _extract_all_leased_blocks(resp: dict[str, Any]) -> list[tuple[str | None, str, str, str, list[dict[str, Any]]]]:
    """Normalize a `POST /api/blocks/lease` response (plural `blocks[]` or singular `block`) into a list of tuples."""
    raw_blocks: list[dict[str, Any]] = []
    if isinstance(resp.get("blocks"), list) and resp["blocks"]:
        raw_blocks = [b for b in resp["blocks"] if isinstance(b, dict)]
    elif isinstance(resp.get("block"), dict):
        raw_blocks = [resp["block"]]
    else:
        raw_blocks = [resp]

    out: list[tuple[str | None, str, str, str, list[dict[str, Any]]]] = []
    for block_obj in raw_blocks:
        lease_id = resp.get("lease_id") or block_obj.get("lease_id")
        block_id = str(block_obj.get("block_id") or block_obj.get("id") or lease_id or f"block-{int(time.time())}")
        cell_context = str(block_obj.get("cell_context") or block_obj.get("cell_name") or resp.get("cell_context") or "A549")
        inferred_ds = "k562" if cell_context.upper() == "K562" else "tahoe"
        dataset = str(block_obj.get("dataset") or resp.get("dataset") or inferred_ds).lower()
        items = (
            block_obj.get("drugs")
            or block_obj.get("tasks")
            or block_obj.get("items")
            or resp.get("drugs")
            or resp.get("tasks")
            or []
        )
        if not isinstance(items, list):
            items = []
        out.append((lease_id, block_id, dataset, cell_context, items))
    return out


def _extract_block_items(resp: dict[str, Any]) -> tuple[str | None, str, str, str, list[dict[str, Any]]]:
    """Normalize a `POST /api/blocks/lease` response into `(lease_id, block_id, dataset, cell_context, items)`."""
    blocks = _extract_all_leased_blocks(resp)
    return blocks[0]


def _normalize_drug_task(item: dict[str, Any], default_dataset: str, default_context: str) -> dict[str, Any]:
    """Ensure a block drug entry has the shape expected by `DatasetAssetCache.build_task_turn`."""
    if item.get("perturbation_json") or item.get("perturbation") or item.get("perturbation_text") or item.get("prompt"):
        task = dict(item)
        task.setdefault("dataset", default_dataset)
        task.setdefault("cell_context", default_context)
        return task

    name = str(item.get("drug") or item.get("drug_name") or item.get("name") or "").strip()
    dose_raw = item.get("dose") or item.get("concentration")
    if not dose_raw and item.get("dose_um") is not None:
        dose_raw = f"{item['dose_um']} uM"
    pert: dict[str, Any] = {
        "drug": name,
        "smiles": str(item.get("smiles") or item.get("canonical_smiles") or item.get("drug_smiles") or "").strip(),
        "concentration": str(dose_raw or "0.5 uM").strip(),
    }
    return {
        "id": item.get("drug_id") or item.get("task_id") or item.get("id") or name,
        "dataset": str(item.get("dataset") or default_dataset).lower(),
        "cell_context": str(item.get("cell_context") or default_context),
        "cell_depmap_id": item.get("cell_depmap_id"),
        "cell_index": int(item.get("cell_index", 0)),
        "drug": name,
        "drug_name": name,
        "pubchem_cid": item.get("pubchem_cid"),
        "smiles": pert["smiles"],
        "dose": pert["concentration"],
        "dose_um": item.get("dose_um"),
        "baseline_id": item.get("baseline_id"),
        "baseline_asset": item.get("baseline_asset"),
        "baseline_sha256": item.get("baseline_sha256"),
        "baseline_file_sha256": item.get("baseline_file_sha256"),
        "model_revision": item.get("model_revision"),
        "campaign_id": item.get("campaign_id"),
        "perturbation": pert,
    }


def run_logit_screen_loop(args: argparse.Namespace) -> None:
    """Fast Logit-Screen Mode (`--mode logit-screen`): 1 prefill + 2 single-token passes per drug.

    Leases disjoint 250-drug blocks via `POST /api/blocks/lease`, scores all ~19,720 genes
    in 2 steps (`ln P(gene | prompt, +) - ln P(gene | prompt, -)`), compresses user-side via `pack_screen_block.py`
    (`vcah-logit-screen-v1`, ~600-900 B/drug), and uploads to `POST /api/blocks/submit`.
    """
    if not torch.cuda.is_available():
        raise RuntimeError(
            "CUDA GPU not detected. VirtualCellAtHome logit-screen mode requires a CUDA GPU with >= 16 GB VRAM."
        )

    gpu_model = torch.cuda.get_device_name(0)
    total_vram_gb = torch.cuda.get_device_properties(0).total_memory / 1e9
    model_sha = detect_model_sha(args.model_id)
    duration_budget_sec = DURATION_BUDGET_SECONDS.get(args.duration, 600)
    infer_batch_size = max(1, int(args.batch_size))

    print(
        f"VirtualCellAtHome Worker v{CLIENT_VERSION} [LOGIT-SCREEN] | handle={args.handle} | "
        f"GPU={gpu_model} ({total_vram_gb:.1f} GB VRAM)",
        flush=True,
    )
    print(
        f"API={args.api_url} | model={args.model_id}@{model_sha} | "
        f"duration={args.duration} ({duration_budget_sec}s) | batch_size={infer_batch_size}",
        flush=True,
    )

    t_load = time.time()
    tokenizer = AutoTokenizer.from_pretrained(args.model_id)
    run_startup_integrity_canary(tokenizer)
    model = AutoModelForCausalLM.from_pretrained(
        args.model_id,
        device_map="auto",
        dtype=torch.bfloat16,
        attn_implementation="sdpa",
        use_kernels=False,
    ).eval()
    run_startup_integrity_canary(tokenizer, model)
    vram_gb = torch.cuda.memory_allocated() / 1e9
    print(f"Model loaded in {time.time() - t_load:.1f}s | Allocated VRAM={vram_gb:.2f} GB", flush=True)

    assets = DatasetAssetCache(args.model_id)
    supported_contexts = assets.get_supported_contexts()
    client = VirtualCellClient(args.api_url)
    gene_tok_cache: dict[str, tuple[list[str], list[int]]] = {}

    save_dir = Path(args.save_blocks_dir) if args.save_blocks_dir else None
    if save_dir is not None:
        save_dir.mkdir(parents=True, exist_ok=True)

    stop_requested = False

    def _handle_sigint(signum: int, _frame: Any) -> None:
        nonlocal stop_requested
        if stop_requested:
            print("\nSecond interrupt received; exiting immediately.", flush=True)
            sys.exit(130)
        stop_requested = True
        print("\nGraceful shutdown requested (Ctrl-C) — finishing current block before exiting...", flush=True)

    signal.signal(signal.SIGINT, _handle_sigint)
    if hasattr(signal, "SIGTERM"):
        signal.signal(signal.SIGTERM, _handle_sigint)

    session_start = time.time()
    blocks_done = 0
    drugs_done = 0
    total_packed_bytes = 0

    single_drug_target = str(getattr(args, "drug", "") or "").strip()
    if single_drug_target and args.max_batches == 0:
        args.max_batches = 1

    def _build_single_drug_block() -> tuple[str | None, str, str, str, list[dict[str, Any]]]:
        cell_ctx = str(getattr(args, "cell", "A549") or "A549").strip()
        dose_val = float(getattr(args, "dose_um", 0.5) or 0.5)
        cell_map = {
            "A549": ("A549", "tahoe", "ACH-000681", None, None),
            "K562": ("K562", "k562", "ACH-000551", None, None),
            "PANC-1": ("PANC-1", "tahoe", "ACH-000164", "tahoe-plate5-dmso-ach-000164-v2", "/assets/data/tahoe_baseline_panc1_v2.json"),
            "PANC1": ("PANC-1", "tahoe", "ACH-000164", "tahoe-plate5-dmso-ach-000164-v2", "/assets/data/tahoe_baseline_panc1_v2.json"),
            "MIA PACA-2": ("MIA PaCa-2", "tahoe", "ACH-000601", "tahoe-plate5-dmso-ach-000601-v2", "/assets/data/tahoe_baseline_miapaca2_v2.json"),
            "MIAPACA-2": ("MIA PaCa-2", "tahoe", "ACH-000601", "tahoe-plate5-dmso-ach-000601-v2", "/assets/data/tahoe_baseline_miapaca2_v2.json"),
            "MIAPACA2": ("MIA PaCa-2", "tahoe", "ACH-000601", "tahoe-plate5-dmso-ach-000601-v2", "/assets/data/tahoe_baseline_miapaca2_v2.json"),
            "ASPC-1": ("AsPC-1", "tahoe", "ACH-000222", "tahoe-plate5-dmso-ach-000222-v2", "/assets/data/tahoe_baseline_aspc1_v2.json"),
            "ASPC1": ("AsPC-1", "tahoe", "ACH-000222", "tahoe-plate5-dmso-ach-000222-v2", "/assets/data/tahoe_baseline_aspc1_v2.json"),
            "A-427": ("A-427", "tahoe", "ACH-000757", "tahoe-plate5-dmso-ach-000757-v2", "/assets/data/tahoe_baseline_a427_v2.json"),
            "A427": ("A-427", "tahoe", "ACH-000757", "tahoe-plate5-dmso-ach-000757-v2", "/assets/data/tahoe_baseline_a427_v2.json"),
        }
        cell_ctx, ds_name, depmap_id, base_id, base_asset = cell_map.get(cell_ctx.upper(), (cell_ctx, "tahoe", "ACH-000681", None, None))
        resolved_name = single_drug_target
        resolved_smiles = lookup_fda_smiles(single_drug_target)
        resolved_cid = None
        try:
            info = client._request(
                "GET",
                f"/api/drug/{urllib.parse.quote(single_drug_target)}",
            )
            if isinstance(info, dict):
                resolved_name = str(info.get("canonical_name") or info.get("name") or resolved_name).strip()
                if info.get("canonical_smiles"):
                    resolved_smiles = canonicalize_smiles_rdkit(str(info["canonical_smiles"]))
                if info.get("cid"):
                    resolved_cid = int(info["cid"])
        except Exception as exc:
            print(f"[warn] Could not query /api/drug/{single_drug_target} ({exc}); using local fallback.", flush=True)
        resolved_smiles = canonicalize_smiles_rdkit(resolved_smiles)
        if not resolved_smiles:
            raise MissingSmilesError(f"Could not resolve SMILES for --drug '{single_drug_target}'.")
        slug_cell = re.sub(r"[^a-z0-9]+", "-", cell_ctx.lower()).strip("-")
        slug_drug = re.sub(r"[^a-z0-9]+", "-", resolved_name.lower()).strip("-")
        blk_id = f"single-{slug_cell}-{slug_drug}-{dose_val:g}um"
        item_dict: dict[str, Any] = {
            "drug_name": resolved_name,
            "drug": resolved_name,
            "smiles": resolved_smiles,
            "pubchem_cid": resolved_cid,
            "dose_um": dose_val,
            "dose": f"{dose_val:g} uM",
            "cell_context": cell_ctx,
            "cell_depmap_id": depmap_id,
            "dataset": ds_name,
        }
        if base_id and base_asset:
            item_dict["baseline_id"] = base_id
            item_dict["baseline_asset"] = base_asset
        return (None, blk_id, ds_name, cell_ctx, [item_dict])

    while not stop_requested:
        elapsed_so_far = time.time() - session_start
        if args.max_batches > 0 and blocks_done >= args.max_batches:
            print(f"Reached --max-batches={args.max_batches} block(s); exiting cleanly.", flush=True)
            break
        if blocks_done > 0 and elapsed_so_far >= duration_budget_sec:
            print(f"Reached --duration={args.duration} ({duration_budget_sec}s) budget; exiting cleanly.", flush=True)
            break

        if single_drug_target:
            lease_id, block_id, default_ds, default_ctx, raw_items = _build_single_drug_block()
        else:
            try:
                lease_resp = client.lease_block(
                    worker_handle=args.handle,
                    duration=args.duration,
                    gpu_model=gpu_model,
                    model_id=args.model_id,
                    model_sha=model_sha,
                    supported_contexts=supported_contexts,
                )
            except Exception as e:
                print(f"[error] Block lease failed: {e}. Retrying in {args.poll_interval}s...", flush=True)
                time.sleep(args.poll_interval)
                continue

            lease_id, block_id, default_ds, default_ctx, raw_items = _extract_block_items(lease_resp)
        if not raw_items:
            print(f"[idle] No logit-screen blocks available; sleeping {args.poll_interval}s...", flush=True)
            for _ in range(args.poll_interval):
                if stop_requested:
                    break
                time.sleep(1)
            continue

        # Prepare prompts for all drugs in the block
        prepared: list[dict[str, Any]] = []
        for raw_item in raw_items:
            task = _normalize_drug_task(raw_item, default_ds, default_ctx)
            tid = str(task.get("id") or task.get("task_id") or task.get("drug") or "unknown")
            try:
                full_turn, genes, _ = assets.build_task_turn(task)
            except (MissingSmilesError, ValueError, KeyError) as exc:
                print(f"[warn] Skipping drug {tid} in block {block_id}: {exc}", flush=True)
                continue
            ds_key = str(task.get("dataset") or default_ds).lower()
            if ds_key not in gene_tok_cache:
                gene_tok_cache[ds_key] = resolve_gene_token_ids(tokenizer, genes)
            tok_ids = tokenizer.encode(full_turn, add_special_tokens=False)
            prepared.append({
                "task": task,
                "dataset": ds_key,
                "cell_context": str(task.get("cell_context") or default_ctx),
                "drug": str(task.get("drug") or raw_item.get("drug") or raw_item.get("name") or tid),
                "drug_id": str(raw_item.get("drug_id") or raw_item.get("id") or ""),
                "smiles": str(task.get("smiles") or raw_item.get("smiles") or ""),
                "dose": str(task.get("dose") or raw_item.get("dose") or ""),
                "tok_ids": tok_ids,
            })

        if not prepared:
            print(f"[warn] All {len(raw_items)} drugs in block {block_id} were skipped; continuing.", flush=True)
            continue

        # Group by dataset so each chunk shares the same gene token ID list, sorted by prompt length
        prepared.sort(key=lambda item: (item["dataset"], len(item["tok_ids"])))

        torch.cuda.synchronize()
        tb0 = time.time()
        packed_records: list[dict[str, Any]] = []

        idx = 0
        while idx < len(prepared):
            ds_cur = prepared[idx]["dataset"]
            chunk: list[dict[str, Any]] = []
            while idx < len(prepared) and prepared[idx]["dataset"] == ds_cur and len(chunk) < infer_batch_size:
                chunk.append(prepared[idx])
                idx += 1

            valid_genes, valid_gene_ids = gene_tok_cache[ds_cur]
            chunk_scores, _ = score_logit_screen_single_or_batch(
                model=model,
                tokenizer=tokenizer,
                prompt_token_lists=[c["tok_ids"] for c in chunk],
                gene_names=valid_genes,
                gene_token_ids=valid_gene_ids,
            )

            # Compress each drug user-side immediately on CPU (strip ~19,400 background genes)
            for item, g_scores in zip(chunk, chunk_scores):
                packed_records.append(
                    pack_screen_block.pack_drug_record(
                        drug=item["drug"],
                        gene_scores=g_scores,
                        smiles=item["smiles"],
                        dose=item["dose"],
                        cell_context=item["cell_context"],
                        cell_depmap_id=str(item["task"].get("cell_depmap_id") or ""),
                        pubchem_cid=item["task"].get("pubchem_cid"),
                        dataset=item["dataset"],
                        drug_id=item["drug_id"],
                    )
                )

        torch.cuda.synchronize()
        block_sec = time.time() - tb0

        gz_bytes = pack_screen_block.pack_block_jsonl_gz(
            packed_records,
            block_id=block_id,
            dataset=default_ds,
            cell_context=default_ctx,
            model_id=args.model_id,
            worker_handle=args.handle,
            source_credit=args.source_credit or args.handle,
            source_license=args.source_license,
            duration=args.duration,
        )

        if save_dir is not None:
            out_file = save_dir / f"{block_id}.vcah-block.jsonl.gz"
            out_file.write_bytes(gz_bytes)

        try:
            sub_resp = client.submit_block(
                gz_bytes=gz_bytes,
                records=packed_records,
                block_id=block_id,
                lease_id=lease_id,
                worker_handle=args.handle,
                gpu_model=gpu_model,
                model_id=args.model_id,
                model_sha=model_sha,
                source_credit=args.source_credit or args.handle,
                source_license=args.source_license,
                elapsed_sec=block_sec,
                duration=args.duration,
                runtime_precision=args.runtime_precision,
            )
        except Exception as e:
            print(f"[error] Block submit failed for {block_id} (lease={lease_id}): {e}", flush=True)
            continue

        blocks_done += 1
        drugs_done += len(packed_records)
        total_packed_bytes += len(gz_bytes)
        b_per_drug = len(gz_bytes) / max(1, len(packed_records))
        drugs_per_sec = len(packed_records) / max(block_sec, 1e-6)
        accepted_msg = sub_resp.get("accepted", len(packed_records))

        print(
            f"[block {blocks_done}] id={block_id} | {len(packed_records)} drugs in {block_sec:.1f}s "
            f"({drugs_per_sec:.2f} drugs/s | {drugs_per_sec * 3600:.0f} drugs/hr) | "
            f"packed={len(gz_bytes):,} B ({b_per_drug:.0f} B/drug) | accepted={accepted_msg}",
            flush=True,
        )

    elapsed_total = time.time() - session_start
    print(
        f"Logit-screen session complete: {blocks_done} blocks, {drugs_done} drugs, "
        f"{total_packed_bytes:,} B uploaded in {elapsed_total:.1f}s.",
        flush=True,
    )


def parse_args(argv: list[str] | None = None) -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="VirtualCellAtHome Volunteer GPU Worker (CellGemma-e4b full Stage 1+2 & fast logit-screen)."
    )
    parser.add_argument("--api-url", default=DEFAULT_API_URL, help="VirtualCellAtHome control-plane API base URL.")
    parser.add_argument("--handle", default="anonymous", help="Public volunteer handle for leaderboard credit.")
    parser.add_argument(
        "--mode",
        choices=["full", "logit-screen"],
        default="full",
        help="Execution mode: 'full' (8,192-token Stage 1+2, default) or 'logit-screen' (fast 2-step block screening).",
    )
    parser.add_argument(
        "--duration",
        choices=["10m", "1h", "overnight"],
        default="10m",
        help="Session duration budget for --mode logit-screen (default: 10m).",
    )
    parser.add_argument("--batch-size", type=int, default=4, help="Concurrent tasks per GPU batch (default: 4).")
    parser.add_argument(
        "--task-id",
        default=None,
        help="Optional specific queued task ID to lease and run (e.g. tahoe-venetoclax-a549).",
    )
    parser.add_argument(
        "--drug",
        default="",
        help="Optional single drug name to run in --mode logit-screen (fills 1 exact tile and exits).",
    )
    parser.add_argument(
        "--cell",
        default="A549",
        help="Target cell context for single-drug --mode logit-screen (default: A549).",
    )
    parser.add_argument(
        "--dose-um",
        type=float,
        default=0.5,
        help="Target dose in uM for single-drug --mode logit-screen (default: 0.5).",
    )
    parser.add_argument(
        "--max-batches",
        type=int,
        default=0,
        help="Stop after N batches/blocks (0 = run continuously until Ctrl-C or --duration).",
    )
    parser.add_argument(
        "--no-spec",
        action="store_true",
        help="Disable lossless sign-token speculative decoding and use standard model.generate().",
    )
    parser.add_argument("--temperature", type=float, default=0.7, help="Sampling temperature (default: 0.7).")
    parser.add_argument("--max-new-tokens", type=int, default=8192, help="Max output tokens per task (default: 8192).")
    parser.add_argument("--model-id", default=DEFAULT_MODEL_ID, help="HuggingFace model ID (default: google/cellgemma-e4b).")
    parser.add_argument(
        "--runtime-precision",
        default=DEFAULT_RUNTIME_PRECISION,
        help=f"Runtime precision tag reported in submissions (default: {DEFAULT_RUNTIME_PRECISION}).",
    )
    parser.add_argument("--poll-interval", type=int, default=15, help="Seconds to wait when queue is empty (default: 15).")
    parser.add_argument("--source-credit", default="", help="Optional source credit for logit-screen blocks.")
    parser.add_argument("--source-license", default="CC-BY-4.0", help="License tag for logit-screen blocks (default: CC-BY-4.0).")
    parser.add_argument(
        "--save-blocks-dir",
        default="",
        help="Optional directory to save local *.vcah-block.jsonl.gz copies in --mode logit-screen.",
    )
    return parser.parse_args(argv)


def main(argv: list[str] | None = None) -> None:
    args = parse_args(argv)
    if args.mode == "logit-screen":
        run_logit_screen_loop(args)
    else:
        run_worker_loop(args)


if __name__ == "__main__":
    main()
